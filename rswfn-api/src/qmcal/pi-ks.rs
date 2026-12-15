//! 冻结 σ 背景下的 π 电子自洽场（π-KS，支持闭壳层与开壳层）
//!
//! 思路：
//! 1. 用 MOCV 把收敛波函数的密度拆成 π / σ 两部分：`D_π^MO`、`D_σ = D − D_π^MO`；
//!    开壳层时 α/β 两套系数分别投影，得到 `D_π^α, D_π^β` 与 `D_σ^α, D_σ^β`；
//!    闭壳层时取 `D^α = D^β = D/2` 归入同一套自旋分辨公式；
//! 2. 把 `D_σ` 冻结为背景（`J_σ`、`K_σ^α, K_σ^β`、格点上的 `ρ_σ^α, ρ_σ^β` 与
//!    `E_xc[ρ_σ]` 只算一次）；
//! 3. 只在 π 约化基里对自旋密度 `D_π^α, D_π^β` 做自洽场迭代，有效泛函为
//!
//!    `E_emb = Tr(D_π H) + Tr(D_π J_σ) + ½ Tr(D_π J[D_π])
//!             − a_x Σ_σ Tr(D_π^σ K_σ^σ) − (a_x/2) Σ_σ Tr(D_π^σ K[D_π^σ])
//!             + E_xc[ρ_π + ρ_σ] − E_xc[ρ_σ]`
//!
//!    在 `D_π = D_π^MO` 处它严格等于现有 `pi_decompose` 的 `E_π + E_πσ`；
//! 4. 允许非整数占据（π 电子数来自 MOCV 投影，一般不是整数）；
//! 5. 约束方式：
//!    - [`PiConstraint::Free`]：所有原子的 π 电子在 π 子空间内自由离域，得到 `E(π_MO)`；
//!    - [`PiConstraint::Atomic`]：不同原子的 π AO 之间去掉耦合（在 Löwdin 正交
//!      π AO 基下做原子块截断），并保持各原子的 MOCV π 布居，得到 `E(π_AO)`；
//!    - [`PiConstraint::Selective`]：按原子指定是否允许与其他原子相互作用；
//!      `true` 的原子之间允许 π 电子离域（离域型），`false` 的原子定域（定域型）。
//!
//! 离域能定义为 `E(π_MO) − E(π_AO)`（离域稳定化时通常为负）。
//!
//! 说明：复用 [`super::lks::LKS`] 的局部坐标系 π 基、格点与 π-π 双电子积分；
//! 单电子积分与 σ 势通过展开矩阵 `B` 投影到 π 基。当前要求 `l >= 2` 的壳层为
//! 笛卡尔形式（与 LKS 的局部 π 约化基约定一致）。

use std::time::{Duration, Instant};

use ndarray::{Array2, s};

use crate::base::Mole;
use crate::maths;
use crate::props::orbtprop::{mocv, obtmat};
use crate::qmcal::diis::Diis;
use crate::qmcal::guess::Guess;
use crate::qmcal::ks::{self, DFT, Spin, UksRho};
use crate::qmcal::lks::LKS;
use crate::rsint::{self, Engine, RsInt};
use crate::rsxcs::{RsXcs, XcFunc};

/// π 电子自洽场的约束方式
///
/// 约束按原子给定：`true` 表示该原子的 π 电子可与其他原子相互作用（离域型），
/// `false` 表示该原子的 π 电子定域在自身原子上（定域型，不与其他原子发生 π 耦合）。
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PiConstraint {
    /// 不约束：所有原子的 π 电子都可在 π 子空间内自由离域（`E(π_MO)`）
    Free,
    /// 所有原子的 π 电子都定域在各自原子上，不同原子间无 π 耦合（`E(π_AO)`）
    Atomic,
    /// 按原子指定：`interact[atm] == true` 的原子之间允许 π 电子离域，
    /// 其余原子定域；向量长度应等于分子原子数
    Selective(Vec<bool>),
}

impl std::fmt::Display for PiConstraint {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Free => write!(f, "Free"),
            Self::Atomic => write!(f, "Atomic"),
            Self::Selective(interact) => {
                let on = interact.iter().filter(|&&on| on).count();
                write!(f, "Selective({on}/{})", interact.len())
            }
        }
    }
}

impl PiConstraint {
    /// 由逐原子的“是否与其他原子相互作用”开关构造约束
    ///
    /// 全 `true` 等价于 [`PiConstraint::Free`]，全 `false` 等价于 [`PiConstraint::Atomic`]。
    pub fn from_interact(interact: &[bool]) -> Self {
        if interact.iter().all(|&on| on) {
            Self::Free
        } else if !interact.iter().any(|&on| on) {
            Self::Atomic
        } else {
            Self::Selective(interact.to_vec())
        }
    }
}

/// 冻结 σ 背景下的 π-Kohn-Sham 计算器
pub struct PiKs<'m> {
    /// 分子结构引用（需要包含基组与轨道系数）
    pub mole: &'m Mole,
    /// 交换相关泛函
    pub func: XcFunc,
    /// 径向格点数
    pub nrad: usize,
    /// 球面格点数
    pub lsph: usize,
    /// 最大 SCF 迭代次数
    pub max_iter: usize,
    /// 收敛阈值（相邻两次迭代的能量变化，Hartree）
    pub tol: f64,
    /// Schwarz 筛选阈值
    pub screen: f64,
    /// 双电子积分块允许占用的最大内存（字节）
    pub max_mem: usize,
}

impl<'m> PiKs<'m> {
    /// 用默认格点（100 × 74）与显式泛函创建计算器
    pub fn new(mole: &'m Mole, func: XcFunc) -> Self {
        Self::with_grid(mole, 100, 74, func)
    }

    /// 用指定格点创建计算器
    pub fn with_grid(mole: &'m Mole, nrad: usize, lsph: usize, func: XcFunc) -> Self {
        Self {
            mole,
            func,
            nrad,
            lsph,
            max_iter: 60,
            tol: 1.0e-8,
            screen: 1.0e-11,
            max_mem: 8 * 1024 * 1024 * 1024,
        }
    }

    /// 计算离域（全部原子允许相互作用）与定域（全部原子定域）两个嵌入 π-SCF，返回离域能
    pub fn run(&self) -> Result<PiDelocResult, String> {
        let interact = vec![true; self.mole.atoms.len()];
        self.run_interact(&interact)
    }

    /// 按原子的相互作用开关计算“离域/指定状态”与“全定域参考态”两个嵌入 π-SCF
    ///
    /// `interact[atm] == true` 表示原子 `atm` 的 π 电子可与其他同样为 `true`
    /// 的原子离域（相互作用）；`false` 表示定域在自身原子上。返回值中：
    /// - `mo`：按 `interact` 指定的状态（全 `true` 时为全离域态 `E(π_MO)`）；
    /// - `ao`：全定域参考态 `E(π_AO)`（所有原子间均无 π 耦合）；
    /// - `e_deloc = e_pi_mo − e_pi_ao`。
    ///
    /// 开关长度必须等于分子原子数。
    pub fn run_interact(&self, interact: &[bool]) -> Result<PiDelocResult, String> {
        let natm = self.mole.atoms.len();
        if interact.len() != natm {
            return Err(format!("原子相互作用开关长度({})与分子原子数({})不一致", interact.len(), natm));
        }
        let setup = build_setup(self.mole, self.func, self.nrad, self.lsph, self.screen, self.max_mem)?;
        let rsfun = RsXcs::with_func(self.func);
        // 静态一致性：E_emb[D_π^MO] 应等于现有 pi_mocv() 的 E_π + E_πσ
        let e_pi_mocv = setup.eval(&setup.dmat_a_init, &setup.dmat_b_init, &rsfun).e_emb;

        let mo = setup.run_scf(PiConstraint::from_interact(interact), self.max_iter, self.tol);
        let ao = setup.run_scf(PiConstraint::Atomic, self.max_iter, self.tol);
        let e_pi_mo = mo.e_emb;
        let e_pi_ao = ao.e_emb;
        Ok(PiDelocResult {
            e_pi_mocv,
            e_pi_mo,
            e_pi_ao,
            e_deloc: e_pi_mo - e_pi_ao,
            npi: setup.lks.npi,
            npi_elec: setup.npi_elec_a + setup.npi_elec_b,
            npi_elec_a: setup.npi_elec_a,
            npi_elec_b: setup.npi_elec_b,
            is_open: setup.is_open,
            pi_atos: setup.lks.pi_atos.clone(),
            mo,
            ao,
        })
    }

    /// 只跑一种约束下的嵌入 π-SCF
    pub fn run_constraint(&self, constraint: PiConstraint) -> Result<PiKsResult, String> {
        self.validate_constraint(&constraint)?;
        let setup = build_setup(self.mole, self.func, self.nrad, self.lsph, self.screen, self.max_mem)?;
        Ok(setup.run_scf(constraint, self.max_iter, self.tol))
    }

    /// 校验按原子指定的约束向量长度
    fn validate_constraint(&self, constraint: &PiConstraint) -> Result<(), String> {
        if let PiConstraint::Selective(interact) = constraint {
            let natm = self.mole.atoms.len();
            if interact.len() != natm {
                return Err(format!("原子相互作用开关长度({})与分子原子数({})不一致", interact.len(), natm));
            }
        }
        Ok(())
    }
}

/// 单次嵌入 π-SCF 的结果（α/β 两套系数、密度与轨道能）
pub struct PiKsResult {
    /// 约束方式（`Free` / `Atomic` / `Selective`）
    pub constraint: PiConstraint,
    /// 是否收敛
    pub converged: bool,
    /// 实际迭代次数
    pub niter: usize,
    /// 最后一次能量变化（Hartree）
    pub delta_eng: f64,
    /// 嵌入 π 电子能量 `E_emb`
    pub e_emb: f64,
    /// 核心部分：`Tr(D H) + Tr(D J_σ) − a_x Σ_σ Tr(D_σ K_σ)`
    pub e_core: f64,
    /// π-π 库仑部分：`½ Tr(D J_π)`
    pub e_j: f64,
    /// π-π 精确交换部分：`−(a_x/2) Σ_σ Tr(D_σ K[D_σ])`
    pub e_k: f64,
    /// 总密度（π + σ）的交换相关能 `E_xc[ρ_π + ρ_σ]`
    pub e_xc_tot: f64,
    /// σ 背景的交换相关能 `E_xc[ρ_σ]`
    pub e_xc_sigma: f64,
    /// π 约化基大小
    pub npi: usize,
    /// 总 π 电子数（α + β，可能非整数）
    pub npi_elec: f64,
    /// α π 电子数（可能非整数）
    pub npi_elec_a: f64,
    /// β π 电子数（可能非整数）
    pub npi_elec_b: f64,
    /// 输入波函数是否为开壳层
    pub is_open: bool,
    /// α 轨道占据数
    pub occs_a: Vec<f64>,
    /// β 轨道占据数
    pub occs_b: Vec<f64>,
    /// α 轨道能量
    pub obt_engs_a: Vec<f64>,
    /// β 轨道能量
    pub obt_engs_b: Vec<f64>,
    /// α 系数矩阵（π 基）
    pub cmat_a: Array2<f64>,
    /// β 系数矩阵（π 基）
    pub cmat_b: Array2<f64>,
    /// α 密度矩阵（π 基）
    pub dmat_a: Array2<f64>,
    /// β 密度矩阵（π 基）
    pub dmat_b: Array2<f64>,
    /// 总 π 密度矩阵（π 基，`dmat_a + dmat_b`）
    pub dmat_tot: Array2<f64>,
    /// π 原子轨道在完整笛卡尔基中的索引
    pub pi_atos: Vec<usize>,
    /// SCF 耗时
    pub time_scf: Duration,
}

/// 离域能计算结果
pub struct PiDelocResult {
    /// 静态 `E_emb[D_π^MO]`（闭壳层时应等于 `pi_mocv` 的 `E_π + E_πσ`）
    pub e_pi_mocv: f64,
    /// 离域 π-SCF 的 `E(π_MO)`
    pub e_pi_mo: f64,
    /// 局域 π-SCF 的 `E(π_AO)`
    pub e_pi_ao: f64,
    /// 离域能 `E(π_MO) − E(π_AO)`（离域稳定化时通常为负）
    pub e_deloc: f64,
    /// π 约化基大小
    pub npi: usize,
    /// 总 π 电子数（α + β，可能非整数）
    pub npi_elec: f64,
    /// α π 电子数
    pub npi_elec_a: f64,
    /// β π 电子数
    pub npi_elec_b: f64,
    /// 输入波函数是否为开壳层
    pub is_open: bool,
    /// π 原子轨道索引（完整笛卡尔基）
    pub pi_atos: Vec<usize>,
    /// 离域 π-SCF 详细结果
    pub mo: PiKsResult,
    /// 局域 π-SCF 详细结果
    pub ao: PiKsResult,
}

/// MOCV 拆分后的 α/β 密度矩阵（完整 raw 基）
struct MocvSpinDmats {
    is_open: bool,
    d_a: Array2<f64>,
    d_b: Array2<f64>,
    d_pi_a: Array2<f64>,
    d_pi_b: Array2<f64>,
}

/// 共享的嵌入设置（σ 背景、π 基积分、MOCV 初猜）
struct PiSetup<'m> {
    mole: &'m Mole,
    func: XcFunc,
    lks: LKS<'m>,
    is_open: bool,
    smat: Array2<f64>,
    hmat: Array2<f64>,
    emat: rsint::Mat2e,
    v_j_sig: Array2<f64>,
    v_k_sig_a: Array2<f64>,
    v_k_sig_b: Array2<f64>,
    xmat: Array2<f64>,
    s_half: Array2<f64>,
    rho_sig_a: Vec<f64>,
    rho_sig_b: Vec<f64>,
    grad_sig_a: Vec<[f64; 3]>,
    grad_sig_b: Vec<[f64; 3]>,
    e_xc_sig: f64,
    exact_x: f64,
    npi_elec_a: f64,
    npi_elec_b: f64,
    atm_of_pi: Vec<usize>,
    p_atom_a: Vec<f64>,
    p_atom_b: Vec<f64>,
    dmat_a_init: Array2<f64>,
    dmat_b_init: Array2<f64>,
}

struct EvalOut {
    f_a: Array2<f64>,
    f_b: Array2<f64>,
    e_emb: f64,
    e_core: f64,
    e_j: f64,
    e_k: f64,
    e_xc_tot: f64,
}

impl<'m> PiSetup<'m> {
    /// 给定 α/β 密度矩阵，计算有效 Fock 与能量分量
    fn eval(&self, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>, rsfun: &RsXcs) -> EvalOut {
        let npi = self.lks.npi;
        let ngrid = self.lks.grids.len();
        let rho_pi = ks::uks_rho_eao(&self.lks.chi0, &self.lks.chi1, ngrid, npi, dmat_a, dmat_b, &self.lks.blocks);

        // 总密度 = π + 冻结 σ；梯度相加后重新算 σ_αα, σ_ββ, σ_αβ
        let mut rho_a = vec![0.0; ngrid];
        let mut rho_b = vec![0.0; ngrid];
        let mut grad_a = vec![[0.0; 3]; ngrid];
        let mut grad_b = vec![[0.0; 3]; ngrid];
        let mut s_aa = vec![0.0; ngrid];
        let mut s_bb = vec![0.0; ngrid];
        let mut s_ab = vec![0.0; ngrid];
        for p in 0..ngrid {
            rho_a[p] = rho_pi.rho_a[p] + self.rho_sig_a[p];
            rho_b[p] = rho_pi.rho_b[p] + self.rho_sig_b[p];
            let ga = [
                rho_pi.grad_a[p][0] + self.grad_sig_a[p][0],
                rho_pi.grad_a[p][1] + self.grad_sig_a[p][1],
                rho_pi.grad_a[p][2] + self.grad_sig_a[p][2],
            ];
            let gb = [
                rho_pi.grad_b[p][0] + self.grad_sig_b[p][0],
                rho_pi.grad_b[p][1] + self.grad_sig_b[p][1],
                rho_pi.grad_b[p][2] + self.grad_sig_b[p][2],
            ];
            grad_a[p] = ga;
            grad_b[p] = gb;
            s_aa[p] = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
            s_bb[p] = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
            s_ab[p] = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
        }
        let (zk, vr_a, vr_b, vs_aa, vs_bb, vs_ab) = rsfun.run_spin(&rho_a, &rho_b, &s_aa, &s_bb, &s_ab);
        let rho_tot = UksRho {
            rho_a,
            rho_b,
            grad_a,
            grad_b,
            sigma_aa: s_aa,
            sigma_bb: s_bb,
            sigma_ab: s_ab,
        };
        let (xc_a, xc_b) = ks::uks_xcmat_eao(&self.lks.chi0, &self.lks.chi1, ngrid, &self.lks.weits, &self.lks.blocks, &rho_tot, &vr_a, &vr_b, &vs_aa, &vs_bb, &vs_ab);
        let e_xc_tot = ks::uks_xc_eng(&rho_tot, &zk, &self.lks.weits);

        let d_tot = dmat_a + dmat_b;
        let (j_pi, _) = rsint::jk_mat(&d_tot, &self.emat);
        let (_j_a, k_pi_a) = rsint::jk_mat(dmat_a, &self.emat);
        let (_j_b, k_pi_b) = rsint::jk_mat(dmat_b, &self.emat);

        let ax = self.exact_x;
        let f_a = &self.hmat + &self.v_j_sig - &self.v_k_sig_a * ax + &j_pi - &k_pi_a * ax + &xc_a;
        let f_b = &self.hmat + &self.v_j_sig - &self.v_k_sig_b * ax + &j_pi - &k_pi_b * ax + &xc_b;

        let tr = |a: &Array2<f64>, b: &Array2<f64>| -> f64 { (a * b).sum() };
        let e_core = tr(&d_tot, &self.hmat) + tr(&d_tot, &self.v_j_sig) - ax * (tr(dmat_a, &self.v_k_sig_a) + tr(dmat_b, &self.v_k_sig_b));
        let e_j = 0.5 * tr(&d_tot, &j_pi);
        let e_k = -0.5 * ax * (tr(dmat_a, &k_pi_a) + tr(dmat_b, &k_pi_b));
        let e_emb = e_core + e_j + e_k + e_xc_tot - self.e_xc_sig;
        EvalOut {
            f_a,
            f_b,
            e_emb,
            e_core,
            e_j,
            e_k,
            e_xc_tot,
        }
    }

    /// 约束方式转换为逐原子的相互作用开关（长度 = 分子原子数）
    fn interact_mask(&self, constraint: &PiConstraint) -> Vec<bool> {
        let natm = self.mole.atoms.len();
        match constraint {
            PiConstraint::Free => vec![true; natm],
            PiConstraint::Atomic => vec![false; natm],
            PiConstraint::Selective(interact) => interact.clone(),
        }
    }

    /// 在正交 π AO 基下屏蔽不允许的原子间 Fock 块
    ///
    /// 不同原子 i、j 之间的块只有在两侧原子都允许与其他原子相互作用时才保留，
    /// 否则置零；同原子块始终保留。
    fn mask_atomic(&self, f_ortho: &mut Array2<f64>, interact: &[bool]) {
        let npi = self.lks.npi;
        for i in 0..npi {
            let ai = self.atm_of_pi[i];
            for j in 0..npi {
                let aj = self.atm_of_pi[j];
                if ai != aj && !(interact[ai] && interact[aj]) {
                    f_ortho[(i, j)] = 0.0;
                }
            }
        }
    }

    /// 施加约束后的有效 Fock（非正交 π AO 基）
    fn effective_fock(&self, f_pi: &Array2<f64>, interact: &[bool]) -> Array2<f64> {
        if interact.iter().all(|&on| on) {
            return f_pi.clone();
        }
        let mut f_ortho = self.xmat.dot(f_pi).dot(&self.xmat);
        self.mask_atomic(&mut f_ortho, interact);
        self.s_half.dot(&f_ortho).dot(&self.s_half)
    }

    /// 由单个自旋通道的 Fock 矩阵对角化得到系数、密度、占据数与轨道能
    ///
    /// `interact` 为逐原子的相互作用开关：`true` 的原子共同构成可离域子空间；
    /// `false` 的原子各自定域，按 MOCV 原子 π 布居 `p_atom[atm]` 填充。
    /// 全 `true` 时退化为整块对角化（自由离域）。
    fn diagonalize(&self, f_pi: &Array2<f64>, interact: &[bool], npi_elec: f64, p_atom: &[f64]) -> (Array2<f64>, Array2<f64>, Vec<f64>, Vec<f64>) {
        let npi = self.lks.npi;
        let mut f_ortho = self.xmat.dot(f_pi).dot(&self.xmat);
        self.mask_atomic(&mut f_ortho, interact);

        let mut cmat_ortho = Array2::<f64>::zeros((npi, npi));
        let mut occs = vec![0.0; npi];
        let mut engs = vec![0.0; npi];
        let mut col = 0usize;
        let natm = self.mole.atoms.len();
        let all_deloc = interact.iter().all(|&on| on);
        let localized_elec: f64 = (0..natm).filter(|&atm| !interact[atm]).map(|atm| p_atom[atm]).sum();
        let mut deloc_done = false;
        for atm in 0..natm {
            let deloc = interact[atm];
            if deloc && deloc_done {
                continue;
            }
            let (idx, nele): (Vec<usize>, f64) = if deloc {
                deloc_done = true;
                let idx = (0..npi).filter(|&k| interact[self.atm_of_pi[k]]).collect();
                let nele = if all_deloc { npi_elec } else { (npi_elec - localized_elec).max(0.0) };
                (idx, nele)
            } else {
                ((0..npi).filter(|&k| self.atm_of_pi[k] == atm).collect(), p_atom[atm])
            };
            let m = idx.len();
            if m == 0 {
                continue;
            }
            let mut fb = Array2::<f64>::zeros((m, m));
            for (a, &i) in idx.iter().enumerate() {
                for (b, &j) in idx.iter().enumerate() {
                    fb[(a, b)] = f_ortho[(i, j)];
                }
            }
            let (vals, vecs) = maths::eigh(&fb);
            let occ = fill_occs(nele, m, 1.0);
            for (a, &i) in idx.iter().enumerate() {
                for k in 0..m {
                    cmat_ortho[(i, col + k)] = vecs[(a, k)];
                }
            }
            for k in 0..m {
                occs[col + k] = occ[k];
                engs[col + k] = vals[k];
            }
            col += m;
        }
        let cmat = self.xmat.dot(&cmat_ortho);
        let dmat = maths::calc_dmat(&cmat, &occs);
        (cmat, dmat, occs, engs)
    }

    /// 执行嵌入 π-SCF
    fn run_scf(&self, constraint: PiConstraint, max_iter: usize, tol: f64) -> PiKsResult {
        let interact = self.interact_mask(&constraint);
        let npi = self.lks.npi;
        let mut dmat_a = self.dmat_a_init.clone();
        let mut dmat_b = self.dmat_b_init.clone();
        let rsfun = RsXcs::with_func(self.func);
        let mut diis_a = Diis::new(8);
        let mut diis_b = Diis::new(8);
        let mut ele_eng = f64::INFINITY;
        let mut delta_eng = f64::INFINITY;
        let mut converged = false;
        let mut niter = 0usize;
        let mut cmat_a = Array2::<f64>::zeros((npi, npi));
        let mut cmat_b = Array2::<f64>::zeros((npi, npi));
        let mut occs_a = vec![0.0; npi];
        let mut occs_b = vec![0.0; npi];
        let mut obt_engs_a = vec![0.0; npi];
        let mut obt_engs_b = vec![0.0; npi];
        let mut e_core = 0.0;
        let mut e_j = 0.0;
        let mut e_k = 0.0;
        let mut e_xc_tot = 0.0;
        let t0 = Instant::now();

        for i in 1..=max_iter {
            niter = i;
            let ev = self.eval(&dmat_a, &dmat_b, &rsfun);
            let eng = ev.e_emb;
            delta_eng = (eng - ele_eng).abs();
            ele_eng = eng;
            e_core = ev.e_core;
            e_j = ev.e_j;
            e_k = ev.e_k;
            e_xc_tot = ev.e_xc_tot;
            log::info!("π-KS 迭代 {i:>3} ({constraint}): E(π) = {:>18.10}  ΔE = {:.2e}  E_xc = {:>16.8}", eng, delta_eng, e_xc_tot);
            if delta_eng < tol {
                let (ca, da, oa, ea) = self.diagonalize(&ev.f_a, &interact, self.npi_elec_a, &self.p_atom_a);
                let (cb, db, ob, eb) = self.diagonalize(&ev.f_b, &interact, self.npi_elec_b, &self.p_atom_b);
                cmat_a = ca;
                dmat_a = da;
                occs_a = oa;
                obt_engs_a = ea;
                cmat_b = cb;
                dmat_b = db;
                occs_b = ob;
                obt_engs_b = eb;
                converged = true;
                break;
            }

            let f_eff_a = self.effective_fock(&ev.f_a, &interact);
            let f_eff_b = self.effective_fock(&ev.f_b, &interact);
            let err_a = Diis::commutator(&f_eff_a, &dmat_a, &self.smat);
            let err_b = Diis::commutator(&f_eff_b, &dmat_b, &self.smat);
            let ext_a = diis_a.extrapolate(&f_eff_a, &err_a);
            let ext_b = diis_b.extrapolate(&f_eff_b, &err_b);
            let fock_a = ext_a.as_ref().unwrap_or(&f_eff_a);
            let fock_b = ext_b.as_ref().unwrap_or(&f_eff_b);
            let (ca, da_step, oa, ea) = self.diagonalize(fock_a, &interact, self.npi_elec_a, &self.p_atom_a);
            let (cb, db_step, ob, eb) = self.diagonalize(fock_b, &interact, self.npi_elec_b, &self.p_atom_b);
            cmat_a = ca;
            occs_a = oa;
            obt_engs_a = ea;
            cmat_b = cb;
            occs_b = ob;
            obt_engs_b = eb;
            if ext_a.is_some() {
                dmat_a = da_step;
            } else {
                dmat_a = &dmat_a * 0.5 + &da_step * 0.5;
            }
            if ext_b.is_some() {
                dmat_b = db_step;
            } else {
                dmat_b = &dmat_b * 0.5 + &db_step * 0.5;
            }
        }
        let time_scf = t0.elapsed();
        let dmat_tot = dmat_a.clone() + &dmat_b;
        PiKsResult {
            constraint,
            converged,
            niter,
            delta_eng,
            e_emb: ele_eng,
            e_core,
            e_j,
            e_k,
            e_xc_tot,
            e_xc_sigma: self.e_xc_sig,
            npi,
            npi_elec: self.npi_elec_a + self.npi_elec_b,
            npi_elec_a: self.npi_elec_a,
            npi_elec_b: self.npi_elec_b,
            is_open: self.is_open,
            occs_a,
            occs_b,
            obt_engs_a,
            obt_engs_b,
            cmat_a,
            cmat_b,
            dmat_a,
            dmat_b,
            dmat_tot,
            pi_atos: self.lks.pi_atos.clone(),
            time_scf,
        }
    }
}

/// 构造嵌入 π-KS 所需的全部共享数据
fn build_setup<'m>(mole: &'m Mole, func: XcFunc, nrad: usize, lsph: usize, screen: f64, max_mem: usize) -> Result<PiSetup<'m>, String> {
    if mole.coefs.is_none() {
        return Err("分子缺少轨道系数，无法做 MOCV π/σ 拆分".to_string());
    }
    if mole.basis.is_none() {
        return Err("分子缺少基组".to_string());
    }
    {
        let shls = &mole.basis().shls;
        for s in 0..shls.len() {
            let shl = shls.get(s);
            if shl.ang >= 2 && shl.form != "car" {
                return Err(format!("π-KS 需要笛卡尔形式的高角动量壳层（当前 ang={} form={}），请先统一为 car 形式", shl.ang, shl.form));
            }
        }
    }

    // 1. MOCV 拆分：α/β 各自得到 D_π 与 D_σ = D − D_π
    let split = mocv_pi_spin_dmats(mole)?;
    let d_sig_a = &split.d_a - &split.d_pi_a;
    let d_sig_b = &split.d_b - &split.d_pi_b;
    let d_sig_tot = &d_sig_a + &d_sig_b;

    // 2. 复用 LKS 的局部坐标系 π 基、格点与 χ（不运行 LKS::run）
    let lks = LKS::with_grid(mole, nrad, lsph, func, None, Guess::Sad);
    let npi = lks.npi;
    if npi == 0 {
        return Err("分子中没有 π 原子轨道".to_string());
    }

    // 3. π 基展开矩阵 B 与单电子积分
    let b = pi_proj_matrix(mole, &lks.pi_atos, &lks.ts);
    let [s_car, t_car, v_car] = RsInt::new(mole).mat1e([1, 1, 1], "car");
    let smat = b.t().dot(&s_car).dot(&b);
    let hmat = b.t().dot(&(&t_car + &v_car)).dot(&b);

    // 4. 双电子积分引擎：π-π 积分 + 冻结 σ 的库仑/交换
    let engine = Engine::new(mole, screen, max_mem);
    let emat = engine.mat2e_local_pi(&lks.ts, &lks.pi_comp, npi);
    let (j_sig, k_sig_a, k_sig_b) = engine.jk_spin(&d_sig_tot, &d_sig_a, &d_sig_b);
    let v_j_sig = b.t().dot(&j_sig).dot(&b);
    let v_k_sig_a = b.t().dot(&k_sig_a).dot(&b);
    let v_k_sig_b = b.t().dot(&k_sig_b).dot(&b);

    // 5. σ 在格点上的 α/β 密度、梯度与 E_xc[ρ_σ]（网格参数与 LKS 相同）
    let dft = DFT::new(mole, func, nrad, lsph, false, Guess::Sad, Spin::Uks);
    if dft.grids.len() != lks.grids.len() || dft.grids.iter().zip(lks.grids.iter()).any(|(a, b)| a != b) {
        return Err("π-KS: DFT 与 LKS 的格点不一致".to_string());
    }
    let rho_sig = dft.calc_rho_spin(&d_sig_a, &d_sig_b);
    let rsfun = RsXcs::with_func(func);
    let (zk_sig, _vr_a, _vr_b, _vs_aa, _vs_bb, _vs_ab) = rsfun.run_spin(&rho_sig.rho_a, &rho_sig.rho_b, &rho_sig.sigma_aa, &rho_sig.sigma_bb, &rho_sig.sigma_ab);
    let e_xc_sig = ks::uks_xc_eng(&rho_sig, &zk_sig, &dft.weits);

    // 6. MOCV π 密度按自旋投影到 π 基；电子数与各原子 π 布居（可能非整数）
    let sinv = maths::inv(&smat);
    let d_pi_a_sub = project_pi_density(&b, &s_car, &sinv, &split.d_pi_a);
    let d_pi_b_sub = project_pi_density(&b, &s_car, &sinv, &split.d_pi_b);
    let npi_elec_a = (&split.d_pi_a * &s_car).sum();
    let npi_elec_b = (&split.d_pi_b * &s_car).sum();

    let s_half = maths::matrix_phalf(&smat);
    let d_ortho_a = s_half.dot(&d_pi_a_sub).dot(&s_half);
    let d_ortho_b = s_half.dot(&d_pi_b_sub).dot(&s_half);
    let atm_of_pi: Vec<usize> = lks.pi_atos.iter().map(|&k| mole.basis().atos().cars[k].atm).collect();
    let mut p_atom_a = vec![0.0; mole.atoms.len()];
    let mut p_atom_b = vec![0.0; mole.atoms.len()];
    for (k, &atm) in atm_of_pi.iter().enumerate() {
        p_atom_a[atm] += d_ortho_a[(k, k)];
        p_atom_b[atm] += d_ortho_b[(k, k)];
    }

    // 诊断：MOCV π 密度应落在 LKS 的局部 π 子空间内
    let d_pi_tot_proj = b.dot(&(&d_pi_a_sub + &d_pi_b_sub)).dot(&b.t());
    let d_pi_tot = &split.d_pi_a + &split.d_pi_b;
    let mut res = 0.0f64;
    for (x, y) in d_pi_tot.iter().zip(d_pi_tot_proj.iter()) {
        res = res.max((x - y).abs());
    }
    if res > 1.0e-6 {
        log::warn!("π-KS: MOCV π 密度与局部 π 基投影的最大偏差 = {res:.3e}");
    }

    let xmat = maths::matrix_nhalf(&smat);
    let exact_x = func.exact_x();

    Ok(PiSetup {
        mole,
        func,
        lks,
        is_open: split.is_open,
        smat,
        hmat,
        emat,
        v_j_sig,
        v_k_sig_a,
        v_k_sig_b,
        xmat,
        s_half,
        rho_sig_a: rho_sig.rho_a,
        rho_sig_b: rho_sig.rho_b,
        grad_sig_a: rho_sig.grad_a,
        grad_sig_b: rho_sig.grad_b,
        e_xc_sig,
        exact_x,
        npi_elec_a,
        npi_elec_b,
        atm_of_pi,
        p_atom_a,
        p_atom_b,
        dmat_a_init: d_pi_a_sub,
        dmat_b_init: d_pi_b_sub,
    })
}

/// 把全基密度投影到 π 基：`D_sub = S_π^{-1} (Bᵀ S D S B) S_π^{-1}`
fn project_pi_density(b: &Array2<f64>, s_car: &Array2<f64>, sinv: &Array2<f64>, d: &Array2<f64>) -> Array2<f64> {
    let num = b.t().dot(s_car).dot(d).dot(s_car).dot(b);
    sinv.dot(&num).dot(sinv)
}

/// MOCV 投影后的 α/β 密度矩阵：`(D_α, D_β, D_π^α, D_π^β)`（完整 raw 基）
///
/// 开壳层沿用本库 `Coefs` 的布局：前一半列为 α，后一半列为 β，占据数按列给出；
/// 闭壳层（系数列数约等于基函数数）则取 `D_α = D_β = D/2`。
fn mocv_pi_spin_dmats(mole: &Mole) -> Result<MocvSpinDmats, String> {
    let coefs = mole.coefs();
    let cmat_raw = coefs.get_cmat("raw", mole);
    let nato = cmat_raw.nrows();
    let nobt = cmat_raw.ncols();
    let occs = &coefs.obt_occs;
    if occs.len() != nobt {
        return Err(format!("Coefs 占据数长度({})与系数列数({})不一致", occs.len(), nobt));
    }
    let is_open = (nobt as f64) > (nato as f64) * 1.5;

    // MOCV π 投影系数
    let (_stms, _atos, cmat_mocv) = obtmat::Calculator::new(mole).pi_mocv(&mocv::MocvDest::PiProperty);
    let mut mole_pi = mole.clone();
    mole_pi.coefs.as_mut().ok_or("分子缺少轨道系数")?.set_cmat("sph", &cmat_mocv, mole);
    let cmat_pi_raw = mole_pi.coefs().get_cmat("raw", &mole_pi).to_owned();

    let (d_a, d_b, d_pi_a, d_pi_b) = if is_open {
        if nobt % 2 != 0 {
            return Err(format!("开壳层系数列数应为偶数，当前 {nobt}"));
        }
        let half = nobt / 2;
        let cm_a = cmat_raw.slice(s![.., 0..half]).to_owned();
        let cm_b = cmat_raw.slice(s![.., half..]).to_owned();
        let oc_a: Vec<f64> = occs[..half].to_vec();
        let oc_b: Vec<f64> = occs[half..].to_vec();
        let d_a = maths::calc_dmat(&cm_a, &oc_a);
        let d_b = maths::calc_dmat(&cm_b, &oc_b);

        let pcm_a = cmat_pi_raw.slice(s![.., 0..half]).to_owned();
        let pcm_b = cmat_pi_raw.slice(s![.., half..]).to_owned();
        let d_pi_a = maths::calc_dmat(&pcm_a, &oc_a);
        let d_pi_b = maths::calc_dmat(&pcm_b, &oc_b);
        (d_a, d_b, d_pi_a, d_pi_b)
    } else {
        let d_tot = maths::calc_dmat(cmat_raw, occs);
        let d_pi_tot = maths::calc_dmat(&cmat_pi_raw, occs);
        let d_a = &d_tot * 0.5;
        let d_b = d_a.clone();
        let d_pi_a = &d_pi_tot * 0.5;
        let d_pi_b = d_pi_a.clone();
        (d_a, d_b, d_pi_a, d_pi_b)
    };
    Ok(MocvSpinDmats { is_open, d_a, d_b, d_pi_a, d_pi_b })
}

/// 把局部 π 原子轨道展开到完整笛卡尔基的矩阵 `B`（`nato_car × npi`）
///
/// 列 `k` 是局部 π 轨道 `pi_atos[k]` 在全局 car 基上的展开；与
/// [`super::lks::LKSResult::expand_coefs`] 中的投影矩阵一致。
fn pi_proj_matrix(mole: &Mole, pi_atos: &[usize], ts: &[Array2<f64>]) -> Array2<f64> {
    let shls = &mole.basis().shls;
    let uplo = shls.uplo("car");
    let nato = shls.nato("car");
    let mut ao2shl = vec![0usize; nato];
    for (s, [up, lo]) in uplo.iter().enumerate() {
        for idx in *up..*lo {
            ao2shl[idx] = s;
        }
    }
    let mut b = Array2::<f64>::zeros((nato, pi_atos.len()));
    for (k, &g) in pi_atos.iter().enumerate() {
        let s = ao2shl[g];
        let [up, _lo] = uplo[s];
        let t = &ts[s];
        let mu = g - up;
        for nu in 0..t.nrows() {
            b[(up + nu, k)] = t[(mu, nu)];
        }
    }
    b
}

/// 按 Aufbau 填充单个自旋通道的占据数（每轨道最多 `cap`，支持非整数总电子数）
fn fill_occs(nele: f64, norb: usize, cap: f64) -> Vec<f64> {
    let mut occs = vec![0.0; norb];
    let mut left = nele.max(0.0);
    for occ in occs.iter_mut() {
        if left <= 1.0e-12 {
            break;
        }
        let v = left.min(cap);
        *occ = v;
        left -= v;
    }
    occs
}
