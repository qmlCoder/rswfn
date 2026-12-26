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
//!    - [`PiConstraint::Atomic`]：不同原子的 π AO 之间去掉耦合，并保持各原子的
//!      MOCV π 布居，得到 `E(π_AO)`；
//!    - [`PiConstraint::Selective`]：按原子指定是否允许与其他原子相互作用；
//!    - [`PiConstraint::Blocks`]：多块约束，块内原子共享离域子空间、块间 Fock 耦合关闭，
//!      未列出的原子自动各自成块；每块可带显式电子数。
//!
//! 6. 定域参考采用 AO6（非正交原子块）：每个块在原始 π AO 子空间内用块重叠
//!    `S_b` 解广义本征问题 `F_b C_b = S_b C_b ε`，块间 Fock 耦合关闭，块间 AO 不必正交。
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

/// 一个 π 离域块
///
/// 块内原子共享一个离域子空间；块间 Fock 耦合关闭；未在 `Blocks` 中列出的
/// 原子自动各自成为单原子块。
#[derive(Clone, Debug, PartialEq)]
pub struct PiBlock {
    /// 块内原子索引（0 基）
    pub atoms: Vec<usize>,
    /// 显式块电子数（α+β 总数）；`None` 时使用块内各原子的 MOCV π 布居之和
    pub electrons: Option<f64>,
}

impl PiBlock {
    /// 用原子列表创建块（电子数由 MOCV π 布居决定）
    pub fn new(atoms: Vec<usize>) -> Self {
        Self { atoms, electrons: None }
    }

    /// 用原子列表与显式总电子数创建块
    pub fn with_electrons(atoms: Vec<usize>, electrons: f64) -> Self {
        Self { atoms, electrons: Some(electrons) }
    }
}

/// π 电子自洽场的约束方式
#[derive(Clone, Debug, PartialEq)]
pub enum PiConstraint {
    /// 不约束：所有原子的 π 电子都可在 π 子空间内自由离域（`E(π_MO)`）
    Free,
    /// 所有原子的 π 电子都定域在各自原子上，不同原子间无 π 耦合（`E(π_AO)`）
    Atomic,
    /// 按原子指定：`interact[atm] == true` 的原子之间允许 π 电子离域，
    /// 其余原子定域；向量长度应等于分子原子数
    Selective(Vec<bool>),
    /// 多块约束：每个块内原子共享离域子空间，块间 Fock 耦合关闭；
    /// 未列出的原子自动各自成块
    Blocks(Vec<PiBlock>),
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
            Self::Blocks(blocks) => write!(f, "Blocks({})", blocks.len()),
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
            max_iter: 200,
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
        let constraint = PiConstraint::from_interact(interact);
        self.validate_constraint(&constraint)?;
        let setup = build_setup(self.mole, self.func, self.nrad, self.lsph, self.screen, self.max_mem)?;
        let rsfun = RsXcs::with_func(self.func);
        // 静态一致性：E_emb[D_π^MO] 应等于现有 pi_mocv() 的 E_π + E_πσ
        let e_pi_mocv = setup.eval(&setup.dmat_a_init, &setup.dmat_b_init, &rsfun).e_emb;

        let mo = setup.run_scf(constraint, self.max_iter, self.tol)?;
        let ao = setup.run_scf(PiConstraint::Atomic, self.max_iter, self.tol)?;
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

    /// 多块约束计算：同时给出全离域参考 `E(π_MO)`、全定域参考 `E(π_AO)` 与
    /// 多块约束态 `E(blocks)`
    pub fn run_blocks(&self, blocks: Vec<PiBlock>) -> Result<PiBlocksResult, String> {
        let constraint = PiConstraint::Blocks(blocks);
        self.validate_constraint(&constraint)?;
        let setup = build_setup(self.mole, self.func, self.nrad, self.lsph, self.screen, self.max_mem)?;
        let rsfun = RsXcs::with_func(self.func);
        let e_pi_mocv = setup.eval(&setup.dmat_a_init, &setup.dmat_b_init, &rsfun).e_emb;

        let mo = setup.run_scf(PiConstraint::Free, self.max_iter, self.tol)?;
        let ao = setup.run_scf(PiConstraint::Atomic, self.max_iter, self.tol)?;
        let blk = setup.run_scf(constraint, self.max_iter, self.tol)?;
        let e_pi_mo = mo.e_emb;
        let e_pi_ao = ao.e_emb;
        let e_blocks = blk.e_emb;
        Ok(PiBlocksResult {
            e_pi_mocv,
            e_pi_mo,
            e_pi_ao,
            e_blocks,
            e_blocks_minus_mo: e_blocks - e_pi_mo,
            e_blocks_minus_ao: e_blocks - e_pi_ao,
            npi: setup.lks.npi,
            npi_elec: setup.npi_elec_a + setup.npi_elec_b,
            npi_elec_a: setup.npi_elec_a,
            npi_elec_b: setup.npi_elec_b,
            is_open: setup.is_open,
            pi_atos: setup.lks.pi_atos.clone(),
            mo,
            ao,
            blocks: blk,
        })
    }

    /// 只跑一种约束下的嵌入 π-SCF
    pub fn run_constraint(&self, constraint: PiConstraint) -> Result<PiKsResult, String> {
        self.validate_constraint(&constraint)?;
        let setup = build_setup(self.mole, self.func, self.nrad, self.lsph, self.screen, self.max_mem)?;
        setup.run_scf(constraint, self.max_iter, self.tol)
    }

    /// 校验按原子/块指定的约束
    fn validate_constraint(&self, constraint: &PiConstraint) -> Result<(), String> {
        let natm = self.mole.atoms.len();
        match constraint {
            PiConstraint::Selective(interact) => {
                if interact.len() != natm {
                    return Err(format!("原子相互作用开关长度({})与分子原子数({})不一致", interact.len(), natm));
                }
            }
            PiConstraint::Blocks(blocks) => {
                let mut seen = vec![false; natm];
                for (bi, blk) in blocks.iter().enumerate() {
                    if blk.atoms.is_empty() {
                        return Err(format!("第 {} 个 π 块没有原子", bi + 1));
                    }
                    for &atm in &blk.atoms {
                        if atm >= natm {
                            return Err(format!("π 块 {} 的原子索引 {atm} 越界（分子共有 {natm} 个原子）", bi + 1));
                        }
                        if seen[atm] {
                            return Err(format!("原子 {} 在多个 π 块中重复出现", atm + 1));
                        }
                        seen[atm] = true;
                    }
                    if let Some(e) = blk.electrons {
                        if !e.is_finite() || e < 0.0 {
                            return Err(format!("π 块 {} 的电子数无效: {e}", bi + 1));
                        }
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }
}

/// 单次嵌入 π-SCF 的结果（α/β 两套系数、密度与轨道能）
pub struct PiKsResult {
    /// 约束方式（`Free` / `Atomic` / `Selective` / `Blocks`）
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

/// 多块约束的计算结果
pub struct PiBlocksResult {
    /// 静态 `E_emb[D_π^MO]`
    pub e_pi_mocv: f64,
    /// 离域参考 `E(π_MO)`
    pub e_pi_mo: f64,
    /// 全定域参考 `E(π_AO)`
    pub e_pi_ao: f64,
    /// 多块约束态 `E(blocks)`
    pub e_blocks: f64,
    /// `E(blocks) − E(π_MO)`（通常用于 Kekulé − MO 比较）
    pub e_blocks_minus_mo: f64,
    /// `E(blocks) − E(π_AO)`
    pub e_blocks_minus_ao: f64,
    /// π 约化基大小
    pub npi: usize,
    /// 总 π 电子数（α + β）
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
    /// 全定域 π-SCF 详细结果
    pub ao: PiKsResult,
    /// 多块约束 π-SCF 详细结果
    pub blocks: PiKsResult,
}

/// 解析后的单个离域块（π 基下标 + α/β 电子数）
struct BlockSpec {
    atoms: Vec<usize>,
    aoids: Vec<usize>,
    elec_a: f64,
    elec_b: f64,
}

/// 解析后的块划分
struct ResolvedBlocks {
    blocks: Vec<BlockSpec>,
    block_of_pi: Vec<usize>,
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
    emat_lr: Option<rsint::Mat2e>,
    v_j_sig: Array2<f64>,
    v_k_sig_a: Array2<f64>,
    v_k_sig_b: Array2<f64>,
    v_k_sig_lr_a: Option<Array2<f64>>,
    v_k_sig_lr_b: Option<Array2<f64>>,
    rho_sig_a: Vec<f64>,
    rho_sig_b: Vec<f64>,
    grad_sig_a: Vec<[f64; 3]>,
    grad_sig_b: Vec<[f64; 3]>,
    tau_sig_a: Vec<f64>,
    tau_sig_b: Vec<f64>,
    e_xc_sig: f64,
    w_full: f64,
    w_lr: f64,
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
        let need_tau = self.func.needs_tau();
        let rho_pi = ks::uks_rho_eao(&self.lks.chi0, &self.lks.chi1, ngrid, npi, dmat_a, dmat_b, &self.lks.blocks, need_tau);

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
        let (tau_a, tau_b) = if need_tau {
            let ta: Vec<f64> = (0..ngrid).map(|p| rho_pi.tau_a[p] + self.tau_sig_a[p]).collect();
            let tb: Vec<f64> = (0..ngrid).map(|p| rho_pi.tau_b[p] + self.tau_sig_b[p]).collect();
            (ta, tb)
        } else {
            (Vec::new(), Vec::new())
        };
        let rho_tot = UksRho {
            rho_a,
            rho_b,
            grad_a,
            grad_b,
            sigma_aa: s_aa,
            sigma_bb: s_bb,
            sigma_ab: s_ab,
            tau_a,
            tau_b,
        };
        let (zk, vr_a, vr_b, vs_aa, vs_bb, vs_ab, vt_a, vt_b) = rsfun.run_spin(&rho_tot.rho_a, &rho_tot.rho_b, &rho_tot.sigma_aa, &rho_tot.sigma_bb, &rho_tot.sigma_ab, &rho_tot.tau_a, &rho_tot.tau_b);
        let (xc_a, xc_b) = ks::uks_xcmat_eao(
            &self.lks.chi0,
            &self.lks.chi1,
            ngrid,
            &self.lks.weits,
            &self.lks.blocks,
            &rho_tot,
            &vr_a,
            &vr_b,
            &vs_aa,
            &vs_bb,
            &vs_ab,
            &vt_a,
            &vt_b,
        );
        let e_xc_tot = ks::uks_xc_eng(&rho_tot, &zk, &self.lks.weits);

        let d_tot = dmat_a + dmat_b;
        let (j_pi, _) = rsint::jk_mat(&d_tot, &self.emat);
        let (_j_a, k_pi_a_full) = rsint::jk_mat(dmat_a, &self.emat);
        let (_j_b, k_pi_b_full) = rsint::jk_mat(dmat_b, &self.emat);

        // 精确交换矩阵 K_ex = w_full * K_full + w_lr * K_erf(ω)
        let (k_pi_a, k_pi_b) = match &self.emat_lr {
            Some(e) => {
                let (_, ka_lr) = rsint::jk_mat(dmat_a, e);
                let (_, kb_lr) = rsint::jk_mat(dmat_b, e);
                (&k_pi_a_full * self.w_full + &ka_lr * self.w_lr, &k_pi_b_full * self.w_full + &kb_lr * self.w_lr)
            }
            None => (&k_pi_a_full * self.w_full, &k_pi_b_full * self.w_full),
        };
        let (k_sig_a, k_sig_b) = match (&self.v_k_sig_lr_a, &self.v_k_sig_lr_b) {
            (Some(ka_lr), Some(kb_lr)) => (&self.v_k_sig_a * self.w_full + ka_lr * self.w_lr, &self.v_k_sig_b * self.w_full + kb_lr * self.w_lr),
            _ => (&self.v_k_sig_a * self.w_full, &self.v_k_sig_b * self.w_full),
        };
        let f_a = &self.hmat + &self.v_j_sig - &k_sig_a + &j_pi - &k_pi_a + &xc_a;
        let f_b = &self.hmat + &self.v_j_sig - &k_sig_b + &j_pi - &k_pi_b + &xc_b;

        let tr = |a: &Array2<f64>, b: &Array2<f64>| -> f64 { (a * b).sum() };
        let e_core = tr(&d_tot, &self.hmat) + tr(&d_tot, &self.v_j_sig) - (tr(dmat_a, &k_sig_a) + tr(dmat_b, &k_sig_b));
        let e_j = 0.5 * tr(&d_tot, &j_pi);
        let e_k = -0.5 * (tr(dmat_a, &k_pi_a) + tr(dmat_b, &k_pi_b));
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

    /// 每个原子对应的 π 基下标列表
    fn pi_aoids_by_atm(&self) -> Vec<Vec<usize>> {
        let natm = self.mole.atoms.len();
        let mut out = vec![Vec::new(); natm];
        for (k, &atm) in self.atm_of_pi.iter().enumerate() {
            out[atm].push(k);
        }
        out
    }

    /// 把约束解析为块划分（每个块包含 π 基下标与 α/β 电子数）
    fn resolve_blocks(&self, constraint: &PiConstraint) -> Result<ResolvedBlocks, String> {
        let natm = self.mole.atoms.len();
        let npi = self.lks.npi;
        let by_atm = self.pi_aoids_by_atm();
        // (原子列表, 显式总电子数, 是否用全局 π 电子数)
        let mut raw: Vec<(Vec<usize>, Option<f64>, bool)> = Vec::new();
        match constraint {
            PiConstraint::Free => {
                raw.push(((0..natm).collect(), None, true));
            }
            PiConstraint::Atomic => {
                for atm in 0..natm {
                    raw.push((vec![atm], None, false));
                }
            }
            PiConstraint::Selective(interact) => {
                if interact.len() != natm {
                    return Err(format!("原子相互作用开关长度({})与分子原子数({})不一致", interact.len(), natm));
                }
                let on: Vec<usize> = (0..natm).filter(|&a| interact[a]).collect();
                if on.len() == natm {
                    raw.push(((0..natm).collect(), None, true));
                } else {
                    if !on.is_empty() {
                        raw.push((on, None, false));
                    }
                    for atm in 0..natm {
                        if !interact[atm] {
                            raw.push((vec![atm], None, false));
                        }
                    }
                }
            }
            PiConstraint::Blocks(blocks) => {
                let mut seen = vec![false; natm];
                for (bi, blk) in blocks.iter().enumerate() {
                    if blk.atoms.is_empty() {
                        return Err(format!("第 {} 个 π 块没有原子", bi + 1));
                    }
                    for &atm in &blk.atoms {
                        if atm >= natm {
                            return Err(format!("π 块 {} 的原子索引 {atm} 越界（分子共有 {natm} 个原子）", bi + 1));
                        }
                        if seen[atm] {
                            return Err(format!("原子 {} 在多个 π 块中重复出现", atm + 1));
                        }
                        seen[atm] = true;
                    }
                    if let Some(e) = blk.electrons {
                        if !e.is_finite() || e < 0.0 {
                            return Err(format!("π 块 {} 的电子数无效: {e}", bi + 1));
                        }
                    }
                    let mut atoms = blk.atoms.clone();
                    atoms.sort_unstable();
                    raw.push((atoms, blk.electrons, false));
                }
                for atm in 0..natm {
                    if !seen[atm] {
                        raw.push((vec![atm], None, false));
                    }
                }
            }
        }

        let mut specs: Vec<BlockSpec> = Vec::new();
        let mut block_of_pi = vec![usize::MAX; npi];
        let mut any_explicit = false;
        let mut assigned_total = 0.0;
        for (bi, (atoms, explicit, force_global)) in raw.into_iter().enumerate() {
            let mut aoids: Vec<usize> = Vec::new();
            for &atm in &atoms {
                aoids.extend_from_slice(&by_atm[atm]);
            }
            aoids.sort_unstable();
            let default_a: f64 = atoms.iter().map(|&a| self.p_atom_a[a]).sum();
            let default_b: f64 = atoms.iter().map(|&a| self.p_atom_b[a]).sum();
            let (ea, eb) = if force_global {
                (self.npi_elec_a, self.npi_elec_b)
            } else if let Some(e) = explicit {
                any_explicit = true;
                let def_tot = default_a + default_b;
                if def_tot > 1.0e-12 {
                    (e * default_a / def_tot, e * default_b / def_tot)
                } else {
                    let tot = self.npi_elec_a + self.npi_elec_b;
                    if tot > 1.0e-12 { (e * self.npi_elec_a / tot, e * self.npi_elec_b / tot) } else { (0.5 * e, 0.5 * e) }
                }
            } else {
                (default_a, default_b)
            };
            assigned_total += ea + eb;
            for &i in &aoids {
                if block_of_pi[i] != usize::MAX {
                    return Err("π 块划分出现重叠的 π 原子轨道".to_string());
                }
                block_of_pi[i] = bi;
            }
            specs.push(BlockSpec { atoms, aoids, elec_a: ea, elec_b: eb });
        }
        if any_explicit {
            let total = self.npi_elec_a + self.npi_elec_b;
            if (assigned_total - total).abs() > 1.0e-3 {
                return Err(format!("显式块电子总数({assigned_total:.6})与 MOCV π 电子总数({total:.6})不一致"));
            }
        }
        if block_of_pi.iter().any(|&b| b == usize::MAX) {
            return Err("π 块划分未覆盖全部 π 原子轨道".to_string());
        }
        Ok(ResolvedBlocks { blocks: specs, block_of_pi })
    }

    /// 按块屏蔽矩阵：不同块之间的元素置零，同块元素保留
    fn mask_blocks(&self, mat: &mut Array2<f64>, block_of_pi: &[usize]) {
        let n = mat.nrows();
        for i in 0..n {
            let bi = block_of_pi[i];
            for j in 0..n {
                if block_of_pi[j] != bi {
                    mat[(i, j)] = 0.0;
                }
            }
        }
    }

    /// 施加约束后的有效 Fock（非正交 π AO 基，AO6）：按块屏蔽块间元素
    fn effective_fock(&self, f_pi: &Array2<f64>, block_of_pi: &[usize]) -> Array2<f64> {
        if block_of_pi.iter().all(|&b| b == block_of_pi[0]) {
            return f_pi.clone();
        }
        let mut f_eff = f_pi.clone();
        self.mask_blocks(&mut f_eff, block_of_pi);
        f_eff
    }

    /// 由单个自旋通道的 Fock 矩阵对角化得到系数、密度、占据数与轨道能
    ///
    /// AO6：逐块在原始 π AO 子空间内解广义本征问题 `F_b C_b = S_b C_b ε`（块内用块重叠 `S_b`）。
    fn diagonalize(&self, f_pi: &Array2<f64>, resolved: &ResolvedBlocks, spin: usize) -> (Array2<f64>, Array2<f64>, Vec<f64>, Vec<f64>) {
        let npi = self.lks.npi;
        let mut cmat = Array2::<f64>::zeros((npi, npi));
        let mut occs = vec![0.0; npi];
        let mut engs = vec![0.0; npi];
        let mut col = 0usize;
        for blk in &resolved.blocks {
            let idx = &blk.aoids;
            let m = idx.len();
            if m == 0 {
                continue;
            }
            let nele = if spin == 0 { blk.elec_a } else { blk.elec_b };
            let fb = submat(f_pi, idx);
            let sb = submat(&self.smat, idx);
            let xb = maths::matrix_nhalf(&sb);
            let (vals, vecs) = maths::eigh(&xb.dot(&fb).dot(&xb));
            let cb = xb.dot(&vecs);
            let occ = fill_occs(nele, m, 1.0);
            for (a, &i) in idx.iter().enumerate() {
                for k in 0..m {
                    cmat[(i, col + k)] = cb[(a, k)];
                }
            }
            for k in 0..m {
                occs[col + k] = occ[k];
                engs[col + k] = vals[k];
            }
            col += m;
        }
        let dmat = maths::calc_dmat(&cmat, &occs);
        (cmat, dmat, occs, engs)
    }

    /// 执行嵌入 π-SCF
    fn run_scf(&self, constraint: PiConstraint, max_iter: usize, tol: f64) -> Result<PiKsResult, String> {
        let resolved = self.resolve_blocks(&constraint)?;
        let npi = self.lks.npi;
        // AO6 约束下密度只落在各自块内：初猜投影到块内（Free 只有一个块，等同不投影）
        let mut dmat_a = project_density_to_blocks(&self.dmat_a_init, &resolved.block_of_pi);
        let mut dmat_b = project_density_to_blocks(&self.dmat_b_init, &resolved.block_of_pi);
        let rsfun = RsXcs::with_func(self.func);
        let mut diis_a = Diis::new(8);
        let mut diis_b = Diis::new(8);
        let use_diis = matches!(constraint, PiConstraint::Free | PiConstraint::Atomic);
        let damping_new = 0.4;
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
                let (ca, da, oa, ea) = self.diagonalize(&ev.f_a, &resolved, 0);
                let (cb, db, ob, eb) = self.diagonalize(&ev.f_b, &resolved, 1);
                let ev_final = self.eval(&da, &db, &rsfun);
                cmat_a = ca;
                dmat_a = da;
                occs_a = oa;
                obt_engs_a = ea;
                cmat_b = cb;
                dmat_b = db;
                occs_b = ob;
                obt_engs_b = eb;
                ele_eng = ev_final.e_emb;
                e_core = ev_final.e_core;
                e_j = ev_final.e_j;
                e_k = ev_final.e_k;
                e_xc_tot = ev_final.e_xc_tot;
                converged = true;
                break;
            }

            if use_diis {
                let f_eff_a = self.effective_fock(&ev.f_a, &resolved.block_of_pi);
                let f_eff_b = self.effective_fock(&ev.f_b, &resolved.block_of_pi);
                let err_a = Diis::commutator(&f_eff_a, &dmat_a, &self.smat);
                let err_b = Diis::commutator(&f_eff_b, &dmat_b, &self.smat);
                let ext_a = diis_a.extrapolate(&f_eff_a, &err_a);
                let ext_b = diis_b.extrapolate(&f_eff_b, &err_b);
                let fock_a = ext_a.as_ref().unwrap_or(&f_eff_a);
                let fock_b = ext_b.as_ref().unwrap_or(&f_eff_b);
                let (ca, da_step, oa, ea) = self.diagonalize(fock_a, &resolved, 0);
                let (cb, db_step, ob, eb) = self.diagonalize(fock_b, &resolved, 1);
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
            } else {
                // 多块/选择性约束：阻尼混合（新密度权重 0.4，总默认迭代 200 次）
                let (ca, da_step, oa, ea) = self.diagonalize(&ev.f_a, &resolved, 0);
                let (cb, db_step, ob, eb) = self.diagonalize(&ev.f_b, &resolved, 1);
                cmat_a = ca;
                occs_a = oa;
                obt_engs_a = ea;
                cmat_b = cb;
                occs_b = ob;
                obt_engs_b = eb;
                dmat_a = &dmat_a * (1.0 - damping_new) + &da_step * damping_new;
                dmat_b = &dmat_b * (1.0 - damping_new) + &db_step * damping_new;
            }
        }
        let time_scf = t0.elapsed();
        let dmat_tot = dmat_a.clone() + &dmat_b;
        Ok(PiKsResult {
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
        })
    }
}

/// 从方阵中抽取指定行/列的块子矩阵
fn submat(mat: &Array2<f64>, idx: &[usize]) -> Array2<f64> {
    let m = idx.len();
    let mut out = Array2::<f64>::zeros((m, m));
    for (a, &i) in idx.iter().enumerate() {
        for (b, &j) in idx.iter().enumerate() {
            out[(a, b)] = mat[(i, j)];
        }
    }
    out
}

/// 把 π 密度投影到块内（块间元素置零）
fn project_density_to_blocks(d: &Array2<f64>, block_of_pi: &[usize]) -> Array2<f64> {
    let n = d.nrows();
    let mut out = Array2::<f64>::zeros((n, n));
    for i in 0..n {
        let bi = block_of_pi[i];
        for j in 0..n {
            if block_of_pi[j] == bi {
                out[(i, j)] = d[(i, j)];
            }
        }
    }
    out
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

    // range-separated（erf）交换积分：仅当泛函需要时构建
    let (emat_lr, v_k_sig_lr_a, v_k_sig_lr_b) = match func.range_separation_omega() {
        Some(omega) => {
            let e = Engine::new_with_omega(mole, screen, max_mem, omega);
            let emat_lr = e.mat2e_local_pi(&lks.ts, &lks.pi_comp, npi);
            let (_, ka, kb) = e.jk_spin(&d_sig_tot, &d_sig_a, &d_sig_b);
            let va = b.t().dot(&ka).dot(&b);
            let vb = b.t().dot(&kb).dot(&b);
            (Some(emat_lr), Some(va), Some(vb))
        }
        None => (None, None, None),
    };

    // 5. σ 在格点上的 α/β 密度、梯度与 E_xc[ρ_σ]（网格参数与 LKS 相同）
    let dft = DFT::new(mole, func, nrad, lsph, false, Guess::Sad, Spin::Uks);
    if dft.grids.len() != lks.grids.len() || dft.grids.iter().zip(lks.grids.iter()).any(|(a, b)| a != b) {
        return Err("π-KS: DFT 与 LKS 的格点不一致".to_string());
    }
    let rho_sig = dft.calc_rho_spin(&d_sig_a, &d_sig_b);
    let rsfun = RsXcs::with_func(func);
    let (zk_sig, _vr_a, _vr_b, _vs_aa, _vs_bb, _vs_ab, _vt_a, _vt_b) = rsfun.run_spin(&rho_sig.rho_a, &rho_sig.rho_b, &rho_sig.sigma_aa, &rho_sig.sigma_bb, &rho_sig.sigma_ab, &rho_sig.tau_a, &rho_sig.tau_b);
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

    let (w_full, w_lr) = func.exchange_weights();

    Ok(PiSetup {
        mole,
        func,
        lks,
        is_open: split.is_open,
        smat,
        hmat,
        emat,
        emat_lr,
        v_j_sig,
        v_k_sig_a,
        v_k_sig_b,
        v_k_sig_lr_a,
        v_k_sig_lr_b,
        rho_sig_a: rho_sig.rho_a,
        rho_sig_b: rho_sig.rho_b,
        grad_sig_a: rho_sig.grad_a,
        grad_sig_b: rho_sig.grad_b,
        tau_sig_a: rho_sig.tau_a,
        tau_sig_b: rho_sig.tau_b,
        e_xc_sig,
        w_full,
        w_lr,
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
