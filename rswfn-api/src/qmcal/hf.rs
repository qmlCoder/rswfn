use std::time::{Duration, Instant};

use ndarray::{Array1, Array2, s};

use crate::base::{Basis, Coefs, Mole};
// 实现HF方法，根据结构和基组信息，计算得到波函数
use crate::maths;
use crate::rsint::RsInt;

use super::diis::Diis;
use super::guess::Guess;

/// 闭壳层Hartree-Fock计算结果
pub struct RhfRes {
    /// 电子能量（电子动能、电子-核吸引、电子-电子排斥之和）
    pub ele_eng: f64,
    /// 核-核排斥能
    pub nuc_eng: f64,
    /// 是否自洽收敛
    pub converged: bool,
    /// 实际迭代次数
    pub niter: usize,
    /// 最后一次迭代的能量变化（Hartree）
    pub delta_eng: f64,
    /// 分子轨道系数
    pub coefs: Coefs,
    /// 与系数形式一致、可直接用于后续分析的基组
    pub basis: Basis,
    /// 实际使用的积分形式（"raw"/"sph"/"car"）
    pub form: String,
    /// 各阶段耗时，依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造]
    pub times: [Duration; 4],
}

impl RhfRes {
    /// 分子总能量（电子能量 + 核排斥能）
    pub fn total_eng(&self) -> f64 {
        self.ele_eng + self.nuc_eng
    }
}

/// 闭壳层Hartree-Fock计算器
pub struct RHF<'m> {
    /// 分子结构引用
    pub mole: &'m Mole,
    /// 最大SCF迭代次数
    pub max_iter: usize,
    /// 收敛阈值（相邻两次迭代的能量变化，Hartree）
    pub tol: f64,
    /// Schwarz 筛选阈值（双电子积分）
    pub screen: f64,
    /// 双电子积分块允许占用的最大内存（字节），超过则退化为直接 SCF
    pub max_mem: usize,
    /// SCF 初猜方法
    pub guess: Guess,
}

/// 根据闭壳层占据轨道系数与电子积分矩阵计算电子能量
///
/// - `dmat`: 由占据轨道系数构造的密度矩阵，`D = 2 C_occ C_occᵀ`
/// - `hmat`: 核心哈密顿量（动能 + 电子-核吸引）
/// - `fmat`: 由单、双电子积分构造的 Fock 矩阵
///
/// 返回电子能量 `E = ½ Tr[D(H + F)]`。
pub fn rhf_ele_eng(dmat: &Array2<f64>, hmat: &Array2<f64>, fmat: &Array2<f64>) -> f64 {
    (dmat * (hmat + fmat)).sum() * 0.5
}

impl<'m> RHF<'m> {
    /// 创建闭壳层 HF 计算器
    ///
    /// # Parameters
    /// - `mole`: 分子结构引用，其基组决定默认积分形式
    /// - `guess`: SCF 初猜方法（[`Guess::Sad`] / [`Guess::Hcore`]）
    ///
    /// # Returns
    /// 使用默认收敛参数（最大迭代 100 次、能量阈值 1e-8）的计算器
    pub fn new(mole: &'m Mole, guess: Guess) -> Self {
        Self {
            mole,
            max_iter: 100,
            tol: 1e-8,
            screen: 1.0e-11,
            max_mem: 8 * 1024 * 1024 * 1024,
            guess,
        }
    }

    /// 计算核-核排斥能
    pub fn nuc_eng(&self) -> f64 {
        self.mole.atoms.nuc_eng()
    }

    /// 执行闭壳层HF自洽场计算
    ///
    /// 通过迭代求解Roothaan方程,收敛后返回能量、分子轨道系数和对应的基组。
    ///
    pub fn run(&self) -> RhfRes {
        let mole = self.mole;
        let [nela, nelb] = mole.atoms.neles;
        assert_eq!(nela, nelb, "RHF 仅支持闭壳层体系：α电子数({nela}) ≠ β电子数({nelb})");
        let nele = nela + nelb;
        let nocc = nele / 2;
        assert!(nocc > 0, "分子没有电子，无法进行 HF 计算");

        let ints = RsInt::new(mole);
        let t_int1e = Instant::now();
        let mat1e = ints.mat1e([1, 1, 1], "raw");
        let time_int1e = t_int1e.elapsed();
        // 双电子积分：走壳层块引擎（并行 + Schwarz 筛选）
        let t_int2e = Instant::now();
        let engine = crate::rsint::Engine::new(mole, self.screen, self.max_mem);
        let time_int2e = t_int2e.elapsed();
        log::info!(
            "双电子积分: {} 个壳层块, {:.2} GB{}",
            engine.nblock,
            engine.mem_bytes as f64 / 1e9,
            if engine.is_direct() { "（直接 SCF：不缓存积分）" } else { "" }
        );
        let [smat, tmat, vmat] = mat1e;
        let nato = smat.shape()[0];
        assert!(nocc <= nato, "基函数数量({nato})不足以容纳 {nocc} 个占据轨道");
        let xmat = maths::matrix_nhalf(&smat);
        let hmat = &tmat + &vmat;

        // 初猜：按指定方法生成初始密度矩阵
        let ao_atm = crate::qmcal::guess::ao_owners(mole, "raw");
        let mut dmat = self.guess.dmat(&smat, &hmat, &ao_atm, mole.atoms.nucs(), nele);
        let mut obt_engs = Array1::zeros(nato);
        let mut cmat = Array2::<f64>::zeros((nato, nato));
        let nuc_eng = self.nuc_eng();

        let mut ele_eng = f64::INFINITY;
        let mut delta_eng = f64::INFINITY;
        let mut converged = false;
        let mut niter = 0;
        let mut diis = Diis::new(8);
        let t_scf = Instant::now();
        let mut time_jk = Duration::ZERO;
        for i in 1..=self.max_iter {
            niter = i;
            let t_jk = Instant::now();
            let (jmat, kmat) = engine.jk(&dmat);
            time_jk += t_jk.elapsed();
            let fmat = &hmat + &jmat - &kmat * 0.5;
            // 能量始终用与当前密度一致的 Fock 矩阵计算
            let eng = rhf_ele_eng(&dmat, &hmat, &fmat);
            delta_eng = (eng - ele_eng).abs();
            log::info!("SCF 迭代 {i:>3}: 电子能量 = {eng:>18.10}  ΔE = {delta_eng:>9.2e}");
            ele_eng = eng;
            if delta_eng < self.tol {
                converged = true;
                break;
            }
            // DIIS 外推；历史不足时退回 0.5 阻尼
            let err = Diis::commutator(&fmat, &dmat, &smat);
            let extrap = diis.extrapolate(&fmat, &err);
            let fock = extrap.as_ref().unwrap_or(&fmat);
            let (engs, cmat_new) = maths::eigh(&xmat.dot(fock).dot(&xmat));
            let cmat_step = xmat.dot(&cmat_new);
            let dmat_step = calc_rdmat(nele, &cmat_step);
            obt_engs = engs;
            cmat = cmat_step;
            if extrap.is_some() {
                dmat = dmat_step;
            } else {
                dmat = &dmat * 0.5 + &dmat_step * 0.5;
            }
        }
        let time_scf = t_scf.elapsed();

        // 检查密度矩阵对应的电子数
        let dmat_fin = calc_rdmat(nele, &cmat);
        let nele_fin = (&dmat_fin * &smat).sum();
        if (nele_fin - nele as f64).abs() > 1.0e-4 {
            eprintln!("警告: 密度矩阵电子数 {nele_fin} 与预期 {nele} 不符");
        }

        // 构造 raw 形式的基组和系数：保留每个壳层记录的形式
        let basis = mole.basis().clone();
        let atos = basis.atos();
        let ato_list = &atos.raws;
        let ato_atms: Vec<usize> = ato_list.iter().map(|ato| ato.atm).collect();
        let ato_shls: Vec<usize> = ato_list.iter().map(|ato| ato.shl).collect();
        let ato_syms: Vec<String> = ato_list.iter().map(|ato| ato.sym.clone()).collect();
        let mut obt_occs = vec![0.0; nato];
        for occ in obt_occs.iter_mut().take(nocc) {
            *occ = 2.0;
        }
        let coefs = Coefs::new(ato_atms, ato_shls, ato_syms, obt_engs.to_vec(), obt_occs, cmat);

        RhfRes {
            ele_eng,
            nuc_eng,
            converged,
            niter,
            delta_eng,
            coefs,
            basis,
            form: "raw".to_string(),
            times: [time_int1e, time_int2e, time_scf, time_jk],
        }
    }
}

/// 开壳层(自旋非限制)Hartree-Fock计算结果
pub struct UhfRes {
    /// 电子能量（α、β 电子能量之和）
    pub ele_eng: f64,
    /// 核-核排斥能
    pub nuc_eng: f64,
    /// 是否自洽收敛
    pub converged: bool,
    /// 实际迭代次数
    pub niter: usize,
    /// 最后一次迭代的能量变化（Hartree）
    pub delta_eng: f64,
    /// 分子轨道系数（α 块在前、β 块在后）
    pub coefs: Coefs,
    /// 与系数形式一致、可直接用于后续分析的基组
    pub basis: Basis,
    /// 实际使用的积分形式（"raw"/"sph"/"car"）
    pub form: String,
    /// 各阶段耗时，依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造]
    pub times: [Duration; 4],
    /// α 电子数
    pub nela: usize,
    /// β 电子数
    pub nelb: usize,
}

impl UhfRes {
    /// 分子总能量（电子能量 + 核排斥能）
    pub fn total_eng(&self) -> f64 {
        self.ele_eng + self.nuc_eng
    }

    /// 自旋多重度 `2S + 1 = n_α − n_β + 1`
    pub fn multip(&self) -> usize {
        self.nela - self.nelb + 1
    }
}

/// 开壳层(自旋非限制)Hartree-Fock计算器
pub struct UHF<'m> {
    /// 分子结构引用
    pub mole: &'m Mole,
}

/// 根据开壳层 α/β 密度矩阵与电子积分矩阵计算电子能量
///
/// - `dmat`: α/β 密度矩阵，由各自的占据轨道系数构造
/// - `tmat` / `vmat`: 动能、电子-核吸引矩阵
/// - `fmat`: α/β 的 Fock 矩阵
///
/// 返回 `[E_α, E_β]`，其中 `E_σ = ½ Tr[D_σ(H + F_σ)]`、`H = T + V`。
pub fn uhf_ele_eng(dmat: &[Array2<f64>; 2], tmat: &Array2<f64>, vmat: &Array2<f64>, fmat: &[Array2<f64>; 2]) -> [f64; 2] {
    let hmat = tmat + vmat;
    let eng_a = ((&hmat + &fmat[0]) * &dmat[0]).sum() * 0.5;
    let eng_b = ((&hmat + &fmat[1]) * &dmat[1]).sum() * 0.5;
    [eng_a, eng_b]
}

impl<'m> UHF<'m> {
    /// 创建新的UHF计算器
    pub fn new(mole: &'m Mole) -> Self {
        Self { mole }
    }

    /// 计算开壳层HF的自洽场
    ///
    /// 迭代求解Pople-Nesbet方程,返回能量、轨道能量和系数矩阵。
    pub fn run(&self) -> UhfRes {
        let mole = self.mole;
        let [nela, nelb] = mole.atoms.neles;
        assert!(nela > 0, "分子没有 α 电子，无法进行 UHF 计算");
        assert!(nela >= nelb, "UHF 要求 α 电子数 ≥ β 电子数（{nela} < {nelb}）");

        let nato = mole.basis().shls.nato("raw");
        let cmat_a = Array2::zeros((nato, nato));
        let cmat_b = Array2::zeros((nato, nato));
        let mut cmat = [cmat_a, cmat_b];

        let dmat_a = Array2::zeros((nato, nato));
        let dmat_b = Array2::zeros((nato, nato));
        let mut dmat = [dmat_a, dmat_b];

        let rs_int = RsInt::new(mole);
        let t_int1e = Instant::now();
        let [smat, tmat, vmat] = rs_int.mat1e([1, 1, 1], "raw");
        let time_int1e = t_int1e.elapsed();
        // 双电子部分：走壳层块引擎（并行 + Schwarz 筛选）
        let t_int2e = Instant::now();
        let engine = crate::rsint::Engine::new(mole, 1.0e-11, 8 * 1024 * 1024 * 1024);
        let time_int2e = t_int2e.elapsed();
        log::info!(
            "双电子积分: {} 个壳层块, {:.2} GB{}",
            engine.nblock,
            engine.mem_bytes as f64 / 1e9,
            if engine.is_direct() { "（直接 SCF：不缓存积分）" } else { "" }
        );

        let xmat = maths::matrix_nhalf(&smat);
        let mut eng = [0.0; 2];
        let mut obt_engs = [Array1::zeros(nato), Array1::zeros(nato)];
        let mut beta = 0.5; // 新旧密度矩阵的混合系数
        let mut old_eng = 100.0;
        let mut delta_eng = f64::INFINITY;
        let mut converged = false;
        let mut niter = 0;
        log::info!("UHF计算");
        let t_scf = Instant::now();
        let mut time_jk = Duration::ZERO;
        for i in 0..50 {
            niter = i + 1;
            let new_dmat = calc_udmat([nela, nelb], [&cmat[0], &cmat[1]]); // 计算密度矩阵
            for c in 0..2 {
                dmat[c] = &dmat[c] * (1.0 - beta) + &new_dmat[c] * beta;
            }
            let t_jk = Instant::now();
            let fmat = {
                let d_tot = &dmat[0] + &dmat[1];
                let (jmat, kmat_a, kmat_b) = engine.jk_spin(&d_tot, &dmat[0], &dmat[1]);
                let hmat = &tmat + &vmat;
                [&hmat + &jmat - &kmat_a, &hmat + &jmat - &kmat_b]
            };
            time_jk += t_jk.elapsed();
            for c in 0..2usize {
                let slice = &fmat[c];
                let fmat_ = xmat.dot(slice).dot(&xmat);
                let (_engs, _cmat) = maths::eigh(&fmat_);
                obt_engs[c] = _engs;
                cmat[c] = xmat.dot(&_cmat);
            }

            eng = uhf_ele_eng(&dmat, &tmat, &vmat, &fmat);
            delta_eng = (eng[0] + eng[1] - old_eng).abs();

            if delta_eng < 1e-2 && beta != 1.0 {
                beta = 1.0;
            }
            if i > 10 {
                beta = 1.0;
            }

            log::info!("epoch:{i:>2},电子能量:{:>10.4} + {:>10.4} = {:>14.8}", eng[0], eng[1], eng[0] + eng[1]);
            if delta_eng < 1e-6 {
                converged = true;
                break;
            }
            old_eng = eng[0] + eng[1];
        }
        let time_scf = t_scf.elapsed();

        // 构造 raw 形式的基组与系数（α 块在前、β 块在后）
        let basis = mole.basis().clone();
        let atos = basis.atos();
        let ato_list = &atos.raws;
        let ato_atms: Vec<usize> = ato_list.iter().map(|ato| ato.atm).collect();
        let ato_shls: Vec<usize> = ato_list.iter().map(|ato| ato.shl).collect();
        let ato_syms: Vec<String> = ato_list.iter().map(|ato| ato.sym.clone()).collect();

        let mut cmat_full = Array2::zeros((nato, 2 * nato));
        cmat_full.slice_mut(s![.., ..nato]).assign(&cmat[0]);
        cmat_full.slice_mut(s![.., nato..]).assign(&cmat[1]);
        let mut obt_engs_v = obt_engs[0].to_vec();
        obt_engs_v.extend(obt_engs[1].to_vec());
        let mut obt_occs = vec![0.0; 2 * nato];
        for occ in obt_occs.iter_mut().take(nela) {
            *occ = 1.0;
        }
        for occ in obt_occs.iter_mut().skip(nato).take(nelb) {
            *occ = 1.0;
        }
        let coefs = Coefs::new(ato_atms, ato_shls, ato_syms, obt_engs_v, obt_occs, cmat_full);

        UhfRes {
            ele_eng: eng[0] + eng[1],
            nuc_eng: mole.atoms.nuc_eng(),
            converged,
            niter,
            delta_eng,
            coefs,
            basis,
            form: "raw".to_string(),
            times: [time_int1e, time_int2e, time_scf, time_jk],
            nela,
            nelb,
        }
    }
}

// 计算闭壳层密度矩阵 D = 2 * C_occ C_occ^T
pub fn calc_rdmat(nele: usize, cmat: &Array2<f64>) -> Array2<f64> {
    let coef = cmat.slice(s![.., ..nele / 2]).to_owned();
    coef.dot(&coef.t()) * 2.0
}

/// 开壳层密度矩阵计算,对α和β电子分别计算
pub fn calc_udmat(
    nele: [usize; 2],        // alpha 和 beta 电子数
    cmat: [&Array2<f64>; 2], // 两个系数矩阵
) -> [Array2<f64>; 2] {
    let coef_a = cmat[0].slice(s![.., ..nele[0]]).to_owned();
    let coef_b = cmat[1].slice(s![.., ..nele[1]]).to_owned();
    let dmat_a = coef_a.dot(&coef_a.t());
    let dmat_b = coef_b.dot(&coef_b.t());
    [dmat_a, dmat_b]
}
