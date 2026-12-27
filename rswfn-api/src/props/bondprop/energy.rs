//! 闭壳层键能量分析与开/闭壳层键相互作用能。
//!
//! [`Calculator::bond_energy`] 是扣除原子对角密度块的四项差；
//! [`Calculator::bond_interaction_energy`] 是 Mulliken 冻结原子对的三项差；
//! [`Calculator::bond_interaction_energy_becke`] 是 Becke 加权占据空间投影的三项差。
//! 两者的密度、核项及交换相关项约定不同，都不是解离能。

mod becke;
mod interaction;
pub use interaction::{InteractionDecomposition, InteractionEnergy};

use std::collections::HashMap;

use ndarray::Array2;

use crate::base::{Mole, Stm, Vec3};
use crate::props::moleprop::energy as mole_energy;
use crate::props::orbtprop::mocv::{MocvDest, mocv_atos};
use crate::props::orbtprop::obtmat;
use crate::qmcal::guess::Guess;
use crate::qmcal::ks;
use crate::rsint::{Engine, RsInt};
use crate::rsxcs::{RsXcs, XcFunc};

/// 键能量计算器
pub struct Calculator<'m> {
    /// 分子引用
    pub mole: &'m Mole,
    /// 显式指定的泛函：`Some` 时不再从来源文件读取
    pub func: Option<XcFunc>,
}

/// KS 电子能量求值器：为 [`Calculator::bond_energy`] / [`Calculator::bond_energy_decom`]
/// 预计算密度矩阵、单/双电子积分与交换相关格点，避免重复构造。
struct EnergyEval<'m> {
    /// 完整密度矩阵 D（raw 形式）
    dmat: Array2<f64>,
    /// 每个 AO 所属的原子
    ato_atms: Vec<usize>,
    /// 核心哈密顿量 H = T + V（raw 形式）
    hmat: Array2<f64>,
    /// 双电子积分引擎（J、K 对密度线性）
    engine: Engine<'m>,
    /// range-separated（erf）交换积分引擎（仅 RSH 泛函为 `Some`）
    engine_lr: Option<Engine<'m>>,
    /// 交换相关能求值所需的 DFT 格点与泛函（HF 为 `None`）
    xc: Option<(ks::DFT<'m>, RsXcs)>,
    /// 精确交换权重：`K_ex = w_full * K_full + w_lr * K_erf(ω)`
    w_full: f64,
    w_lr: f64,
    /// 完整密度对应的电子能量 E(ρ)，多个分解项共用
    e_rho: f64,
}

impl<'m> EnergyEval<'m> {
    /// 由分子与泛函构造求值器
    fn new(mole: &'m Mole, func: XcFunc) -> Self {
        let form = "raw";
        let dmat = mole.coefs().get_dmat(form, mole).clone();
        let ato_atms = mole.basis().atos().atms(form);

        // 单电子积分 H = T + V
        let int_caler = RsInt::new(mole);
        let [_smat, tmat, vmat] = int_caler.mat1e([1, 1, 1], form);
        let hmat = &tmat + &vmat;

        // 双电子积分引擎
        let engine = Engine::new(mole, ks::SCREEN, ks::MAX_MEM);
        let engine_lr = func.range_separation_omega().map(|omega| Engine::new_with_omega(mole, ks::SCREEN, ks::MAX_MEM, omega));
        let (w_full, w_lr) = func.exchange_weights();

        // 交换相关能（HF 没有 XC 项，跳过格点）
        let xc = if func.is_hf() {
            None
        } else {
            Some((ks::DFT::new_rks(mole, func, 100, 74, false, Guess::Sad), RsXcs::with_func(func)))
        };

        let mut eval = Self {
            dmat,
            ato_atms,
            hmat,
            engine,
            engine_lr,
            xc,
            w_full,
            w_lr,
            e_rho: 0.0,
        };
        let e_rho = eval.energy(&eval.dmat);
        eval.e_rho = e_rho;
        eval
    }

    /// 原子 `atm` 的密度块：完整密度矩阵在该原子 AO 子块上的限制，其余置零
    fn atom_dmat(&self, atm: usize) -> Array2<f64> {
        let nato = self.dmat.nrows();
        let mut d = Array2::<f64>::zeros((nato, nato));
        for i in 0..nato {
            if self.ato_atms[i] != atm {
                continue;
            }
            for j in 0..nato {
                if self.ato_atms[j] == atm {
                    d[(i, j)] = self.dmat[(i, j)];
                }
            }
        }
        d
    }

    /// 交换相关能 E_xc[ρ_D]（HF 为 0）
    fn xc_eng(&self, d: &Array2<f64>) -> f64 {
        match &self.xc {
            Some((dft, rsfun)) => {
                let rho = dft.calc_rho(d);
                let (zk, _vrho, _vsigma, _vtau) = rsfun.run(&rho.rho, &rho.sigma, &rho.tau);
                ks::rks_xc_eng(&rho, &zk, &dft.weits)
            }
            None => 0.0,
        }
    }

    /// KS 电子能量泛函 E[D] = Tr(DH) + ½Tr(DJ) − ¼Tr(DK_ex) + E_xc[ρ_D]
    fn energy(&self, d: &Array2<f64>) -> f64 {
        let (jmat, kmat) = self.engine.jk(d);
        let kex = match &self.engine_lr {
            Some(e) => {
                let (_, klr) = e.jk(d);
                &kmat * self.w_full + &klr * self.w_lr
            }
            None => &kmat * self.w_full,
        };
        ks::rks_ele_eng_kex(d, &self.hmat, &jmat, &kex, self.xc_eng(d))
    }

    /// 给定 A、B 两个原子的密度块，按
    /// `E(ρ) + E(ρ-ρ_A-ρ_B) − E(ρ-ρ_A) − E(ρ-ρ_B)` 计算键能
    ///
    /// 核-核排斥能与密度无关，在该线性组合中恰好抵消。
    fn bond_energy_with(&self, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>) -> f64 {
        let dmat_minus_a = &self.dmat - dmat_a;
        let dmat_minus_b = &self.dmat - dmat_b;
        let dmat_minus_ab = &self.dmat - dmat_a - dmat_b;
        let e_minus_a = self.energy(&dmat_minus_a);
        let e_minus_b = self.energy(&dmat_minus_b);
        let e_minus_ab = self.energy(&dmat_minus_ab);
        self.e_rho + e_minus_ab - e_minus_a - e_minus_b
    }
}

/// 将原子 `atm` 的原子轨道按局部坐标系 `stm` 变换，只保留 `atos` 指定的
/// 局部坐标系原子轨道，再映射回全局坐标系，得到其密度矩阵（raw 形式）
fn projected_atom_dmat(mole: &Mole, atm: usize, stm: &Stm, atos: &Vec<usize>) -> Result<Array2<f64>, String> {
    // 只有该原子有局部坐标系，其余原子系数置零（keep_other = false）
    let mut stms = HashMap::new();
    stms.insert(atm, stm.clone());

    let cmat_sph = obtmat::Calculator::new(mole).mocv(&stms, atos, false);

    // 映射回全局坐标系后转成 raw 形式，再求该原子的密度矩阵
    let mut mole_proj = mole.clone();
    mole_proj.coefs.as_mut().ok_or_else(|| "分子没有轨道系数".to_string())?.set_cmat("sph", &cmat_sph, mole);
    Ok(mole_proj.coefs().get_dmat("raw", &mole_proj).clone())
}

impl<'m> Calculator<'m> {
    /// 创建一个新的 Calculator 实例（泛函从来源文件读取）
    pub fn new(mole: &'m Mole) -> Self {
        Calculator { mole, func: None }
    }

    /// 用显式泛函创建计算器，不再从来源文件读取泛函
    ///
    /// 适合承接本程序 `qmcal hf` / `qmcal dft` 的结果：`Mole` 只有基组与系数，
    /// 没有来源文件时也能计算。
    pub fn with_func(mole: &'m Mole, func: XcFunc) -> Self {
        Calculator { mole, func: Some(func) }
    }

    /// 校验键的两个原子下标
    fn check_atoms(&self, atm1: usize, atm2: usize) -> Result<(), String> {
        let natm = self.mole.atoms().len();
        if atm1 >= natm || atm2 >= natm {
            return Err(format!("原子序号越界: {atm1}, {atm2}（分子共有 {natm} 个原子）"));
        }
        if atm1 == atm2 {
            return Err("键能量需要两个不同的原子".to_string());
        }
        Ok(())
    }

    /// 计算键能，键的两个原子记为A和B
    /// 分子的总的电子密度为E(ρ)
    /// 扣除A，B电子密度计算能量为E(ρ-ρ_A-ρ_B)
    /// 其中，ρ_A和ρ_B分别为A和B原子的电子密度
    /// 扣除A的电子密度计算能量为E(ρ-ρ_A)
    /// 扣除B的电子密度计算能量为E(ρ-ρ_B)
    /// 则定义键能为E(ρ)+E(ρ-ρ_A-ρ_B)-E(ρ-ρ_A)-E(ρ-ρ_B)
    pub fn bond_energy(&self, atm1: usize, atm2: usize) -> Result<f64, String> {
        self.check_atoms(atm1, atm2)?;
        // 解析泛函；若来源文件带基组，则顺手补全
        let (owned_mole, func) = mole_energy::prepare(self.mole, self.func)?;
        let mole = owned_mole.as_ref().map_or(self.mole, |mole| mole);

        let eval = EnergyEval::new(mole, func);
        let dmat_a = eval.atom_dmat(atm1);
        let dmat_b = eval.atom_dmat(atm2);
        Ok(eval.bond_energy_with(&dmat_a, &dmat_b))
    }

    /// 参考bond_energy的实现
    /// 进一步将键能分解为不同成分
    /// 根据mocv方法键级分解时保留不同类型的原子轨道
    /// 把bond_energy中的原子的电子密度替换为以两个原子的键为局部坐标系的z轴，保留不同键类型的局部坐标系下的原子轨道
    /// 映射回全局坐标系，计算密度矩阵，然后处理就和bond_energy一样
    ///
    /// 返回 `(σ, π, δ, φ)` 四种键型对应的键能成分。
    pub fn bond_energy_decom(&self, atm1: usize, atm2: usize) -> Result<(f64, f64, f64, f64), String> {
        self.check_atoms(atm1, atm2)?;
        let (owned_mole, func) = mole_energy::prepare(self.mole, self.func)?;
        let mole = owned_mole.as_ref().map_or(self.mole, |mole| mole);

        // 以两原子的键为局部坐标系的 z 轴（与键级分解 order.decom 一致）
        let ez = mole.atoms.vec(atm1, atm2).normalize();
        let er = Vec3::rand();
        let ey = ez.cross(&er);
        let ex = ey.cross(&ez);
        let stm = Stm::new(ex.into_arr(), ey.into_arr(), ez.into_arr());

        // σ / π / δ / φ 四种键型（对应 MOCV 键级分解保留的局部坐标系原子轨道）
        let dests = ["OrderDecom-SI", "OrderDecom-PI", "OrderDecom-DE", "OrderDecom-PH"];
        let dests: Vec<MocvDest> = dests
            .iter()
            .map(|name| MocvDest::from_str(name).ok_or_else(|| format!("未知的 MOCV 分解类型: {name}")))
            .collect::<Result<Vec<_>, _>>()?;

        let eval = EnergyEval::new(mole, func);

        let mut vals = [0.0f64; 4];
        for (i, dest) in dests.iter().enumerate() {
            let atos = mocv_atos(mole, dest);
            let dmat_a = projected_atom_dmat(mole, atm1, &stm, &atos)?;
            let dmat_b = projected_atom_dmat(mole, atm2, &stm, &atos)?;
            vals[i] = eval.bond_energy_with(&dmat_a, &dmat_b);
        }
        Ok((vals[0], vals[1], vals[2], vals[3]))
    }
}
