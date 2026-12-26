//! 冻结的 Mulliken 原子对相互作用。不在可能非正定的原子/通道密度上求 XC。

use std::array;
use std::collections::HashMap;

use ndarray::{Array2, Axis, Zip, s};

use super::Calculator;
use crate::base::{Mole, Stm, Vec3};
use crate::datas::btrans;
use crate::maths;
use crate::props::moleprop::energy::prepare;
use crate::props::orbtprop::mocv::{self, MocvDest, OrderDType};
use crate::qmcal::ks;
use crate::rsint::{Engine, RsInt};
use crate::rsxcs::XcFunc;

type Mat = Array2<f64>;

/// 原子对或一个通道对的五项相互作用能（Hartree，含符号）。
#[derive(Debug, Clone, Copy, Default)]
pub struct InteractionEnergy {
    /// 核间排斥。
    pub nuclear: f64,
    /// A 的电子与 B 的核。
    pub electrons_a_nucleus_b: f64,
    /// B 的电子与 A 的核。
    pub electrons_b_nucleus_a: f64,
    /// 电子库仑交叉项。
    pub coulomb: f64,
    /// 已乘以泛函精确交换比例的交换交叉项。
    pub exchange: f64,
}

impl InteractionEnergy {
    /// 静电部分（不含交换），Hartree。
    pub fn electrostatic(&self) -> f64 {
        self.nuclear + self.electrons_a_nucleus_b + self.electrons_b_nucleus_a + self.coulomb
    }

    /// 键相互作用能 M，负值表示该约定下的稳定化，Hartree。
    pub fn total(&self) -> f64 {
        self.electrostatic() + self.exchange
    }
}

/// Mulliken 键相互作用能的可加分解。所有通道数组均按 σ、π、δ、φ 排列。
#[derive(Debug, Clone)]
pub struct InteractionDecomposition {
    /// 不经通道投影独立计算的总量。
    pub energy: InteractionEnergy,
    /// A 端各通道的 Mulliken 布居（电子数，可有负值）。
    pub population_a: [f64; 4],
    /// B 端各通道的 Mulliken 布居（电子数，可有负值）。
    pub population_b: [f64; 4],
    /// 行为 A 的通道，列为 B 的通道。含全部混合项，核电荷按本端布居比例分摊。
    pub matrix: [[InteractionEnergy; 4]; 4],
}

impl InteractionDecomposition {
    // 行和与列和的平均：同类格只计一次，不同通道平分交叉格。
    fn share(&self, term: impl Fn(&InteractionEnergy) -> f64) -> [f64; 4] {
        array::from_fn(|g| (0..4).map(|h| 0.5 * (term(&self.matrix[g][h]) + term(&self.matrix[h][g]))).sum())
    }

    /// 各通道的总贡献（Hartree）。
    pub fn components(&self) -> [f64; 4] {
        self.share(InteractionEnergy::total)
    }

    /// 各通道中的精确交换贡献（Hartree）。
    pub fn exchange_components(&self) -> [f64; 4] {
        self.share(|e| e.exchange)
    }

    /// 各通道之和减去未投影的总量（Hartree）。
    pub fn closure_error(&self) -> f64 {
        self.components().iter().sum::<f64>() - self.energy.total()
    }
}

fn contract(d: &Mat, v: &Mat) -> f64 {
    Zip::from(d).and(v).fold(0.0, |acc, &x, &y| acc + x * y)
}

// 仅选密度的一个指标，然后对称化；不要用 P D Pᵀ（会丢掉跨中心/跨通道项）。
fn sym(d: Mat) -> Mat {
    (&d + &d.t()) * 0.5
}

fn frame(axis: Vec3) -> Stm {
    let z = axis.normalize();
    let reference = if z.into_arr()[0].abs() < 0.8 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
    let y = z.cross(&reference).normalize();
    Stm::new(y.cross(&z).into_arr(), y.into_arr(), z.into_arr())
}

// 在归一化 Cartesian 壳中补齐球谐变换的迹空间：6D 多一个 r²，10F 多 r²(x,y,z)。
// 例如 x³ + xy² + xz² 的归一化 AO 系数比为 1 : 1/√5 : 1/√5。
fn complete_cartesian(l: usize, n: usize) -> Mat {
    let mut u = Mat::zeros((n, n));
    let pure = btrans::sph2car_tmat(l);
    u.slice_mut(s![.., ..pure.ncols()]).assign(pure);
    for (i, powers) in btrans::ang2lmns(l).iter().enumerate() {
        if l == 2 && powers.contains(&2) {
            u[[i, 5]] = 1.;
        } else if l == 3 && *powers != [1, 1, 1] {
            let axis = powers.iter().position(|p| p % 2 == 1).unwrap();
            u[[i, 7 + axis]] = if powers[axis] == 3 { 1. } else { 1. / 5_f64.sqrt() };
        }
    }
    u
}

// G 的列为局部谐函数在全局 raw AO 中的系数。投影 P_g = G mask_g G⁻¹，
// 不是 G mask_g Gᵀ。复用 MOCV 键级的角向分类，但不能像价层键级那样删除芯 p。
fn projectors(l: usize, n: usize, axes: &Stm) -> [Mat; 4] {
    let mut labels = btrans::ang2syms(l, "sph");
    let g = if n == labels.len() {
        mocv::get_tmat_sph(n, &axes.mat).reversed_axes()
    } else {
        labels.extend(btrans::ang2syms(l - 2, "sph"));
        mocv::get_tmat_car(n, &axes.mat).t().dot(&complete_cartesian(l, n))
    };
    let inverse = maths::inv(&g);
    [OrderDType::SI, OrderDType::PI, OrderDType::DE, OrderDType::PH].map(|kind| {
        let keep = mocv::mocv_syms(&MocvDest::OrderDecom(kind), 0);
        let idx: Vec<_> = (0..n).filter(|&i| keep.iter().any(|s| s == labels[i])).collect();
        g.select(Axis(1), &idx).dot(&inverse.select(Axis(0), &idx))
    })
}

fn weights(population: [f64; 4]) -> Result<[f64; 4], String> {
    let sum = population.iter().sum::<f64>();
    if !sum.is_finite() || sum <= 1e-10 {
        return Err(format!("原子 Mulliken 布居为 {sum}，无法按比例分摊核电荷"));
    }
    Ok(population.map(|n| n / sum))
}

struct Pair<'m> {
    mole: &'m Mole,
    atoms: [usize; 2],
    engine: Engine<'m>,
    engine_lr: Option<Engine<'m>>,
    nuclear: f64,
    va: Mat,
    vb: Mat,
    w_full: f64,
    w_lr: f64,
}

impl<'m> Pair<'m> {
    fn new(mole: &'m Mole, func: XcFunc, a: usize, b: usize) -> Result<Self, String> {
        let atoms = mole.atoms();
        let r = atoms.dist(a, b);
        if !r.is_finite() || r <= 1e-10 {
            return Err("两原子的距离必须有限且非零".into());
        }
        if atoms.nucs().iter().zip(atoms.crgs()).any(|(&z, &q)| z == 0 || q != z as f64) {
            return Err("键相互作用能仅支持全电子计算，不支持有效芯势或虚原子".into());
        }

        let coefs = mole.coefs();
        if coefs.obt_occs.iter().any(|&x| x != 0. && x != 2.) {
            return Err("键相互作用能要求限制性闭壳层轨道（占据数为 0 或 2）".into());
        }
        let shells = &mole.basis().shls;
        if shells.shls.iter().any(|sh| sh.ang > 3) {
            return Err("键相互作用能目前仅支持 s/p/d/f 基函数".into());
        }
        let c = coefs.get_cmat("raw", mole);
        if c.ncols() != coefs.obt_occs.len() || c.nrows() != mole.basis().atos().len("raw") || coefs.coef_raw().atms != mole.basis().atos().atms("raw") {
            return Err("基组、轨道系数或占据数的维度或原子顺序不一致".into());
        }
        let ints = RsInt::new(mole);
        let [_, _, va] = ints.mat1e_atms(&[a], [0, 0, 1], "raw");
        let [_, _, vb] = ints.mat1e_atms(&[b], [0, 0, 1], "raw");
        let (w_full, w_lr) = func.exchange_weights();
        let engine_lr = func.range_separation_omega().map(|omega| Engine::new_with_omega(mole, ks::SCREEN, ks::MAX_MEM, omega));
        Ok(Self {
            mole,
            atoms: [a, b],
            engine: Engine::new(mole, ks::SCREEN, ks::MAX_MEM),
            engine_lr,
            nuclear: atoms.crgs()[a] * atoms.crgs()[b] / r,
            va,
            vb,
            w_full,
            w_lr,
        })
    }

    fn total(&self) -> Result<InteractionEnergy, String> {
        // 直接按两个 AO 各自归属计算，独立于下方的逐壳投影。
        let d = self.mole.coefs().get_dmat("raw", self.mole);
        let centers = &self.mole.coefs().coef_raw().atms;
        let [da, db] = self.atoms.map(|atom| {
            Mat::from_shape_fn(d.dim(), |(i, j)| {
                let count = (centers[i] == atom) as u8 + (centers[j] == atom) as u8;
                0.5 * f64::from(count) * d[[i, j]]
            })
        });
        let (j, k) = self.engine.jk(&db);
        let kex = match &self.engine_lr {
            Some(e) => {
                let (_, klr) = e.jk(&db);
                &k * self.w_full + &klr * self.w_lr
            }
            None => &k * self.w_full,
        };
        let energy = InteractionEnergy {
            nuclear: self.nuclear,
            electrons_a_nucleus_b: contract(&da, &self.vb),
            electrons_b_nucleus_a: contract(&db, &self.va),
            coulomb: contract(&da, &j),
            exchange: -0.5 * contract(&da, &kex),
        };
        if !energy.total().is_finite() {
            return Err("键相互作用能非有限，请检查轨道及基组".into());
        }
        Ok(energy)
    }

    fn channels(&self) -> [[Mat; 4]; 2] {
        let [a, b] = self.atoms;
        let axes = frame(self.mole.atoms().vec(a, b));
        let sh = &self.mole.basis().shls;
        let d = self.mole.coefs().get_dmat("raw", self.mole);
        let mut cache = HashMap::new();
        self.atoms.map(|atom| {
            let mut parts = array::from_fn(|_| Mat::zeros(d.dim()));
            for (k, &[i, j]) in sh.uplo("raw").iter().enumerate() {
                let shell = sh.get(k);
                if shell.atm != atom {
                    continue;
                }
                let ps = cache.entry(j - i).or_insert_with(|| projectors(shell.ang, j - i, &axes));
                for (part, p) in parts.iter_mut().zip(ps.iter()) {
                    part.slice_mut(s![i..j, ..]).assign(&p.dot(&d.slice(s![i..j, ..])));
                }
            }
            parts.map(sym)
        })
    }

    fn decompose(&self) -> Result<InteractionDecomposition, String> {
        let energy = self.total()?;
        let [da, db] = self.channels();
        let s = RsInt::new(self.mole).smat("raw");
        let population_a = da.each_ref().map(|d| contract(d, &s));
        let population_b = db.each_ref().map(|d| contract(d, &s));
        let wa = weights(population_a)?;
        let wb = weights(population_b)?;
        let eab = da.each_ref().map(|d| contract(d, &self.vb));
        let eba = db.each_ref().map(|d| contract(d, &self.va));
        let mut matrix = [[InteractionEnergy::default(); 4]; 4];
        for (h, dh) in db.iter().enumerate() {
            // 零净布居不等于零密度。只有整块为零才可跳过该列。
            if dh.iter().all(|&x| x == 0.) {
                continue;
            }
            let (j, k) = self.engine.jk(dh);
            let kex = match &self.engine_lr {
                Some(e) => {
                    let (_, klr) = e.jk(dh);
                    &k * self.w_full + &klr * self.w_lr
                }
                None => &k * self.w_full,
            };
            for (g, dg) in da.iter().enumerate() {
                matrix[g][h] = InteractionEnergy {
                    nuclear: self.nuclear * wa[g] * wb[h],
                    electrons_a_nucleus_b: eab[g] * wb[h],
                    electrons_b_nucleus_a: eba[h] * wa[g],
                    coulomb: contract(dg, &j),
                    exchange: -0.5 * contract(dg, &kex),
                };
            }
        }
        let result = InteractionDecomposition {
            energy,
            population_a,
            population_b,
            matrix,
        };
        let err = result.closure_error();
        if !err.is_finite() || err.abs() > 1e-7 {
            return Err(format!("键相互作用能分解不闭合，偏差 {err:e} Hartree"));
        }
        Ok(result)
    }
}

impl Calculator<'_> {
    /// Mulliken 键相互作用能 `M = E(A+B) − E(A) − E(B)`（0 基原子序号，Hartree）。
    ///
    /// 固定母体闭壳层密度，`D_A = (P_A D + D P_Aᵀ)/2`。动能与按原子归属的
    /// 半局域 XC 在三项差中抵消，保留核排斥、两向核吸引、库仑和精确交换。
    /// 不做片段自洽，不是键解离能。仅适用于全电子 s/p/d/f 和 HF 或 rsxcs 支持的泛函。
    pub fn bond_interaction_energy(&self, a: usize, b: usize) -> Result<InteractionEnergy, String> {
        self.check_atoms(a, b)?;
        let (owned, func) = prepare(self.mole, self.func)?;
        Pair::new(owned.as_ref().unwrap_or(self.mole), func, a, b)?.total()
    }

    /// 沿键轴按 MOCV 角向分类分解 [`Self::bond_interaction_energy`]。
    ///
    /// 保留芯层和 Cartesian 迹空间。每端按 Mulliken 布居分摊核电荷；若任一端
    /// 总布居非正或近零则报错。分解只是一种可加的归属约定，不是独立断键能。
    pub fn bond_interaction_energy_decom(&self, a: usize, b: usize) -> Result<InteractionDecomposition, String> {
        self.check_atoms(a, b)?;
        let (owned, func) = prepare(self.mole, self.func)?;
        Pair::new(owned.as_ref().unwrap_or(self.mole), func, a, b)?.decompose()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complete_projectors_are_independent_of_transverse_frame() {
        let axes = frame(Vec3::new(1., -2., 3.));
        let (s, c) = 0.63_f64.sin_cos();
        let x = array::from_fn(|i| c * axes.ex[i] + s * axes.ey[i]);
        let y = array::from_fn(|i| c * axes.ey[i] - s * axes.ex[i]);
        let rotated = Stm::new(x, y, axes.ez);
        for (l, n, ranks) in [(0, 1, [1, 0, 0, 0]), (1, 3, [1, 2, 0, 0]), (2, 5, [1, 2, 2, 0]), (2, 6, [2, 2, 2, 0]), (3, 7, [1, 2, 2, 2]), (3, 10, [2, 4, 2, 2])] {
            let ps = projectors(l, n, &axes);
            let qs = projectors(l, n, &rotated);
            let check = |diff: Mat| assert!(diff.iter().all(|x| x.abs() < 1e-11), "n={n}: {diff}");
            let mut sum = Mat::zeros((n, n));
            for (i, p) in ps.iter().enumerate() {
                assert!((p.diag().sum() - ranks[i] as f64).abs() < 1e-11);
                check(p - &qs[i]);
                check(p.dot(p) - p);
                check(p.dot(&sum));
                sum += p;
            }
            check(sum - Mat::eye(n));
        }
    }
}
