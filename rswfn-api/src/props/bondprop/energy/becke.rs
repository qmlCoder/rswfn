//! Becke 加权占据空间投影的冻结键相互作用能。
//!
//! 与 [`super::interaction`] 的 Mulliken 原子块不同，这里先把每个原子的
//! Becke 权重积分到占据轨道的 Gram 矩阵中，再用总 Gram 的逆平方根归一化，
//! 得到覆盖整个分子 AO 空间的两端原子密度 `D_A^P`、`D_B^P`。随后沿用相同的
//! 五项交叉能量定义 `M = E(A+B) − E(A) − E(B)`。
//!
//! 局域角向 σ/π/δ/φ 分解是**复合约定**：对 P 的两端原子密度再施加沿键轴的
//! 单指标局域 AO 投影并对称化。它与 P 的总量严格闭合，但不是 P 自带的唯一标签。

use std::array;
use std::collections::HashMap;

use ndarray::{Array2, ArrayView2, Axis, s};
use rayon::prelude::*;

use super::Calculator;
use super::interaction::{self, InteractionDecomposition, InteractionEnergy, Pair};
use crate::base::Mole;
use crate::datas::{FACS, btrans, lebedev};
use crate::maths;
use crate::props::gridprop::dftgrid;
use crate::props::moleprop::energy::prepare_wavefunction;

type Mat = Array2<f64>;

/// 与实验 8 主网格一致的未裁剪径向点数。
pub const BECKE_DEFAULT_NRAD: usize = 110;
/// 与实验 8 主网格一致、`lebedev::NSPH` 中的球面点数。
pub const BECKE_DEFAULT_NSPH: usize = 1454;

/// 一个用于只求 AO 取值的壳层预计算表。
///
/// 同一壳层的各笛卡尔分量共享径向高斯和，只有单项式与归一化因子不同；
/// 球谐壳层最后再乘 `car2sph_tmat`。这一实现与 `ks::ato_wfn_raw` 的数值
/// 定义一致，但不计算不用的梯度，适合占据空间 Gram 的格点积分。
struct ShellEval {
    center: [f64; 3],
    alphas: Vec<f64>,
    /// 已乘上第一笛卡尔分量归一化分母补偿的共同径向系数。
    base_coeff: Vec<f64>,
    /// 每个笛卡尔分量 `(l, m, n, 1/sqrt(FACS[l] FACS[m] FACS[n]))`。
    components: Vec<([usize; 3], f64)>,
    raw_start: usize,
    raw_dim: usize,
    is_sph: bool,
    ang: usize,
}

impl ShellEval {
    fn from_shell(mole: &Mole, sh: &crate::base::Shl, raw: [usize; 2], car: [usize; 2]) -> Self {
        let atos = mole.basis().atos();
        let first = &atos.cars[car[0]];
        let [l, m, n] = *first.lmn();
        let fac_first = (FACS[l] * FACS[m] * FACS[n]) as f64;
        let base_coeff = first.coes_norm().iter().map(|x| x * fac_first.sqrt()).collect();
        let components = (car[0]..car[1])
            .map(|j| {
                let [l, m, n] = *atos.cars[j].lmn();
                ([l, m, n], ((FACS[l] * FACS[m] * FACS[n]) as f64).sqrt().recip())
            })
            .collect();
        Self {
            center: mole.atoms().get(sh.atm).xyz,
            alphas: sh.alps.clone(),
            base_coeff,
            components,
            raw_start: raw[0],
            raw_dim: raw[1] - raw[0],
            is_sph: sh.ang >= 2 && sh.form == "sph",
            ang: sh.ang,
        }
    }

    /// 把该壳层的 raw 布局 AO 值写入 `out[0..raw_dim]`。
    #[inline]
    fn values(&self, point: &[f64; 3], out: &mut [f64]) {
        let [ax, ay, az] = self.center;
        let x = point[0] - ax;
        let y = point[1] - ay;
        let z = point[2] - az;
        let r2 = x * x + y * y + z * z;
        let radial: f64 = self.alphas.iter().zip(self.base_coeff.iter()).map(|(&a, &c)| c * (-a * r2).exp()).sum();
        // 最多支持 s/p/d/f；10F 有 10 个笛卡尔分量。
        let mut car = [0.0f64; 10];
        for (j, &([l, m, n], inv_sqrt_fac)) in self.components.iter().enumerate() {
            // 用整数幂避免 0^0 与 powi 的边界歧义：x^0=1（包括 x=0）。
            let px = if l == 0 { 1.0 } else { x.powi(l as i32) };
            let py = if m == 0 { 1.0 } else { y.powi(m as i32) };
            let pz = if n == 0 { 1.0 } else { z.powi(n as i32) };
            car[j] = radial * px * py * pz * inv_sqrt_fac;
        }
        if self.is_sph {
            let tmat = btrans::car2sph_tmat(self.ang);
            for k in 0..self.raw_dim {
                out[k] = (0..self.components.len()).map(|j| tmat[(k, j)] * car[j]).sum();
            }
        } else {
            out[..self.raw_dim].copy_from_slice(&car[..self.raw_dim]);
        }
    }
}

fn shell_evaluators(mole: &Mole) -> Result<Vec<ShellEval>, String> {
    let shls = mole.basis().shls.clone();
    let uplo_raw = shls.uplo("raw").to_vec();
    let uplo_car = shls.uplo("car").to_vec();
    if shls.shls.iter().any(|s| s.ang > 3) {
        return Err("Becke 键相互作用能仅支持 s/p/d/f 基函数".into());
    }
    Ok((0..shls.len()).map(|k| ShellEval::from_shell(mole, shls.get(k), uplo_raw[k], uplo_car[k])).collect())
}

#[inline]
fn fill_values(shells: &[ShellEval], points: &[[f64; 3]], out: &mut [f64], nato: usize) {
    for (row, point) in points.iter().enumerate() {
        let v = &mut out[row * nato..(row + 1) * nato];
        for shell in shells {
            let [i, j] = [shell.raw_start, shell.raw_start + shell.raw_dim];
            shell.values(point, &mut v[i..j]);
        }
    }
}

/// 每个原子的未裁剪 Becke 格点及归一化分子权重。
struct AtomGrid {
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
}

fn atom_grid(c: &dftgrid::Calculator<'_>, atom: usize, nrad: usize, lsph: usize) -> AtomGrid {
    let a = c.mole.atoms().get(atom);
    let (mut points, base_weights) = c.elm_grids(a.nuc, nrad, lsph);
    for p in &mut points {
        for k in 0..3 {
            p[k] += a.xyz[k];
        }
    }
    let weights = c.a2m_weits(atom, &points, &base_weights);
    AtomGrid { points, weights }
}

/// 在全部原子上积分占据轨道 Gram 矩阵 `G_A`（nocc × nocc）。
fn occupied_grams(mole: &Mole, cocc: &Mat, nrad: usize, nsph: usize) -> Result<Vec<Mat>, String> {
    let lsph = lebedev::nsph2lsph(nsph);
    if lsph >= lebedev::NSPH.len() || lebedev::NSPH[lsph] != nsph {
        return Err(format!("Becke 格点不支持 nsph={nsph}；应为 lebedev::NSPH 中的点数"));
    }
    if nrad == 0 {
        return Err("Becke 格点径向点数 nrad 必须大于 0".into());
    }
    let shells = shell_evaluators(mole)?;
    let calc = dftgrid::Calculator::new(mole);
    let natm = mole.atoms().len();
    let grids: Vec<AtomGrid> = (0..natm).into_par_iter().map(|a| atom_grid(&calc, a, nrad, lsph)).collect();
    let nato = cocc.nrows();
    let nocc = cocc.ncols();
    const BLOCK: usize = 256;

    // 把所有原子格点分成小块并统一做 Rayon reduce；各任务只写自己的原子 Gram。
    let mut tasks = Vec::new();
    for (a, g) in grids.iter().enumerate() {
        let mut p0 = 0;
        while p0 < g.points.len() {
            let p1 = (p0 + BLOCK).min(g.points.len());
            tasks.push((a, p0, p1));
            p0 = p1;
        }
    }
    let pieces: Vec<(usize, Mat)> = tasks
        .into_par_iter()
        .map(|(a, p0, p1)| {
            let g = &grids[a];
            let m = p1 - p0;
            let mut chi = vec![0.0f64; m * nato];
            fill_values(&shells, &g.points[p0..p1], &mut chi, nato);
            let chi = ArrayView2::from_shape((m, nato), &chi[..]).expect("AO 块形状错误");
            let mo = chi.dot(cocc);
            let mut wmo = mo.clone();
            for (mut row, &w) in wmo.rows_mut().into_iter().zip(&g.weights[p0..p1]) {
                row *= w;
            }
            (a, mo.t().dot(&wmo))
        })
        .collect();
    let mut grams = vec![Mat::zeros((nocc, nocc)); natm];
    for (a, g) in pieces {
        grams[a] += &g;
    }
    Ok(grams)
}

/// 给逆平方根的对角值：总占据 Gram 必须正定。
fn inv_sqrt_psd(g: &Mat) -> Result<Mat, String> {
    let (vals, vecs) = maths::eigh(&g);
    if vals.iter().any(|&x| !x.is_finite() || x <= 1e-10) {
        let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
        return Err(format!("Becke 占据空间 Gram 矩阵非正定或近奇异（最小本征值 {min:.3e}）"));
    }
    let mut d = Mat::zeros(g.dim());
    for (i, &x) in vals.iter().enumerate() {
        d[(i, i)] = 1.0 / x.sqrt();
    }
    Ok(vecs.dot(&d).dot(&vecs.t()))
}

/// 闭壳层检查并返回双占据轨道系数；Becke 投影当前仅支持每轨道占据 2。
fn closed_shell_occupied(mole: &Mole) -> Result<Mat, String> {
    let coefs = mole.coefs();
    let c = coefs.get_cmat("raw", mole);
    let occ = &coefs.obt_occs;
    if c.ncols() != occ.len() {
        return Err("轨道系数列数与占据数长度不一致".into());
    }
    let spin = interaction::spin_occupations(occ, c.nrows(), mole.atoms().neles)?;
    if spin.is_some() {
        return Err("Becke 加权占据空间投影目前仅支持闭壳层双占据轨道；开壳层请使用 Mulliken 方法".into());
    }
    let cols: Vec<usize> = occ.iter().enumerate().filter_map(|(i, &x)| (x == 2.0).then_some(i)).collect();
    if cols.is_empty() {
        return Err("Becke 投影没有找到占据数为 2 的轨道".into());
    }
    Ok(c.select(Axis(1), &cols))
}

/// 由冻结母体波函数构造 Becke 加权的 C2/C3 占据空间投影密度矩阵（raw 形式）。
///
/// 返回 `(D_A^becke, D_B^becke)`，均为完整的 nato × nato 密度矩阵，且仅支持闭壳层。
/// 默认 `nrad=110, nsph=1454` 与实验 8 的未裁剪主网格一致。
pub(super) fn becke_atomic_densities(mole: &Mole, a: usize, b: usize, nrad: usize, nsph: usize) -> Result<(Mat, Mat), String> {
    let natm = mole.atoms().len();
    if a >= natm || b >= natm || a == b {
        return Err("Becke 投影需要两个不同且有效的原子序号".into());
    }
    let cocc = closed_shell_occupied(mole)?;
    let grams = occupied_grams(mole, &cocc, nrad, nsph)?;
    let mut total = Mat::zeros((cocc.ncols(), cocc.ncols()));
    for g in &grams {
        total += g;
    }
    total = (&total + &total.t()) * 0.5;
    let inv = inv_sqrt_psd(&total)?;
    let f = cocc.dot(&inv);
    let density = |which: usize| {
        let x = f.dot(&grams[which]).dot(&f.t());
        // D_A = 2 sym(F G_A Fᵀ) = X + Xᵀ；当 X 对称时即 2X。
        &x + &x.t()
    };
    Ok((density(a), density(b)))
}

/// 对 P 的完整原子密度矩阵按键轴局部 AO 角向投影并对称化。
///
/// 与 Mulliken 的只投影本原子 shell 不同，P 的 `D_A` 在全部 AO 上都有分量，
/// 所以这里对全部分子的所有壳层施加同一套局域键轴投影 `Q_g`，再取
/// `sym(Q_g D_A)`。四个投影加和为 I；没有 f 壳时 φ 通道严格为零。
fn local_channels(mole: &Mole, d: &Mat, a: usize, b: usize) -> [Mat; 4] {
    let axes = interaction::frame(mole.atoms().vec(a, b));
    let shls = &mole.basis().shls;
    let n = d.nrows();
    let mut parts = array::from_fn(|_| Mat::zeros((n, n)));
    let mut cache: HashMap<(usize, usize), [Mat; 4]> = HashMap::new();
    for (k, &[i, j]) in shls.uplo("raw").iter().enumerate() {
        let shell = shls.get(k);
        let nsh = j - i;
        let ps = cache.entry((shell.ang, nsh)).or_insert_with(|| interaction::projectors(shell.ang, nsh, &axes));
        let rows = d.slice(s![i..j, ..]);
        for (part, p) in parts.iter_mut().zip(ps.iter()) {
            let block = p.dot(&rows);
            part.slice_mut(s![i..j, ..]).assign(&block);
        }
    }
    parts.map(interaction::sym)
}

fn run(calc: &Calculator<'_>, a: usize, b: usize, nrad: usize, nsph: usize, decompose: bool) -> Result<(InteractionEnergy, Option<InteractionDecomposition>), String> {
    calc.check_atoms(a, b)?;
    let (owned, func) = prepare_wavefunction(calc.mole, calc.func)?;
    let mole = owned.as_ref().map_or(calc.mole, |m| m);
    let (da, db) = becke_atomic_densities(mole, a, b, nrad, nsph)?;
    let pair = Pair::new(mole, func, a, b)?;
    let energy = pair.closed_shell_total(&da, &db)?;
    if !decompose {
        return Ok((energy, None));
    }
    let ca = local_channels(mole, &da, a, b);
    let cb = local_channels(mole, &db, a, b);
    let dec = pair.finish_decomposition(energy, ca, cb)?;
    Ok((energy, Some(dec)))
}

impl Calculator<'_> {
    /// Becke 加权占据空间投影的键相互作用能（0 基原子序号，Hartree）。
    ///
    /// 原子密度由占据轨道在各原子的 Becke 格点权重下积分，再用总 Gram 的
    /// 逆平方根归一化；五项交叉能量沿用冻结母体定义，不做片段自洽。目前
    /// 仅支持闭壳层双占据轨道、全电子 s/p/d/f 基函数。默认使用实验 8
    /// 的未裁剪 Becke 网格（110 个径向点 × 1454 个球面点）。
    pub fn bond_interaction_energy_becke(&self, a: usize, b: usize) -> Result<InteractionEnergy, String> {
        Ok(run(self, a, b, BECKE_DEFAULT_NRAD, BECKE_DEFAULT_NSPH, false)?.0)
    }

    /// 在给定未裁剪 Becke 网格 `(nrad, nsph)` 下计算 Becke 键相互作用能。
    ///
    /// 供网格收敛检验与测试使用；主结果应使用 [`Self::bond_interaction_energy_becke`]
    /// 的 `110 × 1454` 默认网格。
    pub fn bond_interaction_energy_becke_with_grid(&self, a: usize, b: usize, nrad: usize, nsph: usize) -> Result<InteractionEnergy, String> {
        Ok(run(self, a, b, nrad, nsph, false)?.0)
    }

    /// Becke 键相互作用能，并叠加沿键轴的局域 AO σ/π/δ/φ 分解。
    ///
    /// 分解规则是对 P 的原子密度矩阵施加单指标投影
    /// `D_{A,g} = (Q_g D_A + D_A Q_g)/2`，再按实验 8 的规则组装 4×4
    /// 通道矩阵并把混合格平分为 `E_g = Σ_h (W_{g h}+W_{h g})/2`。
    /// `sum_g D_{A,g}=D_A`、`sum_g E_g=M`。无 f 壳层时 φ 恒为零。
    /// 这是“P + 局域 AO 角向标签”的复合约定，不是 P 自带的天然通道。
    pub fn bond_interaction_energy_becke_decom(&self, a: usize, b: usize) -> Result<InteractionDecomposition, String> {
        run(self, a, b, BECKE_DEFAULT_NRAD, BECKE_DEFAULT_NSPH, true)?.1.ok_or_else(|| "Becke 分解未生成结果".into())
    }

    /// 在给定未裁剪 Becke 网格 `(nrad, nsph)` 下做 Becke 键相互作用能及局域角向分解。
    pub fn bond_interaction_energy_becke_decom_with_grid(&self, a: usize, b: usize, nrad: usize, nsph: usize) -> Result<InteractionDecomposition, String> {
        run(self, a, b, nrad, nsph, true)?.1.ok_or_else(|| "Becke 分解未生成结果".into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qmcal::ks;

    #[test]
    fn raw_shell_values_match_reference_evaluator() {
        // s、p、6D 的 C2H4 基组；逐点检查只求值实现与 ks::ato_wfn_raw 一致。
        let m = Mole::from_file("../moles/C2H4.out");
        let shells = shell_evaluators(&m).unwrap();
        let nato = m.basis().atos().raws.len();
        let mut got = vec![0.0; nato];
        for p in [[0.1, -0.3, 0.7], [2.4, 1.1, -0.5], [-1.7, 2.2, 0.9], [0.0, 0.0, 0.0]] {
            fill_values(&shells, &[p], &mut got, nato);
            let (want, _) = ks::ato_wfn_raw(&m, &p);
            let err = got.iter().zip(&want).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
            assert!(err < 1e-8, "point {p:?}: err={err}");
        }
    }
}
