//! SCF 初猜：叠加原子密度（SAD-style）与核心哈密顿量（1e / core）
//!
//! 通过 [`Guess`] 枚举选择具体方法：
//! - [`Guess::Sad`]：下文的叠加原子密度；
//! - [`Guess::Hcore`]：核心哈密顿量（1e / core / bare-nuclei）初猜。
//!
//! 经典做法是把"整分子核心哈密顿量 + 上标"作为初猜，但对长链/大分子，这个
//! 初猜几乎没有原子壳层结构，前几轮 SCF 会大幅摆动（C18H38 的 B3LYP 实测
//! 需要 28 轮，而 g16 用叠加原子密度只需 11 轮）。
//!
//! 这里按原子切开：每个原子在自己的 AO 子空间里对 `H_a` 做广义本征值分解
//! （用 `S_a^{-1/2}` 正交化），再按该原子的电子数填充，最后把各原子块直和
//! 成整分子密度。它保留了孤对/价层的原子结构，是 Gaussian 默认 SAD 初猜的
//! 廉价近似（不含原子密度表，直接由基组现算）。

use ndarray::Array2;

use crate::base::Mole;
use crate::maths;

use super::hf::{calc_rdmat, calc_udmat};

/// SCF 初猜方法
///
/// - [`Guess::Sad`]：叠加原子密度（SAD-style），逐原子对角化核心哈密顿量块再
///   拼接，保留原子的壳层结构；原子块无法正交化时自动退回 [`Guess::Hcore`]。
/// - [`Guess::Hcore`]：核心哈密顿量（1e / core / bare-nuclei）初猜，直接对整分子
///   核心哈密顿量做一次广义本征值分解，最便宜但忽略了电子间排斥。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Guess {
    /// 叠加原子密度（SAD-style）
    Sad,
    /// 核心哈密顿量（1e / core / bare-nuclei）初猜
    Hcore,
}

impl Guess {
    /// 由名称解析（CLI / 配置用）；接受 `sad`、`hcore`/`1e`/`core`/`bare-nuclei`
    pub fn from_name(name: &str) -> Option<Self> {
        match name.trim().to_ascii_lowercase().as_str() {
            "sad" => Some(Guess::Sad),
            "hcore" | "1e" | "core" | "bare" | "bare-nuclei" => Some(Guess::Hcore),
            _ => None,
        }
    }

    /// 初猜方法名称
    pub fn name(&self) -> &'static str {
        match self {
            Guess::Sad => "sad",
            Guess::Hcore => "hcore",
        }
    }

    /// 生成闭壳层（自旋求和）初猜密度矩阵
    ///
    /// - `smat`/`hmat`：重叠矩阵与核心哈密顿量
    /// - `ao_atm`：每个原子轨道所属的原子索引（仅 `Sad` 使用）
    /// - `nucs`：各原子核电荷（仅 `Sad` 使用）
    /// - `nele`：分子总电子数
    pub fn dmat(&self, smat: &Array2<f64>, hmat: &Array2<f64>, ao_atm: &[usize], nucs: &[usize], nele: usize) -> Array2<f64> {
        match self {
            Guess::Hcore => hcore_dmat(smat, hmat, nele),
            Guess::Sad => sad_dmat(smat, hmat, ao_atm, nucs, nele).unwrap_or_else(|| hcore_dmat(smat, hmat, nele)),
        }
    }

    /// 生成开壳层 α/β 初猜密度矩阵
    ///
    /// `Hcore` 对 α、β 各自按电子数分别填充；`Sad` 先生成总密度，再按各自电子数
    /// 比例拆分（闭壳层极限下各占一半）。
    pub fn udmat(&self, smat: &Array2<f64>, hmat: &Array2<f64>, ao_atm: &[usize], nucs: &[usize], nela: usize, nelb: usize) -> [Array2<f64>; 2] {
        match self {
            Guess::Hcore => {
                let c = hcore_cmat(smat, hmat);
                calc_udmat([nela, nelb], [&c, &c])
            }
            Guess::Sad => {
                let nele = nela + nelb;
                let d = self.dmat(smat, hmat, ao_atm, nucs, nele);
                if nela == nelb {
                    [&d * 0.5, &d * 0.5]
                } else {
                    [&d * (nela as f64 / nele as f64), &d * (nelb as f64 / nele as f64)]
                }
            }
        }
    }
}

/// 核心哈密顿量初猜的轨道系数 `C = X · eigh(X H X)`，`X = S^{-1/2}`
pub fn hcore_cmat(smat: &Array2<f64>, hmat: &Array2<f64>) -> Array2<f64> {
    let x = maths::matrix_nhalf(smat);
    let (_engs, cmat) = maths::eigh(&x.dot(hmat).dot(&x));
    x.dot(&cmat)
}

/// 核心哈密顿量初猜（1e / core / bare-nuclei）
///
/// 直接对角化整分子核心哈密顿量得到占据轨道，再组装闭壳层密度矩阵
/// `D = 2 C_occ C_occᵀ`。忽略电子–电子排斥，是最便宜的初猜。
pub fn hcore_dmat(smat: &Array2<f64>, hmat: &Array2<f64>, nele: usize) -> Array2<f64> {
    calc_rdmat(nele, &hcore_cmat(smat, hmat))
}

/// 每个原子轨道所属的原子索引（顺序与 `nato` 一致）
pub fn ao_owners(mole: &Mole, form: &str) -> Vec<usize> {
    let atos = mole.basis().atos();
    let list = match form {
        "car" => &atos.cars,
        "sph" => &atos.sphs,
        _ => &atos.raws,
    };
    list.iter().map(|a| a.atm).collect()
}

/// 由"逐原子求解核哈密顿量块"构造叠加原子密度矩阵
///
/// - `smat`/`hmat`：整分子的重叠矩阵与核心哈密顿量
/// - `ao_atm`：每个原子轨道所属的原子索引
/// - `nucs`：各原子核电荷（用于按比例分配总电子数）
/// - `nele`：分子总电子数
///
/// 返回 `None` 表示某个原子块无法正交化（基组近线性相关），调用方应退回
/// 核心哈密顿量初猜。
pub fn sad_dmat(smat: &Array2<f64>, hmat: &Array2<f64>, ao_atm: &[usize], nucs: &[usize], nele: usize) -> Option<Array2<f64>> {
    let nato = smat.shape()[0];
    let natm = nucs.len();
    let zsum: usize = nucs.iter().sum();
    if nato == 0 || natm == 0 || zsum == 0 || nele == 0 {
        return None;
    }
    let mut dmat = Array2::<f64>::zeros((nato, nato));
    for atm in 0..natm {
        let idx: Vec<usize> = (0..nato).filter(|&i| ao_atm[i] == atm).collect();
        let m = idx.len();
        if m == 0 {
            continue;
        }
        let mut s = Array2::<f64>::zeros((m, m));
        let mut h = Array2::<f64>::zeros((m, m));
        for (a, &i) in idx.iter().enumerate() {
            for (b, &j) in idx.iter().enumerate() {
                s[(a, b)] = smat[(i, j)];
                h[(a, b)] = hmat[(i, j)];
            }
        }
        let x = maths::matrix_nhalf(&s);
        for v in x.iter() {
            if !v.is_finite() {
                return None;
            }
        }
        let f = x.t().dot(&h).dot(&x);
        let (_engs, cmat) = maths::eigh(&f);
        let c = x.dot(&cmat);
        // 该原子的电子数：按核电荷比例分摊总电子数（中性分子即 Z_a）
        let nel = (nucs[atm] as f64 * nele as f64 / zsum as f64).round() as usize;
        let mut left = nel;
        for k in 0..m {
            if left == 0 {
                break;
            }
            let occ = left.min(2) as f64;
            left -= occ as usize;
            for a in 0..m {
                let ca = c[(a, k)] * occ;
                if ca == 0.0 {
                    continue;
                }
                for b in 0..m {
                    dmat[(idx[a], idx[b])] += ca * c[(b, k)];
                }
            }
        }
    }
    Some(dmat)
}
