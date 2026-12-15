//! 高斯一致（Gaussian-style）的 VWN3 LDA 相关能。
//!
//! B3LYP 的局部相关项使用 VWN3。外部 `rsxcs` 的 `lda_c_vwn_3` 采用的自旋插值
//! 与之不同（其未极化极限退化为 VWN5），若直接使用会让 B3LYP 能量偏离 Gaussian
//! 约几十 mHa。因此这里的 VWN3 仍按 Gaussian 的形式计算（RPA 参数 + 标准自旋
//! 插值），作为 `rsxcs` 后端的一个数值修正。

use std::f64::consts::PI;

use super::{RksEval, UksEval};

/// VWN 参数集（四个参数）
#[derive(Clone, Copy)]
struct VwnParams {
    a: f64,
    b: f64,
    c: f64,
    x0: f64,
}

/// VWN3 未极化（paramagnetic，ζ = 0）参数，取自 libxc 的 `LDA_C_VWN_3`
const VWN3_P: VwnParams = VwnParams {
    a: 0.0310907,
    b: 13.0720,
    c: 42.7198,
    x0: -0.409286,
};

/// VWN3 完全极化（ferromagnetic，ζ = 1）参数
const VWN3_F: VwnParams = VwnParams {
    a: 0.01554535,
    b: 20.1231,
    c: 101.578,
    x0: -0.743294,
};

/// 由 `rs` 计算 VWN 的相关能 `eps` 及其对 `rs` 的导数
fn vwn_eps(rs: f64, p: &VwnParams) -> (f64, f64) {
    let q = (4.0 * p.c - p.b * p.b).sqrt();
    // x = sqrt(rs)
    let x = rs.sqrt();
    let xx = x * x + p.b * x + p.c; // X(x)
    let dx = 2.0 * x + p.b;
    let at = (q / dx).atan();
    let ln1 = (x * x / xx).ln();
    let ln2 = ((x - p.x0) * (x - p.x0) / xx).ln();
    let bx0 = p.b * p.x0 / (p.x0 * p.x0 + p.b * p.x0 + p.c);
    let b2x0 = p.b + 2.0 * p.x0;
    let eps = p.a * (ln1 + 2.0 * p.b / q * at - bx0 * (ln2 + 2.0 * b2x0 / q * at));

    // d eps / dx
    let dat = -2.0 * q / (dx * dx) / (1.0 + (q / dx) * (q / dx));
    let deps_dx = p.a * (2.0 / x - dx / xx + 2.0 * p.b / q * dat - bx0 * (2.0 / (x - p.x0) - dx / xx + 2.0 * b2x0 / q * dat));
    let deps_drs = deps_dx / (2.0 * x);
    (eps, deps_drs)
}

/// VWN3（Vosko-Wilk-Nusair 参量化 III）的未极化 LDA 相关能
///
/// `zk` 返回能量密度（单位体积），`vrho` 返回其对密度的导数。
fn vwn3(rho: &[f64], zk: &mut [f64], vrho: &mut [f64]) {
    for i in 0..rho.len() {
        let r = rho[i];
        zk[i] = 0.0;
        vrho[i] = 0.0;
        if r <= 1.0e-20 {
            continue;
        }
        let rs = (3.0 / (4.0 * PI * r)).powf(1.0 / 3.0);
        let (eps, deps_drs) = vwn_eps(rs, &VWN3_P);
        zk[i] = r * eps;
        // vrho = d(ρ·eps)/dρ = eps - (rs/3)·d eps/d rs
        vrho[i] = eps - rs / 3.0 * deps_drs;
    }
}

/// VWN3 的自旋极化 LDA 相关能
///
/// 采用自旋插值 `ε_c(rs, ζ) = ε_P + (ε_F − ε_P)·f(ζ)`，其中
/// `f(ζ) = [(1+ζ)^(4/3) + (1−ζ)^(4/3) − 2] / (2^(4/3) − 2)`。
///
/// `zk` 返回能量密度（单位体积），`vrho_a`/`vrho_b` 返回其对 α/β 密度的导数。
fn vwn3_spin(rho_a: &[f64], rho_b: &[f64], zk: &mut [f64], vrho_a: &mut [f64], vrho_b: &mut [f64]) {
    let denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    for i in 0..rho_a.len() {
        let ra = rho_a[i].max(0.0);
        let rb = rho_b[i].max(0.0);
        let rho = ra + rb;
        zk[i] = 0.0;
        vrho_a[i] = 0.0;
        vrho_b[i] = 0.0;
        if rho <= 1.0e-20 {
            continue;
        }
        let rs = (3.0 / (4.0 * PI * rho)).powf(1.0 / 3.0);
        let (eps_p, deps_p) = vwn_eps(rs, &VWN3_P);
        let (eps_f, deps_f) = vwn_eps(rs, &VWN3_F);

        let zeta = (ra - rb) / rho;
        let pa = 1.0 + zeta;
        let pb = 1.0 - zeta;
        let f = (pa.powf(4.0 / 3.0) + pb.powf(4.0 / 3.0) - 2.0) / denom;
        // df/dζ
        let df = 4.0 / 3.0 * (pa.powf(1.0 / 3.0) - pb.powf(1.0 / 3.0)) / denom;

        let eps = eps_p + (eps_f - eps_p) * f;
        let deps_drs = deps_p + (deps_f - deps_p) * f;
        let deps_dzeta = (eps_f - eps_p) * df;

        zk[i] = rho * eps;
        vrho_a[i] = eps - rs / 3.0 * deps_drs + (1.0 - zeta) * deps_dzeta;
        vrho_b[i] = eps - rs / 3.0 * deps_drs - (1.0 + zeta) * deps_dzeta;
    }
}

/// VWN3 的闭壳层求值结果
pub(super) fn vwn3_rks(rho: &[f64]) -> RksEval {
    let n = rho.len();
    let mut zk = vec![0.0; n];
    let mut vrho = vec![0.0; n];
    vwn3(rho, &mut zk, &mut vrho);
    for i in 0..n {
        zk[i] = if rho[i] > 1.0e-20 { zk[i] / rho[i] } else { 0.0 };
    }
    RksEval { exc: zk, vrho, vsigma: vec![0.0; n] }
}

/// VWN3 的开壳层求值结果
pub(super) fn vwn3_uks(rho_a: &[f64], rho_b: &[f64]) -> UksEval {
    let n = rho_a.len();
    let mut zk = vec![0.0; n];
    let mut vrho_a = vec![0.0; n];
    let mut vrho_b = vec![0.0; n];
    vwn3_spin(rho_a, rho_b, &mut zk, &mut vrho_a, &mut vrho_b);
    for i in 0..n {
        let rho = rho_a[i] + rho_b[i];
        zk[i] = if rho > 1.0e-20 { zk[i] / rho } else { 0.0 };
    }
    UksEval {
        exc: zk,
        vrho_a,
        vrho_b,
        vsigma_aa: vec![0.0; n],
        vsigma_bb: vec![0.0; n],
        vsigma_ab: vec![0.0; n],
    }
}
