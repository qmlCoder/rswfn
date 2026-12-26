//! 外部 `rsxcs`（GitHub 完整 c2rust libxc 7.1.2 后端）适配层。
//!
//! 新后端通过 [`rsxcs::Xc`] 按「编号 + 自旋」初始化泛函，再调用 `eval` 求
//! `exc` / `vxc` / `vsigma` / `vtau`。本模块负责对 **单个 libxc 分量** 求值
//! （多分量组合的求和由 [`super::RsXcs`] 完成）：
//! - 根据泛函家族决定是否需要 `sigma` 与 `tau`；
//! - 把 libxc 的输入/输出布局整理成本项目使用的 `(exc, vrho, vsigma, vtau)`；
//! - 对 meta-GGA 传入零 Laplacian（当前 `rswfn` 格点路径只计算 `ρ, ∇ρ, τ`，
//!   不计算 `∇²ρ`；M06/TPSS 等常规 meta-GGA 不依赖 Laplacian）。

use ::rsxcs::{Family, Order, Spin, Xc};

/// 新建一个外部泛函实例（初始化失败直接报错）
fn new_xc(id: u32, spin: Spin) -> Xc {
    Xc::new(id, spin).unwrap_or_else(|e| panic!("rsxcs 泛函 {id} 初始化失败: {e}"))
}

fn needs_sigma(family: Family) -> bool {
    !matches!(family, Family::Lda)
}

fn needs_tau(family: Family) -> bool {
    matches!(family, Family::Mgga)
}

/// 闭壳层下整份外部泛函的求值
///
/// 返回 `(exc, vrho, vsigma, vtau)`。`sigma` 总是返回与 `rho` 等长的向量
/// （LDA 时为零）；`vtau` 仅 meta-GGA 返回与 `rho` 等长的向量，其余为空。
pub(super) fn run_rks(id: u32, rho: &[f64], sigma: &[f64], tau: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let npt = rho.len();
    if npt == 0 {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }
    let xc = new_xc(id, Spin::Unpolarized);
    let name = xc.name().to_string();
    let family = xc.family();
    let gga = needs_sigma(family);
    let mgga = needs_tau(family);
    if gga {
        assert_eq!(sigma.len(), npt, "{name}: rho 与 sigma 长度不一致");
    }
    if mgga {
        assert_eq!(tau.len(), npt, "{name}: meta-GGA 需要与 rho 等长的动能密度 tau");
    }
    let sigma_arg = if gga { Some(sigma) } else { None };
    let tau_arg = if mgga { Some(tau) } else { None };
    let lapl = if mgga { Some(vec![0.0; npt]) } else { None };
    let out = xc.eval(rho, sigma_arg, lapl.as_deref(), tau_arg, Order::Vxc).unwrap_or_else(|e| panic!("rsxcs 泛函 {name} 求值失败: {e}"));
    let mut vsigma = out.vsigma;
    if vsigma.is_empty() {
        vsigma = vec![0.0; npt];
    }
    let vtau = if mgga { out.vtau } else { Vec::new() };
    (out.exc, out.vxc, vsigma, vtau)
}

/// 开壳层下整份外部泛函的求值
///
/// 返回 `(exc, vrho_a, vrho_b, vsigma_aa, vsigma_bb, vsigma_ab, vtau_a,
/// vtau_b)`。`vsigma_*` 总是返回与自旋密度等长的向量（LDA 时为零）；
/// `vtau_*` 仅 meta-GGA 返回，其余为空。
#[allow(clippy::too_many_arguments)]
pub(super) fn run_uks(id: u32, rho_a: &[f64], rho_b: &[f64], saa: &[f64], sbb: &[f64], sab: &[f64], tau_a: &[f64], tau_b: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let npt = rho_a.len();
    assert_eq!(rho_b.len(), npt, "rho_a 与 rho_b 长度不一致");
    if npt == 0 {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }
    let xc = new_xc(id, Spin::Polarized);
    let name = xc.name().to_string();
    let family = xc.family();
    let gga = needs_sigma(family);
    let mgga = needs_tau(family);
    if gga {
        assert_eq!(saa.len(), npt, "{name}: sigma_aa 长度不一致");
        assert_eq!(sbb.len(), npt, "{name}: sigma_bb 长度不一致");
        assert_eq!(sab.len(), npt, "{name}: sigma_ab 长度不一致");
    }
    if mgga {
        assert_eq!(tau_a.len(), npt, "{name}: meta-GGA 需要与自旋密度等长的 alpha 动能密度 tau_a");
        assert_eq!(tau_b.len(), npt, "{name}: meta-GGA 需要与自旋密度等长的 beta 动能密度 tau_b");
    }

    let mut rho = Vec::with_capacity(2 * npt);
    for i in 0..npt {
        rho.push(rho_a[i]);
        rho.push(rho_b[i]);
    }
    let sigma = if gga {
        let mut s = Vec::with_capacity(3 * npt);
        for i in 0..npt {
            s.push(saa[i]);
            s.push(sab[i]);
            s.push(sbb[i]);
        }
        Some(s)
    } else {
        None
    };
    let tau = if mgga {
        let mut t = Vec::with_capacity(2 * npt);
        for i in 0..npt {
            t.push(tau_a[i]);
            t.push(tau_b[i]);
        }
        Some(t)
    } else {
        None
    };
    let lapl = if mgga { Some(vec![0.0; 2 * npt]) } else { None };
    let out = xc
        .eval(&rho, sigma.as_deref(), lapl.as_deref(), tau.as_deref(), Order::Vxc)
        .unwrap_or_else(|e| panic!("rsxcs 泛函 {name} 求值失败: {e}"));

    let mut vra = vec![0.0; npt];
    let mut vrb = vec![0.0; npt];
    for i in 0..npt {
        vra[i] = out.vxc[2 * i];
        vrb[i] = out.vxc[2 * i + 1];
    }
    let mut vaa = vec![0.0; npt];
    let mut vbb = vec![0.0; npt];
    let mut vab = vec![0.0; npt];
    if !out.vsigma.is_empty() {
        for i in 0..npt {
            vaa[i] = out.vsigma[3 * i];
            vab[i] = out.vsigma[3 * i + 1];
            vbb[i] = out.vsigma[3 * i + 2];
        }
    }
    let mut vta = Vec::new();
    let mut vtb = Vec::new();
    if mgga {
        assert_eq!(out.vtau.len(), 2 * npt, "{name}: libxc 返回的 vtau 长度错误");
        vta.resize(npt, 0.0);
        vtb.resize(npt, 0.0);
        for i in 0..npt {
            vta[i] = out.vtau[2 * i];
            vtb[i] = out.vtau[2 * i + 1];
        }
    }
    (out.exc, vra, vrb, vaa, vbb, vab, vta, vtb)
}
