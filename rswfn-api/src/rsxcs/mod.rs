//! 交换相关泛函计算
//!
//! 对外只提供 DFT 计算中常用的泛函：B3LYP、PBE0、M06-L、M06-2X、wB97XD，
//! 不再暴露 `rsxcs` / libxc 的短名。每个泛函在内部映射到一个或多个 libxc
//! 分量（由 `rsxcs` 的 GitHub 完整 c2rust 后端求值）；多分量组合的能量与势
//! 等于各分量之和。
//!
//! [`XcFunc::HF`] 仅作为方法标签（无 DFT 分量），供能量分解等路径使用；
//! 真正的 Hartree-Fock 计算请用 [`crate::qmcal::hf::RHF`]。
//!
//! wB97XD 是 range-separated 杂化泛函：精确交换由全程库伦与长程（erf）交换
//! 积分组合 `K_ex = (α+β) K_full − β K_erf(ω)`，其中 α、β、ω 取自 libxc。

mod rsxcs;

use std::sync::LazyLock;

use ::rsxcs::{Family, Spin, Xc};

/// 项目支持的 DFT 泛函（内部映射到 libxc 分量）
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum XcFunc {
    /// Hartree-Fock：没有任何 DFT 分量，精确交换系数为 1
    ///
    /// 它不是 DFT 泛函，不出现在 [`supported`] / [`supported_names`] 中，
    /// 只为那些「需要指出波函数用的是什么泛函」的路径（能量分解、π/σ 拆分等）
    /// 提供统一表示：`exact_x = 1`，求值结果全为 0。真正做 HF 计算请用
    /// [`crate::qmcal::hf::RHF`]。
    HF,
    /// B3LYP（libxc `hyb_gga_xc_b3lyp`）
    B3LYP,
    /// PBE0（libxc `hyb_gga_xc_pbeh`）
    PBE0,
    /// M06-L（`mgga_x_m06_l` + `mgga_c_m06_l`）
    M06L,
    /// M06-2X（`hyb_mgga_x_m06_2x` + `mgga_c_m06_2x`）
    M062X,
    /// wB97XD（libxc `hyb_gga_xc_wb97x_d`，range-separated 杂化）
    WB97XD,
}

/// 所有公开支持的 DFT 泛函（顺序与 [`supported`] / [`supported_names`] 一致）
const ALL: [XcFunc; 5] = [XcFunc::B3LYP, XcFunc::PBE0, XcFunc::M06L, XcFunc::M062X, XcFunc::WB97XD];

struct FuncMeta {
    family: &'static str,
    hybrid: bool,
    mgga: bool,
    cam_alpha: f64,
    cam_beta: f64,
    cam_omega: f64,
}

fn family_label(family: Family, hybrid: bool, cam_omega: f64) -> &'static str {
    let rsh = hybrid && cam_omega.abs() > 1e-12;
    match (family, hybrid, rsh) {
        (Family::Lda, false, _) => "LDA",
        (Family::Lda, true, false) => "杂化 LDA",
        (Family::Lda, true, true) => "range-separated 杂化 LDA",
        (Family::Gga, false, _) => "GGA",
        (Family::Gga, true, false) => "杂化 GGA",
        (Family::Gga, true, true) => "range-separated 杂化 GGA",
        (Family::Mgga, false, _) => "MGGA",
        (Family::Mgga, true, false) => "杂化 MGGA",
        (Family::Mgga, true, true) => "range-separated 杂化 MGGA",
    }
}

/// 从 libxc 分量汇总元数据（初始化一次并缓存）
fn build_meta(func: XcFunc) -> FuncMeta {
    let mut family = Family::Lda;
    let mut hybrid = false;
    let mut mgga = false;
    let mut cam_alpha = 0.0;
    let mut cam_beta = 0.0;
    let mut cam_omega = 0.0_f64;
    for &id in func.components() {
        let xc = Xc::new(id, Spin::Unpolarized).unwrap_or_else(|e| panic!("rsxcs 泛函 {id} 初始化失败: {e}"));
        let f = xc.family();
        match f {
            Family::Mgga => {
                family = Family::Mgga;
                mgga = true;
            }
            Family::Gga if !matches!(family, Family::Mgga) => family = Family::Gga,
            _ => {}
        }
        hybrid |= xc.is_hybrid();
        cam_alpha += xc.cam_alpha();
        cam_beta += xc.cam_beta();
        if cam_omega.abs() < 1e-12 {
            cam_omega = xc.cam_omega();
        }
    }
    FuncMeta {
        family: family_label(family, hybrid, cam_omega),
        hybrid,
        mgga,
        cam_alpha,
        cam_beta,
        cam_omega,
    }
}

static METAS: LazyLock<Vec<FuncMeta>> = LazyLock::new(|| ALL.iter().map(|&f| build_meta(f)).collect());

impl XcFunc {
    /// 从泛函名解析（忽略大小写、连字符与下划线）
    ///
    /// 支持常用名 `B3LYP`、`PBE0`（`pbeh`/`pbe1pbe`）、`M06-L`/`m06l`、
    /// `M06-2X`/`m062x`、`wB97XD`，以及方法标签 `hf`/`rhf`/`uhf`。
    /// 不接受 libxc / rsxcs 短名或其它组合写法。
    pub fn from_name(name: &str) -> Option<Self> {
        match name_key(name).as_str() {
            "hf" | "rhf" | "uhf" => Some(Self::HF),
            "b3lyp" => Some(Self::B3LYP),
            "pbe0" | "pbeh" | "pbe1pbe" => Some(Self::PBE0),
            "m06l" => Some(Self::M06L),
            "m062x" => Some(Self::M062X),
            "wb97xd" => Some(Self::WB97XD),
            _ => None,
        }
    }

    /// 规范名称（如 `B3LYP`、`M06-2X`、`wB97XD`；HF 为 `HF`）
    pub fn name(&self) -> &'static str {
        match self {
            Self::HF => "HF",
            Self::B3LYP => "B3LYP",
            Self::PBE0 => "PBE0",
            Self::M06L => "M06-L",
            Self::M062X => "M06-2X",
            Self::WB97XD => "wB97XD",
        }
    }

    fn index(&self) -> Option<usize> {
        match self {
            Self::HF => None,
            Self::B3LYP => Some(0),
            Self::PBE0 => Some(1),
            Self::M06L => Some(2),
            Self::M062X => Some(3),
            Self::WB97XD => Some(4),
        }
    }

    fn meta(&self) -> Option<&'static FuncMeta> {
        self.index().map(|i| &METAS[i])
    }

    /// 内部映射的 libxc 分量编号（组合泛函为多个）
    fn components(&self) -> &'static [u32] {
        match self {
            Self::HF => &[],
            Self::B3LYP => &[402],
            Self::PBE0 => &[406],
            Self::M06L => &[203, 233],
            Self::M062X => &[450, 236],
            Self::WB97XD => &[471],
        }
    }

    /// 精确（Hartree-Fock）交换系数
    ///
    /// 全局杂化泛函为混合系数 `cam_alpha`；range-separated 泛函返回长程精确
    /// 交换系数 `cam_alpha`（完整算符请用 [`XcFunc::exchange_weights`]）。
    pub fn exact_x(&self) -> f64 {
        match self {
            Self::HF => 1.0,
            _ => self.meta().map_or(0.0, |m| m.cam_alpha),
        }
    }

    /// 精确交换算符权重 `(w_full, w_lr)`
    ///
    /// 精确交换算符为 `w_full * (1/r12) + w_lr * erf(ω r12) / r12`（ω 为
    /// [`XcFunc::cam_omega`]）；全局杂化与纯泛函的 `w_lr == 0`。
    /// 对 range-separated 杂化使用 libxc 的 CAM 约定：
    /// `w_full = cam_alpha + cam_beta`、`w_lr = -cam_beta`
    /// （即短程比例 `cam_alpha + cam_beta`、长程比例 `cam_alpha`）。
    pub fn exchange_weights(&self) -> (f64, f64) {
        match self {
            Self::HF => (1.0, 0.0),
            _ => match self.meta() {
                Some(m) if m.hybrid && m.cam_omega.abs() > 1e-12 => (m.cam_alpha + m.cam_beta, -m.cam_beta),
                Some(m) if m.hybrid => (m.cam_alpha, 0.0),
                _ => (0.0, 0.0),
            },
        }
    }

    /// 若精确交换需要 range-separated（erf）积分，返回 `ω`（逆 Bohr）
    pub fn range_separation_omega(&self) -> Option<f64> {
        let (_, lr) = self.exchange_weights();
        let omega = self.cam_omega().abs();
        if lr.abs() > 1e-14 && omega > 1e-12 { Some(omega) } else { None }
    }

    /// libxc 的 `cam_alpha`（长程精确交换比例）
    pub fn cam_alpha(&self) -> f64 {
        self.meta().map_or(0.0, |m| m.cam_alpha)
    }

    /// libxc 的 `cam_beta`（短程精确交换附加比例）
    pub fn cam_beta(&self) -> f64 {
        self.meta().map_or(0.0, |m| m.cam_beta)
    }

    /// libxc 的 `cam_omega`（range-separation 参数，逆 Bohr）
    pub fn cam_omega(&self) -> f64 {
        self.meta().map_or(0.0, |m| m.cam_omega)
    }

    /// 是否为 range-separated 杂化泛函
    pub fn is_range_separated(&self) -> bool {
        self.is_hybrid() && self.cam_omega().abs() > 1e-12
    }

    /// 是否为 Hartree-Fock（没有交换相关项）
    pub fn is_hf(&self) -> bool {
        matches!(self, Self::HF)
    }

    /// 是否为杂化泛函（含精确交换的 DFT 泛函）
    ///
    /// HF 的精确交换系数虽然为 1，但它没有 DFT 分量，不算杂化泛函。
    pub fn is_hybrid(&self) -> bool {
        self.meta().is_some_and(|m| m.hybrid)
    }

    /// 是否为 meta-GGA（求值需要动能密度 `τ`）
    pub fn needs_tau(&self) -> bool {
        self.meta().is_some_and(|m| m.mgga)
    }

    /// 泛函家族标签（如 `杂化 GGA`、`杂化 MGGA`、`range-separated 杂化 GGA`）
    pub fn family(&self) -> &'static str {
        match self {
            Self::HF => "HF",
            _ => self.meta().map_or("未知泛函", |m| m.family),
        }
    }

    /// 一行说明（用于 `rswfn qmcal dft list-funcs` 等提示）
    pub fn describe(&self) -> &'static str {
        match self {
            Self::HF => "Hartree-Fock：无 DFT 分量（仅用于能量分解等路径）",
            _ => self.family(),
        }
    }
}

impl std::fmt::Display for XcFunc {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// 名字归一化：只保留 ASCII 字母数字并转小写
fn name_key(name: &str) -> String {
    name.chars().filter(|c| c.is_ascii_alphanumeric()).map(|c| c.to_ascii_lowercase()).collect()
}

/// 支持的 DFT 泛函列表（不含 HF）
pub fn supported() -> Vec<XcFunc> {
    ALL.to_vec()
}

/// 支持的 DFT 泛函名称列表（顺序与 [`supported`] 一致）
pub fn supported_names() -> Vec<&'static str> {
    ALL.iter().map(|f| f.name()).collect()
}

/// 泛函说明（用于 `qmcal dft list-funcs` 等提示）
#[derive(Debug, Clone)]
pub struct FuncInfo {
    /// 规范名称
    pub name: &'static str,
    /// 家族标签
    pub family: &'static str,
    /// 是否为杂化泛函
    pub hybrid: bool,
    /// 是否为 meta-GGA（需要动能密度 τ）
    pub needs_tau: bool,
    /// 长程/全局精确交换系数 cam_alpha
    pub exact_x: f64,
    /// 长程精确交换比例
    pub cam_alpha: f64,
    /// 短程精确交换附加比例
    pub cam_beta: f64,
    /// range-separation 参数
    pub cam_omega: f64,
    /// 是否为 range-separated 杂化
    pub range_separated: bool,
}

/// 所有支持泛函的元数据清单（顺序与 [`supported`] 一致）
pub fn func_infos() -> Vec<FuncInfo> {
    ALL.iter()
        .map(|f| {
            let m = f.meta().expect("supported 泛函必有元数据");
            FuncInfo {
                name: f.name(),
                family: m.family,
                hybrid: m.hybrid,
                needs_tau: m.mgga,
                exact_x: f.exact_x(),
                cam_alpha: m.cam_alpha,
                cam_beta: m.cam_beta,
                cam_omega: m.cam_omega,
                range_separated: f.is_range_separated(),
            }
        })
        .collect()
}

/// 泛函计算器
///
/// 由 [`RsXcs::with_func`] 指定具体泛函；[`RsXcs::new`] 默认使用 B3LYP。
/// 泛函由外部 `rsxcs` 全部求值；精确交换算符的权重通过
/// [`XcFunc::exchange_weights`] 提供给 KS 模块。
pub struct RsXcs {
    func: XcFunc,
}

impl RsXcs {
    /// 创建默认（B3LYP）泛函计算器
    pub fn new() -> Self {
        Self::with_func(XcFunc::B3LYP)
    }

    /// 创建指定泛函的计算器
    pub fn with_func(func: XcFunc) -> Self {
        Self { func }
    }

    /// 当前使用的泛函
    pub fn func(&self) -> XcFunc {
        self.func
    }

    /// 当前泛函的精确交换系数
    pub fn exact_x(&self) -> f64 {
        self.func.exact_x()
    }

    /// 计算交换相关泛函的能量及其一阶导数
    ///
    /// `tau` 为动能密度 `τ = ½ Σ_i |∇ψ_i|²`（闭壳层与总密度同口径：每个空间
    /// 轨道按双重占据计入，即 `τ = Σ_occ |∇φ_i|²`）；仅 meta-GGA 使用，其余
    /// 泛函可传空切片。返回 `(zk, vrho, vsigma, vtau)`：
    ///
    /// - `zk`: 每个粒子的交换相关能 (exc)，与 libxc 的 `exc` 语义一致
    /// - `vrho`: 能量密度对电子密度的导数
    /// - `vsigma`: 能量密度对 `sigma = |∇ρ|²` 的导数（LDA 时为零向量）
    /// - `vtau`: 能量密度对 `tau` 的导数（非 meta-GGA 时为空向量）
    pub fn run(&self, rho: &[f64], sigma: &[f64], tau: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        if self.func.is_hf() {
            let n = rho.len();
            return (vec![0.0; n], vec![0.0; n], vec![0.0; n], Vec::new());
        }
        let ids = self.func.components();
        let n = rho.len();
        let mut exc = vec![0.0; n];
        let mut vrho = vec![0.0; n];
        let mut vsigma = vec![0.0; n];
        let mut vtau = if self.func.needs_tau() { vec![0.0; n] } else { Vec::new() };
        for &id in ids {
            let (e, vr, vs, vt) = rsxcs::run_rks(id, rho, sigma, tau);
            for i in 0..n {
                exc[i] += e[i];
                vrho[i] += vr[i];
                vsigma[i] += vs[i];
            }
            if !vtau.is_empty() && vt.len() == n {
                for i in 0..n {
                    vtau[i] += vt[i];
                }
            }
        }
        (exc, vrho, vsigma, vtau)
    }

    /// 计算自旋极化交换相关泛函的能量及其一阶导数
    ///
    /// 精确交换由调用方（UKS 模块）按 [`XcFunc::exchange_weights`] 额外加入。
    /// `tau_a`/`tau_b` 为 α/β 动能密度（`τ_σ = ½ Σ_{i∈occ,σ} |∇ψ_i|²`），
    /// 仅 meta-GGA 使用，其余泛函可传空切片。
    ///
    /// 返回 `(zk, vrho_a, vrho_b, vsigma_aa, vsigma_bb, vsigma_ab, vtau_a,
    /// vtau_b)`：
    /// - `zk`: 每个粒子的交换相关能（exc）
    /// - `vrho_a`/`vrho_b`: 能量密度对 α/β 密度的导数
    /// - `vsigma_aa`/`vsigma_bb`/`vsigma_ab`: 能量密度对
    ///   `σ_αα = |∇ρ_α|²`、`σ_ββ = |∇ρ_β|²`、`σ_αβ = ∇ρ_α·∇ρ_β` 的导数
    ///   （LDA 时为零向量）
    /// - `vtau_a`/`vtau_b`: 能量密度对 α/β 动能密度的导数（非 meta-GGA 时
    ///   为空向量）
    #[allow(clippy::too_many_arguments)]
    pub fn run_spin(&self, rho_a: &[f64], rho_b: &[f64], saa: &[f64], sbb: &[f64], sab: &[f64], tau_a: &[f64], tau_b: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = rho_a.len();
        assert_eq!(rho_b.len(), n, "rho_a 与 rho_b 长度不一致");
        if self.func.is_hf() {
            return (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], Vec::new(), Vec::new());
        }
        let ids = self.func.components();
        let mut exc = vec![0.0; n];
        let mut vra = vec![0.0; n];
        let mut vrb = vec![0.0; n];
        let mut vaa = vec![0.0; n];
        let mut vbb = vec![0.0; n];
        let mut vab = vec![0.0; n];
        let (mut vta, mut vtb) = if self.func.needs_tau() { (vec![0.0; n], vec![0.0; n]) } else { (Vec::new(), Vec::new()) };
        for &id in ids {
            let (e, ra, rb, aa, bb, ab, ta, tb) = rsxcs::run_uks(id, rho_a, rho_b, saa, sbb, sab, tau_a, tau_b);
            for i in 0..n {
                exc[i] += e[i];
                vra[i] += ra[i];
                vrb[i] += rb[i];
                vaa[i] += aa[i];
                vbb[i] += bb[i];
                vab[i] += ab[i];
            }
            if !vta.is_empty() && ta.len() == n {
                for i in 0..n {
                    vta[i] += ta[i];
                    vtb[i] += tb[i];
                }
            }
        }
        (exc, vra, vrb, vaa, vbb, vab, vta, vtb)
    }
}

impl Default for RsXcs {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::{RsXcs, XcFunc, func_infos, supported, supported_names};

    fn energy_density(exc: &[f64], rho: &[f64], i: usize) -> f64 {
        exc[i] * rho[i]
    }

    /// 测试用的物理合理格点（保证 `τ ≥ τ_W`）
    fn test_grid() -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let rho = vec![0.01_f64, 0.1, 0.5, 1.0, 2.0];
        let sigma = vec![0.0001_f64, 0.05, 0.2, 0.8, 1.5];
        let tau: Vec<f64> = rho.iter().zip(sigma.iter()).map(|(&r, &s)| 0.3 * r.powf(5.0 / 3.0) + s / (8.0 * r)).collect();
        (rho, sigma, tau)
    }

    #[test]
    fn names_and_metadata() {
        // 常用名与别名
        assert_eq!(XcFunc::from_name("B3LYP"), Some(XcFunc::B3LYP));
        assert_eq!(XcFunc::from_name("b3lyp"), Some(XcFunc::B3LYP));
        assert_eq!(XcFunc::from_name("pbe-0"), Some(XcFunc::PBE0));
        assert_eq!(XcFunc::from_name("pbeh"), Some(XcFunc::PBE0));
        assert_eq!(XcFunc::from_name("M06-L"), Some(XcFunc::M06L));
        assert_eq!(XcFunc::from_name("m06l"), Some(XcFunc::M06L));
        assert_eq!(XcFunc::from_name("M06-2X"), Some(XcFunc::M062X));
        assert_eq!(XcFunc::from_name("m062x"), Some(XcFunc::M062X));
        assert_eq!(XcFunc::from_name("wB97XD"), Some(XcFunc::WB97XD));
        assert_eq!(XcFunc::from_name("wb97x-d"), Some(XcFunc::WB97XD));
        assert_eq!(XcFunc::from_name("hf"), Some(XcFunc::HF));

        // 不再接受 libxc / rsxcs 短名与组合写法
        for old in ["hyb_gga_xc_b3lyp", "hyb_gga_xc_pbeh", "mgga_x_tpss", "gga_x_pbe", "lda_x", "hyb_mgga_x_m06_2x+mgga_c_m06_2x", "not-a-func"] {
            assert_eq!(XcFunc::from_name(old), None, "不应接受 libxc 短名 {old}");
        }

        // 元数据
        assert_eq!(XcFunc::B3LYP.exact_x(), 0.20);
        assert_eq!(XcFunc::PBE0.exact_x(), 0.25);
        assert_eq!(XcFunc::B3LYP.exchange_weights(), (0.20, 0.0));
        assert_eq!(XcFunc::PBE0.exchange_weights(), (0.25, 0.0));
        assert!(XcFunc::B3LYP.is_hybrid());
        assert!(XcFunc::PBE0.is_hybrid());
        assert!(!XcFunc::B3LYP.needs_tau());
        assert!(!XcFunc::PBE0.needs_tau());
        assert!(!XcFunc::B3LYP.is_range_separated());
        assert!(!XcFunc::PBE0.is_range_separated());

        assert!(!XcFunc::M06L.is_hybrid());
        assert!(XcFunc::M06L.needs_tau());
        assert_eq!(XcFunc::M06L.exact_x(), 0.0);
        assert_eq!(XcFunc::M06L.exchange_weights(), (0.0, 0.0));
        assert!(!XcFunc::M06L.is_range_separated());

        assert!(XcFunc::M062X.is_hybrid());
        assert!(XcFunc::M062X.needs_tau());
        assert_eq!(XcFunc::M062X.exact_x(), 0.54);
        assert_eq!(XcFunc::M062X.exchange_weights(), (0.54, 0.0));
        assert!(!XcFunc::M062X.is_range_separated());

        // wB97XD：range-separated 杂化（α=1, β=-0.778, ω=0.2）
        assert!(XcFunc::WB97XD.is_hybrid());
        assert!(!XcFunc::WB97XD.needs_tau());
        assert!(XcFunc::WB97XD.is_range_separated());
        assert_eq!(XcFunc::WB97XD.exact_x(), 1.0);
        assert!((XcFunc::WB97XD.cam_alpha() - 1.0).abs() < 1e-12);
        assert!((XcFunc::WB97XD.cam_beta() + 0.777964).abs() < 1e-5);
        assert!((XcFunc::WB97XD.cam_omega() - 0.2).abs() < 1e-12);
        let (wf, wl) = XcFunc::WB97XD.exchange_weights();
        assert!((wf - 0.222036).abs() < 1e-5, "w_full={wf}");
        assert!((wl - 0.777964).abs() < 1e-5, "w_lr={wl}");
        assert!((XcFunc::WB97XD.range_separation_omega().unwrap() - 0.2).abs() < 1e-12);
        assert_eq!(XcFunc::B3LYP.range_separation_omega(), None);

        assert_eq!(supported_names(), vec!["B3LYP", "PBE0", "M06-L", "M06-2X", "wB97XD"]);
        let supported = supported();
        assert_eq!(supported.len(), 5);
        for func in &supported {
            assert_eq!(XcFunc::from_name(func.name()), Some(*func));
            assert!(func.family().contains("GGA") || func.family().contains("MGGA"));
        }
        let infos = func_infos();
        assert_eq!(infos.len(), 5);
        let wb = infos.iter().find(|i| i.name == "wB97XD").unwrap();
        assert!(wb.range_separated && wb.hybrid && !wb.needs_tau);
        let m06l = infos.iter().find(|i| i.name == "M06-L").unwrap();
        assert!(!m06l.hybrid && m06l.needs_tau && !m06l.range_separated);
    }

    /// 所有支持泛函的求值与导数有限；长度约定正确
    #[test]
    fn all_supported_functionals_are_usable() {
        let rho = [0.5_f64];
        let sigma = [0.05_f64];
        let tau = [5.0_f64];
        let rho_a = [0.4_f64];
        let rho_b = [0.1_f64];
        let saa = [0.05_f64];
        let sbb = [0.02_f64];
        let sab = [0.01_f64];
        let tau_a = [4.0_f64];
        let tau_b = [1.0_f64];

        for func in supported() {
            let fun = RsXcs::with_func(func);
            let (zk, vrho, vsigma, vtau) = fun.run(&rho, &sigma, &tau);
            let (zs, vra, vrb, vaa, vbb, vab, vta, vtb) = fun.run_spin(&rho_a, &rho_b, &saa, &sbb, &sab, &tau_a, &tau_b);
            assert_eq!(zk.len(), rho.len(), "{func}: zk 长度错误");
            assert_eq!(vrho.len(), rho.len(), "{func}: vrho 长度错误");
            assert_eq!(vsigma.len(), rho.len(), "{func}: vsigma 长度错误");
            assert_eq!(vtau.len(), if func.needs_tau() { rho.len() } else { 0 }, "{func}: vtau 长度错误");
            assert!(zk[0].is_finite() && vrho[0].is_finite() && vsigma[0].is_finite());
            assert!(zs[0].is_finite() && vra[0].is_finite() && vrb[0].is_finite());
            assert!(vaa[0].is_finite() && vbb[0].is_finite() && vab[0].is_finite());
            if func.needs_tau() {
                assert!(vtau[0].is_finite() && vta[0].is_finite() && vtb[0].is_finite());
            }
        }
    }

    #[test]
    fn derivatives_match_finite_difference() {
        let (rho0, sigma0, tau0) = test_grid();
        for func in supported() {
            let fun = RsXcs::with_func(func);
            let (_, vrho, vsigma, vtau) = fun.run(&rho0, &sigma0, &tau0);

            // ∂(ρ·exc)/∂ρ = vrho
            for i in 0..rho0.len() {
                let h = 1.0e-6 * rho0[i].max(1.0);
                let mut rho_p = rho0.clone();
                let mut rho_m = rho0.clone();
                rho_p[i] += h;
                rho_m[i] -= h;
                let (zk_p, _, _, _) = fun.run(&rho_p, &sigma0, &tau0);
                let (zk_m, _, _, _) = fun.run(&rho_m, &sigma0, &tau0);
                let num = (energy_density(&zk_p, &rho_p, i) - energy_density(&zk_m, &rho_m, i)) / (2.0 * h);
                assert!((num - vrho[i]).abs() < 1.0e-4 * vrho[i].abs().max(1.0), "{func} vrho[{i}]: finite-difference={num}, analytic={}", vrho[i]);
            }

            // ∂(ρ·exc)/∂σ = vsigma
            for i in 0..sigma0.len() {
                if sigma0[i] == 0.0 {
                    continue;
                }
                let h = 1.0e-6 * sigma0[i].max(1.0);
                let mut sigma_p = sigma0.clone();
                let mut sigma_m = sigma0.clone();
                sigma_p[i] += h;
                sigma_m[i] -= h;
                let (zk_p, _, _, _) = fun.run(&rho0, &sigma_p, &tau0);
                let (zk_m, _, _, _) = fun.run(&rho0, &sigma_m, &tau0);
                let num = (energy_density(&zk_p, &rho0, i) - energy_density(&zk_m, &rho0, i)) / (2.0 * h);
                assert!((num - vsigma[i]).abs() < 1.0e-4 * vsigma[i].abs().max(1.0), "{func} vsigma[{i}]: finite-difference={num}, analytic={}", vsigma[i]);
            }

            // ∂(ρ·exc)/∂τ = vtau（仅 meta-GGA）
            for i in 0..vtau.len() {
                let h = 1.0e-6 * tau0[i].max(1.0);
                let mut tau_p = tau0.clone();
                let mut tau_m = tau0.clone();
                tau_p[i] += h;
                tau_m[i] -= h;
                let (zk_p, _, _, _) = fun.run(&rho0, &sigma0, &tau_p);
                let (zk_m, _, _, _) = fun.run(&rho0, &sigma0, &tau_m);
                let num = (energy_density(&zk_p, &rho0, i) - energy_density(&zk_m, &rho0, i)) / (2.0 * h);
                assert!((num - vtau[i]).abs() < 1.0e-4 * vtau[i].abs().max(1.0), "{func} vtau[{i}]: finite-difference={num}, analytic={}", vtau[i]);
            }
        }
    }

    /// 自旋极化泛函在闭壳层极限（ρ_α = ρ_β）下应与未极化泛函一致
    #[test]
    fn spin_closed_shell_matches_unpolarized() {
        let (rho, sigma, tau) = test_grid();
        let rho_a: Vec<f64> = rho.iter().map(|r| 0.5 * r).collect();
        let rho_b = rho_a.clone();
        let saa: Vec<f64> = sigma.iter().map(|s| 0.25 * s).collect();
        let sbb = saa.clone();
        let sab = saa.clone();
        let tau_a: Vec<f64> = tau.iter().map(|t| 0.5 * t).collect();
        let tau_b = tau_a.clone();

        for func in supported() {
            let fun = RsXcs::with_func(func);
            let (zk0, vrho0, vsig0, vtau0) = fun.run(&rho, &sigma, &tau);
            let (zk, vra, vrb, vaa, vbb, vab, vta, vtb) = fun.run_spin(&rho_a, &rho_b, &saa, &sbb, &sab, &tau_a, &tau_b);

            for i in 0..rho.len() {
                assert!((zk[i] - zk0[i]).abs() < 1e-9, "{func} zk[{i}]: {} vs {}", zk[i], zk0[i]);
                assert!(
                    (vra[i] + vrb[i] - 2.0 * vrho0[i]).abs() < 1e-7 * vrho0[i].abs().max(1.0),
                    "{func} vrho[{i}]: {} vs {}",
                    vra[i] + vrb[i],
                    2.0 * vrho0[i]
                );
                if sigma[i] != 0.0 && !vsig0.is_empty() {
                    assert!(
                        (vaa[i] + vbb[i] + vab[i] - 4.0 * vsig0[i]).abs() < 1e-7 * vsig0[i].abs().max(1.0),
                        "{func} vsigma[{i}]: {} vs {}",
                        vaa[i] + vbb[i] + vab[i],
                        4.0 * vsig0[i]
                    );
                }
                if !vtau0.is_empty() {
                    assert!((vta[i] - vtau0[i]).abs() < 1e-8 * vtau0[i].abs().max(1.0), "{func} vtau_a[{i}]: {} vs {}", vta[i], vtau0[i]);
                    assert!((vtb[i] - vtau0[i]).abs() < 1e-8 * vtau0[i].abs().max(1.0), "{func} vtau_b[{i}]: {} vs {}", vtb[i], vtau0[i]);
                }
            }
        }
    }

    /// 自旋极化泛函的解析导数应与有限差分一致（含 meta-GGA 的 τ 导数）
    #[test]
    fn spin_derivatives_match_finite_difference() {
        let rho_a0 = [0.4_f64, 0.8, 1.2];
        let rho_b0 = [0.1_f64, 0.4, 0.6];
        let saa0 = [0.2_f64, 0.1, 0.8];
        let sbb0 = [0.05_f64, 0.3, 0.2];
        let sab0 = [0.1_f64, 0.15, 0.4];
        let tau_a0 = [0.3_f64, 0.5, 0.7];
        let tau_b0 = [0.1_f64, 0.2, 0.3];

        for func in [XcFunc::B3LYP, XcFunc::M06L, XcFunc::WB97XD] {
            let fun = RsXcs::with_func(func);
            let energy = |ra: &[f64], rb: &[f64], aa: &[f64], bb: &[f64], ab: &[f64], ta: &[f64], tb: &[f64], i: usize| {
                let (zk, _, _, _, _, _, _, _) = fun.run_spin(ra, rb, aa, bb, ab, ta, tb);
                zk[i] * (ra[i] + rb[i])
            };
            let (_, vra, vrb, vaa, vbb, vab, vta, vtb) = fun.run_spin(&rho_a0, &rho_b0, &saa0, &sbb0, &sab0, &tau_a0, &tau_b0);

            for i in 0..rho_a0.len() {
                let mut rho_a_p = rho_a0;
                let mut rho_a_m = rho_a0;
                let h = 1e-6 * rho_a0[i].max(1.0);
                rho_a_p[i] += h;
                rho_a_m[i] -= h;
                let num = (energy(&rho_a_p, &rho_b0, &saa0, &sbb0, &sab0, &tau_a0, &tau_b0, i) - energy(&rho_a_m, &rho_b0, &saa0, &sbb0, &sab0, &tau_a0, &tau_b0, i)) / (2.0 * h);
                assert!((num - vra[i]).abs() < 1e-4 * vra[i].abs().max(1.0), "{func} vrho_a[{i}]: fd={num}, analytic={}", vra[i]);

                let mut rho_b_p = rho_b0;
                let mut rho_b_m = rho_b0;
                let h = 1e-6 * rho_b0[i].max(1.0);
                rho_b_p[i] += h;
                rho_b_m[i] -= h;
                let num = (energy(&rho_a0, &rho_b_p, &saa0, &sbb0, &sab0, &tau_a0, &tau_b0, i) - energy(&rho_a0, &rho_b_m, &saa0, &sbb0, &sab0, &tau_a0, &tau_b0, i)) / (2.0 * h);
                assert!((num - vrb[i]).abs() < 1e-4 * vrb[i].abs().max(1.0), "{func} vrho_b[{i}]: fd={num}, analytic={}", vrb[i]);

                let mut saa_p = saa0;
                let mut saa_m = saa0;
                let h = 1e-6 * saa0[i].max(1.0);
                saa_p[i] += h;
                saa_m[i] -= h;
                let num = (energy(&rho_a0, &rho_b0, &saa_p, &sbb0, &sab0, &tau_a0, &tau_b0, i) - energy(&rho_a0, &rho_b0, &saa_m, &sbb0, &sab0, &tau_a0, &tau_b0, i)) / (2.0 * h);
                assert!((num - vaa[i]).abs() < 1e-4 * vaa[i].abs().max(1.0), "{func} vsigma_aa[{i}]: fd={num}, analytic={}", vaa[i]);

                let mut sbb_p = sbb0;
                let mut sbb_m = sbb0;
                let h = 1e-6 * sbb0[i].max(1.0);
                sbb_p[i] += h;
                sbb_m[i] -= h;
                let num = (energy(&rho_a0, &rho_b0, &saa0, &sbb_p, &sab0, &tau_a0, &tau_b0, i) - energy(&rho_a0, &rho_b0, &saa0, &sbb_m, &sab0, &tau_a0, &tau_b0, i)) / (2.0 * h);
                assert!((num - vbb[i]).abs() < 1e-4 * vbb[i].abs().max(1.0), "{func} vsigma_bb[{i}]: fd={num}, analytic={}", vbb[i]);

                let mut sab_p = sab0;
                let mut sab_m = sab0;
                let h = 1e-6 * sab0[i].max(1.0);
                sab_p[i] += h;
                sab_m[i] -= h;
                let num = (energy(&rho_a0, &rho_b0, &saa0, &sbb0, &sab_p, &tau_a0, &tau_b0, i) - energy(&rho_a0, &rho_b0, &saa0, &sbb0, &sab_m, &tau_a0, &tau_b0, i)) / (2.0 * h);
                assert!((num - vab[i]).abs() < 1e-4 * vab[i].abs().max(1.0), "{func} vsigma_ab[{i}]: fd={num}, analytic={}", vab[i]);

                if !vta.is_empty() {
                    let mut ta_p = tau_a0;
                    let mut ta_m = tau_a0;
                    let h = 1e-6 * tau_a0[i].max(1.0);
                    ta_p[i] += h;
                    ta_m[i] -= h;
                    let num = (energy(&rho_a0, &rho_b0, &saa0, &sbb0, &sab0, &ta_p, &tau_b0, i) - energy(&rho_a0, &rho_b0, &saa0, &sbb0, &sab0, &ta_m, &tau_b0, i)) / (2.0 * h);
                    assert!((num - vta[i]).abs() < 1e-4 * vta[i].abs().max(1.0), "{func} vtau_a[{i}]: fd={num}, analytic={}", vta[i]);
                }
                if !vtb.is_empty() {
                    let mut tb_p = tau_b0;
                    let mut tb_m = tau_b0;
                    let h = 1e-6 * tau_b0[i].max(1.0);
                    tb_p[i] += h;
                    tb_m[i] -= h;
                    let num = (energy(&rho_a0, &rho_b0, &saa0, &sbb0, &sab0, &tau_a0, &tb_p, i) - energy(&rho_a0, &rho_b0, &saa0, &sbb0, &sab0, &tau_a0, &tb_m, i)) / (2.0 * h);
                    assert!((num - vtb[i]).abs() < 1e-4 * vtb[i].abs().max(1.0), "{func} vtau_b[{i}]: fd={num}, analytic={}", vtb[i]);
                }
            }
        }
    }
}
