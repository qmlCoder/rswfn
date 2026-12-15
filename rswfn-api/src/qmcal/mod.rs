// 所有量子化学计算器的目的都是根据分子结构和基组信息来计算波函数信息
// 波函数=f(分子结构，基组信息)

use std::f64::consts::PI;

/// DHMO 方法相关计算
pub mod dhmo;
/// DHMO 方法的第二版实现（任意朝向 p 轨道的重叠积分）
pub mod dhmo2;
pub mod diis;
pub mod guess;
/// Hartree-Fock（HF）自洽场计算
pub mod hf;
/// Kohn-Sham（KS）密度泛函理论自洽场计算
pub mod ks;
pub mod lks;
/// 冻结 σ 背景下的 π 电子 Kohn-Sham 自洽场
#[path = "pi-ks.rs"]
pub mod pi_ks;
/// 半经验（Semi-Empirical）量子化学方法
pub mod se;

/// 计算Slater交换泛函的数值
///
/// 基于均匀电子气模型的交换能密度公式:
/// \(E_x[\rho] = -\frac{3}{4}\left(\frac{3}{\pi}\right)^{1/3} \rho^{4/3}\)
pub fn SlaterX(rho: f64) -> f64 {
    -3.0 / 4.0 * (3.0 / PI).powf(1.0 / 3.0) * rho.powf(4.0 / 3.0)
}
