use super::diis::Diis;
use super::guess::{self, Guess};
use super::hf::{calc_rdmat, calc_udmat};
use crate::base::{Ato, Basis, Coefs, Mole};
use crate::datas::btrans;
use crate::maths;
use crate::props::gridprop;
use crate::props::gridprop::wfnfunc;
use crate::rsint::{Engine, RsInt};
use crate::rsxcs::{RsXcs, XcFunc};
use ndarray::{Array2, s};
use rayon::prelude::*;
use std::time::{Duration, Instant};

pub static SCREEN: f64 = 1.0e-11;
pub static MAX_MEM: usize = 8 * 1024 * 1024 * 1024;
pub static MAX_SCF: usize = 100; // 自洽场迭代的最大次数

/// 一个格点块：块内格点同属一个原子，半径落在 `[rmin, rmax]`
#[derive(Clone, Debug)]
pub struct GridBlock {
    /// 起始格点下标
    pub p0: usize,
    /// 结束格点下标（不含）
    pub p1: usize,
    /// 所属原子
    pub atm: usize,
    /// 块内最小径向半径
    pub rmin: f64,
    /// 块内最大径向半径
    pub rmax: f64,
    pub eaos: Vec<usize>,
}

impl GridBlock {
    /// 获取该块内“值得计算”的原子轨道下标列表（升序）
    ///
    /// 判据：块内格点都在以 `blk.atm` 为中心、半径区间 `[rmin, rmax]` 的球壳上，
    /// 因此到原子 `b` 中心的最小距离 `min_d` 可以精确给出。
    /// 若 `min_d >= ato_cut`（或超过该轨道自身有效半径），该轨道在块内可忽略。
    fn calc_eaos(atm: usize, rmin: f64, rmax: f64, atm_atos: &[Vec<usize>], ato_cut: f64, atm_dist: &[f64], ato_rads: &[f64]) -> Vec<usize> {
        let natm = atm_atos.len();
        let cut = ato_cut;
        let mut eaos = Vec::new(); // 有效原子轨道
        for b in 0..natm {
            let atos = &atm_atos[b];
            if atos.is_empty() {
                continue;
            }
            let dist = atm_dist[atm * natm + b];
            // 球壳到原子b的最小距离
            let min_d = if dist < rmin {
                rmin - dist // b 在球壳内部：最近点在球壳内壁
            } else if dist > rmax {
                dist - rmax // b 在球壳外部：最近点在球壳外壁
            } else {
                0.0 // b 落在球壳半径范围内：可能有格点正好重合
            };
            for &iato in atos {
                if min_d < ato_rads[iato] + cut {
                    eaos.push(iato);
                }
            }
        }
        eaos.sort_unstable();
        eaos
    }

    /// 格点分块的批大小（控制单个分块的 χ 体积，约 4 MB）
    pub fn batch_size(nato: usize) -> usize {
        (1_000_000 / (8 * nato.max(1))).clamp(128, 4096)
    }
}

/// 计算单个笛卡尔原子轨道在某格点处的取值与一阶导数
pub fn ato_wfn_car(atoms: &crate::base::Atoms, ato: &Ato, grid: &[f64; 3]) -> (f64, [f64; 3]) {
    let [ax, ay, az] = atoms.get(ato.atm).xyz;
    let xyz = [grid[0] - ax, grid[1] - ay, grid[2] - az];
    let (val0, val1, _val2) = wfnfunc::cgf(&xyz, ato.lmn(), &ato.alps, ato.coes_norm(), 1);
    (val0, val1)
}

/// 计算某个格点处所有原子轨道（raw 形式）的取值与一阶导数
///
/// raw 形式按基组中每个壳层记录的 form（sph/car）逐壳层求值：
/// - car 壳层（以及 s、p：两种形式逐分量相同）直接求笛卡尔分量；
/// - sph 壳层（l >= 2）先算出该壳层全部笛卡尔分量，再按
///   `φ_sph = car2sph_tmat · φ_car` 组合成球谐分量。
///
/// 返回值按 raw 布局排列，与 [`crate::base::Shls::uplo`] 的 `"raw"` 一致。
pub fn ato_wfn_raw(mole: &Mole, grid: &[f64; 3]) -> (Vec<f64>, Vec<f64>) {
    let basis = mole.basis();
    let atos = basis.atos();
    let shls = &basis.shls;
    let atoms = mole.atoms();
    let uplo_raw = shls.uplo("raw");
    let uplo_car = shls.uplo("car");
    let nato = atos.raws.len();
    let mut wfn0 = vec![0.0; nato];
    // 一阶导数按 [r * nato + i] 存放（r = 0,1,2 对应 x,y,z），便于按方向连续读取。
    let mut wfn1 = vec![0.0; nato * 3];
    for s in 0..shls.len() {
        let ang = shls.get(s).ang;
        let [ru, rl] = uplo_raw[s];
        let [cu, cl] = uplo_car[s];
        if ang < 2 || shls.get(s).form == "car" {
            // car 壳层：raw 布局与 car 一致，直接取笛卡尔分量
            for (k, i) in (ru..rl).enumerate() {
                let (val0, val1) = ato_wfn_car(atoms, &atos.cars[cu + k], grid);
                wfn0[i] = val0;
                for r in 0..3 {
                    wfn1[r * nato + i] = val1[r];
                }
            }
        } else {
            // sph 壳层：先算笛卡尔分量，再组合成球谐分量
            // 最高支持 h 壳层（21 个笛卡尔分量），用栈数组避免每格点堆分配
            let ncar = cl - cu;
            debug_assert!(ncar <= 21, "球谐壳层最多支持 h（21 个笛卡尔分量）");
            let mut car0 = [0.0; 21];
            let mut car1 = [0.0; 63];
            for j in 0..ncar {
                let (val0, val1) = ato_wfn_car(atoms, &atos.cars[cu + j], grid);
                car0[j] = val0;
                for r in 0..3 {
                    car1[r * ncar + j] = val1[r];
                }
            }
            let tmat = btrans::car2sph_tmat(ang);
            for (k, i) in (ru..rl).enumerate() {
                let mut val0 = 0.0;
                let mut val1 = [0.0; 3];
                for j in 0..ncar {
                    let t = tmat[(k, j)];
                    if t == 0.0 {
                        continue;
                    }
                    val0 += t * car0[j];
                    for r in 0..3 {
                        val1[r] += t * car1[r * ncar + j];
                    }
                }
                wfn0[i] = val0;
                for r in 0..3 {
                    wfn1[r * nato + i] = val1[r];
                }
            }
        }
    }
    (wfn0, wfn1)
}

/// 自旋模式：内部区分闭壳层（RKS）与开壳层（UKS）
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spin {
    /// 闭壳层：α、β 共用一套密度
    Rks,
    /// 开壳层（自旋极化）：α、β 各自一套密度
    Uks,
}

/// 一个格点块上的动能密度 `τ = ½ Σ_{μν} D_{μν} ∇χ_μ·∇χ_ν`
///
/// 闭壳层时 `D = 2 C_occ C_occᵀ`，于是 `τ = Σ_occ |∇φ_i|²`，与 rsxcs/libxc
/// 的 `τ = ½ Σ_i |∇ψ_i|²`（含 α/β 两个自旋）一致；开壳层时 `D_σ = C_σ C_σᵀ`，
/// 得到 `τ_σ = ½ Σ_{i∈occ,σ} |∇φ_i|²`。
fn block_tau(chi1: &[f64], p0: usize, n: usize, nato: usize, eaos: &[usize], d_v: &ndarray::ArrayView2<f64>) -> Vec<f64> {
    let m = eaos.len();
    let mut tau = vec![0.0f64; n];
    if m == 0 {
        return tau;
    }
    for r in 0..3 {
        let mut dbuf = vec![0.0f64; n * m];
        for q in 0..n {
            let src = (p0 + q) * 3 * nato + r * nato;
            for (k, &i) in eaos.iter().enumerate() {
                dbuf[q * m + k] = chi1[src + i];
            }
        }
        let g_v = ndarray::ArrayView2::from_shape((n, m), &dbuf[..]).expect("chi1 形状错误");
        let gt = g_v.dot(d_v);
        for q in 0..n {
            let base = q * m;
            let mut s = 0.0f64;
            for k in 0..m {
                s += gt[(q, k)] * dbuf[base + k];
            }
            tau[q] += 0.5 * s;
        }
    }
    tau
}

/// 显著 AO 路径下的电子密度与梯度
///
/// 与 [`DFT::calc_rho`] 相同的数学，但每个格点块只取 `block_sig` 给出的
/// 显著轨道：`ρ = Σ_{i∈sig} T_i χ_i`，`T = χ_sig · D_sig`。
/// 大分子上把每块的 `nato²` 计算量降到 `m²`（m ≪ nato）。`with_tau` 为
/// 真时同时计算动能密度 `τ`（meta-GGA 需要），否则 `tau` 为空。
pub fn rks_rho_eao(chi0: &[f64], chi1: &[f64], ngrid: usize, nato: usize, dmat: &Array2<f64>, blocks: &Vec<GridBlock>, with_tau: bool) -> RksRho {
    //确保 dmat 是“标准布局“（C 序 / 行优先连续内存）的二维数组，好让下一行能安全地拿到一块连续的 &[f64]
    let dmat = dmat.as_standard_layout();
    let dval = dmat.as_slice().expect("密度矩阵不是连续存储");
    let parts: Vec<(usize, Vec<f64>, Vec<[f64; 3]>, Vec<f64>)> = blocks
        .par_iter()
        .map(|blk| {
            let eaos = &blk.eaos;
            let neao = eaos.len();
            let n = blk.p1 - blk.p0;
            let mut chi = vec![0.0f64; n * neao];
            for q in 0..n {
                let src = (blk.p0 + q) * nato;
                for (k, &i) in eaos.iter().enumerate() {
                    chi[q * neao + k] = chi0[src + i];
                }
            }
            let mut dsig = vec![0.0f64; neao * neao];
            for (ki, &i) in eaos.iter().enumerate() {
                let row = i * nato;
                for (kj, &j) in eaos.iter().enumerate() {
                    dsig[ki * neao + kj] = dval[row + j];
                }
            }
            let chi_v = ndarray::ArrayView2::from_shape((n, neao), &chi[..]).expect("chi0 形状错误");
            let d_v = ndarray::ArrayView2::from_shape((neao, neao), &dsig[..]).expect("密度子块形状错误");
            let tau = if with_tau { block_tau(chi1, blk.p0, n, nato, eaos, &d_v) } else { Vec::new() };
            let t = chi_v.dot(&d_v);
            let mut r0 = vec![0.0f64; n];
            let mut r1 = vec![[0.0f64; 3]; n];
            for q in 0..n {
                let cbase = q * neao;
                let gbase = (blk.p0 + q) * 3 * nato;
                let trow = t.row(q);
                let (mut a0, mut d0, mut d1, mut d2) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
                for (k, &i) in eaos.iter().enumerate() {
                    let ti = trow[k];
                    a0 += ti * chi[cbase + k];
                    d0 += ti * chi1[gbase + i];
                    d1 += ti * chi1[gbase + nato + i];
                    d2 += ti * chi1[gbase + 2 * nato + i];
                }
                r0[q] = a0;
                r1[q] = [2.0 * d0, 2.0 * d1, 2.0 * d2];
            }
            (blk.p0, r0, r1, tau)
        })
        .collect();
    let mut rho0s = vec![0.0f64; ngrid];
    let mut rho1s = vec![[0.0f64; 3]; ngrid];
    let mut sigmas = vec![0.0f64; ngrid];
    let mut taus = if with_tau { vec![0.0f64; ngrid] } else { Vec::new() };
    for (p0, r0, r1, tau) in parts {
        for (q, v) in r0.into_iter().enumerate() {
            let [dx, dy, dz] = r1[q];
            rho0s[p0 + q] = v;
            rho1s[p0 + q] = [dx, dy, dz];
            sigmas[p0 + q] = dx * dx + dy * dy + dz * dz;
            if with_tau {
                taus[p0 + q] = tau[q];
            }
        }
    }
    RksRho {
        rho: rho0s,
        grad: rho1s,
        sigma: sigmas,
        tau: taus,
    }
}

/// 显著 AO 路径下的 α/β 密度与梯度（每块只取 `block_sig` 给出的轨道）
///
/// `with_tau` 为真时同时计算 α/β 动能密度 `τ_α`/`τ_β`（meta-GGA 需要）。
pub fn uks_rho_eao(chi0: &[f64], chi1: &[f64], ngrid: usize, nato: usize, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>, blocks: &[GridBlock], with_tau: bool) -> UksRho {
    let da_std = dmat_a.as_standard_layout();
    let da = da_std.as_slice().expect("dmat_a 不是连续存储");
    let db_std = dmat_b.as_standard_layout();
    let db = db_std.as_slice().expect("dmat_b 不是连续存储");
    let parts: Vec<(usize, Vec<f64>, Vec<[f64; 3]>, Vec<f64>, Vec<[f64; 3]>, Vec<f64>, Vec<f64>)> = blocks
        .par_iter()
        .map(|blk| {
            let eaos = &blk.eaos;
            let m = eaos.len();
            let n = blk.p1 - blk.p0;
            let mut chi = vec![0.0f64; n * m];
            for q in 0..n {
                let src = (blk.p0 + q) * nato;
                for (k, &i) in eaos.iter().enumerate() {
                    chi[q * m + k] = chi0[src + i];
                }
            }
            let mut dsa = vec![0.0f64; m * m];
            let mut dsb = vec![0.0f64; m * m];
            for (ki, &i) in eaos.iter().enumerate() {
                let row = i * nato;
                for (kj, &j) in eaos.iter().enumerate() {
                    dsa[ki * m + kj] = da[row + j];
                    dsb[ki * m + kj] = db[row + j];
                }
            }
            let chi_v = ndarray::ArrayView2::from_shape((n, m), &chi[..]).expect("chi0 形状错误");
            let da_v = ndarray::ArrayView2::from_shape((m, m), &dsa[..]).expect("密度子块形状错误");
            let db_v = ndarray::ArrayView2::from_shape((m, m), &dsb[..]).expect("密度子块形状错误");
            let tau_a = if with_tau { block_tau(chi1, blk.p0, n, nato, eaos, &da_v) } else { Vec::new() };
            let tau_b = if with_tau { block_tau(chi1, blk.p0, n, nato, eaos, &db_v) } else { Vec::new() };
            let ta = chi_v.dot(&da_v);
            let tb = chi_v.dot(&db_v);
            let mut ra = vec![0.0f64; n];
            let mut ga = vec![[0.0f64; 3]; n];
            let mut rb = vec![0.0f64; n];
            let mut gb = vec![[0.0f64; 3]; n];
            for q in 0..n {
                let cbase = q * m;
                let gbase = (blk.p0 + q) * 3 * nato;
                let ta_row = ta.row(q);
                let tb_row = tb.row(q);
                let (mut a0, mut ax, mut ay, mut az) = (0.0, 0.0, 0.0, 0.0);
                let (mut b0, mut bx, mut by, mut bz) = (0.0, 0.0, 0.0, 0.0);
                for (k, &i) in eaos.iter().enumerate() {
                    let ca = ta_row[k];
                    a0 += ca * chi[cbase + k];
                    ax += ca * chi1[gbase + i];
                    ay += ca * chi1[gbase + nato + i];
                    az += ca * chi1[gbase + 2 * nato + i];
                    let cb = tb_row[k];
                    b0 += cb * chi[cbase + k];
                    bx += cb * chi1[gbase + i];
                    by += cb * chi1[gbase + nato + i];
                    bz += cb * chi1[gbase + 2 * nato + i];
                }
                ra[q] = a0;
                ga[q] = [2.0 * ax, 2.0 * ay, 2.0 * az];
                rb[q] = b0;
                gb[q] = [2.0 * bx, 2.0 * by, 2.0 * bz];
            }
            (blk.p0, ra, ga, rb, gb, tau_a, tau_b)
        })
        .collect();
    let mut rho_a = vec![0.0f64; ngrid];
    let mut rho_b = vec![0.0f64; ngrid];
    let mut grad_a = vec![[0.0f64; 3]; ngrid];
    let mut grad_b = vec![[0.0f64; 3]; ngrid];
    let mut sigma_aa = vec![0.0f64; ngrid];
    let mut sigma_bb = vec![0.0f64; ngrid];
    let mut sigma_ab = vec![0.0f64; ngrid];
    let mut tau_a = if with_tau { vec![0.0f64; ngrid] } else { Vec::new() };
    let mut tau_b = if with_tau { vec![0.0f64; ngrid] } else { Vec::new() };
    for (p0, ra, ga, rb, gb, ta, tb) in parts {
        for (q, v) in ra.into_iter().enumerate() {
            let p = p0 + q;
            let ga_q = ga[q];
            let gb_q = gb[q];
            rho_a[p] = v;
            rho_b[p] = rb[q];
            grad_a[p] = ga_q;
            grad_b[p] = gb_q;
            sigma_aa[p] = ga_q[0] * ga_q[0] + ga_q[1] * ga_q[1] + ga_q[2] * ga_q[2];
            sigma_bb[p] = gb_q[0] * gb_q[0] + gb_q[1] * gb_q[1] + gb_q[2] * gb_q[2];
            sigma_ab[p] = ga_q[0] * gb_q[0] + ga_q[1] * gb_q[1] + ga_q[2] * gb_q[2];
            if with_tau {
                tau_a[p] = ta[q];
                tau_b[p] = tb[q];
            }
        }
    }
    UksRho {
        rho_a,
        rho_b,
        grad_a,
        grad_b,
        sigma_aa,
        sigma_bb,
        sigma_ab,
        tau_a,
        tau_b,
    }
}

/// 显著 AO 路径下的交换相关矩阵
///
/// 每块只在显著轨道子空间上累加 `V_sig = χᵀ diag(w v_ρ) χ + …`，再散射回完整矩阵；
/// 块内累加器按线程折叠（`fold`/`reduce`），避免把上千个`nato×nato` 临时矩阵同时留在内存里。
pub fn rks_xcmat_eao(chi0: &[f64], chi1: &[f64], ngrid: usize, weits: &[f64], vrhos: &[f64], vsigmas: &[f64], vtaus: &[f64], rho1s: &[[f64; 3]], blocks: &Vec<GridBlock>) -> Array2<f64> {
    // `chi0` 按 `[p * nato + i]` 存储（共 `ngrid * nato` 个元素），这里要的是 AO 数。
    let nato = chi0.len() / ngrid.max(1);
    let zero = || vec![0.0f64; nato * nato];
    let acc = blocks
        .par_iter()
        .fold(zero, |mut acc, blk| {
            let eaos = &blk.eaos;
            let m = eaos.len();
            let n = blk.p1 - blk.p0;
            let mut chi = vec![0.0f64; n * m];
            for q in 0..n {
                let src = (blk.p0 + q) * nato;
                for (k, &i) in eaos.iter().enumerate() {
                    chi[q * m + k] = chi0[src + i];
                }
            }
            let chi_v = ndarray::ArrayView2::from_shape((n, m), &chi[..]).expect("chi0 形状错误");
            let mut v = vec![0.0f64; m * m];
            // LDA 部分
            let a: Vec<f64> = (blk.p0..blk.p1).map(|p| weits[p] * vrhos[p]).collect();
            let av = ndarray::ArrayView1::from(&a[..]).insert_axis(ndarray::Axis(1));
            let xa = &chi_v * &av;
            let t = xa.t().dot(&chi_v);
            for k in 0..m * m {
                v[k] += t.as_slice().expect("LDA 子块非连续")[k];
            }
            // 梯度（GGA）部分
            for r in 0..3 {
                let b: Vec<f64> = (blk.p0..blk.p1).map(|p| weits[p] * vsigmas[p] * rho1s[p][r]).collect();
                let bv = ndarray::ArrayView1::from(&b[..]).insert_axis(ndarray::Axis(1));
                let xb = &chi_v * &bv;
                let mut dbuf = vec![0.0f64; n * m];
                for q in 0..n {
                    let src = (blk.p0 + q) * 3 * nato + r * nato;
                    for (k, &i) in eaos.iter().enumerate() {
                        dbuf[q * m + k] = chi1[src + i];
                    }
                }
                let dchi = ndarray::ArrayView2::from_shape((n, m), &dbuf[..]).expect("chi1 形状错误");
                let mm = xb.t().dot(&dchi);
                for ki in 0..m {
                    let row = ki * m;
                    for kj in 0..m {
                        v[row + kj] += 2.0 * (mm[(ki, kj)] + mm[(kj, ki)]);
                    }
                }
            }
            // 动能密度（meta-GGA）部分：½ Σ_r ∇χᵀ diag(w v_τ) ∇χ
            if !vtaus.is_empty() {
                let wv: Vec<f64> = (blk.p0..blk.p1).map(|p| 0.5 * weits[p] * vtaus[p]).collect();
                let wv_axis = ndarray::ArrayView1::from(&wv[..]).insert_axis(ndarray::Axis(1));
                for r in 0..3 {
                    let mut dbuf = vec![0.0f64; n * m];
                    for q in 0..n {
                        let src = (blk.p0 + q) * 3 * nato + r * nato;
                        for (k, &i) in eaos.iter().enumerate() {
                            dbuf[q * m + k] = chi1[src + i];
                        }
                    }
                    let dchi = ndarray::ArrayView2::from_shape((n, m), &dbuf[..]).expect("chi1 形状错误");
                    let mt = (&dchi * &wv_axis).t().dot(&dchi);
                    let mts = mt.as_slice().expect("vtau 子块非连续");
                    for k in 0..m * m {
                        v[k] += mts[k];
                    }
                }
            }
            // 散射回完整矩阵（原子轨道的下标在 sig 中升序）
            for (ki, &i) in eaos.iter().enumerate() {
                let row = i * nato;
                let brow = ki * m;
                for (kj, &j) in eaos.iter().enumerate() {
                    acc[row + j] += v[brow + kj];
                }
            }
            acc
        })
        .reduce(zero, |mut a, b| {
            for (x, y) in a.iter_mut().zip(b.iter()) {
                *x += y;
            }
            a
        });
    Array2::from_shape_vec((nato, nato), acc).expect("XC 矩阵形状错误")
}

/// 显著 AO 路径下的 α/β 交换相关矩阵
pub fn uks_xcmat_eao(
    chi0: &[f64],
    chi1: &[f64],
    ngrid: usize,
    weits: &[f64],
    blocks: &[GridBlock],
    rho: &UksRho,
    vr_a: &[f64],
    vr_b: &[f64],
    vs_aa: &[f64],
    vs_bb: &[f64],
    vs_ab: &[f64],
    vt_a: &[f64],
    vt_b: &[f64],
) -> (Array2<f64>, Array2<f64>) {
    let nato = chi0.len() / ngrid;
    let zero = || (vec![0.0f64; nato * nato], vec![0.0f64; nato * nato]);
    let acc = blocks
        .par_iter()
        .fold(zero, |(mut acca, mut accb), blk| {
            let eaos = &blk.eaos;
            let m = eaos.len();
            let n = blk.p1 - blk.p0;
            let mut chi = vec![0.0f64; n * m];
            for q in 0..n {
                let src = (blk.p0 + q) * nato;
                for (k, &i) in eaos.iter().enumerate() {
                    chi[q * m + k] = chi0[src + i];
                }
            }
            let chi_v = ndarray::ArrayView2::from_shape((n, m), &chi[..]).expect("chi0 形状错误");
            let mut va = vec![0.0f64; m * m];
            let mut vb = vec![0.0f64; m * m];
            // LDA 部分
            let wa: Vec<f64> = (blk.p0..blk.p1).map(|p| weits[p] * vr_a[p]).collect();
            let wb: Vec<f64> = (blk.p0..blk.p1).map(|p| weits[p] * vr_b[p]).collect();
            let wa_axis = ndarray::ArrayView1::from(&wa[..]).insert_axis(ndarray::Axis(1));
            let wb_axis = ndarray::ArrayView1::from(&wb[..]).insert_axis(ndarray::Axis(1));
            let ma = (&chi_v * &wa_axis).t().dot(&chi_v);
            let mb = (&chi_v * &wb_axis).t().dot(&chi_v);
            for k in 0..m * m {
                va[k] += ma.as_slice().expect("LDA 子块非连续")[k];
                vb[k] += mb.as_slice().expect("LDA 子块非连续")[k];
            }
            // 梯度（GGA）部分
            for r in 0..3 {
                let wga: Vec<f64> = (blk.p0..blk.p1).map(|p| weits[p] * (2.0 * vs_aa[p] * rho.grad_a[p][r] + vs_ab[p] * rho.grad_b[p][r])).collect();
                let wgb: Vec<f64> = (blk.p0..blk.p1).map(|p| weits[p] * (2.0 * vs_bb[p] * rho.grad_b[p][r] + vs_ab[p] * rho.grad_a[p][r])).collect();
                let mut dbuf = vec![0.0f64; n * m];
                for q in 0..n {
                    let src = (blk.p0 + q) * 3 * nato + r * nato;
                    for (k, &i) in eaos.iter().enumerate() {
                        dbuf[q * m + k] = chi1[src + i];
                    }
                }
                let dchi = ndarray::ArrayView2::from_shape((n, m), &dbuf[..]).expect("chi1 形状错误");
                let ga = (&chi_v * &ndarray::ArrayView1::from(&wga[..]).insert_axis(ndarray::Axis(1))).t().dot(&dchi);
                let gbm = (&chi_v * &ndarray::ArrayView1::from(&wgb[..]).insert_axis(ndarray::Axis(1))).t().dot(&dchi);
                for ki in 0..m {
                    for kj in 0..m {
                        va[ki * m + kj] += ga[(ki, kj)] + ga[(kj, ki)];
                        vb[ki * m + kj] += gbm[(ki, kj)] + gbm[(kj, ki)];
                    }
                }
            }
            // 动能密度（meta-GGA）部分：½ Σ_r ∇χᵀ diag(w v_τ) ∇χ（α/β 各一套）
            if !vt_a.is_empty() || !vt_b.is_empty() {
                for r in 0..3 {
                    let mut dbuf = vec![0.0f64; n * m];
                    for q in 0..n {
                        let src = (blk.p0 + q) * 3 * nato + r * nato;
                        for (k, &i) in eaos.iter().enumerate() {
                            dbuf[q * m + k] = chi1[src + i];
                        }
                    }
                    let dchi = ndarray::ArrayView2::from_shape((n, m), &dbuf[..]).expect("chi1 形状错误");
                    if !vt_a.is_empty() {
                        let wa: Vec<f64> = (blk.p0..blk.p1).map(|p| 0.5 * weits[p] * vt_a[p]).collect();
                        let wa_axis = ndarray::ArrayView1::from(&wa[..]).insert_axis(ndarray::Axis(1));
                        let mt = (&dchi * &wa_axis).t().dot(&dchi);
                        let mts = mt.as_slice().expect("vtau 子块非连续");
                        for k in 0..m * m {
                            va[k] += mts[k];
                        }
                    }
                    if !vt_b.is_empty() {
                        let wb: Vec<f64> = (blk.p0..blk.p1).map(|p| 0.5 * weits[p] * vt_b[p]).collect();
                        let wb_axis = ndarray::ArrayView1::from(&wb[..]).insert_axis(ndarray::Axis(1));
                        let mt = (&dchi * &wb_axis).t().dot(&dchi);
                        let mts = mt.as_slice().expect("vtau 子块非连续");
                        for k in 0..m * m {
                            vb[k] += mts[k];
                        }
                    }
                }
            }
            // 散射回完整矩阵
            for (ki, &i) in eaos.iter().enumerate() {
                let row = i * nato;
                let brow = ki * m;
                for (kj, &j) in eaos.iter().enumerate() {
                    acca[row + j] += va[brow + kj];
                    accb[row + j] += vb[brow + kj];
                }
            }
            (acca, accb)
        })
        .reduce(zero, |(mut aa, mut ba), (ab, bb)| {
            for (x, y) in aa.iter_mut().zip(ab.iter()) {
                *x += y;
            }
            for (x, y) in ba.iter_mut().zip(bb.iter()) {
                *x += y;
            }
            (aa, ba)
        });
    (
        Array2::from_shape_vec((nato, nato), acc.0).expect("xcmat(α) 形状错误"),
        Array2::from_shape_vec((nato, nato), acc.1).expect("xcmat(β) 形状错误"),
    )
}

/// 根据闭壳层占据轨道系数与电子积分矩阵计算 KS 电子能量
///
/// - `dmat`: 由占据轨道系数构造的密度矩阵，`D = 2 C_occ C_occᵀ`
/// - `hmat`: 核心哈密顿量（动能 + 电子-核吸引）
/// - `jmat` / `kmat`: 由双电子积分构造的库伦/交换矩阵
/// - `exact_x`: 泛函中精确交换的混合系数 `a_x`
/// - `xc_eng`: 格点积分得到的交换相关能
///
/// 返回 `E = Tr(DH) + ½Tr(DJ) − ¼ a_x Tr(DK) + E_xc`。
pub fn rks_ele_eng(dmat: &Array2<f64>, hmat: &Array2<f64>, jmat: &Array2<f64>, kmat: &Array2<f64>, exact_x: f64, xc_eng: f64) -> f64 {
    (dmat * hmat).sum() + (dmat * jmat).sum() * 0.5 - (dmat * kmat).sum() * exact_x * 0.25 + xc_eng
}

/// 使用已加权精确交换矩阵 `K_ex` 的闭壳层 KS 电子能量
///
/// 返回 `E = Tr(DH) + ½Tr(DJ) − ¼Tr(DK_ex) + E_xc`。全局杂化与 range-separated
/// 泛函均可用同一个 `K_ex = w_full K_full + w_lr K_erf(ω)` 表示。
pub fn rks_ele_eng_kex(dmat: &Array2<f64>, hmat: &Array2<f64>, jmat: &Array2<f64>, kex: &Array2<f64>, xc_eng: f64) -> f64 {
    (dmat * hmat).sum() + (dmat * jmat).sum() * 0.5 - (dmat * kex).sum() * 0.25 + xc_eng
}

/// 根据开壳层 α/β 轨道密度与电子积分矩阵计算 KS 电子能量
///
/// - `dmat`: 总密度矩阵，`D = D_α + D_β`
/// - `dmat_a` / `dmat_b`: α/β 分自旋密度矩阵，由各自的占据轨道系数构造
/// - `hmat`: 核心哈密顿量（动能 + 电子-核吸引）
/// - `jmat`: 由总密度构造的库伦矩阵
/// - `kmat_a` / `kmat_b`: α/β 分自旋交换矩阵
/// - `exact_x`: 精确交换混合系数 `a_x`
/// - `xc_eng`: 格点积分得到的交换相关能
///
/// 返回 `E = Tr(DH) + ½Tr(DJ) − ½ a_x [Tr(D_α K_α) + Tr(D_β K_β)] + E_xc`。
pub fn uks_ele_eng(dmat: &Array2<f64>, hmat: &Array2<f64>, jmat: &Array2<f64>, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>, kmat_a: &Array2<f64>, kmat_b: &Array2<f64>, exact_x: f64, xc_eng: f64) -> f64 {
    (dmat * hmat).sum() + (dmat * jmat).sum() * 0.5 - ((dmat_a * kmat_a).sum() + (dmat_b * kmat_b).sum()) * exact_x * 0.5 + xc_eng
}

/// 使用已加权精确交换矩阵 `K_ex,α/β` 的开壳层 KS 电子能量
///
/// 返回 `E = Tr(DH) + ½Tr(DJ) − ½[Tr(D_α K_ex,α) + Tr(D_β K_ex,β)] + E_xc`。
#[allow(clippy::too_many_arguments)]
pub fn uks_ele_eng_kex(dmat: &Array2<f64>, hmat: &Array2<f64>, jmat: &Array2<f64>, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>, kex_a: &Array2<f64>, kex_b: &Array2<f64>, xc_eng: f64) -> f64 {
    (dmat * hmat).sum() + (dmat * jmat).sum() * 0.5 - ((dmat_a * kex_a).sum() + (dmat_b * kex_b).sum()) * 0.5 + xc_eng
}

pub fn rks_xc_eng(rho: &RksRho, zk: &Vec<f64>, weits: &Vec<f64>) -> f64 {
    (0..rho.rho.len()).map(|p| zk[p] * rho.rho[p] * weits[p]).sum()
}

pub fn uks_xc_eng(rho: &UksRho, zk: &Vec<f64>, weits: &Vec<f64>) -> f64 {
    (0..rho.rho_a.len()).map(|p| zk[p] * (rho.rho_a[p] + rho.rho_b[p]) * weits[p]).sum()
}

pub struct RksRho {
    pub rho: Vec<f64>,
    pub grad: Vec<[f64; 3]>,
    pub sigma: Vec<f64>,
    /// 动能密度 τ = ½ Σ_{μν} D_{μν} ∇χ_μ·∇χ_ν（仅 meta-GGA 计算，否则为空）
    pub tau: Vec<f64>,
}

/// 自旋分辨的格点密度信息（α/β 密度、梯度及梯度内积）
pub struct UksRho {
    /// α 电子密度在各格点的值
    pub rho_a: Vec<f64>,
    /// β 电子密度在各格点的值
    pub rho_b: Vec<f64>,
    /// α 电子密度梯度
    pub grad_a: Vec<[f64; 3]>,
    /// β 电子密度梯度
    pub grad_b: Vec<[f64; 3]>,
    /// σ_αα = |∇ρ_α|²
    pub sigma_aa: Vec<f64>,
    /// σ_ββ = |∇ρ_β|²
    pub sigma_bb: Vec<f64>,
    /// σ_αβ = ∇ρ_α·∇ρ_β
    pub sigma_ab: Vec<f64>,
    /// α 动能密度 τ_α（仅 meta-GGA 计算，否则为空）
    pub tau_a: Vec<f64>,
    /// β 动能密度 τ_β（仅 meta-GGA 计算，否则为空）
    pub tau_b: Vec<f64>,
}

/// Kohn-Sham（DFT）计算器，内部用 [`Spin`] 区分 RKS / UKS
///
/// 双电子部分用解析高斯积分构造库伦/交换矩阵，交换相关部分在原子中心格点上做
/// 数值积分。泛函由构造时的 [`XcFunc`] 指定（全部由外部 `rsxcs` 求值）。闭壳层走
/// RKS 分支，开壳层走 UKS 分支，共用同一套格点与积分设置。
pub struct DFT<'m> {
    /// 分子结构引用
    pub mole: &'m Mole,
    /// 交换相关泛函
    pub func: XcFunc,
    /// 径向格点数
    pub nrad: usize,
    /// 球面格点数
    pub nsph: usize,
    /// 最大SCF迭代次数
    pub max_iter: usize,
    /// 收敛阈值（相邻两次迭代的能量变化，Hartree）
    pub tol: f64,
    /// 所有格点坐标
    pub grids: Vec<[f64; 3]>,
    /// 所有格点权重
    pub weits: Vec<f64>,
    /// 格点总数
    pub ngrid: usize,
    /// 原子轨道数（与 raw 布局一致）
    pub nato: usize,
    /// 各格点处所有原子轨道的取值，按 `[p * nato + i]` 展开
    pub chi0: Vec<f64>,
    /// 各格点处所有原子轨道的一阶导数，按 `[p * 3 * nato + r * nato + i]` 展开
    pub chi1: Vec<f64>,
    /// Schwarz 筛选阈值（双电子积分）
    pub screen: f64,
    /// 双电子积分块允许占用的最大内存（字节），超过则退化为直接 SCF
    pub max_mem: usize,
    /// 原子间距矩阵，按 `[i * natm + j]` 存放
    pub atm_dist: Vec<f64>,
    /// 每个原子轨道所属的原子索引
    pub ato_atms: Vec<usize>,
    /// 每个原子轨道的有效半径（Bohr），由基函数径向部分衰减到 1e-7 决定
    pub ato_rads: Vec<f64>,
    /// 按原子分组的原子轨道索引（升序）
    pub atm_atos: Vec<Vec<usize>>,
    /// 每个格点的所属原子
    pub grid_atm: Vec<usize>,
    /// 每个格点到所属原子中心的距离（Bohr）
    pub grid_dis: Vec<f64>,
    /// 格点分块（与原子边界对齐），供显著 AO 路径使用
    pub blocks: Vec<GridBlock>,
    /// SCF 初猜方法
    pub guess: Guess,
    /// 内部区分闭壳层 RKS / 开壳层 UKS
    pub spin: Spin,
}

impl<'m> DFT<'m> {
    /// 用指定格点数创建计算器；`spin` 决定内部走 RKS 还是 UKS 分支
    pub fn new(mole: &'m Mole, func: XcFunc, nrad: usize, nsph: usize, prune: bool, guess: Guess, spin: Spin) -> Self {
        // 统一按 raw（每个壳层自己记录的形式）做积分与格点求值
        let grid_caler = gridprop::dftgrid::Calculator::new(mole);
        // 对外接收球面格点数 nsph，底层按 NSPH 下标 lsph 生成格点
        let lsph = crate::datas::lebedev::nsph2lsph(nsph);
        let (grids, weits, grid_atm, grid_dis) = grid_caler.mol_grids(nrad, lsph);
        let atos = mole.basis().atos();
        let nato = atos.raws.len();
        let ngrid = grids.len();
        let mut chi0 = vec![0.0f64; ngrid * nato];
        let mut chi1 = vec![0.0f64; ngrid * nato * 3];
        chi0.par_chunks_mut(nato.max(1)).zip(chi1.par_chunks_mut(nato.max(1) * 3)).zip(grids.par_iter()).for_each(|((c0, c1), grid)| {
            let (v0, v1) = ato_wfn_raw(mole, grid);
            c0.copy_from_slice(&v0);
            c1.copy_from_slice(&v1);
        });
        // 每个原子轨道的归属原子与有效半径（用于格点积分按块筛选）
        let ato_list = &atos.raws;
        let ato_atms: Vec<usize> = ato_list.iter().map(|a| a.atm).collect();
        // 原子轨道半径：sph 壳层用同一壳层笛卡尔分量的最大有效半径作为上界
        let ato_rads: Vec<f64> = {
            let shls = &mole.basis().shls;
            let uplo_raw = shls.uplo("raw");
            let uplo_car = shls.uplo("car");
            let mut ato_rads = vec![0.0f64; nato];
            for s in 0..shls.len() {
                let [ru, rl] = uplo_raw[s];
                let [cu, cl] = uplo_car[s];
                if shls.get(s).ang < 2 || shls.get(s).form == "car" {
                    for (k, i) in (ru..rl).enumerate() {
                        ato_rads[i] = atos.cars[cu + k].effrad(1e-7);
                    }
                } else {
                    let mut ext = 0.0f64;
                    for j in cu..cl {
                        ext = ext.max(atos.cars[j].effrad(1e-7));
                    }
                    for i in ru..rl {
                        ato_rads[i] = ext;
                    }
                }
            }
            ato_rads
        };
        let natm = mole.atoms.len();
        let mut atm_atos: Vec<Vec<usize>> = vec![Vec::new(); natm];
        for (i, &a) in ato_atms.iter().enumerate() {
            atm_atos[a].push(i);
        }
        let mut atm_dist = vec![0.0f64; natm * natm];
        for i in 0..natm {
            for j in 0..natm {
                atm_dist[i * natm + j] = mole.atoms.dist(i, j);
            }
        }
        // 格点分块：与原子边界对齐，保证块内格点同属一个原子中心
        let nbatch = GridBlock::batch_size(nato);
        let mut blocks: Vec<GridBlock> = Vec::new();
        let mut g = 0usize;
        while g < ngrid {
            let atm = grid_atm[g];
            let mut e = g;
            // 找到同一原子的区间 [g, e)
            while e < ngrid && grid_atm[e] == atm {
                e += 1;
            }
            let mut p = g;
            while p < e {
                let q = (p + nbatch).min(e);
                let mut rmin = f64::INFINITY;
                let mut rmax = 0.0f64;
                for k in p..q {
                    let r = grid_dis[k];
                    if r < rmin {
                        rmin = r;
                    }
                    if r > rmax {
                        rmax = r;
                    }
                }
                let eaos = GridBlock::calc_eaos(atm, rmin, rmax, &atm_atos, 1e-7, &atm_dist, &ato_rads);
                let block = GridBlock { p0: p, p1: q, atm: atm, rmin, rmax, eaos };
                blocks.push(block);
                p = q;
            }
            g = e;
        }
        Self {
            mole,
            func,
            nrad,
            nsph,
            ngrid,
            nato,
            max_iter: 60,
            tol: 1e-8,
            grids,
            weits,
            chi0,
            chi1,
            screen: SCREEN,
            max_mem: MAX_MEM,
            atm_dist,
            ato_atms,
            ato_rads,
            atm_atos,
            grid_atm,
            grid_dis,
            blocks,
            guess,
            spin,
        }
    }

    /// 创建闭壳层（RKS）计算器
    pub fn new_rks(mole: &'m Mole, func: XcFunc, nrad: usize, nsph: usize, prune: bool, guess: Guess) -> Self {
        Self::new(mole, func, nrad, nsph, prune, guess, Spin::Rks)
    }

    /// 创建开壳层（UKS）计算器
    pub fn new_uks(mole: &'m Mole, func: XcFunc, nrad: usize, nsph: usize, prune: bool, guess: Guess) -> Self {
        let [nela, nelb] = mole.atoms.neles;
        assert!(nela >= nelb, "UKS 要求 α 电子数 ≥ β 电子数（{nela} < {nelb}）");
        Self::new(mole, func, nrad, nsph, prune, guess, Spin::Uks)
    }

    /// 显著 AO 路径的统计信息：`(块数, 平均每块 AO 数, 最大每块 AO 数)`
    pub fn eao_stats(&self) -> (usize, f64, usize) {
        let mut total = 0usize;
        let mut mx = 0usize;
        for blk in &self.blocks {
            let neao = blk.eaos.len();
            total += neao;
            mx = mx.max(neao);
        }
        let n = self.blocks.len().max(1);
        (n, total as f64 / n as f64, mx)
    }
    /// 计算所有格点处的电子密度、密度梯度与 |∇ρ|²（RKS 路径）
    ///
    /// 分块做矩阵乘法：每个分块先算 `T = χ · D`（一次 GEMM），再用
    /// `T` 与 `χ`、`∇χ` 逐行点积得到 ρ 与 ∇ρ。相比逐点双重循环，
    /// 这样把 O(ngrid·nato²) 的乘法交给 BLAS 级的内核，且访存连续。
    pub fn calc_rho(&self, dmat: &Array2<f64>) -> RksRho {
        rks_rho_eao(&self.chi0, &self.chi1, self.ngrid, self.nato, dmat, &self.blocks, self.func.needs_tau())
    }

    // 计算交换相关矩阵
    //
    // V_ij = Σ_p w_p [ φ_i φ_j v_ρ + 2 v_σ ∇ρ·(φ_i ∇φ_j + φ_j ∇φ_i) ]
    //
    // 分块写成矩阵乘法：
    //   V = χᵀ diag(w v_ρ) χ + 2 Σ_r [ (χ·w v_σ g_r)ᵀ ∂_rχ + 转置 ]
    pub fn calc_xcmat(&self, vrhos: &[f64], vsigmas: &[f64], vtaus: &[f64], rho1s: &[[f64; 3]]) -> Array2<f64> {
        rks_xcmat_eao(&self.chi0, &self.chi1, self.ngrid, &self.weits, vrhos, vsigmas, vtaus, rho1s, &self.blocks)
    }

    /// 给定密度矩阵，返回格点上积分得到的电子数
    pub fn grid_ele(&self, dmat: &Array2<f64>) -> f64 {
        let RksRho {
            rho: rho0s,
            grad: _rho1s,
            sigma: _sigmas,
            tau: _tau,
        } = self.calc_rho(dmat);
        (0..rho0s.len()).map(|p| rho0s[p] * self.weits[p]).sum()
    }

    /// 执行闭壳层（RKS）KS-DFT 自洽场计算（泛函由构造时指定）
    fn run_rks(&self) -> DftRes {
        let mole = self.mole;
        let [nela, nelb] = mole.atoms.neles;
        assert_eq!(nela, nelb, "RKS 仅支持闭壳层体系：α电子数({nela}) ≠ β电子数({nelb})");
        assert!(nela + nelb > 0, "分子没有电子，无法进行 DFT 计算");
        let nele = nela + nelb;
        let nocc = nele / 2; // 占据轨道数量

        // 电子积分
        let int_caler = RsInt::new(mole);
        let t_int1e = Instant::now();
        let [smat, tmat, vmat] = int_caler.mat1e([1, 1, 1], "raw");
        let time_int1e = t_int1e.elapsed();
        let t_int2e = Instant::now();
        let engine = Engine::new(mole, self.screen, self.max_mem);
        let engine_lr = self.func.range_separation_omega().map(|omega| Engine::new_with_omega(mole, self.screen, self.max_mem, omega));
        let time_int2e = t_int2e.elapsed();
        log::info!(
            "双电子积分: {} 个壳层块, {:.2} GB{}",
            engine.nblock,
            engine.mem_bytes as f64 / 1e9,
            if engine.is_direct() { "（直接 SCF：不缓存积分）" } else { "" }
        );
        if let Some(e) = &engine_lr {
            log::info!(
                "range-separated 交换积分: {} 个壳层块, {:.2} GB{}",
                e.nblock,
                e.mem_bytes as f64 / 1e9,
                if e.is_direct() { "（直接 SCF）" } else { "" }
            );
        }
        let hmat = &tmat + &vmat; // 核心哈密顿矩阵
        let nato = smat.shape()[0];
        assert!(nocc <= nato, "基函数数量({nato})不足以容纳 {nocc} 个占据轨道");
        let xmat = maths::matrix_nhalf(&smat);

        let rsfun = RsXcs::with_func(self.func);
        let (w_full, w_lr) = self.func.exchange_weights();
        let nuc_eng = mole.atoms.nuc_eng();

        // 初猜：按指定方法生成初始密度矩阵
        let ao_atm = guess::ao_owners(mole, "raw");
        let mut dmat = self.guess.dmat(&smat, &hmat, &ao_atm, mole.atoms.nucs(), nele);
        let mut cmat = Array2::<f64>::zeros((nato, nato));
        let mut obt_engs = Vec::new();

        let mut ele_eng = f64::INFINITY;
        let mut xc_eng = 0.0;
        let mut delta_eng = f64::INFINITY;
        let mut converged = false;
        let mut niter = 0;
        let mut diis = Diis::new(8);
        let t_scf = Instant::now();
        let mut time_jk = Duration::ZERO;
        let mut time_grid = Duration::ZERO;
        for i in 1..=self.max_iter {
            niter = i;
            let t_grid = Instant::now();
            // 格点上的密度与梯度
            let t_prof = Instant::now();
            let rho = self.calc_rho(&dmat);
            let t_rho = t_prof.elapsed();
            let t_prof = Instant::now();
            let (zk, vrho, vsigma, vtau) = rsfun.run(&rho.rho, &rho.sigma, &rho.tau);
            let t_xcfun = t_prof.elapsed();
            let t_prof = Instant::now();
            let xcmat = self.calc_xcmat(&vrho, &vsigma, &vtau, &rho.grad);
            if std::env::var("RSWFN_PROF").is_ok() && i == 1 {
                eprintln!(
                    "PROF grid: rho {:.2} s ({} pts), xcfun {:.2} s, xcmat {:.2} s",
                    t_rho.as_secs_f64(),
                    rho.rho.len(),
                    t_xcfun.as_secs_f64(),
                    t_prof.elapsed().as_secs_f64()
                );
            }
            xc_eng = rks_xc_eng(&rho, &zk, &self.weits);
            time_grid += t_grid.elapsed();

            // 库伦/交换矩阵与 Fock 矩阵
            // 精确交换按加权 K_ex = w_full K_full + w_lr K_erf(ω) 加入：F += -0.5 K_ex
            let t_jk = Instant::now();
            let (jmat, kmat) = engine.jk(&dmat);
            let kex = match &engine_lr {
                Some(e) => {
                    let (_, kmat_lr) = e.jk(&dmat);
                    &kmat * w_full + &kmat_lr * w_lr
                }
                None => &kmat * w_full,
            };
            time_jk += t_jk.elapsed();
            let fmat = &hmat + &jmat - &kex * 0.5 + &xcmat;

            // 能量：Tr(DH) + 1/2 Tr(DJ) - 1/4 Tr(D K_ex) + E_xc（与当前密度一致）
            let eng = rks_ele_eng_kex(&dmat, &hmat, &jmat, &kex, xc_eng);
            delta_eng = (eng - ele_eng).abs();
            log::info!("SCF 迭代 {i:>3}: 电子能量 = {eng:>18.10}  ΔE = {delta_eng:>9.2e}  E_xc = {xc_eng:>16.8}");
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
            obt_engs = engs.to_vec();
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
        let coefs = Coefs::new(ato_atms, ato_shls, ato_syms, obt_engs, obt_occs, cmat);

        DftRes {
            ele_eng,
            xc_eng,
            nuc_eng,
            func: self.func,
            converged,
            niter,
            delta_eng,
            coefs,
            basis,
            form: "raw".to_string(),
            ngrid: self.grids.len(),
            times: [time_int1e, time_int2e, time_scf, time_jk, time_grid],
            spin_sq: 0.0,
        }
    }

    /// 执行 KS-DFT 自洽场计算；按构造时的 [`Spin`] 选择 RKS 或 UKS 分支
    pub fn run(&self) -> DftRes {
        match self.spin {
            Spin::Rks => self.run_rks(),
            Spin::Uks => self.run_uks(),
        }
    }

    /// 自旋极化（开壳层，UKS）路径：与 RKS 共用同一套原子中心数值积分格点，
    /// α、β 两套密度各自自洽。库伦项用总密度，交换项按自旋分别处理，交换相关泛函走
    /// [`RsXcs::run_spin`]（自旋极化版本）。
    ///
    /// 计算所有格点处的 α/β 密度、梯度与梯度内积（UKS 路径）
    pub fn calc_rho_spin(&self, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>) -> UksRho {
        uks_rho_eao(&self.chi0, &self.chi1, self.grids.len(), self.nato, dmat_a, dmat_b, &self.blocks, self.func.needs_tau())
    }

    /// 计算 ⟨S²⟩ = s_z(s_z+1) + n_β − Tr(D_α S D_β S)
    pub fn spin_sq(&self, dmat_a: &Array2<f64>, dmat_b: &Array2<f64>, smat: &Array2<f64>) -> f64 {
        let n = dmat_a.nrows();
        let [nela, nelb] = self.mole.atoms().neles;
        let sz = (nela as f64 - nelb as f64) / 2.0;
        let m = dmat_a.dot(smat).dot(dmat_b).dot(smat);
        let mut tr = 0.0;
        for i in 0..n {
            tr += m[(i, i)];
        }
        sz * (sz + 1.0) + nelb as f64 - tr
    }

    /// 执行自旋极化（UKS）KS-DFT 自洽场计算（泛函由构造时指定）
    fn run_uks(&self) -> DftRes {
        let mole = self.mole;
        let [nela, nelb] = self.mole.atoms().neles;
        assert!(nela > 0, "分子没有 α 电子，无法进行 UKS 计算");

        // 电子积分
        let int_caler = RsInt::new(mole);
        let t_int1e = Instant::now();
        let [smat, tmat, vmat] = int_caler.mat1e([1, 1, 1], "raw");
        let time_int1e = t_int1e.elapsed();
        let t_int2e = Instant::now();
        let engine = Engine::new(mole, self.screen, self.max_mem);
        let engine_lr = self.func.range_separation_omega().map(|omega| Engine::new_with_omega(mole, self.screen, self.max_mem, omega));
        let time_int2e = t_int2e.elapsed();
        log::info!(
            "双电子积分: {} 个壳层块, {:.2} GB{}",
            engine.nblock,
            engine.mem_bytes as f64 / 1e9,
            if engine.is_direct() { "（直接 SCF：不缓存积分）" } else { "" }
        );
        if let Some(e) = &engine_lr {
            log::info!(
                "range-separated 交换积分: {} 个壳层块, {:.2} GB{}",
                e.nblock,
                e.mem_bytes as f64 / 1e9,
                if e.is_direct() { "（直接 SCF）" } else { "" }
            );
        }
        let hmat = &tmat + &vmat;
        let nato = smat.shape()[0];
        assert!(nela <= nato && nelb <= nato, "基函数数量({nato})不足以容纳占据轨道");
        let xmat = maths::matrix_nhalf(&smat);

        let rsfun = RsXcs::with_func(self.func);
        let (w_full, w_lr) = self.func.exchange_weights();
        let nuc_eng = mole.atoms.nuc_eng();

        // 初猜：按指定方法生成 α/β 初始密度矩阵
        let ao_atm = guess::ao_owners(mole, "raw");
        let [mut dmat_a, mut dmat_b] = self.guess.udmat(&smat, &hmat, &ao_atm, mole.atoms.nucs(), nela, nelb);
        let mut cmat_a = Array2::<f64>::zeros((nato, nato));
        let mut cmat_b = Array2::<f64>::zeros((nato, nato));
        let mut engs_a = vec![0.0; nato];
        let mut engs_b = vec![0.0; nato];

        let mut ele_eng = f64::INFINITY;
        let mut xc_eng = 0.0;
        let mut delta_eng = f64::INFINITY;
        let mut converged = false;
        let mut niter = 0; // 迭代次数
        let mut diis_a = Diis::new(8);
        let mut diis_b = Diis::new(8);
        let t_scf = Instant::now();
        let mut time_jk = Duration::ZERO;
        let mut time_grid = Duration::ZERO;
        let ngrid = self.grids.len();

        for i in 1..=self.max_iter {
            niter = i;
            let dmat = &dmat_a + &dmat_b;
            let t_grid = Instant::now();
            let rho = self.calc_rho_spin(&dmat_a, &dmat_b);
            let (zk, vr_a, vr_b, vs_aa, vs_bb, vs_ab, vt_a, vt_b) = rsfun.run_spin(&rho.rho_a, &rho.rho_b, &rho.sigma_aa, &rho.sigma_bb, &rho.sigma_ab, &rho.tau_a, &rho.tau_b);
            let (xc_a, xc_b) = uks_xcmat_eao(&self.chi0, &self.chi1, ngrid, &self.weits, &self.blocks, &rho, &vr_a, &vr_b, &vs_aa, &vs_bb, &vs_ab, &vt_a, &vt_b);
            xc_eng = uks_xc_eng(&rho, &zk, &self.weits);
            time_grid += t_grid.elapsed();

            // 库伦项用总密度，交换项按自旋分别处理；精确交换按加权 K_ex 加入
            let t_jk = Instant::now();
            let (jmat, kmat_a, kmat_b) = engine.jk_spin(&dmat, &dmat_a, &dmat_b);
            let (kex_a, kex_b) = match &engine_lr {
                Some(e) => {
                    let (_, ka_lr, kb_lr) = e.jk_spin(&dmat, &dmat_a, &dmat_b);
                    (&kmat_a * w_full + &ka_lr * w_lr, &kmat_b * w_full + &kb_lr * w_lr)
                }
                None => (&kmat_a * w_full, &kmat_b * w_full),
            };
            time_jk += t_jk.elapsed();
            let fmat_a = &hmat + &jmat - &kex_a + &xc_a;
            let fmat_b = &hmat + &jmat - &kex_b + &xc_b;

            // 能量：Tr(D_tot H) + ½Tr(D_tot J) − ½ [Tr(D_a K_ex,a) + Tr(D_b K_ex,b)] + E_xc
            let eng = uks_ele_eng_kex(&dmat, &hmat, &jmat, &dmat_a, &dmat_b, &kex_a, &kex_b, xc_eng);
            delta_eng = (eng - ele_eng).abs();
            log::info!("SCF 迭代 {i:>3}: 电子能量 = {eng:>18.10}  ΔE = {delta_eng:>9.2e}  E_xc = {xc_eng:>16.8}");
            ele_eng = eng;
            if delta_eng < self.tol {
                converged = true;
                break;
            }

            // α、β 各用一套 DIIS；历史不足时退回 0.5 阻尼
            let err_a = Diis::commutator(&fmat_a, &dmat_a, &smat);
            let err_b = Diis::commutator(&fmat_b, &dmat_b, &smat);
            let ext_a = diis_a.extrapolate(&fmat_a, &err_a);
            let ext_b = diis_b.extrapolate(&fmat_b, &err_b);
            let fock_a = ext_a.as_ref().unwrap_or(&fmat_a);
            let fock_b = ext_b.as_ref().unwrap_or(&fmat_b);

            let (e_a, c_a) = maths::eigh(&xmat.dot(fock_a).dot(&xmat));
            let (e_b, c_b) = maths::eigh(&xmat.dot(fock_b).dot(&xmat));
            let cmat_a_new = xmat.dot(&c_a);
            let cmat_b_new = xmat.dot(&c_b);
            let [dmat_a_new, dmat_b_new] = calc_udmat([nela, nelb], [&cmat_a_new, &cmat_b_new]);
            engs_a = e_a.to_vec();
            engs_b = e_b.to_vec();
            cmat_a = cmat_a_new;
            cmat_b = cmat_b_new;
            if ext_a.is_some() {
                dmat_a = dmat_a_new;
            } else {
                dmat_a = &dmat_a * 0.5 + &dmat_a_new * 0.5;
            }
            if ext_b.is_some() {
                dmat_b = dmat_b_new;
            } else {
                dmat_b = &dmat_b * 0.5 + &dmat_b_new * 0.5;
            }
        }
        let time_scf = t_scf.elapsed();

        // 检查电子数
        // let dmat_a_fin = calc_spin_dmat(nela, &cmat_a);
        // let dmat_b_fin = calc_spin_dmat(nelb, &cmat_b);
        let [dmat_a_fin, dmat_b_fin] = calc_udmat([nela, nelb], [&cmat_a, &cmat_b]);

        let na_fin = (&dmat_a_fin * &smat).sum();
        let nb_fin = (&dmat_b_fin * &smat).sum();
        if (na_fin - nela as f64).abs() > 1.0e-4 || (nb_fin - nelb as f64).abs() > 1.0e-4 {
            eprintln!("警告: α/β 电子数 {na_fin}/{nb_fin} 与预期 {nela}/{nelb} 不符");
        }
        let spin_sq = self.spin_sq(&dmat_a_fin, &dmat_b_fin, &smat);

        // 构造 raw 形式的基组与系数（α 块在前、β 块在后）
        let basis = mole.basis().clone();
        let atos = basis.atos();
        let ato_list = &atos.raws;
        let ato_atms: Vec<usize> = ato_list.iter().map(|ato| ato.atm).collect();
        let ato_shls: Vec<usize> = ato_list.iter().map(|ato| ato.shl).collect();
        let ato_syms: Vec<String> = ato_list.iter().map(|ato| ato.sym.clone()).collect();

        let mut cmat = Array2::zeros((nato, 2 * nato));
        cmat.slice_mut(s![.., ..nato]).assign(&cmat_a);
        cmat.slice_mut(s![.., nato..]).assign(&cmat_b);
        let mut obt_engs = engs_a;
        obt_engs.extend(engs_b);
        let mut obt_occs = vec![0.0; 2 * nato];
        for occ in obt_occs.iter_mut().take(nela) {
            *occ = 1.0;
        }
        for occ in obt_occs.iter_mut().skip(nato).take(nelb) {
            *occ = 1.0;
        }
        let coefs = Coefs::new(ato_atms, ato_shls, ato_syms, obt_engs, obt_occs, cmat);

        DftRes {
            ele_eng,
            xc_eng,
            nuc_eng,
            func: self.func,
            converged,
            niter,
            delta_eng,
            coefs,
            basis,
            form: "raw".to_string(),
            ngrid: self.grids.len(),
            times: [time_int1e, time_int2e, time_scf, time_jk, time_grid],
            spin_sq,
        }
    }
}

/// KS-DFT 计算结果（RKS / UKS 共用）
pub struct DftRes {
    /// 电子能量（包含交换相关能）
    pub ele_eng: f64,
    /// 交换相关能
    pub xc_eng: f64,
    /// 核-核排斥能
    pub nuc_eng: f64,
    /// 交换相关泛函
    pub func: XcFunc,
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
    /// 数值积分格点数量
    pub ngrid: usize,
    /// 各阶段耗时，依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造, 格点部分]
    pub times: [Duration; 5],
    /// ⟨S²⟩ 期望值；闭壳层（RKS）为 0，开壳层（UKS）由 α/β 密度矩阵给出
    pub spin_sq: f64,
}

impl DftRes {
    /// 分子总能量（电子能量 + 核排斥能）
    pub fn total_eng(&self) -> f64 {
        self.ele_eng + self.nuc_eng
    }
}
