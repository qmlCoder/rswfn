//! 量子化学计算任务（HF / DFT / LKS / DHMO）。

use std::path::{Path, absolute};
use std::time::{Duration, Instant};

use crate::cli::report::{Column, Field, Report, Table};
use rswfn_api::base::Mole;
use rswfn_api::qmcal;
use rswfn_api::qmcal::guess::Guess;
use rswfn_api::qmcal::pi_ks::{PiBlock, PiConstraint, PiKsResult};
use rswfn_api::reader::{FchReader, LogReader};
use rswfn_api::rsxcs::{self, XcFunc, supported_names};
use rswfn_api::writer::{FchWriter, MfnWriter, Writer};

use super::moleprop::parse_atom_list;
use super::{ServiceResult, absolute_str, ext_of, report_for, require_coefs};

/// `qmcal hf` / `qmcal dft` 的 SCF 数值参数
#[derive(Clone, Copy, Debug)]
pub struct ScfOptions {
    /// 双电子积分 Schwarz 筛选阈值
    pub screen: f64,
    /// 双电子积分块内存上限（MB），超过后自动退化为直接 SCF
    pub max_mem_mb: usize,
    /// SCF 能量收敛阈值（Hartree）
    pub conv: f64,
    /// 最大 SCF 迭代次数
    pub max_iter: usize,
    /// SCF 初猜方法
    pub guess: Guess,
}

impl Default for ScfOptions {
    fn default() -> Self {
        Self {
            screen: 1.0e-11,
            max_mem_mb: 8000,
            conv: 1.0e-8,
            max_iter: 100,
            guess: Guess::Sad,
        }
    }
}

/// `qmcal pi-ks` 的数值与格点参数
#[derive(Clone, Copy, Debug)]
pub struct PiKsOptions {
    /// 双电子积分 Schwarz 筛选阈值
    pub screen: f64,
    /// 双电子积分块内存上限（MB）
    pub max_mem_mb: usize,
    /// SCF 能量收敛阈值（Hartree）
    pub conv: f64,
    /// 最大 SCF 迭代次数
    pub max_iter: usize,
    /// 径向格点数
    pub nrad: usize,
    /// 球面（Lebedev）格点数
    pub lsph: usize,
}

impl Default for PiKsOptions {
    fn default() -> Self {
        Self {
            screen: 1.0e-11,
            max_mem_mb: 8000,
            conv: 1.0e-8,
            max_iter: 200,
            nrad: 100,
            lsph: 74,
        }
    }
}

/// `qmcal dft` 的数值积分格点参数
#[derive(Clone, Copy, Debug)]
pub struct GridOptions {
    /// 径向格点数（默认 99，对应 Gaussian 的 UltraFine）
    pub nrad: usize,
    /// 球面（Lebedev）格点数（默认 590，对应 Gaussian 的 UltraFine）
    pub nsph: usize,
    /// 是否做径向-角向剪枝（默认开启，格点数约为不剪枝的 1/4）
    pub prune: bool,
}

impl Default for GridOptions {
    fn default() -> Self {
        Self { nrad: 99, nsph: 590, prune: true }
    }
}

/// 读取 qmcal 的输入文件，并按需使用程序提供的基组数据覆盖文件中的基组
fn load_calc_mole(input: &Path, basis: Option<&str>) -> ServiceResult<(Mole, String)> {
    let from = absolute(input).map_err(|err| format!("无法解析输入路径 {}: {err}", input.display()))?;
    let from_path = from.to_str().ok_or_else(|| format!("路径不是有效的 UTF-8: {}", from.display()))?.to_string();
    let mut mole = super::load_any_mole(input)?;
    match basis {
        Some(name) => {
            let basis = rswfn_api::rsbse::from_name(name, &mole.atoms).ok_or_else(|| format!("无法加载基组: {name}（可以是基组名，或 .txt 基组文件路径；用 `rswfn qmcal list-basis` 查看可用基组）"))?;
            mole.basis = Some(basis);
            // 基组已更换，文件中原有的轨道系数不再对应
            mole.coefs = None;
        }
        None => {
            if mole.basis.is_none() {
                return Err("输入文件不含基组信息，请提供 .fch/.fchk、.log/.out 等包含基组的文件，或用 -b 指定基组".to_string());
            }
        }
    }
    Ok((mole, from_path))
}

/// 计算公共信息字段
fn calc_header_fields(path: &str, mole: &Mole, method: &str) -> Vec<Field> {
    let [nela, nelb] = mole.atoms.neles;
    let nato = mole.basis().shls.nato("raw");
    vec![
        Field::new("方法", method.to_string()),
        Field::new("输入文件", path.to_string()),
        Field::new("分子式", mole.formula()),
        Field::new("电子数", format!("{}（α {nela}，β {nelb}）", nela + nelb)),
        Field::new("基函数数", nato.to_string()),
        Field::new("积分形式", "raw".to_string()),
    ]
}

/// SCF 收敛情况字段
fn calc_status_fields(converged: bool, niter: usize, delta_eng: f64) -> Vec<Field> {
    vec![
        Field::new("SCF 状态", if converged { "收敛" } else { "未收敛" }),
        Field::new("迭代次数", niter.to_string()),
        Field::new("ΔE", format!("{delta_eng:.2e}")),
    ]
}

/// 各阶段耗时（备注行）
fn timing_notes(t_load: Duration, t_grid: Option<Duration>, t_int1e: Duration, t_int2e: Duration, t_scf: Duration, t_export: Duration, t_total: Duration) -> Vec<String> {
    let mut notes = vec!["耗时统计".to_string()];
    notes.push(format!("  读取输入  : {:>9.3} s", t_load.as_secs_f64()));
    if let Some(t_grid) = t_grid {
        notes.push(format!("  格点初始化: {:>9.3} s", t_grid.as_secs_f64()));
    }
    notes.push(format!("  单电子积分: {:>9.3} s", t_int1e.as_secs_f64()));
    notes.push(format!("  双电子积分: {:>9.3} s", t_int2e.as_secs_f64()));
    notes.push(format!("  SCF 迭代  : {:>9.3} s", t_scf.as_secs_f64()));
    notes.push(format!("  导出波函数: {:>9.3} s", t_export.as_secs_f64()));
    notes.push(format!("  总耗时    : {:>9.3} s", t_total.as_secs_f64()));
    notes
}

/// 将计算得到的波函数导出为 .fch 文件，返回实际写入路径
fn write_fch(mole: &Mole, output: Option<&Path>, basis: rswfn_api::base::Basis, coefs: rswfn_api::base::Coefs, energy: f64, method: &str) -> ServiceResult<Option<String>> {
    let Some(output) = output else {
        return Ok(None);
    };
    let dest = absolute(output).map_err(|err| format!("无法解析输出路径 {}: {err}", output.display()))?;
    if ext_of(&dest).as_deref() != Some("fch") {
        return Err(format!("计算结果目前仅支持导出 .fch 文件，收到: {}", dest.display()));
    }
    let dest_path = dest.to_str().ok_or_else(|| format!("输出路径不是有效的 UTF-8: {}", dest.display()))?;
    // 头部写一行作业关键词，能量分解等后续分析据此识别泛函
    let prefix = if mole.is_open() { "u" } else { "r" };
    let route = match basis.name.as_deref() {
        Some(name) => format!("#p {prefix}{method}/{name}"),
        None => format!("#p {prefix}{method}"),
    };
    let calc_mole = Mole::new(mole.atoms.clone(), Some(basis), Some(coefs));
    let mut writer = FchWriter::new();
    writer.read_mole(&calc_mole);
    writer.charge = calc_mole.charge();
    writer.multip = calc_mole.multip();
    writer.energy = energy;
    writer.route = Some(route);
    writer.save(dest_path);
    Ok(Some(dest_path.to_string()))
}

/// 闭壳层 Hartree-Fock（RHF）计算
pub fn hf(input: &Path, basis: Option<&str>, output: Option<&Path>) -> ServiceResult<Report> {
    hf_with(input, basis, output, &ScfOptions::default())
}

/// 带 SCF 数值参数的闭壳层 Hartree-Fock（RHF）计算
pub fn hf_with(input: &Path, basis: Option<&str>, output: Option<&Path>, opts: &ScfOptions) -> ServiceResult<Report> {
    let t_total = Instant::now();
    let t_load = Instant::now();
    let (mole, from_path) = load_calc_mole(input, basis)?;
    let t_load = t_load.elapsed();

    let [nela, nelb] = mole.atoms.neles;
    if nela != nelb {
        return Err(format!("qmcal hf 目前仅支持闭壳层体系（α {nela} ≠ β {nelb}）；开壳层请使用 qmcal dft（UKS）"));
    }

    let mut report = Report::new("Hartree-Fock（RHF）计算");
    report.fields.extend(calc_header_fields(&from_path, &mole, "RHF"));

    let mut caler = qmcal::hf::RHF::new(&mole, opts.guess);
    caler.screen = opts.screen;
    caler.max_mem = opts.max_mem_mb * 1024 * 1024;
    caler.tol = opts.conv;
    caler.max_iter = opts.max_iter;
    let res = caler.run();
    let total_eng = res.total_eng();
    let (ele_eng, nuc_eng, converged, niter, delta_eng) = (res.ele_eng, res.nuc_eng, res.converged, res.niter, res.delta_eng);
    let [time_int1e, time_int2e, time_scf, time_jk] = res.times;

    report.fields.extend(calc_status_fields(converged, niter, delta_eng));
    report.fields.push(Field::new("电子能量", format!("{ele_eng:>20.10} Hartree")));
    report.fields.push(Field::new("核排斥能", format!("{nuc_eng:>20.10} Hartree")));
    report.fields.push(Field::new("总能量", format!("{total_eng:>20.10} Hartree")));

    let t_export = Instant::now();
    let saved = write_fch(&mole, output, res.basis, res.coefs, total_eng, "hf")?;
    let t_export = t_export.elapsed();

    report.notes.extend(timing_notes(t_load, None, time_int1e, time_int2e, time_scf, t_export, t_total.elapsed()));
    report.notes.push(format!("  SCF 细分  : J/K 构造 {:>7.3} s", time_jk.as_secs_f64()));
    if let Some(path) = saved {
        report.notes.push(format!("波函数已导出到: {path}"));
    }
    if !converged {
        report.notes.push(format!("警告: SCF 在 {niter} 次迭代后仍未收敛，结果可能不可靠"));
    }
    Ok(report)
}

/// 密度泛函计算（闭壳层 RKS / 开壳层 UKS 自动选择）
pub fn dft(input: &Path, basis: Option<&str>, func: &str, output: Option<&Path>) -> ServiceResult<Report> {
    dft_with(input, basis, func, output, &ScfOptions::default(), &GridOptions::default())
}

/// 带 SCF 与格点参数的密度泛函计算
pub fn dft_with(input: &Path, basis: Option<&str>, func: &str, output: Option<&Path>, opts: &ScfOptions, grid: &GridOptions) -> ServiceResult<Report> {
    let t_total = Instant::now();
    let t_load = Instant::now();
    let (mole, from_path) = load_calc_mole(input, basis)?;
    let t_load = t_load.elapsed();

    let xc = XcFunc::from_name(func).ok_or_else(|| format!("未知的交换相关泛函: {func}（可用: {}）", supported_names().join("、")))?;
    if xc.is_hf() {
        return Err("hf 不是 DFT 泛函；Hartree-Fock 请用 `qmcal hf`（不需要格点积分）。".to_string());
    }
    let func_name = xc.name();
    let [nela, nelb] = mole.atoms.neles;

    let is_open = nela != nelb;
    let spin_tag = if is_open { "UKS" } else { "RKS" };
    let mut report = Report::new(format!("Kohn-Sham（{spin_tag}，{func_name}）计算"));
    report.fields.extend(calc_header_fields(&from_path, &mole, spin_tag));

    let t_grid = Instant::now();
    let mut caler = if is_open {
        qmcal::ks::DFT::new_uks(&mole, xc, grid.nrad, grid.nsph, grid.prune, opts.guess)
    } else {
        qmcal::ks::DFT::new_rks(&mole, xc, grid.nrad, grid.nsph, grid.prune, opts.guess)
    };
    caler.screen = opts.screen;
    caler.max_mem = opts.max_mem_mb * 1024 * 1024;
    caler.tol = opts.conv;
    caler.max_iter = opts.max_iter;
    let t_grid = t_grid.elapsed();
    report.fields.push(Field::new("格点", format!("{} 径向 × {} 球面（共 {} 个）", caler.nrad, caler.nsph, caler.grids.len())));
    let (nblk, mean_ao, max_ao) = caler.eao_stats();
    report
        .fields
        .push(Field::new("显著 AO", format!("{} 个格点块，平均 {:.0}/{:.0}（最多 {}）", nblk, mean_ao, caler.nato as f64, max_ao)));

    let res = caler.run();
    let total_eng = res.total_eng();
    let (ele_eng, xc_eng, nuc_eng) = (res.ele_eng, res.xc_eng, res.nuc_eng);
    let (converged, niter, delta_eng) = (res.converged, res.niter, res.delta_eng);
    let [time_int1e, time_int2e, time_scf, time_jk, time_grid] = res.times;

    report.fields.extend(calc_status_fields(converged, niter, delta_eng));
    report.fields.push(Field::new("电子能量", format!("{ele_eng:>20.10} Hartree")));
    report.fields.push(Field::new("交换相关能", format!("{xc_eng:>19.10} Hartree")));
    report.fields.push(Field::new("核排斥能", format!("{nuc_eng:>20.10} Hartree")));
    report.fields.push(Field::new("总能量", format!("{total_eng:>20.10} Hartree")));
    if is_open {
        report.fields.push(Field::new("<S^2>", format!("{:.6}（多重度 {}）", res.spin_sq, nela - nelb + 1)));
    }
    report.notes.push(format!("  SCF 细分  : J/K 构造 {:>7.3} s，格点部分 {:>7.3} s", time_jk.as_secs_f64(), time_grid.as_secs_f64()));

    let t_export = Instant::now();
    let saved = write_fch(&mole, output, res.basis, res.coefs, total_eng, xc.name())?;
    let t_export = t_export.elapsed();

    report.notes.extend(timing_notes(t_load, Some(t_grid), time_int1e, time_int2e, time_scf, t_export, t_total.elapsed()));
    if let Some(path) = saved {
        report.notes.push(format!("波函数已导出到: {path}"));
    }
    if !converged {
        report.notes.push(format!("警告: SCF 在 {niter} 次迭代后仍未收敛，结果可能不可靠"));
    }
    Ok(report)
}

/// 局部坐标系下的 π-only Kohn-Sham（DFT）计算（MOCV，π 约化基）
///
/// 只保留局部坐标系中 π 对称的原子轨道，在远小于全基组的约化基上做自洽场。
/// 因丢掉 σ 与核内层，其能量是 π 子系统模型值，**不是**分子总能量（参考
/// `docs/pi电子能量.md`）；主要用途是低成本获得 π 分子轨道与轨道能。
pub fn lks(input: &Path, basis: Option<&str>, func: &str, npi_elec: Option<usize>, output: Option<&Path>, print_mo: bool) -> ServiceResult<Report> {
    lks_with(input, basis, func, npi_elec, output, print_mo, &ScfOptions::default())
}

/// 带 SCF 数值参数的 π-only Kohn-Sham（LKS）计算
pub fn lks_with(input: &Path, basis: Option<&str>, func: &str, npi_elec: Option<usize>, output: Option<&Path>, print_mo: bool, opts: &ScfOptions) -> ServiceResult<Report> {
    let t_total = Instant::now();
    let t_load = Instant::now();
    let (mole, from_path) = load_calc_mole(input, basis)?;
    let t_load = t_load.elapsed();

    let xc = XcFunc::from_name(func).ok_or_else(|| format!("未知的交换相关泛函: {func}（可用: {}）", supported_names().join("、")))?;
    if xc.is_hf() {
        return Err("hf 不是 DFT 泛函；Hartree-Fock 请用 `qmcal hf`（不需要格点积分）。".to_string());
    }
    let func_name = xc.name();
    let [nela, nelb] = mole.atoms.neles;
    if nela != nelb {
        return Err(format!("qmcal lks 目前仅支持闭壳层体系（α {nela} ≠ β {nelb}）"));
    }

    let mut report = Report::new(format!("局部坐标系 π-only Kohn-Sham（LKS，{func_name}）计算"));
    report.fields.extend(calc_header_fields(&from_path, &mole, "LKS"));

    let t_grid = Instant::now();
    let mut caler = qmcal::lks::LKS::with_grid(&mole, 100, 74, xc, npi_elec, opts.guess);
    caler.screen = opts.screen;
    caler.max_mem = opts.max_mem_mb * 1024 * 1024;
    caler.tol = opts.conv;
    caler.max_iter = opts.max_iter;
    let t_grid = t_grid.elapsed();
    let nato_car = mole.basis().shls.nato("car");
    report.fields.push(Field::new("格点", format!("{} 径向 × {} 球面（共 {} 个）", caler.radial, caler.angular, caler.grids.len())));
    report.fields.push(Field::new("π 约化基", format!("{} / {}（笛卡尔原子轨道）", caler.pi_atos.len(), nato_car)));
    report.fields.push(Field::new("π 积分形式", "car（局部坐标系）"));

    let res = caler.run();
    let (ele_eng, xc_eng, nuc_eng) = (res.ele_eng, res.xc_eng, res.nuc_eng);
    let (converged, niter, delta_eng) = (res.converged, res.niter, res.delta_eng);
    let (time_int1e, time_int2e, time_scf) = (res.time_int1e, res.time_int2e, res.time_scf);

    report.fields.extend(calc_status_fields(converged, niter, delta_eng));
    report.fields.push(Field::new("π 电子数", res.npi_elec.to_string()));
    report.fields.push(Field::new("π 电子能量（模型）", format!("{ele_eng:>20.10} Hartree")));
    report.fields.push(Field::new("交换相关能", format!("{xc_eng:>19.10} Hartree")));
    report.fields.push(Field::new("核排斥能（完整分子）", format!("{nuc_eng:>18.10} Hartree")));

    // π 分子轨道能量
    let mut mo_notes = vec!["π 分子轨道能量（Hartree）".to_string()];
    let nocc = res.nocc();
    for (i, eng) in res.obt_engs.iter().enumerate() {
        let occ = if i < nocc { "occ" } else { "vir" };
        mo_notes.push(format!("  #{:<3} {:<4} {eng:>18.10}", i + 1, occ));
    }
    report.notes.extend(mo_notes);

    // 局部坐标系下的 π 分子轨道系数（可选，行标签只含 π 成分）
    if print_mo {
        report.notes.push("局部坐标系下的 π 分子轨道系数（行 = π 原子轨道，列 = π 分子轨道）".to_string());
        for line in res.mo_table_local(&mole).lines() {
            report.notes.push(line.to_string());
        }
    }

    // 导出为 fch / mwfn（系数已展开回全局笛卡尔基）
    let t_export = Instant::now();
    let saved = match output {
        Some(output) => {
            let dest = absolute(output).map_err(|err| format!("无法解析输出路径 {}: {err}", output.display()))?;
            let ext = ext_of(&dest).unwrap_or_default();
            let dest_path = dest.to_str().ok_or_else(|| format!("输出路径不是有效的 UTF-8: {}", dest.display()))?.to_string();
            let out_mole = res.to_mole(&mole);
            match ext.as_str() {
                "fch" | "fchk" => {
                    let mut writer = FchWriter::from_mole(&out_mole);
                    writer.energy = res.ele_eng;
                    writer.charge = out_mole.charge();
                    writer.multip = out_mole.multip();
                    writer.save(&dest_path);
                }
                "mwfn" | "mfn" => {
                    let mut writer = MfnWriter::from_mole(&out_mole);
                    writer.energy = res.ele_eng;
                    writer.save(&dest_path);
                }
                _ => return Err(format!("LKS 仅支持导出 .fch/.fchk 或 .mwfn，收到: {}", dest.display())),
            }
            Some(dest_path)
        }
        None => None,
    };
    let t_export = t_export.elapsed();

    report.notes.extend(timing_notes(t_load, Some(t_grid), time_int1e, time_int2e, time_scf, t_export, t_total.elapsed()));
    if let Some(path) = saved {
        report.notes.push(format!("已导出 π 波函数（系数已展开到全局基，电子数=π 电子数）到: {path}"));
    }
    report.notes.push("提示: LKS 是 π 子系统模型，能量不含 σ 电子与核内层，不是分子总能量".to_string());
    if !converged {
        report.notes.push(format!("警告: SCF 在 {niter} 次迭代后仍未收敛，结果可能不可靠"));
    }
    Ok(report)
}

/// 解析 π-KS 使用的泛函：优先用 `--func`，否则从来源文件头读取
fn pi_ks_func(mole: &Mole, func: Option<&str>) -> ServiceResult<XcFunc> {
    let xc = if let Some(name) = func {
        XcFunc::from_name(name).ok_or_else(|| format!("未知的交换相关泛函: {name}（可用: {}、hf）", supported_names().join("、")))?
    } else {
        let path = mole.path.as_deref().ok_or("分子没有来源文件路径，无法读取泛函；请用 -f 指定泛函")?;
        let lower = path.to_lowercase();
        let job = if lower.ends_with(".log") || lower.ends_with(".out") {
            LogReader::new(path).read_gau_job()
        } else if lower.ends_with(".fch") || lower.ends_with(".fchk") {
            FchReader::new(path).read_gau_job()
        } else {
            None
        };
        let job = job.ok_or("无法从文件头解析泛函；请用 -f 指定泛函（如 B3LYP、PBE0、hf）")?;
        let name = job.functional.ok_or("文件中未识别到交换相关泛函；请用 -f 指定泛函（如 B3LYP、PBE0、hf）")?;
        XcFunc::from_name(&name).ok_or_else(|| format!("文件中的泛函不受支持: {name}；请用 -f 指定泛函"))?
    };
    Ok(xc)
}

/// 解析多块约束字符串，如 `1-2:2;3-4:2;5-6:2`（原子 1 基，分号分隔块，`:` 后为可选总电子数）
fn parse_pi_blocks(spec: &str, natm: usize) -> ServiceResult<Vec<PiBlock>> {
    let mut blocks = Vec::new();
    for seg in spec.split(';') {
        let seg = seg.trim();
        if seg.is_empty() {
            continue;
        }
        let (atom_spec, electrons) = match seg.split_once(':') {
            Some((a, e)) => {
                let e: f64 = e.trim().parse().map_err(|_| format!("无法解析 π 块电子数: {seg}"))?;
                (a, Some(e))
            }
            None => (seg, None),
        };
        let atoms = parse_atom_list(atom_spec.trim(), natm)?;
        if atoms.is_empty() {
            return Err(format!("π 块为空: {seg}"));
        }
        blocks.push(match electrons {
            Some(e) => PiBlock::with_electrons(atoms, e),
            None => PiBlock::new(atoms),
        });
    }
    if blocks.is_empty() {
        return Err(format!("未解析到任何 π 块: {spec}"));
    }
    Ok(blocks)
}

/// 由 `--atoms` / `--localized-atoms` 构造逐原子的 π 相互作用开关
fn pi_ks_interact(mole: &Mole, atoms: Option<&str>, localized_atoms: Option<&str>) -> ServiceResult<Vec<bool>> {
    let natm = mole.atoms().len();
    if let Some(spec) = atoms {
        let mut mask = vec![false; natm];
        for idx in parse_atom_list(spec, natm)? {
            mask[idx] = true;
        }
        Ok(mask)
    } else if let Some(spec) = localized_atoms {
        let mut mask = vec![true; natm];
        for idx in parse_atom_list(spec, natm)? {
            mask[idx] = false;
        }
        Ok(mask)
    } else {
        Ok(vec![true; natm])
    }
}

/// 追加单个 π-KS SCF 状态的收敛信息到备注
fn push_pi_ks_state_notes(report: &mut Report, name: &str, state: &PiKsResult) {
    report.notes.push(format!(
        "{name}: {}，迭代 {} 次，ΔE = {:.2e}，SCF 耗时 {:.3} s",
        if state.converged { "已收敛" } else { "未收敛" },
        state.niter,
        state.delta_eng,
        state.time_scf.as_secs_f64()
    ));
}

/// 冻结 σ 背景下的 π 电子 Kohn-Sham 自洽场（π-KS）
///
/// `interact[atm] == true` 表示该原子的 π 电子可与其他原子相互作用（离域），
/// `false` 表示定域在该原子上；同时计算该状态与全定域参考态的能量。
///
/// 定域参考采用 AO6（非正交原子块）；
/// 给定 `blocks` 时运行多块约束（`PiConstraint::Blocks`），同时输出全离域/全定域/多块能量。
pub fn pi_ks(input: &Path, func: Option<&str>, atoms: Option<&str>, localized_atoms: Option<&str>, blocks: Option<&str>, opts: &PiKsOptions) -> ServiceResult<Report> {
    let mole = super::load_mole(input)?;
    require_coefs(&mole)?;
    let xc = pi_ks_func(&mole, func)?;
    let func_name = xc.name();
    let [nela, nelb] = mole.atoms.neles;
    let is_open = nela != nelb;
    let nato_car = mole.basis().shls.nato("car");

    let mut caler = qmcal::pi_ks::PiKs::with_grid(&mole, opts.nrad, opts.lsph, xc);
    caler.screen = opts.screen;
    caler.max_mem = opts.max_mem_mb * 1024 * 1024;
    caler.tol = opts.conv;
    caler.max_iter = opts.max_iter;

    let t0 = Instant::now();

    if let Some(block_spec) = blocks {
        let natm = mole.atoms().len();
        let blocks = parse_pi_blocks(block_spec, natm)?;
        let res = caler.run_blocks(blocks)?;
        let time_total = t0.elapsed();

        let mut report = report_for(format!("冻结 σ 背景下的 π 电子 Kohn-Sham（π-KS，{func_name}）"), &mole);
        report.fields.push(Field::new("泛函", func_name));
        report.fields.push(Field::new("定域参考", "AO6（非正交原子块）"));
        report.fields.push(Field::new("波函数", if res.is_open { "开壳层（α/β 两套通道）" } else { "闭壳层" }));
        report.fields.push(Field::new("π 约化基", format!("{} / {nato_car}（笛卡尔原子轨道）", res.npi)));
        report.fields.push(Field::new("格点", format!("{} 径向 × {} 球面", opts.nrad, opts.lsph)));
        report.fields.push(Field::new(
            "π 电子数",
            if res.is_open {
                format!("{:.6}（α {:.6}，β {:.6}）", res.npi_elec, res.npi_elec_a, res.npi_elec_b)
            } else {
                format!("{:.6}", res.npi_elec)
            },
        ));

        let syms = mole.atoms().syms();
        if let PiConstraint::Blocks(blocks) = &res.blocks.constraint {
            let mut btable = Table::new(vec![Column::left("块"), Column::left("原子"), Column::left("显式电子数"), Column::left("SCF 状态")]);
            for (i, blk) in blocks.iter().enumerate() {
                let atoms_str: Vec<String> = blk.atoms.iter().map(|&a| format!("{}({})", a + 1, syms[a])).collect();
                let e_str = match blk.electrons {
                    Some(e) => format!("{e}"),
                    None => "MOCV".to_string(),
                };
                btable.push_row([(i + 1).to_string(), atoms_str.join(" "), e_str, if res.blocks.converged { "已收敛".to_string() } else { "未收敛".to_string() }]);
            }
            report.tables.push(btable);
        }

        let mut energy_table = Table::new(vec![Column::left("状态"), Column::left("说明"), Column::right("E_emb（Hartree）")]);
        energy_table.push_row(["全离域态 E(π_MO)".to_string(), "所有原子的 π 电子在 π 子空间自由离域".to_string(), format!("{:.10}", res.e_pi_mo)]);
        energy_table.push_row(["全定域态 E(π_AO)".to_string(), "所有原子间无 π 耦合".to_string(), format!("{:.10}", res.e_pi_ao)]);
        energy_table.push_row(["多块约束态 E(blocks)".to_string(), "块内离域、块间 Fock 耦合关闭".to_string(), format!("{:.10}", res.e_blocks)]);
        energy_table.push_row(["E(blocks) − E(π_MO)".to_string(), "多块相对离域参考".to_string(), format!("{:.10}", res.e_blocks_minus_mo)]);
        energy_table.push_row(["E(blocks) − E(π_AO)".to_string(), "多块相对全定域参考".to_string(), format!("{:.10}", res.e_blocks_minus_ao)]);
        report.tables.push(energy_table);

        let mut breakdown = Table::new(vec![Column::left("能量分量"), Column::left("表达式"), Column::right("离域态"), Column::right("全定域态"), Column::right("多块态")]);
        let rows = [
            ("核心部分", "Tr(D_π H) + Tr(D_π J_σ) − Σ_σ Tr(D_π^σ K_ex,σ^σ)", res.mo.e_core, res.ao.e_core, res.blocks.e_core),
            ("π-π 库仑", "½ Tr(D_π J_π)", res.mo.e_j, res.ao.e_j, res.blocks.e_j),
            ("π-π 精确交换", "−(1/2) Σ_σ Tr(D_π^σ K_ex[D_π^σ])", res.mo.e_k, res.ao.e_k, res.blocks.e_k),
            ("总密度 XC", "E_xc[ρ_π + ρ_σ]", res.mo.e_xc_tot, res.ao.e_xc_tot, res.blocks.e_xc_tot),
            ("σ 背景 XC", "E_xc[ρ_σ]", res.mo.e_xc_sigma, res.ao.e_xc_sigma, res.blocks.e_xc_sigma),
            ("嵌入 π 能量", "E_emb", res.mo.e_emb, res.ao.e_emb, res.blocks.e_emb),
        ];
        for (label, expr, v_mo, v_ao, v_blk) in rows {
            breakdown.push_row([label.to_string(), expr.to_string(), format!("{v_mo:.10}"), format!("{v_ao:.10}"), format!("{v_blk:.10}")]);
        }
        report.tables.push(breakdown);

        report.fields.push(Field::new("静态 E_emb[D_π^MO]", format!("{:>20.10} Hartree", res.e_pi_mocv)));
        let kcal = 627.509474;
        report
            .notes
            .push(format!("E(blocks) − E(π_MO) = {:.10} Hartree = {:.2} kcal/mol", res.e_blocks_minus_mo, res.e_blocks_minus_mo * kcal));
        report
            .notes
            .push(format!("E(blocks) − E(π_AO) = {:.10} Hartree = {:.2} kcal/mol", res.e_blocks_minus_ao, res.e_blocks_minus_ao * kcal));
        for (name, state) in [("全离域态", &res.mo), ("全定域态", &res.ao), ("多块约束态", &res.blocks)] {
            push_pi_ks_state_notes(&mut report, name, state);
        }
        report.notes.push(format!("总耗时（含初始化）: {:.3} s", time_total.as_secs_f64()));
        if !res.mo.converged || !res.ao.converged || !res.blocks.converged {
            report.notes.push("警告: 至少一个 SCF 未收敛，结果可能不可靠".to_string());
        }
        report.notes.push("提示: π-KS 能量为冻结 σ 背景下的 π 电子嵌入能（E_emb），不含核排斥与 σ 自能，不是分子总能量".to_string());
        return Ok(report);
    }

    let interact = pi_ks_interact(&mole, atoms, localized_atoms)?;
    let custom = atoms.is_some() || localized_atoms.is_some();
    let res = caler.run_interact(&interact)?;
    let time_total = t0.elapsed();

    let mut report = report_for(format!("冻结 σ 背景下的 π 电子 Kohn-Sham（π-KS，{func_name}）"), &mole);
    report.fields.push(Field::new("泛函", func_name));
    report.fields.push(Field::new("定域参考", "AO6（非正交原子块）"));
    report.fields.push(Field::new("波函数", if res.is_open { "开壳层（α/β 两套通道）" } else { "闭壳层" }));
    report.fields.push(Field::new("π 约化基", format!("{} / {nato_car}（笛卡尔原子轨道）", res.npi)));
    report.fields.push(Field::new("格点", format!("{} 径向 × {} 球面", opts.nrad, opts.lsph)));
    report.fields.push(Field::new(
        "π 电子数",
        if res.is_open {
            format!("{:.6}（α {:.6}，β {:.6}）", res.npi_elec, res.npi_elec_a, res.npi_elec_b)
        } else {
            format!("{:.6}", res.npi_elec)
        },
    ));

    let mo_label = if interact.iter().all(|&on| on) {
        "全离域态（全部原子相互作用）"
    } else if !interact.iter().any(|&on| on) {
        "全定域态（所有原子无原子间相互作用）"
    } else {
        "指定离域态（仅选定原子间相互作用）"
    };
    let ao_label = "全定域态（所有原子无原子间相互作用）";

    let mut energy_table = Table::new(vec![Column::left("状态"), Column::left("说明"), Column::right("E_emb（Hartree）")]);
    energy_table.push_row([mo_label.to_string(), "给定原子相互作用开关对应的 π 电子状态".to_string(), format!("{:.10}", res.e_pi_mo)]);
    energy_table.push_row([ao_label.to_string(), "π 电子定域在各自原子上，原子间无 π 耦合".to_string(), format!("{:.10}", res.e_pi_ao)]);
    energy_table.push_row(["离域能 ΔE".to_string(), "E(离域/指定状态) − E(全定域)".to_string(), format!("{:.10}", res.e_deloc)]);
    report.tables.push(energy_table);

    let mut breakdown = Table::new(vec![Column::left("能量分量"), Column::left("表达式"), Column::right("离域/指定态"), Column::right("全定域态")]);
    let rows = [
        ("核心部分", "Tr(D_π H) + Tr(D_π J_σ) − Σ_σ Tr(D_π^σ K_ex,σ^σ)", res.mo.e_core, res.ao.e_core),
        ("π-π 库仑", "½ Tr(D_π J_π)", res.mo.e_j, res.ao.e_j),
        ("π-π 精确交换", "−(1/2) Σ_σ Tr(D_π^σ K_ex[D_π^σ])", res.mo.e_k, res.ao.e_k),
        ("总密度 XC", "E_xc[ρ_π + ρ_σ]", res.mo.e_xc_tot, res.ao.e_xc_tot),
        ("σ 背景 XC", "E_xc[ρ_σ]", res.mo.e_xc_sigma, res.ao.e_xc_sigma),
        ("嵌入 π 能量", "E_emb", res.mo.e_emb, res.ao.e_emb),
    ];
    for (label, expr, v_mo, v_ao) in rows {
        breakdown.push_row([label.to_string(), expr.to_string(), format!("{v_mo:.10}"), format!("{v_ao:.10}")]);
    }
    report.tables.push(breakdown);

    report.fields.push(Field::new("静态 E_emb[D_π^MO]", format!("{:>20.10} Hartree", res.e_pi_mocv)));
    if custom {
        let syms = mole.atoms().syms();
        let deloc: Vec<String> = interact.iter().enumerate().filter(|&(_, &on)| on).map(|(i, _)| format!("{}({})", i + 1, syms[i])).collect();
        let loc: Vec<String> = interact.iter().enumerate().filter(|&(_, &on)| !on).map(|(i, _)| format!("{}({})", i + 1, syms[i])).collect();
        report.notes.push(format!("允许相互作用的原子: {}", if deloc.is_empty() { "无".to_string() } else { deloc.join(" ") }));
        report.notes.push(format!("定域原子: {}", if loc.is_empty() { "无".to_string() } else { loc.join(" ") }));
    }

    for (name, state) in [("离域/指定态", &res.mo), ("全定域态", &res.ao)] {
        push_pi_ks_state_notes(&mut report, name, state);
    }
    report.notes.push(format!("总耗时（含初始化）: {:.3} s", time_total.as_secs_f64()));
    if !res.mo.converged || !res.ao.converged {
        report.notes.push("警告: 至少一个 SCF 未收敛，结果可能不可靠".to_string());
    }
    report.notes.push("提示: π-KS 能量为冻结 σ 背景下的 π 电子嵌入能（E_emb），不含核排斥与 σ 自能，不是分子总能量".to_string());
    Ok(report)
}

/// DHMO 计算：读取 `.dmi`（局部坐标系数据），输出 `.dmo`
pub fn dhmo(input: &Path, output: Option<&Path>) -> ServiceResult<Report> {
    if ext_of(input).as_deref() != Some("dmi") {
        return Err(format!("DHMO 计算的输入必须是 .dmi 文件，收到: {}", input.display()));
    }
    let text = std::fs::read_to_string(input).map_err(|err| format!("无法读取输入文件 {}: {err}", input.display()))?;
    if !text.lines().any(|line| line.trim() == "#atos") {
        return Err(format!("{} 缺少 `#atos`（局部坐标系）数据，无法进行 DHMO 计算；请使用含 #atos 段的 .dmi 文件", input.display()));
    }
    let from_path = absolute_str(input, "输入文件")?;
    let dest = match output {
        Some(output) => Some(absolute_str(output, "输出文件")?),
        None => None,
    };
    let shown = dest.clone().unwrap_or_else(|| from_path.replace(".dmi", ".dmo"));

    qmcal::dhmo::output(&from_path, dest);

    let mut report = Report::new("DHMO 计算");
    report.fields.push(Field::new("输入", from_path));
    report.fields.push(Field::new("输出", shown));
    report.notes.push("DHMO 计算完成".to_string());
    Ok(report)
}

/// 列出全部可用基组（内置 + `basis` 目录中的文件）
pub fn basis_list() -> ServiceResult<Report> {
    let entries = rswfn_api::rsbse::basis_entries();
    if entries.is_empty() {
        return Err("没有可用的基组".to_string());
    }

    let mut table = Table::new(vec![Column::left("基组名"), Column::left("来源")]);
    for entry in &entries {
        let source = match (entry.builtin, entry.file.is_some()) {
            (true, true) => "内置 + 文件",
            (true, false) => "内置",
            (false, true) => "文件",
            (false, false) => "",
        };
        table.push_row([entry.name.clone(), source.to_string()]);
    }

    let mut report = Report::new(format!("可用基组（{} 个）", entries.len()))
        .field("基组目录", rswfn_api::rsbse::basis_dir().display().to_string())
        .table(table);
    report = report.note("`basis` 目录下的 .txt 优先于内置基组；`-b` 也可直接指定基组文件路径");
    Ok(report.note("用法: 在 qmcal hf / dft / lks 中用 -b <基组名|基组文件> 指定；不指定则用输入文件自带的基组"))
}

/// 列出全部交换相关泛函（常用 DFT 泛函，全部来自外部 rsxcs）
pub fn func_list() -> ServiceResult<Report> {
    let infos = rsxcs::func_infos();
    let mut report = Report::new(format!("支持的交换相关泛函（{} 个常用 DFT 泛函，全部来自外部 rsxcs）", infos.len()));

    let mut table = Table::new(vec![Column::left("名称"), Column::left("家族"), Column::left("精确交换"), Column::left("说明")]);
    for info in &infos {
        let exact = if !info.hybrid {
            "-".to_string()
        } else if info.range_separated {
            format!("α={:.3}, β={:.3}, ω={:.4}", info.cam_alpha, info.cam_beta, info.cam_omega)
        } else {
            format!("{:.3}", info.exact_x)
        };
        let note = if info.range_separated {
            "range-separated 杂化（仅 XC 部分，不含经验色散）"
        } else if info.needs_tau {
            if info.hybrid { "meta-GGA 杂化，需要 τ" } else { "meta-GGA 纯泛函，需要 τ" }
        } else if info.hybrid {
            "全局杂化"
        } else {
            "半局域泛函"
        };
        table.push_row([info.name.to_string(), info.family.to_string(), exact, note.to_string()]);
    }
    report.tables.push(table);

    report.notes.push("名称不区分大小写与连字符/下划线（如 m06l、M06-2X、wb97x-d 均可）；不接受 libxc 短名".to_string());
    report.notes.push("wB97XD 精确交换为 (α+β)K_full + (−β)K_erf(ω)；能量不含经验色散项".to_string());
    report
        .notes
        .push("用法: rswfn qmcal dft -i <文件> -f <泛函名>（默认 b3lyp；hf 仅用于能量分解，HF SCF 请用 `qmcal hf`）".to_string());
    Ok(report)
}
