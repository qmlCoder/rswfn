//! 键属性分析任务。

use ndarray::Array2;

use crate::cli::report::{Column, Report, Table};
use rswfn_api::base::Mole;
use rswfn_api::props::bondprop;

use super::{ServiceResult, check_atom, parse_func, report_for, require_coefs};

/// 键级表：只保留 |键级| > 0.01 的原子对
fn bond_order_table(mole: &Mole, omat: &Array2<f64>) -> Table {
    let syms = mole.atoms().syms();
    let natm = mole.atoms().len();
    let mut table = Table::new(vec![Column::left("原子对"), Column::right("序号"), Column::right("键级")]);
    for i in 0..natm {
        for j in (i + 1)..natm {
            let order = omat[(i, j)];
            if order.abs() > 0.01 {
                let pair = format!("{}-{}", syms[i], syms[j]);
                table.push_row(vec![pair, format!("{}-{}", i + 1, j + 1), format!("{order:.6}")]);
            }
        }
    }
    table
}

fn bond_order_report(mole: &Mole, omat: &Array2<f64>, title: &str) -> Report {
    let mut report = report_for(title, mole);
    report.tables.push(bond_order_table(mole, omat));
    report.notes.push("仅显示 |键级| > 0.01 的原子对".to_string());
    report
}

/// 校验原子对（1 基，且不能是同一个原子）
fn check_pair(mole: &Mole, atm1: usize, atm2: usize) -> ServiceResult<()> {
    check_atom(mole, atm1)?;
    check_atom(mole, atm2)?;
    if atm1 == atm2 {
        return Err("需要两个不同的原子".to_string());
    }
    Ok(())
}

/// Mayer 键级
pub fn mayer(mole: &Mole) -> ServiceResult<Report> {
    require_coefs(mole)?;
    let caler = bondprop::order::Calculator::new(mole);
    let omat = caler.mayer();
    Ok(bond_order_report(mole, &omat, "Mayer 键级分析"))
}

/// Wiberg 键级
pub fn wiberg(mole: &Mole) -> ServiceResult<Report> {
    require_coefs(mole)?;
    let caler = bondprop::order::Calculator::new(mole);
    let omat = caler.wiberg();
    Ok(bond_order_report(mole, &omat, "Wiberg 键级分析"))
}

/// 指定分子轨道对键级的贡献
pub fn order_obt(mole: &Mole, obt: usize, otype: &str) -> ServiceResult<Report> {
    require_coefs(mole)?;
    let nobt = mole.coefs().obt_occs.len();
    if obt == 0 || obt > nobt {
        return Err(format!("轨道序号越界: {obt}（共 {nobt} 个轨道，序号从 1 开始）"));
    }
    let caler = bondprop::order::Calculator::new(mole);
    let omat = caler.order_obt(otype, obt - 1);
    Ok(bond_order_report(mole, &omat, &format!("分子轨道 {obt} 对{otype}键级的贡献")))
}

/// π 键级（POCV / MOCV）
pub fn pi_order(mole: &Mole, method: &str, otype: &str) -> ServiceResult<Report> {
    require_coefs(mole)?;
    let caler = bondprop::order::Calculator::new(mole);
    let omat = match method {
        "pocv" => caler.pi_pocv(otype)?.1,
        "mocv" => caler.pi_mocv(otype).2,
        other => return Err(format!("未知的轨道改造方法: {other}（可用: pocv | mocv）")),
    };
    Ok(bond_order_report(mole, &omat, &format!("π键级分析（{}，{otype}）", method.to_uppercase())))
}

/// 键级分解为 σ、π、δ、φ
///
/// 只对这两个原子做 σ/π/δ/φ 投影，其余原子的轨道系数保持不变。
pub fn decom(mole: &Mole, atm1: usize, atm2: usize) -> ServiceResult<Report> {
    require_coefs(mole)?;
    check_pair(mole, atm1, atm2)?;
    let caler = bondprop::order::Calculator::new(mole);
    let vals = caler.decom(atm1 - 1, atm2 - 1, "mayer");
    let syms = mole.atoms().syms();

    let mut report = report_for(format!("Mayer 键级分解: 原子{}({}) - 原子{}({})", atm1, syms[atm1 - 1], atm2, syms[atm2 - 1]), mole);
    let mut table = Table::new(vec![Column::left("分量"), Column::right("键级")]);
    for (name, value) in ["σ键级", "π键级", "δ键级", "φ键级"].iter().zip(vals) {
        table.push_row(vec![name.to_string(), format!("{value:.6}")]);
    }
    report.tables.push(table);
    Ok(report)
}

/// 冻结原子对的三项差，非原有的密度扣除键能。`method` 选择 Mulliken 或 Becke。
pub fn interaction(mole: &Mole, atm1: usize, atm2: usize, decom: bool, func: Option<&str>, method: &str) -> ServiceResult<Report> {
    const KCAL: f64 = 627.5094740631;
    const LABELS: [&str; 4] = ["σ", "π", "δ", "φ"];
    require_coefs(mole)?;
    check_pair(mole, atm1, atm2)?;
    let calc = match parse_func(func)? {
        Some(f) => bondprop::energy::Calculator::with_func(mole, f),
        None => bondprop::energy::Calculator::new(mole),
    };
    let (a, b) = (atm1 - 1, atm2 - 1);
    let syms = mole.atoms().syms();
    let (label, parts, e) = match method {
        "mulliken" => {
            let parts = decom.then(|| calc.bond_interaction_energy_decom(a, b)).transpose()?;
            let e = match &parts {
                Some(p) => p.energy,
                None => calc.bond_interaction_energy(a, b)?,
            };
            ("Mulliken", parts, e)
        }
        "becke" => {
            let parts = decom.then(|| calc.bond_interaction_energy_becke_decom(a, b)).transpose()?;
            let e = match &parts {
                Some(p) => p.energy,
                None => calc.bond_interaction_energy_becke(a, b)?,
            };
            ("Becke", parts, e)
        }
        other => return Err(format!("未知的键相互作用分区方法: {other}（可用: mulliken | becke）")),
    };
    let mut report = report_for(format!("{label} 键相互作用能: {atm1}({}) - {atm2}({})", syms[a], syms[b]), mole);
    let mut terms = Table::new(vec![Column::left("项目"), Column::right("Hartree"), Column::right("kcal/mol")]);
    for (name, value) in [
        ("核排斥", e.nuclear),
        ("A电子-B核", e.electrons_a_nucleus_b),
        ("B电子-A核", e.electrons_b_nucleus_a),
        ("库仑", e.coulomb),
        ("精确交换", e.exchange),
        ("M", e.total()),
    ] {
        terms.push_row([name.to_string(), format!("{value:.12}"), format!("{:.8}", value * KCAL)]);
    }
    report.tables.push(terms);
    report.notes.push("M = E(A+B) − E(A) − E(B)；冻结母体密度，负值表示稳定化，不是解离能。".into());
    if method == "becke" {
        report.notes.push("Becke 加权占据空间投影：使用未裁剪 Becke 网格 110 × 1454，当前仅支持闭壳层双占据轨道。".into());
        if decom {
            report.notes.push("σ/π/δ/φ 是 P 原子密度再叠加沿键轴局域 AO 单指标投影的复合约定；无 f 壳层时 φ 为零。".into());
        }
    } else if mole.coefs().obt_occs.contains(&1.) {
        let [na, nb] = mole.atoms().neles;
        report.notes.push(format!("母体 α/β 电子数：{na}/{nb}。静电和布居取总密度，精确交换仅计同自旋。"));
    }
    if let Some(p) = parts {
        let totals = p.components();
        let exchange = p.exchange_components();
        let mut channels = Table::new(vec![
            Column::left("通道"),
            Column::right("A电子数"),
            Column::right("B电子数"),
            Column::right("静电(Ha)"),
            Column::right("交换(Ha)"),
            Column::right("合计(Ha)"),
            Column::right("kcal/mol"),
        ]);
        let mut cols = vec![Column::left("A/B (Ha)")];
        cols.extend(LABELS.map(Column::right));
        let mut matrix = Table::new(cols);
        for (i, label) in LABELS.iter().enumerate() {
            channels.push_row([
                label.to_string(),
                format!("{:.9}", p.population_a[i]),
                format!("{:.9}", p.population_b[i]),
                format!("{:.12}", totals[i] - exchange[i]),
                format!("{:.12}", exchange[i]),
                format!("{:.12}", totals[i]),
                format!("{:.8}", totals[i] * KCAL),
            ]);
            let mut row = vec![label.to_string()];
            row.extend(p.matrix[i].map(|cell| format!("{:.12}", cell.total())));
            matrix.push_row(row);
        }
        report.tables.extend([channels, matrix]);
        report = report.field("分量和 − M (Ha)", format!("{:.3e}", p.closure_error()));
        report.notes.push("核电荷按本端布居比例分摊；矩阵行为 A、列为 B，各分量取行和与列和的平均。".into());
    }
    Ok(report)
}

/// 键能（以及可选的 σ/π/δ/φ 键能分解）
///
/// `decom` 为真时改用 `bond_energy_decom`，按 MOCV 局部坐标系分别保留
/// σ/π/δ/φ 类型的原子轨道再计算键能。
/// `func` 为显式泛函（如 `hf`、`b3lyp`）；为 `None` 时从文件头读取。
pub fn bond_energy(mole: &Mole, atm1: usize, atm2: usize, decom: bool, func: Option<&str>) -> ServiceResult<Report> {
    require_coefs(mole)?;
    check_atom(mole, atm1)?;
    check_atom(mole, atm2)?;
    if atm1 == atm2 {
        return Err("需要两个不同的原子".to_string());
    }
    let func = parse_func(func)?;
    let caler = match func {
        Some(func) => bondprop::energy::Calculator::with_func(mole, func),
        None => bondprop::energy::Calculator::new(mole),
    };
    let syms = mole.atoms().syms();
    let title = format!("键能量分解: 原子{}({}) - 原子{}({})（单位: Hartree）", atm1, syms[atm1 - 1], atm2, syms[atm2 - 1]);
    let mut report = report_for(title, mole);
    if decom {
        let (e_sigma, e_pi, e_delta, e_phi) = caler.bond_energy_decom(atm1 - 1, atm2 - 1)?;
        let vals = [e_sigma, e_pi, e_delta, e_phi];
        let mut table = Table::new(vec![Column::left("分量"), Column::right("键能")]);
        for (name, value) in ["σ键能", "π键能", "δ键能", "φ键能"].iter().zip(vals) {
            table.push_row(vec![name.to_string(), format!("{value:.10}")]);
        }
        report.tables.push(table);
        report.notes.push("按 MOCV 局部坐标系分解：分别保留 σ/π/δ/φ 类型的原子轨道再计算键能".to_string());
        return Ok(report);
    }
    let e = caler.bond_energy(atm1 - 1, atm2 - 1)?;
    let mut table = Table::new(vec![Column::left("项目"), Column::left("表达式"), Column::right("数值")]);
    table.push_row(vec!["键能".to_string(), "E_bond".to_string(), format!("{e:.10}")]);
    report.tables.push(table);
    report.notes.push("E_bond = E(ρ) + E(ρ-ρ_A-ρ_B) − E(ρ-ρ_A) − E(ρ-ρ_B)".to_string());
    Ok(report)
}
