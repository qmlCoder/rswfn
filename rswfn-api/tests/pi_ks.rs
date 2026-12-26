use rswfn_api::base::{Atoms, Basis, Mole};
use rswfn_api::props::moleprop::energy;
use rswfn_api::qmcal::pi_ks::{PiBlock, PiConstraint, PiKs};
use rswfn_api::rsxcs::XcFunc;

/// 乙烯（C2H4，B3LYP/6-31G(d)）的冻结 σ 背景 π-KS 离域能
///
/// 验证：
/// 1. 静态 `E_emb[D_π^MO]` 与现有 `pi_mocv()` 一致；
/// 2. 离域 / 局域两个嵌入 π-SCF 都收敛；
/// 3. 离域能 `E(π_MO) − E(π_AO) ≤ 0`（离域稳定化）。
#[test]
fn test_pi_ks_c2h4() {
    let mole = Mole::from_file("../moles/C2H4.out");
    let func = XcFunc::B3LYP;

    let parts = energy::Calculator::with_func(&mole, func).pi_mocv_parts().expect("MOCV π 能量分解失败");
    let res = PiKs::with_grid(&mole, 100, 74, func).run().expect("π-KS 计算失败");

    println!(
        "npi={} npi_elec={:.6} e_pi_mocv={:.8} (pi_mocv={:.8}) e_pi_mo={:.8} e_pi_ao={:.8} e_deloc={:.8}",
        res.npi,
        res.npi_elec,
        res.e_pi_mocv,
        parts.pi(),
        res.e_pi_mo,
        res.e_pi_ao,
        res.e_deloc
    );

    assert!(res.mo.converged, "离域 π-SCF 未收敛（迭代 {} 次）", res.mo.niter);
    assert!(res.ao.converged, "局域 π-SCF 未收敛（迭代 {} 次）", res.ao.niter);
    assert!((res.e_pi_mocv - parts.pi()).abs() < 1.0e-6, "静态嵌入能量与 pi_mocv 不一致: {} vs {}", res.e_pi_mocv, parts.pi());
    assert!(res.e_deloc <= 1.0e-8, "离域能应为非正（离域更稳定），实际 {}", res.e_deloc);
}

/// 开壳层（C6H6^−，UB3LYP/6-31G(d)）的冻结 σ 背景 π-KS
///
/// 验证开壳层的 MOCV α/β 拆分、σ 背景与两个嵌入 π-SCF 都能正常工作。
#[test]
fn test_pi_ks_c6h6_anion_open_shell() {
    let mole = Mole::from_file("../moles/C6H6_N.fch");
    assert_eq!(mole.atoms.neles, [22, 21]);

    let res = PiKs::with_grid(&mole, 40, 50, XcFunc::B3LYP).run().expect("开壳层 π-KS 计算失败");
    println!(
        "open: npi={} npi_elec={:.6} (a={:.6}, b={:.6}) e_pi_mocv={:.8} e_pi_mo={:.8} e_pi_ao={:.8} e_deloc={:.8}",
        res.npi, res.npi_elec, res.npi_elec_a, res.npi_elec_b, res.e_pi_mocv, res.e_pi_mo, res.e_pi_ao, res.e_deloc
    );

    assert!(res.is_open, "C6H6^- 应识别为开壳层");
    assert!(res.mo.converged, "开壳层离域 π-SCF 未收敛（迭代 {} 次）", res.mo.niter);
    assert!(res.ao.converged, "开壳层局域 π-SCF 未收敛（迭代 {} 次）", res.ao.niter);
    assert!(res.npi > 0);
    assert!(res.npi_elec > 0.0 && res.npi_elec_a > 0.0 && res.npi_elec_b > 0.0);
    assert!(res.npi_elec_a > res.npi_elec_b, "苯负离子 α π 电子数应多于 β: {:.6} vs {:.6}", res.npi_elec_a, res.npi_elec_b);
    assert!(res.e_deloc <= 1.0e-8, "离域能应为非正，实际 {}", res.e_deloc);
}

/// 按原子指定 π 电子是否与其他原子相互作用的约束
///
/// 验证：
/// 1. 全 `true` 与全离域 `Free` 等价、全 `false` 与全定域 `Atomic` 等价；
/// 2. 仅一个原子允许相互作用时，没有原子对能耦合，应退化为全定域；
/// 3. 开关长度与原子数不一致时报错。
#[test]
fn test_pi_ks_selective_c2h4() {
    let mole = Mole::from_file("../moles/C2H4.out");
    let func = XcFunc::B3LYP;
    let natm = mole.atoms.len();
    let caler = PiKs::with_grid(&mole, 40, 50, func);

    let free = caler.run().expect("π-KS 计算失败");
    let all_on = caler.run_interact(&vec![true; natm]).expect("全离域开关计算失败");
    assert!((all_on.e_pi_mo - free.e_pi_mo).abs() < 1.0e-8, "全 true 应与全离域一致: {} vs {}", all_on.e_pi_mo, free.e_pi_mo);
    assert!((all_on.e_pi_ao - free.e_pi_ao).abs() < 1.0e-8, "全定域参考应一致: {} vs {}", all_on.e_pi_ao, free.e_pi_ao);
    assert!(matches!(all_on.mo.constraint, PiConstraint::Free));

    let all_off = caler.run_interact(&vec![false; natm]).expect("全定域开关计算失败");
    assert!((all_off.e_pi_mo - free.e_pi_ao).abs() < 1.0e-8, "全 false 应与全定域一致: {} vs {}", all_off.e_pi_mo, free.e_pi_ao);
    assert!(matches!(all_off.mo.constraint, PiConstraint::Atomic));

    // 只让 1 个原子允许相互作用：不存在两个可耦合的原子，退化为全定域
    let mut one = vec![false; natm];
    one[0] = true;
    let partial = caler.run_interact(&one).expect("部分原子约束计算失败");
    assert!(partial.mo.converged && partial.ao.converged);
    assert!(matches!(partial.mo.constraint, PiConstraint::Selective(_)));
    println!("selective partial: e_pi_mo={:.8} (atomic={:.8}) e_deloc={:.8}", partial.e_pi_mo, free.e_pi_ao, partial.e_deloc);
    assert!((partial.e_pi_mo - free.e_pi_ao).abs() < 1.0e-5, "单个原子允许相互作用应退化为全定域: {} vs {}", partial.e_pi_mo, free.e_pi_ao);

    let err = match caler.run_interact(&vec![true; natm - 1]) {
        Ok(_) => panic!("开关长度与原子数不一致时应报错"),
        Err(err) => err,
    };
    assert!(err.contains("不一致"), "错误信息应提示长度不一致: {err}");
}

/// 苯（C6H6，B3LYP/6-31G(d)）的 AO6 参考与 Kekulé 多块约束
///
/// 验证：
/// 1. AO6 的 `E(π_MO)`、`E(π_AO)` 与参考报告一致量级（E_AO ≈ -6.23 Ha）；
/// 2. 三个 Kekulé 双键块（每块 2e）的 `E(blocks) − E(π_MO)` 约为 +21.7 kcal/mol；
/// 3. 显式块电子总数与 MOCV π 电子总数不一致时报错。
#[test]
fn test_pi_ks_c6h6_ao6_kekule() {
    let mole = Mole::from_file("../moles/C6H6.fch");
    let func = XcFunc::B3LYP;

    let ao6 = PiKs::with_grid(&mole, 100, 74, func);
    let res = ao6.run().expect("AO6 π-KS 计算失败");
    println!("C6H6 AO6: npi={} npi_elec={:.6} e_mo={:.8} e_ao={:.8} e_deloc={:.8}", res.npi, res.npi_elec, res.e_pi_mo, res.e_pi_ao, res.e_deloc);
    assert!(res.mo.converged && res.ao.converged);
    assert!(res.e_deloc <= 1.0e-8, "离域能应为非正: {}", res.e_deloc);

    let blocks = vec![PiBlock::with_electrons(vec![0, 1], 2.0), PiBlock::with_electrons(vec![2, 3], 2.0), PiBlock::with_electrons(vec![4, 5], 2.0)];
    let res_blk = ao6.run_blocks(blocks).expect("Kekulé 多块计算失败");
    let diff_kcal = res_blk.e_blocks_minus_mo * 627.509474;
    println!(
        "C6H6 Kekulé: e_mo={:.8} e_ao={:.8} e_blocks={:.8} blocks-mo={:.8} Ha ({:.2} kcal/mol)",
        res_blk.e_pi_mo, res_blk.e_pi_ao, res_blk.e_blocks, res_blk.e_blocks_minus_mo, diff_kcal
    );
    assert!(res_blk.blocks.converged);
    assert!((res_blk.e_pi_mo - res.e_pi_mo).abs() < 1.0e-6);
    assert!((res_blk.e_pi_ao - res.e_pi_ao).abs() < 1.0e-6);
    assert!((diff_kcal - 21.7).abs() < 1.5, "Kekulé−MO 应约为 +21.7 kcal/mol，实际 {:.2}", diff_kcal);

    let bad = vec![PiBlock::with_electrons(vec![0, 1], 2.0), PiBlock::with_electrons(vec![2, 3], 2.0), PiBlock::with_electrons(vec![4, 5], 1.0)];
    let err = match ao6.run_blocks(bad) {
        Ok(_) => panic!("显式块电子总数与 MOCV π 电子总数不一致时应报错"),
        Err(err) => err,
    };
    assert!(err.contains("不一致"), "错误信息应提示电子数不一致: {err}");
}

/// 芯层 p 壳层识别：S 在 6-31G(d) 中应恰好标记最紧的 1 个 p 壳层（2p），
/// 且对 ECP 原子（有效核电荷明显小于核电荷）不标记。
#[test]
fn test_core_p_shell_mask_sulfur() {
    let atoms = Atoms::new(&vec![16], &vec![[0.0; 3]], &vec![16.0]);
    let basis = Basis::from_name("6-31G(d)", &atoms, "car").expect("加载 6-31G(d) 硫基组失败");
    let mole = Mole::new(atoms, Some(basis), None);
    let mask = mole.core_p_shell_mask();
    let shls = &mole.basis().shls;
    let marked: Vec<usize> = mask.iter().enumerate().filter(|&(_, &m)| m).map(|(i, _)| i).collect();
    assert_eq!(marked.len(), 1, "S 应只标记 1 个芯层 p 壳层，实际 {marked:?}");
    let shl = shls.get(marked[0]);
    assert_eq!(shl.ang, 1, "标记的应为 p 壳层");
    let alp_max = shl.alps.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    assert!(alp_max > 50.0, "芯层 2p 壳层应很紧，实际最大指数 {alp_max}");

    // 有明显 ECP（crg 明显小于核电荷）时不标记
    let ecp_atoms = Atoms::new(&vec![16], &vec![[0.0; 3]], &vec![6.0]);
    let ecp_basis = Basis::from_name("6-31G(d)", &ecp_atoms, "car").expect("加载硫基组失败");
    let ecp_mole = Mole::new(ecp_atoms, Some(ecp_basis), None);
    assert!(ecp_mole.core_p_shell_mask().iter().all(|&m| !m), "ECP 原子不应被标记芯层 p");
}
