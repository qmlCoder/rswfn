use rswfn_api::base::Mole;
use rswfn_api::props::moleprop::energy;
use rswfn_api::qmcal::pi_ks::{PiConstraint, PiKs};
use rswfn_api::rsxcs::XcFunc;

/// 乙烯（C2H4，B3LYP/6-31G(d)）的冻结 σ 背景 π-KS 离域能
///
/// 验证：
/// 1. 静态 `E_emb[D_π^MO]` 与现有 `pi_mocv()` 一致；
/// 2. 离域 / 局域两个嵌入 π-SCF 都收敛；
/// 3. 离域能 `E(π_MO) − E(π_AO) ≤ 0`（离域稳定化）。
#[test]
fn test_pi_ks_c2h4() {
    let mole = Mole::from_file("moles/C2H4.out");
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
    let mole = Mole::from_file("moles/C6H6_N.fch");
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
    let mole = Mole::from_file("moles/C2H4.out");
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
