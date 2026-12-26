use rswfn_api::base::Mole;
use rswfn_api::props::moleprop::aromacity;

/// 苯环的 PISD（环内 π 键级总体标准差）：理想对称苯环的 6 条环 π 键级相等，PISD≈0；
/// 非法环输入（非简单环 / 越界 / 重复原子）应返回错误；无指定环时返回全分子非氢键统计。
#[test]
fn test_pisd_benzene() {
    let mole = Mole::from_file("../moles/C6H6.fch");
    let rings = mole.rings();
    assert_eq!(rings.len(), 1, "苯应检测到 1 个环");
    let caler = aromacity::Calculator::new(&mole);

    let vals = caler.PISD(Some(&rings), "pocv").expect("苯环 PISD 计算失败");
    assert_eq!(vals.len(), 1);
    println!("benzene PISD = {:.10}", vals[0]);
    assert!(vals[0].abs() < 1.0e-6, "苯环 π 键级均匀，PISD 应接近 0: {}", vals[0]);

    let vals_mocv = caler.PISD(Some(&rings), "mocv").expect("苯环 MOCV PISD 计算失败");
    println!("benzene MOCV PISD = {:.10}", vals_mocv[0]);
    assert_eq!(vals_mocv.len(), 1);
    assert!(vals_mocv[0].is_finite() && vals_mocv[0] >= 0.0);

    let all = caler.PISD(None, "pocv").expect("全分子非氢键统计失败");
    assert_eq!(all.len(), 1);
    assert!(all[0].is_finite() && all[0] >= 0.0);

    let err = match caler.PISD(Some(&rings), "bogus") {
        Ok(_) => panic!("未知方法应报错"),
        Err(err) => err,
    };
    assert!(err.contains("未知的轨道改造方法"), "错误信息应提示未知方法: {err}");

    let err = match caler.PISD(Some(&vec![vec![0, 1, 2]]), "pocv") {
        Ok(_) => panic!("非简单环应报错"),
        Err(err) => err,
    };
    assert!(err.contains("简单环"), "错误信息应提示非简单环: {err}");

    let err = match caler.PISD(Some(&vec![vec![0, 1, 99]]), "pocv") {
        Ok(_) => panic!("越界原子应报错"),
        Err(err) => err,
    };
    assert!(err.contains("越界"), "错误信息应提示原子越界: {err}");

    let err = match caler.PISD(Some(&vec![vec![0, 0, 1]]), "pocv") {
        Ok(_) => panic!("重复原子应报错"),
        Err(err) => err,
    };
    assert!(err.contains("重复"), "错误信息应提示重复原子: {err}");
}

/// 苯酚环（取代基破坏均匀性）：PISD 应大于 0，量级与环键级涨落相符。
#[test]
fn test_pisd_phenol() {
    let mole = Mole::from_file("../moles/phenol.fch");
    let rings = mole.rings();
    assert!(!rings.is_empty(), "苯酚应检测到环");
    let caler = aromacity::Calculator::new(&mole);
    let vals = caler.PISD(Some(&rings), "pocv").expect("苯酚 PISD 计算失败");
    assert_eq!(vals.len(), rings.len());
    println!("phenol POCV PISD = {:.10}", vals[0]);
    assert!(vals.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(vals[0] > 0.0 && vals[0] < 0.1, "苯酚 PISD 应为小正数: {}", vals[0]);

    let vals_mocv = caler.PISD(Some(&rings), "mocv").expect("苯酚 MOCV PISD 计算失败");
    println!("phenol MOCV PISD = {:.10}", vals_mocv[0]);
    assert!(vals_mocv[0].is_finite() && vals_mocv[0] > 0.0);
}
