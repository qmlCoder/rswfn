use std::process::Command;

#[test]
fn interaction_reports_total_and_optional_channels() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../moles/C2H4.out");
    let run = |extra: &[&str]| Command::new(env!("CARGO_BIN_EXE_rswfn")).args(["--json", "bondprop", "interaction", "1", "4", path]).args(extra).output().unwrap();
    let report = |args: &[&str]| {
        let out = run(args);
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        json["tables"].as_array().unwrap().clone()
    };
    let plain = report(&[]);
    let split = report(&["--func", "b3lyp", "--decom"]);
    assert_eq!(plain.len(), 1);
    assert_eq!(split.len(), 3);
    for tables in [&plain, &split] {
        let total: f64 = tables[0]["rows"][5][1].as_str().unwrap().parse().unwrap();
        assert!((total + 0.508327445001).abs() < 1e-9);
    }
    for table in &split[1..] {
        assert_eq!(table["rows"].as_array().unwrap().len(), 4);
        assert_eq!(table["rows"][1][0], "π");
    }
    assert!(!run(&["--func", "not-a-functional"]).status.success());
}

#[test]
fn radical_anion_uses_ub3lyp_from_fch() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../moles/C6H6_N.fch");
    let out = Command::new(env!("CARGO_BIN_EXE_rswfn")).args(["--json", "bondprop", "interaction", "1", "2", path, "--decom"]).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(doc["notes"].as_array().unwrap().iter().any(|note| note.as_str().unwrap().contains("22/21")));
    let value = |table: usize, row: usize, col: usize| doc["tables"][table]["rows"][row][col].as_str().unwrap().parse::<f64>().unwrap();
    assert!((value(0, 5, 1) + 0.452122307468).abs() < 1e-9);
    assert!((value(0, 4, 1) + 0.100811295594).abs() < 1e-9);
    assert!((value(1, 1, 5) + 0.116918379854).abs() < 1e-9);
}

#[test]
fn becke_interaction_reports_channels_and_supports_open_shell() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../moles/C2H4.out");
    let out = Command::new(env!("CARGO_BIN_EXE_rswfn"))
        .args(["--json", "bondprop", "interaction", "1", "4", path, "--func", "b3lyp", "--method", "becke", "--decom"])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let tables = doc["tables"].as_array().unwrap();
    assert_eq!(tables.len(), 3);
    let value = |table: usize, row: usize, col: usize| tables[table]["rows"][row][col].as_str().unwrap().parse::<f64>().unwrap();
    // Becke 110×1454 未裁剪网格的 C2H4 回归，单位 Hartree。
    assert!((value(0, 5, 1) + 2.488398214357).abs() < 2e-7);
    assert!((value(1, 0, 5) + 1.558424055484).abs() < 2e-7);
    assert!((value(1, 1, 5) + 0.929160966298).abs() < 2e-7);
    assert!((value(1, 2, 5) + 0.000813192575).abs() < 2e-7);
    assert!(value(1, 3, 5).abs() < 1e-12);
    assert!(doc["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("Becke")));
    // 开壳层波函数按自旋分辨的占据轨道投影计算，并输出同自旋交换与闭合的通道能。
    let radical = concat!(env!("CARGO_MANIFEST_DIR"), "/../moles/C6H6_N.fch");
    let open = Command::new(env!("CARGO_BIN_EXE_rswfn"))
        .args(["--json", "bondprop", "interaction", "1", "2", radical, "--method", "becke", "--decom"])
        .output()
        .unwrap();
    assert!(open.status.success(), "{}", String::from_utf8_lossy(&open.stderr));
    let doc: serde_json::Value = serde_json::from_slice(&open.stdout).unwrap();
    let tables = doc["tables"].as_array().unwrap();
    assert_eq!(tables.len(), 3);
    let value = |table: usize, row: usize, col: usize| tables[table]["rows"][row][col].as_str().unwrap().parse::<f64>().unwrap();
    let total = value(0, 5, 1);
    let sum: f64 = (0..4).map(|g| value(1, g, 5)).sum();
    assert!((sum - total).abs() < 1e-5, "{sum} != {total}");
    assert!(value(0, 4, 1).abs() > 1e-3);
    assert!(doc["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("22/21")));
}
