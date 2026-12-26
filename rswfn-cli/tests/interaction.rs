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
