use std::process::Command;

#[test]
fn interaction_reports_total_and_optional_channels() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../rswfn-api/moles/C2H4.out");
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
