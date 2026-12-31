//! Becke 加权占据空间投影键相互作用能的独立测试。
use ndarray::Array2;
use rswfn_api::base::{Atoms, Basis, Coefs, Mole, Shl};
use rswfn_api::datas::btrans;
use rswfn_api::props::bondprop::energy::Calculator;
use rswfn_api::rsint::RsInt;
use rswfn_api::rsxcs::XcFunc;

fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-9, "{x} != {y}");
}

fn loose(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() < tol, "{x} != {y} (tol {tol})");
}

// 与 Mulliken 测试相同的 H2 s 模型；不依赖外部波函数文件。
fn h2_s() -> Mole {
    let atoms = Atoms::new(&vec![1, 1], &vec![[0., 0., 0.], [0., 0., 1.4]], &vec![1., 1.]);
    let sh = (0..2).map(|a| Shl::new(a, 0, 0, "car".into(), vec![1.], vec![1.])).collect();
    let mut m = Mole::new(atoms, Some(Basis::new(sh, None)), None);
    let s = RsInt::new(&m).smat("raw");
    let c = Array2::from_elem((2, 1), s.sum().sqrt().recip());
    let ao = m.basis().atos();
    m.coefs = Some(Coefs::new(ao.atms("raw"), ao.shls("raw"), ao.syms("raw"), vec![0.], vec![2.], c));
    m
}

#[test]
fn h2_s_becke_total_matches_sigma_and_closes() {
    let m = h2_s();
    let calc = Calculator::with_func(&m, XcFunc::HF);
    // 小网格只用于语义/闭合验证；主默认网格另有乙烯回归。
    let p = calc.bond_interaction_energy_becke_decom_with_grid(0, 1, 24, 110).unwrap();
    let energy = calc.bond_interaction_energy_becke_with_grid(0, 1, 24, 110).unwrap();
    loose(p.energy.total(), energy.total(), 1e-10);
    assert!(p.closure_error().abs() < 1e-10);
    assert!(p.components()[0].abs() > 1e-5);
    assert!(p.components()[1..].iter().all(|x| x.abs() < 1e-10));
    assert!(p.population_a[0] > 0.0 && p.population_b[0] > 0.0);
    // A/B 交换：能量不变、矩阵转置。
    let q = calc.bond_interaction_energy_becke_decom_with_grid(1, 0, 24, 110).unwrap();
    close(p.energy.total(), q.energy.total());
    for i in 0..4 {
        close(p.components()[i], q.components()[i]);
        close(p.population_a[i], q.population_b[i]);
        for j in 0..4 {
            close(p.matrix[i][j].total(), q.matrix[j][i].total());
        }
    }
}

#[test]
fn f_phi_channel_is_nonzero_for_sph_and_car_becke() {
    // 两端均只有一个 F+3（m=±3）占据轨道的模型：φ 应保留全部电子与能量。
    let evaluate = |form: &str| {
        let atoms = Atoms::new(&vec![1, 1], &vec![[0., 0., 0.], [0., 0., 1.4]], &vec![1., 1.]);
        let sh = (0..2).map(|a| Shl::new(a, 0, 3, form.into(), vec![1.], vec![1.])).collect();
        let mut m = Mole::new(atoms, Some(Basis::new(sh, None)), None);
        let ao = m.basis().atos();
        let n = ao.len("raw") / 2;
        let mut c = Array2::from_shape_fn((2 * n, 1), |(i, _)| match form {
            "sph" => (i % n == 5) as u8 as f64,
            _ => btrans::FMAT[[i % n, 5]],
        });
        let s = RsInt::new(&m).smat("raw");
        let norm = c.t().dot(&s).dot(&c)[[0, 0]].sqrt();
        c.mapv_inplace(|x| x / norm);
        m.coefs = Some(Coefs::new(ao.atms("raw"), ao.shls("raw"), ao.syms("raw"), vec![0.], vec![2.], c));
        Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy_becke_decom_with_grid(0, 1, 24, 110).unwrap()
    };
    let p = evaluate("sph");
    let q = evaluate("car");
    for r in [&p, &q] {
        assert!(r.closure_error().abs() < 1e-10);
        assert!(r.components()[3].abs() > 1e-5, "phi={}", r.components()[3]);
        assert!(r.components()[..3].iter().all(|x| x.abs() < 1e-10), "non-phi={:?}", r.components());
        loose(r.population_a[3], 1.0, 1e-5);
        loose(r.population_b[3], 1.0, 1e-5);
    }
    loose(p.energy.total(), q.energy.total(), 1e-7);
    loose(p.components()[3], q.components()[3], 1e-7);
}

#[test]
fn open_shell_shared_and_unrestricted_blocks_agree() {
    // 共用空间轨道（ROHF 型）与 α | β 两组等宽轨道的 UHF 表示，对同一
    // 开壳层波函数应给出完全相同的 Becke 投影、交换项与通道分解。
    let base = h2_s();
    let s = RsInt::new(&base).smat("raw");
    let g = s.sum().sqrt().recip();
    let u = (2.0 - 2.0 * s[[0, 1]]).sqrt().recip();
    let c = Array2::from_shape_fn((2, 2), |(i, j)| match (i, j) {
        (0, 0) | (1, 0) => g,
        (0, 1) => u,
        _ => -u,
    });
    let build = |neles: [usize; 2], c: Array2<f64>, occ: Vec<f64>| {
        let mut m = h2_s();
        let (atms, shls, syms) = {
            let ao = m.basis().atos();
            (ao.atms("raw"), ao.shls("raw"), ao.syms("raw"))
        };
        m.atoms.neles = neles;
        m.coefs = Some(Coefs::new(atms, shls, syms, vec![0.; occ.len()], occ, c));
        m
    };
    let separate_c = ndarray::concatenate![ndarray::Axis(1), c, c];
    for (neles, shared_occ, separate_occ) in [
        ([2usize, 1usize], vec![2., 1.], vec![1., 1., 1., 0.]),
        ([2usize, 0usize], vec![1., 1.], vec![1., 1., 0., 0.]),
    ] {
        let shared = build(neles, c.clone(), shared_occ);
        let separate = build(neles, separate_c.clone(), separate_occ);
        for func in [XcFunc::HF, XcFunc::B3LYP, XcFunc::M06L, XcFunc::WB97XD] {
            let a = Calculator::with_func(&shared, func).bond_interaction_energy_becke_decom_with_grid(0, 1, 24, 110).unwrap();
            let b = Calculator::with_func(&separate, func).bond_interaction_energy_becke_decom_with_grid(0, 1, 24, 110).unwrap();
            assert!((a.energy.total() - b.energy.total()).abs() < 1e-9, "{func:?}: {} != {}", a.energy.total(), b.energy.total());
            assert!((a.energy.exchange - b.energy.exchange).abs() < 1e-9);
            assert!(a.closure_error().abs() < 1e-10);
            for g in 0..4 {
                assert!((a.components()[g] - b.components()[g]).abs() < 1e-9);
                assert!((a.exchange_components()[g] - b.exchange_components()[g]).abs() < 1e-9);
                assert!((a.population_a[g] - b.population_a[g]).abs() < 1e-9);
            }
            if func == XcFunc::M06L {
                assert!(a.energy.exchange.abs() < 1e-12);
            }
        }
    }
}

#[test]
fn open_shell_radical_anion_channel_exchange_closes_and_transposes() {
    let m = Mole::from_file("../moles/C6H6_N.fch");
    let calc = Calculator::new(&m);
    let p = calc.bond_interaction_energy_becke_decom(0, 1).unwrap();
    let q = calc.bond_interaction_energy_becke_decom(1, 0).unwrap();
    assert!(p.closure_error().abs() < 1e-10);
    assert!((p.energy.total() - calc.bond_interaction_energy_becke(0, 1).unwrap().total()).abs() < 1e-10);
    assert!(p.energy.exchange.abs() > 1e-3);
    assert!((p.exchange_components().iter().sum::<f64>() - p.energy.exchange).abs() < 1e-9);
    for i in 0..4 {
        assert!((p.components()[i] - q.components()[i]).abs() < 1e-8);
        assert!((p.population_a[i] - q.population_b[i]).abs() < 1e-7);
        for j in 0..4 {
            assert!((p.matrix[i][j].total() - q.matrix[j][i].total()).abs() < 1e-7);
            assert!((p.matrix[i][j].exchange - q.matrix[j][i].exchange).abs() < 1e-8);
        }
    }
}

#[test]
fn ethylene_default_grid_matches_reference_and_reverses() {
    // 实验 8 主网格的独立回归；C2H4.out 的 B3LYP 母体，C1–C2 为原子 1 和 4。
    // 参考值由未裁剪 110×1454 Becke 占据空间投影导出，单位 Hartree。
    let m = Mole::from_file("../moles/C2H4.out");
    let calc = Calculator::with_func(&m, XcFunc::B3LYP);
    let p = calc.bond_interaction_energy_becke_decom(0, 3).unwrap();
    loose(p.energy.total(), -2.488398214357, 2e-7);
    loose(p.components()[0], -1.558424055484, 2e-7);
    loose(p.components()[1], -0.929160966298, 2e-7);
    loose(p.components()[2], -0.000813192575, 2e-7);
    assert!(p.components()[3].abs() < 1e-12);
    assert!(p.closure_error().abs() < 1e-10);
    // 独立总额与分解中的能量一致。
    let e = calc.bond_interaction_energy_becke(0, 3).unwrap();
    loose(e.total(), p.energy.total(), 1e-10);
    // 交换端点 A/B：能量守恒，矩阵转置。
    let q = calc.bond_interaction_energy_becke_decom(3, 0).unwrap();
    loose(p.energy.total(), q.energy.total(), 1e-9);
    for i in 0..4 {
        loose(p.components()[i], q.components()[i], 1e-8);
        loose(p.population_a[i], q.population_b[i], 1e-8);
        for j in 0..4 {
            loose(p.matrix[i][j].total(), q.matrix[j][i].total(), 1e-7);
        }
    }
}
