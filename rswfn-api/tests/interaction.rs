//! 冻结原子对能：三项差、电子数、通道混合、端点互换与拒绝路径。
use ndarray::Array2;
use rswfn_api::base::{Atoms, Basis, Coefs, Mole, Shl};
use rswfn_api::props::bondprop::energy::Calculator;
use rswfn_api::qmcal::ks;
use rswfn_api::rsint::{Engine, RsInt};
use rswfn_api::rsxcs::XcFunc;

fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-9, "{x} != {y}");
}

// 两个归一化 s 型高斯函数的等权成键组合；不依赖外部波函数文件。
fn h2() -> Mole {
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
fn hf_matches_three_frozen_subsets() {
    let m = h2();
    let d = m.coefs().get_dmat("raw", &m);
    let engine = Engine::new(&m, ks::SCREEN, ks::MAX_MEM);
    // 独立构造 E(A+B), E(A), E(B)，包括完整的动能和自能项。
    let subset = |ids: &[usize], nn| {
        let x = Array2::from_shape_fn(d.dim(), |(i, j)| d[[i, j]] * 0.5 * (ids.contains(&i) as u8 + ids.contains(&j) as u8) as f64);
        let [_, t, v] = RsInt::new(&m).mat1e_atms(ids, [0, 1, 1], "raw");
        let (j, k) = engine.jk(&x);
        ks::rks_ele_eng(&x, &(t + v), &j, &k, 1., 0.) + nn
    };
    let expected = subset(&[0, 1], 1. / 1.4) - subset(&[0], 0.) - subset(&[1], 0.);
    let calc = Calculator::with_func(&m, XcFunc::HF);
    let p = calc.bond_interaction_energy_decom(0, 1).unwrap();
    close(p.energy.total(), expected);
    close(p.population_a[0], 1.);
    close(p.population_b[0], 1.);
    close(p.components()[0], expected);
    assert_eq!(p.components()[1..], [0.; 3]);
    close(p.closure_error(), 0.);
    // 同一 D 下只改 a_x。M06-L 为纯泛函（无精确交换），B3LYP/PBE0 为全局杂化。
    for (func, ax) in [(XcFunc::from_name("M06-L").unwrap(), 0.), (XcFunc::B3LYP, 0.2), (XcFunc::PBE0, 0.25)] {
        let e = Calculator::with_func(&m, func).bond_interaction_energy(0, 1).unwrap();
        close(e.electrostatic(), p.energy.electrostatic());
        close(e.exchange, ax * p.energy.exchange);
    }
}

fn orbitals(mut m: Mole, neles: [usize; 2], c: Array2<f64>, occ: Vec<f64>) -> Mole {
    m.atoms.neles = neles;
    let ao = m.basis().atos();
    m.coefs = Some(Coefs::new(ao.atms("raw"), ao.shls("raw"), ao.syms("raw"), vec![0.; occ.len()], occ, c));
    m
}

#[test]
fn unrestricted_singlets_use_both_spin_blocks() {
    let m = h2();
    let r = Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy(0, 1).unwrap();
    // 两组各只保留一列。Dα = Dβ 时应严格退化为受限结果。
    let c = m.coefs().get_cmat("raw", &m)[[0, 0]];
    let equal = orbitals(h2(), [1, 1], Array2::from_elem((2, 2), c), vec![1., 1.]);
    let u = Calculator::with_func(&equal, XcFunc::HF).bond_interaction_energy(0, 1).unwrap();
    close(u.total(), r.total());
    close(u.exchange, r.exchange);
    // α 和 β 分别完全局域在不同中心。虽然两个 AO 有重叠，异自旋交换仍严格为零。
    let broken = orbitals(h2(), [1, 1], Array2::eye(2), vec![1., 1.]);
    let p = Calculator::with_func(&broken, XcFunc::HF).bond_interaction_energy_decom(0, 1).unwrap();
    close(p.energy.exchange, 0.);
    close(p.exchange_components()[0], 0.);
    assert!(p.energy.coulomb > 0.);
}

#[test]
fn open_shell_matches_explicit_spin_subset_energies() {
    // 人工双重态：每端一个 s 和一个 p 壳。α 的两个占据列不连续，β 的空间轨道不同。
    let sh = (0..2).flat_map(|a| (0..2).map(move |l| Shl::new(a, l, l, "car".into(), vec![1.], vec![1.]))).collect();
    let m = Mole::new(h2().atoms, Some(Basis::new(sh, None)), None);
    let s = RsInt::new(&m).smat("raw");
    let mut c = Array2::zeros((8, 6));
    for (col, i, j, ratio) in [(0, 0, 4, 1.), (2, 1, 5, 0.7), (4, 0, 4, 0.4)] {
        c[[i, col]] = 1.;
        c[[j, col]] = ratio;
        let norm = c.column(col).dot(&s.dot(&c.column(col))).sqrt();
        c.column_mut(col).mapv_inplace(|x| x / norm);
    }
    let a = c.select(ndarray::Axis(1), &[0, 2]);
    let b = c.select(ndarray::Axis(1), &[4]);
    let (alpha, beta) = (a.dot(&a.t()), b.dot(&b.t()));
    let m = orbitals(m, [2, 1], c, vec![1., 0., 1., 0., 1., 0.]);
    let engine = Engine::new(&m, ks::SCREEN, ks::MAX_MEM);
    for func in [XcFunc::HF, XcFunc::B3LYP, XcFunc::M06L, XcFunc::WB97XD] {
        // 参照用 α/β 独立子集、jk_spin 与 UKS 自能，不用 D/Δ 交叉公式或通道投影。
        let lr = func.range_separation_omega().map(|w| Engine::new_with_omega(&m, ks::SCREEN, ks::MAX_MEM, w));
        let (full, long) = func.exchange_weights();
        let subset = |ids: &[usize], nn| {
            let [da, db] = [&alpha, &beta].map(|d| Array2::from_shape_fn(d.dim(), |(i, j)| d[[i, j]] * 0.5 * (ids.contains(&(i / 4)) as u8 + ids.contains(&(j / 4)) as u8) as f64));
            let d = &da + &db;
            let [_, t, v] = RsInt::new(&m).mat1e_atms(ids, [0, 1, 1], "raw");
            let (j, ka, kb) = engine.jk_spin(&d, &da, &db);
            let (xa, xb) = if let Some(erf) = &lr {
                let (_, la, lb) = erf.jk_spin(&d, &da, &db);
                (ka * full + la * long, kb * full + lb * long)
            } else {
                (ka * full, kb * full)
            };
            ks::uks_ele_eng_kex(&d, &(t + v), &j, &da, &db, &xa, &xb, 0.) + nn
        };
        let expected = subset(&[0, 1], 1. / 1.4) - subset(&[0], 0.) - subset(&[1], 0.);
        let calc = Calculator::with_func(&m, func);
        let p = calc.bond_interaction_energy_decom(0, 1).unwrap();
        let q = calc.bond_interaction_energy_decom(1, 0).unwrap();
        close(p.energy.total(), expected);
        close(p.closure_error(), 0.);
        close(p.exchange_components().iter().sum(), p.energy.exchange);
        close(p.population_a.iter().chain(&p.population_b).sum(), 3.);
        close(p.population_a[1] + p.population_b[1], 1.);
        if func == XcFunc::M06L {
            close(p.energy.exchange, 0.);
        } else {
            assert!(p.exchange_components()[1].abs() > 1e-5);
        }
        for i in 0..4 {
            for j in 0..4 {
                close(p.matrix[i][j].total(), q.matrix[j][i].total());
                close(p.matrix[i][j].exchange, q.matrix[j][i].exchange);
            }
        }
    }
}

#[test]
fn shared_orbitals_match_explicit_unrestricted_blocks() {
    let m = h2();
    let s = RsInt::new(&m).smat("raw");
    let g = s.sum().sqrt().recip();
    let u = (2. - 2. * s[[0, 1]]).sqrt().recip();
    let c = ndarray::array![[g, u], [g, -u]];
    for (neles, ro, beta) in [([2, 1], vec![2., 1.], 1.), ([2, 0], vec![1., 1.], 0.)] {
        let shared = orbitals(h2(), neles, c.clone(), ro);
        let separate = orbitals(h2(), neles, ndarray::concatenate![ndarray::Axis(1), c, c], vec![1., 1., beta, 0.]);
        let energy = |m| Calculator::with_func(m, XcFunc::HF).bond_interaction_energy(0, 1).unwrap();
        close(energy(&shared).exchange, energy(&separate).exchange);
        close(energy(&shared).total(), energy(&separate).total());
        assert!(Calculator::with_func(&shared, XcFunc::HF).bond_energy(0, 1).is_err());
    }
}

#[test]
fn ethylene_6d_includes_mixed_terms_and_reverses() {
    let m = Mole::from_file("../moles/C2H4.out");
    let calc = Calculator::new(&m);
    // 此文件的碳原子为 1 和 4。参考值来自壳内重叠度量投影，单位 Ha。
    let p = calc.bond_interaction_energy_decom(0, 3).unwrap();
    close(p.energy.total(), -0.50832744500128);
    close(p.matrix[0][1].total(), -0.13036841814675);
    close(p.components()[1], -0.14835204271779);
    close(p.components()[2], -0.00022583929909);
    close(p.components()[3], 0.);
    close(p.exchange_components().iter().sum(), p.energy.exchange);
    close(p.closure_error(), 0.);
    // 不等价两端：异类矩阵不是对称矩阵，交换 A/B 时才转置。
    let ab = calc.bond_interaction_energy_decom(0, 1).unwrap();
    let ba = calc.bond_interaction_energy_decom(1, 0).unwrap();
    assert!(ab.matrix[1][0].total().abs() > 1e-3);
    close(ab.matrix[0][1].total(), 0.);
    for i in 0..4 {
        close(ab.components()[i], ba.components()[i]);
        close(ab.population_a[i], ba.population_b[i]);
        for j in 0..4 {
            close(ab.matrix[i][j].total(), ba.matrix[j][i].total());
            close(ab.matrix[i][j].electrons_a_nucleus_b, ba.matrix[j][i].electrons_b_nucleus_a);
        }
    }
}

#[test]
fn same_phi_state_in_7f_and_10f() {
    // 人工构造两端均只有 F+3 的双占据轨道。检验非零 φ，不把模型当作真实 H₂ 波函数。
    let evaluate = |form: &str| {
        let sh = (0..2).map(|a| Shl::new(a, 0, 3, form.into(), vec![1.], vec![1.])).collect();
        let mut m = Mole::new(h2().atoms, Some(Basis::new(sh, None)), None);
        let ao = m.basis().atos();
        let n = ao.len("raw") / 2;
        let mut c = Array2::from_shape_fn((2 * n, 1), |(i, _)| match form {
            "sph" => (i % n == 5) as u8 as f64,
            _ => rswfn_api::datas::btrans::FMAT[[i % n, 5]],
        });
        let s = RsInt::new(&m).smat("raw");
        c /= c.t().dot(&s).dot(&c)[[0, 0]].sqrt();
        m.coefs = Some(Coefs::new(ao.atms("raw"), ao.shls("raw"), ao.syms("raw"), vec![0.], vec![2.], c));
        let p = Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy_decom(0, 1).unwrap();
        close(p.population_a[3], 1.);
        close(p.population_b[3], 1.);
        close(p.matrix[3][3].total(), p.energy.total());
        assert!(p.components()[3].abs() > 1e-4);
        p.components()[3]
    };
    close(evaluate("sph"), evaluate("car"));
}

#[test]
fn invalid_pair_or_wavefunction_is_an_error() {
    let mut m = h2();
    let calc = Calculator::with_func(&m, XcFunc::HF);
    assert!(calc.bond_interaction_energy(1, 1).is_err());
    assert!(calc.bond_interaction_energy_decom(0, 2).is_err());
    assert!(Calculator::new(&m).bond_interaction_energy(0, 1).is_err());
    m.atoms.neles = [2, 0];
    assert!(Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy(0, 1).is_err());
    m.atoms.neles = [1, 1];
    m.coefs.as_mut().unwrap().obt_occs[0] = 1.;
    assert!(Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy(0, 1).is_err());
    m.coefs.as_mut().unwrap().obt_occs[0] = 0.;
    assert!(Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy_decom(0, 1).is_err());
    m.coefs = None;
    assert!(Calculator::with_func(&m, XcFunc::HF).bond_interaction_energy(0, 1).is_err());
    for occ in [vec![1., 0., 1.], vec![1., 1., 0., 0.], vec![1.5, 0.5], vec![1., f64::NAN]] {
        let bad = orbitals(h2(), [1, 1], Array2::zeros((2, occ.len())), occ);
        assert!(Calculator::with_func(&bad, XcFunc::HF).bond_interaction_energy(0, 1).is_err());
    }
}
