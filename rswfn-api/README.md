# rswfn-api

[![crates.io](https://img.shields.io/crates/v/rswfn-api.svg)](https://crates.io/crates/rswfn-api)
[![docs.rs](https://docs.rs/rswfn-api/badge.svg)](https://docs.rs/rswfn-api)
[![license](https://img.shields.io/crates/l/rswfn-api.svg)](#license)

**rswfn-api** (Rust Wavefunction) is a wavefunction analysis library for quantum
chemistry, written in Rust. It reads electronic-structure data produced by
common quantum chemistry programs and performs a wide range of wavefunction
analyses — population analysis, bonding analysis, aromaticity, orbital analysis,
real-space (grid) function analysis, and simple SCF calculations.

This is the library crate of the `rswfn` workspace; the command-line / TUI front
end lives in the sibling `rswfn-cli` crate.

## Features

- **Readers** for Gaussian (`.gjf`, `.log`, `.out`, `.fch`, `.fchk`), ORCA
  (`.inp`, `.out`), Molden (`.molden`), cube (`.cub`), `.mol`, `.sdf`, `.xyz`,
  and a custom `.dmi` / `.dmo` format that carries per-atom local coordinate
  frames.
- **Atomic properties**: Mulliken / Löwdin / Hirshfeld charges, spin
  population, π-electron population (the POCV and MOCV orbital-transformation
  methods), Fukui functions and dual descriptors, and free valence.
- **Bond properties**: Mayer and Wiberg bond orders, per-orbital bond-order
  contributions, σ / π / δ / φ decomposition, π bond orders, and bond-energy
  decomposition (bond / rest / cross, with an optional π-only two-centre
  variant).
- **Molecular & orbital properties**: π-based aromaticity (PISD), multipole
  moments, orbital composition, per-orbital π-electron counts, and π/σ energy
  decomposition.
- **Real-space / grid analysis**: electron density and its derivatives,
  sign(λ₂)ρ, RDG, IRI, ELF / LOL, kinetic-energy densities, electrostatic
  potential, information entropy, Fukui-function grids, and topology search
  for critical points.
- **Quantum-chemical calculations**: closed-shell Hartree-Fock (RHF) and
  Kohn-Sham DFT from a geometry plus basis set. The DFT functional is selected
  from the common set `B3LYP`, `PBE0`, `M06-L`, `M06-2X`, `wB97XD`
  (`XcFunc::from_name`, case/separator insensitive; raw libxc short names are
  not exposed), and the resulting wavefunction is exportable as `.fch`.
- **Integrals** over Gaussian basis sets: overlap, kinetic, nuclear-attraction
  and two-electron repulsion.
- **Writers** for cube (`.cub`), `.xyz`, `.gjf`, `.fch`, `.mol` / `.dmo` and
  `.obj`.

## Installation

```sh
cargo add rswfn-api
```

## Quick start

```rust
use rswfn_api::base::Mole;
use rswfn_api::props::atomprop::charge;
use rswfn_api::props::bondprop::order;

fn main() {
    // The file format is detected from the extension.
    let mole = Mole::from_file("C6H6.fch");

    // Mulliken charges
    let charges = charge::Calculator::new(&mole).mulliken();
    println!("{charges:?}");

    // Mayer bond orders
    let omat = order::Calculator::new(&mole).mayer();
    println!("{omat:?}");
}
```

For a **frozen Mulliken pair interaction** (not a dissociation energy), use
`bond_interaction_energy` for the five signed terms, or
`bond_interaction_energy_decom` for the same total and its additive local-axis
channels. Indices are zero-based, energies in Hartree. Both methods accept real,
all-electron s/p/d/f wavefunctions with HF or a built-in functional: restricted
closed shells, UHF/UKS (equal-width α then β blocks, including broken-symmetry
singlets), and high-spin shared spatial orbitals (0/1/2 occupations, unpaired α).
Electrostatics and populations use the total density; exact exchange couples
only equal spins, including for range-separated hybrids. Unlike `bond_energy`,
the three-term difference includes nuclear repulsion and assigns semilocal XC
to the atoms, not the pair.

```rust
use rswfn_api::{base::Mole, props::bondprop::energy::Calculator};

let molecule = Mole::from_file("moles/C2H4.out");
let parts = Calculator::new(&molecule).bond_interaction_energy_decom(0, 3).unwrap();
println!("M = {} Ha; [σ, π, δ, φ] = {:?}", parts.energy.total(), parts.components());
println!("σ(A)–π(B) = {} Ha", parts.matrix[0][1].total());
```

[Derivation, conventions and examples (Chinese PDF)](docs/键相互作用能.pdf)

For the **Becke-weighted occupied-space projection** (closed and open shells),
`bond_interaction_energy_becke` / `bond_interaction_energy_becke_decom` return
the same five signed terms and the optional composite σ/π/δ/φ decomposition.
The atomic density is integrated from occupied orbitals on Becke-weighted
grids and normalized by the total occupied Gram matrix; open-shell exchange
uses spin-resolved projections. The default unpruned
grid is 110 radial × 1454 Lebedev points; use the `*_with_grid` variants for
grid-convergence checks. No f shells means φ is zero; with f shells the local
AO projector retains the φ channel. This is a composite convention
`P + local angular projection`, not a unique intrinsic partition of Becke P.

```rust
let b = Calculator::with_func(&molecule, rswfn_api::rsxcs::XcFunc::B3LYP)
    .bond_interaction_energy_becke_decom(0, 3).unwrap();
println!("Becke M = {} Ha; [σ, π, δ, φ] = {:?}", b.energy.total(), b.components());
```

A π energy decomposition and an SCF calculation look like this:

```rust
use rswfn_api::base::{Atoms, Mole};
use rswfn_api::props::moleprop::energy;
use rswfn_api::qmcal::guess::Guess;
use rswfn_api::qmcal::ks::RKS;
use rswfn_api::rsxcs::XcFunc;

// π/σ/πσ decomposition of an existing wavefunction
let mole = Mole::from_file("C6H6.out");
let parts = energy::Calculator::new(&mole).pi_pocv_parts().unwrap();
println!("E_pi = {}", parts.pi());

// A Kohn-Sham calculation from geometry + basis set
let atoms = Atoms::new(&vec![6], &vec![[0.0, 0.0, 0.0]], &vec![6.0]);
let basis = rswfn_api::rsbse::from_name("6-31G(d,p)", &atoms).unwrap();
let mole = Mole::new(atoms, Some(basis), None);
let res = RKS::new(&mole, XcFunc::B3LYP, 50, 74, false, Guess::Sad).run();
println!("E_total = {}", res.ks.total_eng());
```

## Basis sets and functionals

A few common all-electron basis sets are bundled and work fully offline:
`STO-3G`, `6-31G`, `6-31G(d)`, `6-31G(d,p)`, `6-311G(d,p)`, `cc-pVDZ`,
`def2-SVP` and `def2-TZVP` (H–Kr; a couple of them only reach Ar/Ca).

Load a set by name, or from a basis file in Gaussian94 format:

```rust
use rswfn_api::rsbse;

let basis = rsbse::from_name("6-31G(d,p)", &atoms);
let basis = rsbse::from_file("./basis/def2-SVP.txt", &atoms);
```

`rsbse::supported_names()` lists the bundled names; `rsbse::init()` exports the
bundled sets into a writable `basis/` directory next to the executable (files
there take priority over the built-in data).

Exchange–correlation functionals come from the full libxc 7.1.2 c2rust port of
[`rsxcs`](https://github.com/qmlCoder/rsxcs) (GitHub dependency; only the features
needed by the five exposed functionals are enabled, instead of `all`).
The public API exposes only the common DFT functionals `B3LYP`, `PBE0`,
`M06-L`, `M06-2X` and `wB97XD` (raw libxc short names are not accepted):
M06-L / M06-2X are evaluated as exchange + correlation component sums, and
wB97XD includes range-separated exact exchange via `erf(ω r12)/r12` integrals
(no empirical D2 dispersion). See `rswfn_api::rsxcs::supported_names()` /
`func_infos()` and `rswfn qmcal dft list-funcs` for the list.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option.

Unless you explicitly state otherwise, any contribution intentionally submitted
for inclusion in this crate by you, as defined in the Apache-2.0 license, shall
be dual licensed as above, without any additional terms or conditions.

## 中文简介

`rswfn` 是一个用 Rust 编写的量子化学**波函数分析库**，可以读取 Gaussian、
ORCA、Molden 等程序的输出文件，进行各类波函数分析，包括：原子电荷布居
（Mulliken / Löwdin / Hirshfeld）、π 电子布居（POCV / MOCV）、福井函数与双描述符、
自由价、键级（Mayer / Wiberg）及其分解、键/π 能量分解、芳香性、轨道成分分析，
以及实空间函数（密度、静电势、ELF、RDG 等）的格点计算与导出，并可从坐标与基组
做闭壳层 Hartree-Fock（RHF）与 Kohn-Sham DFT 计算（泛函来自外部 `rsxcs`，
只暴露常用泛函 B3LYP、PBE0、M06-L、M06-2X、wB97XD；meta-GGA 需要 `τ`；
wB97XD 支持 range-separated 精确交换但不含经验色散项）。

命令行 / TUI 前端位于同一工作空间的 `rswfn-cli` crate，本 crate 仅提供库。

这个crate的所有代码都是我亲手完成的，杜绝使用AI直接生成代码
