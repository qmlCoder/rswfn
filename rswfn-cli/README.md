# rswfn

**rswfn** is the command-line front end for the
[`rswfn-api`](https://crates.io/crates/rswfn-api) wavefunction-analysis library. It
reads electronic-structure data produced by common quantum chemistry programs
and runs population, bonding, aromaticity, orbital, grid and simple SCF
calculations directly from the terminal.

## Installation (prebuilt binary, no Rust toolchain needed)

Both mirrors below install the same prebuilt binaries, verify them against
`SHA256SUMS`, and need no Rust toolchain.

### From GitHub Releases (default)

Windows (PowerShell):

```powershell
irm https://raw.githubusercontent.com/qmlCoder/rswfn/main/install.ps1 | iex
```

Linux (x86_64 and aarch64):

```sh
curl -fsSL https://raw.githubusercontent.com/qmlCoder/rswfn/main/install.sh | sh
```

### From the Aliyun OSS mirror (no GitHub access needed)

Handy when GitHub is slow or unreachable (for example on many networks in
mainland China). The OSS-hosted installers resolve the latest version from the
mirror's `latest.txt` and never contact GitHub:

Windows (PowerShell):

```powershell
irm https://wmview.oss-cn-hangzhou.aliyuncs.com/rswfn/install.ps1 | iex
```

Linux:

```sh
curl -fsSL https://wmview.oss-cn-hangzhou.aliyuncs.com/rswfn/install.sh | sh
```

Both installers download the matching archive from the chosen mirror, verify it
against `SHA256SUMS`, and install the binary:

| Platform | Archive | Default install directory |
| --- | --- | --- |
| Windows x86_64 (MSVC) | `rswfn-<version>-x86_64-pc-windows-msvc.zip` | `%LOCALAPPDATA%\Programs\rswfn` (appended to the user `PATH`) |
| Linux x86_64 | `rswfn-<version>-x86_64-unknown-linux-musl.tar.gz` (fully static) | `~/.local/bin` |
| Linux aarch64 | `rswfn-<version>-aarch64-unknown-linux-gnu.tar.gz` | `~/.local/bin` |

On Linux x86_64 the installer picks the fully static **musl** build, so it runs
on any distribution or container — Alpine, CentOS 7, Debian 11, … — regardless
of the installed glibc version. The aarch64 build is glibc-based and requires
glibc ≥ 2.39. Advanced users who prefer the dynamically linked build can install
it with `--target x86_64-unknown-linux-gnu`. The Windows binary uses the static
CRT: it is a single self-contained `.exe` with no `vcruntime140.dll`
dependency.

Options (pin a version, choose the install directory, force a Linux target,
uninstall, or install from a mirror):

```sh
# Linux: arguments after `sh -s --` are passed to the installer
base=https://raw.githubusercontent.com/qmlCoder/rswfn/main/install.sh
curl -fsSL "$base" | sh -s -- --version 0.2.1
curl -fsSL "$base" | sh -s -- --dir "$HOME/bin"
curl -fsSL "$base" | sh -s -- --target x86_64-unknown-linux-gnu
curl -fsSL "$base" | sh -s -- --uninstall
curl -fsSL "$base" | sh -s -- --version 0.2.1 --base-url /mnt/usb/rswfn-mirror
```

```powershell
# Windows: download the script first, then run it with options
irm https://raw.githubusercontent.com/qmlCoder/rswfn/main/install.ps1 -OutFile install.ps1
powershell -ExecutionPolicy Bypass -File .\install.ps1 -Version 0.2.1
powershell -ExecutionPolicy Bypass -File .\install.ps1 -Dir "D:\tools\rswfn" -NoPath
powershell -ExecutionPolicy Bypass -File .\install.ps1 -Uninstall
powershell -ExecutionPolicy Bypass -File .\install.ps1 -Version 0.2.1 -BaseUrl D:\rswfn-mirror
```

The environment variables `RSWFN_VERSION`, `RSWFN_INSTALL_DIR`,
`RSWFN_BASE_URL`, `RSWFN_TARGET` and `RSWFN_SKIP_VERIFY` do the same job; the
command line takes precedence. See [docs/install.md](docs/install.md) for the
complete reference.

On Linux the installer never edits your shell configuration: it installs to
`~/.local/bin` and prints the `export PATH=...` line to add if that directory is
missing from your `PATH`. On Windows it appends the install directory to your
user `PATH` by default (pass `-NoPath` to skip it); reopen the terminal
afterwards.

## Command-line usage

Running `rswfn` with no arguments (or `rswfn --help`) prints usage. Subcommands
run as a CLI:

```sh
# Mulliken / Löwdin / Hirshfeld charges and spin population
rswfn atomprop charge mulliken C6H6.fch
rswfn atomprop charge lowdin C6H6.fch
rswfn atomprop charge hirshfeld C6H6.fch
rswfn atomprop charge spin C6H6.fch

# π-electron population (POCV / MOCV)
rswfn atomprop charge pi-pop C6H6.fch --method pocv

# Fukui functions and dual descriptor (needs the N, N+1 and N-1 wavefunctions)
rswfn atomprop activity fukui phenol.out phenol_N+1.out phenol_N-1.out

# Mayer / Wiberg bond orders
rswfn bondprop order mayer C6H6.fch

# π bond orders (POCV / MOCV)
rswfn bondprop order pi-order C6H6.fch --method pocv

# σ/π/δ/φ decomposition of the bond order between atoms 1 and 2
rswfn bondprop order decom 1 2 C6H6.fch

# Bond energy between atoms 1 and 2 (closed-shell; reads the functional/basis
# from log/out or fch/fchk)
rswfn bondprop energy 1 2 C6H6.out
rswfn bondprop energy 1 2 C6H6.fch

# Explicit functional instead of reading it from the file header
# (use "hf" for a Hartree-Fock wavefunction, e.g. one written by qmcal hf)
rswfn bondprop energy 1 2 C6H6_hf.fch --func hf

# σ/π/δ/φ bond-energy components
rswfn bondprop energy 1 2 C6H6.out --decom

# Frozen Mulliken pair interaction M = E(A+B) - E(A) - E(B), not a BDE.
# All-electron s/p/d/f, HF or built-in DFT. One-based atom indices.
rswfn bondprop interaction 1 4 C2H4.out
# Signed terms, populations, additive σ/π/δ/φ components and full pair matrix
rswfn --json bondprop interaction 1 4 C2H4.out --func b3lyp --decom
# Open shells: UHF/UKS (including unrestricted singlets) or high-spin shared
# orbitals. No spin flag: occupations determine the same-spin exchange terms.
rswfn bondprop interaction 1 2 C6H6_N.fch --decom
# Becke weighted occupied-space projection (closed/open shells; 110×1454 grid).
# --decom adds a composite local-AO σ/π/δ/φ decomposition; φ=0 without f shells.
rswfn bondprop interaction 1 4 C2H4.out --method becke --func b3lyp --decom

# Aromaticity (PISD): π bond order standard deviation, POCV (default) or MOCV
rswfn moleprop aromacity C6H6.fch
rswfn moleprop aromacity C6H6.fch --method mocv

# π electron energy decomposition (POCV, or --method mocv)
rswfn moleprop pi-energy C6H6.out
# ... also works on a wavefunction computed by this program (no file header needed)
rswfn moleprop pi-energy C6H6_hf.fch --func hf

# Composition of molecular orbital 21
rswfn orbtprop composition 21 C6H6.fch

# Export a real-space function on a grid to a cube file
rswfn gridprop density C6H6.fch rho.cub --func density --step 0.2
# Electrostatic potential in a.u. (analytic Gaussian integrals, Multiwfn convention)
rswfn gridprop potential C6H6.fch esp.cub

# Closed-shell Hartree-Fock from a file that carries geometry + basis set
rswfn qmcal hf -i C6H6.fch -o C6H6_hf.fch

# Kohn-Sham DFT on the same kind of input (B3LYP by default)
rswfn qmcal dft -i C6H6.fch -o C6H6_b3lyp.fch

# Pick another exchange-correlation functional
rswfn qmcal dft -i C6H6.fch --func pbe0 -o C6H6_pbe0.fch

# π-KS (frozen-σ background): localized (AO6) vs delocalized π energies
rswfn qmcal pi-ks C6H6.out
# Kekulé-like multi-block constraint: three 2-electron π pairs
rswfn qmcal pi-ks C6H6.fch --blocks "1-2:2;3-4:2;5-6:2"
# ... same blocks with MOCV-derived block electron counts (omit ":2")
rswfn qmcal pi-ks C6H6.fch --blocks "1-2;3-4;5-6"
# ... only atoms 1-6 may interact (delocalized), the rest stay localized
rswfn qmcal pi-ks C6H6.out --atoms 1-6

# DHMO (simple Hückel) from a .dmi local-coordinate file
rswfn qmcal dhmo -i C6H6.dmi -o C6H6.dmo

# Discover what --basis / --func accept
rswfn qmcal list-basis
rswfn qmcal dft list-funcs

# Extract coordinates, convert formats, extract supporting information
rswfn coord C6H6.fch coords.xyz
rswfn trans C6H6.fch C6H6.gjf
rswfn si scan1.log scan2.log -o si.txt

# Preview the molecular structure in the terminal
# (colour comes from CPK colours; `--style space` and `--style wire` also work)
rswfn view C6H6.fch --size 100x40 --style ball --rotate 20,12
rswfn view phenol.fch --style space --color always

# Tree view of every subcommand (add --args to also list each command's options)
rswfn list
rswfn list --args
```

Run `rswfn --help`, or `rswfn <subcommand> --help`, for the full set of options.

## Basis sets and functionals

A few common all-electron basis sets are bundled and work fully offline:
`STO-3G`, `6-31G`, `6-31G(d)`, `6-31G(d,p)`, `6-311G(d,p)`, `cc-pVDZ`,
`def2-SVP` and `def2-TZVP` (H–Kr; a couple of them only reach Ar/Ca).

On startup `rswfn` creates a `basis/` directory next to the executable and writes
those built-in sets there as `<name>.txt` (Gaussian94 format). You can edit them
or drop in more files: the file name (without `.txt`) is the basis name, and
files take priority over the built-in data. `-b` accepts a basis name or a path
to a basis file:

```sh
rswfn qmcal hf -i C6H6.fch -b def2-SVP
rswfn qmcal hf -i C6H6.fch -b ./basis/def2-SVP.txt
```

`rswfn qmcal list-basis` lists every available set.

All exchange–correlation functionals come from the GitHub
[`rsxcs`](https://github.com/qmlCoder/rsxcs) repository's c2rust port of
libxc 7.1.2 (only the features needed by the exposed functionals are enabled,
instead of `all`). The CLI exposes the common
DFT functionals `B3LYP`, `PBE0`, `M06-L`, `M06-2X` and `wB97XD` (case and
separator insensitive; raw libxc short names are not accepted).
`rswfn qmcal dft list-funcs` lists the supported names, families, exact-exchange
parameters and notes (M06-L/M06-2X are meta-GGA; wB97XD is range-separated and
excludes empirical dispersion).

## Build from source

This crate is the CLI front end and depends on the `rswfn-api` library. From the
workspace root with a Rust toolchain:

```sh
cargo build --release -p rswfn-cli
# the binary is target/release/rswfn (rswfn.exe on Windows)
```

## Releasing

Maintainers build and publish the prebuilt binaries (GitHub Release + Aliyun
OSS mirror) with:

```sh
# bump the version in the workspace root Cargo.toml first
sh scripts/release.sh
```

The same script syncs `install.sh` / `install.ps1` to the OSS mirror.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option.

## 中文简介

`rswfn` 是量子化学波函数分析库 [`rswfn-api`](https://crates.io/crates/rswfn-api) 的
命令行前端。它可以读取 Gaussian、ORCA、Molden 等程序的
输出文件，进行各类波函数分析，包括原子电荷布居、π 电子布居（POCV / MOCV）、
福井函数、自由价、键级及其分解、键/π 能量分解、芳香性、轨道成分，以及实空间
函数（密度、静电势、ELF、RDG 等）的格点计算与导出，并可从坐标与基组做
闭壳层 Hartree-Fock 与 Kohn-Sham DFT 计算；还能在终端里预览分子结构
（`rswfn view 文件`）。

安装见上方「一键安装」或 [docs/install.md](docs/install.md)。
