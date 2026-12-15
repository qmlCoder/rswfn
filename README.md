# rswfn

**rswfn** (Rust Wavefunction) 是一个用 Rust 编写的量子化学波函数分析工作空间。
它读取 Gaussian、ORCA、Molden 等程序产生的电子结构数据，提供各类波函数分析
（布居、键级、芳香性、轨道、实空间格点等）与简单的 SCF 计算。

本仓库是一个 Cargo workspace，包含两个 crate：

| 目录 | crate | 说明 |
| --- | --- | --- |
| [`rswfn-api/`](rswfn-api) | `rswfn-api` | 波函数分析**库**（发布到 crates.io / docs.rs） |
| [`rswfn-cli/`](rswfn-cli) | `rswfn-cli` | 命令行**前端**（可执行文件名 `rswfn`） |

## 构建与测试

```sh
# 构建全部（库 + 二进制 rswfn）
cargo build

# 只构建命令行前端
cargo build -p rswfn-cli

# 运行库的测试
cargo test -p rswfn-api

# 格式化（使用仓库根目录的 rustfmt.toml）
cargo fmt
```

## 使用该库

```sh
cargo add rswfn-api
```

```rust
use rswfn_api::base::Mole;
use rswfn_api::props::atomprop::charge;

let mole = Mole::from_file("C6H6.fch");
let charges = charge::Calculator::new(&mole).mulliken();
```

库的详细功能与 API 见 [`rswfn-api/README.md`](rswfn-api/README.md)。

## 安装命令行工具

预编译二进制（`rswfn`）的安装与发布说明见
[`rswfn-cli/README.md`](rswfn-cli/README.md) 与
[`rswfn-cli/docs/install.md`](rswfn-cli/docs/install.md)。

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option.
