# 变更记录

## 2026-12-31 发布 rswfn-api v0.6.1 到 crates.io（含 musl 链接修复）

- 0.6.0 发布后立即发现 `x86_64-unknown-linux-musl` 链接失败：c2rust 生成的 libxc
  代码引用 glibc 的 `backtrace` / `backtrace_symbols_fd`，而 musl 没有 `execinfo.h`；
  原来的 `c2rust_shims.c` 只在 Windows 编译。
- 修复：`rswfn-api/build.rs` 在 `target_env == "musl"` 时也编译 `c2rust_shims.c`；
  `c2rust_shims.c` 增加 musl 分支的空桩（仅 `backtrace` 相关两个函数）。
  glibc 与 Windows 构建不变。
- 版本 0.6.0 → 0.6.1（根 `Cargo.toml`、`Cargo.lock`），重新 `cargo publish -p rswfn-api --allow-dirty`，
  并 yank 0.6.0（其仅 musl 源码构建受影响）。
- 本次自 0.5.0 以来的内容：新增 Becke 加权占据空间投影键相互作用能（闭壳层 /
  UHF-UKS / 高自旋共用轨道）及 σ/π/δ/φ 分解，另有内部重构（方法集中到
  `energy.rs`，实现文件改为 `_BIE.rs` / `_becke.rs`）。向后兼容的新功能，按 0.x
  规则走 minor。
- 验证：`cargo test --release --workspace` 全部通过；`cargo publish --dry-run` 通过；
  发布后 crates.io 显示 `rswfn-api 0.6.1`；`rswfn-cli/scripts/release.sh` 发布 v0.6.1 的四个平台
  二进制（Windows x64 / Linux x64 gnu、musl / aarch64 gnu）到 GitHub Release 与 OSS。

## 2026-12-31 键相互作用能方法集中到 `energy.rs`

- 将 `Calculator` 的键相互作用能方法移入 `rswfn-api/src/props/bondprop/energy.rs`：
  `bond_interaction_energy` / `bond_interaction_energy_decom`（Mulliken）从
  `energy/interaction.rs` 迁出，`bond_interaction_energy_becke*` 四个网格/分解方法从
  `energy/becke.rs` 迁出；实现仍留在子模块，只把 `Pair::{total, decompose}` 与
  `becke::run` 提升为 `pub(super)`，并清理 `interaction.rs` 中不再使用的导入。
- 验证：`cargo test --release --workspace` 全部通过（`interaction` 7/7、`becke_interaction` 5/5、CLI `interaction` 3/3）。
  此前记录的 `open_shell_shared_and_unrestricted_blocks_agree` 0×0 Gram panic 已不再复现。
- 文件改名：`energy/interaction.rs` → `energy/_BIE.rs`，`energy/becke.rs` →
  `energy/_becke.rs`；模块名同步改为 `_BIE`（`#[allow(non_snake_case)] mod _BIE;`）
  与 `_becke`，`_becke.rs` 内部改引用 `super::_BIE`。

## 2026-12-28 Becke 加权占据空间投影支持开壳层

- `becke.rs`：按占据数拆出 α、β 各自占据的空间轨道（闭壳层、共用空间轨道的高自旋开壳层、UHF/UKS 等宽两块），分别积分 `G_A^s` 并用 `(G^s)^(-1/2)` 归一化；`D_A^s = sym(F^s G_A^s F^{sT})`，总密度 `D_A = D_A^α + D_A^β`，自旋密度 `Δ_A = D_A^α − D_A^β`。闭壳层 `C^α = C^β` 只积分一套 Gram，结果与原先 `D_A = X + Xᵀ` 完全一致。
- 交换项改为 `−½(<D_A,Kx(D_B)> + <Δ_A,Kx(Δ_B)>)`，通道分解同样对总密度和自旋密度做局域 AO 投影（`finish_decomposition_with_spin`）；纯泛函不需要自旋密度补正。Mulliken 路径行为不变。
- 测试：`becke_interaction.rs` 用共用轨道与 UHF 分块等价性（HF/B3LYP/M06-L/wB97XD）及 `C6H6_N.fch` 开壳层闭合/转置检查替换原来的开壳层拒绝测试；CLI 测试改为检查开壳层 Becke 输出闭合。
- 文档同步：`becke.rs` 注释、`bondprop.rs` 说明、`cli/mod.rs` 帮助、两份 README；`notes.md` 本条。
- 应用：用此实现重算 `E:\articles\MOCV` 中 N₂、Cr₂、P₂Si₂⁻ 与丁二烯扭转扫描的 Becke 键相互作用能及 σ/π/δ/φ 分解（结果见该项目的 `manus/results/键相互作用能-becke.typ`）。

## 2026-12-27 Becke 加权占据空间投影键相互作用能（功能分支）

- 分支 `feat/becke-bond-interaction` 基于远程 `origin/main`（`15aae57`，含 PR #4 的开壳层 Mulliken 支持）；未修改 `main` 或原实验 `rswfn/` 源码副本。
- `rswfn-api/src/props/bondprop/energy/becke.rs`：新增 `Calculator::bond_interaction_energy_becke`、`bond_interaction_energy_becke_decom`，以及 `*_with_grid` 网格检验接口。默认未裁剪 Becke 网格 110 径向 × 1454 Lebedev 球面点，与实验 8 的 P 结果一致。
- 构造方法：对全部原子的占据轨道在未裁剪 Becke 权重格点上积分，得到占据空间 Gram 矩阵 `G_A`；用 `G=Σ_A G_A` 的对称逆平方根归一化，返回完整 AO 空间的 `D_A^P = F G_A F^T + (F G_A F^T)^T`（`F=C_occ G^{-1/2}`）。保留五项交叉能与冻结母体定义，不做片段 SCF，不是键解离能。
- σ/π/δ/φ：对 P 的全部原子密度矩阵叠加沿键轴局域 AO 单指标投影 `D_{A,g}=(Q_g D_A^P+D_A^P Q_g)/2`，再组装 4×4 通道矩阵并取行/列平均。全分子所有 AO 壳均参与投影，因此闭合到 P 总量；当前五套基组无 f 函数，φ 严格为零，有 f 时 φ 可非零。该分解是 `P + local angular` 的复合约定，不宣称是 P 的内禀唯一分解。
- 测试：新增 `rswfn-api/tests/becke_interaction.rs`（H2 闭合/端点交换、7F/10F φ、开壳层拒绝、乙烯 110×1454 默认网格回归），并扩展 CLI 集成测试。样例独立对照：实验 8 的 1,3-丁二烯 6-311G(d,p) 0°，P 总量 −947.07680400 kcal/mol，σ/π/δ/φ 分别为 −747.15109333/-198.82776588/-1.09794479/0 kcal/mol，与实验 8 Python/Rust 桥接结果一致；乙烯 B3LYP/6-31G(d) 默认网格 M=−2.488398214357 Ha。
- CLI：`rswfn bondprop interaction ... --method becke [--decom]`，默认方法仍为 Mulliken。Becke 当前仅支持闭壳层双占据轨道，开壳层返回明确错误；Mulliken 原开/闭壳层行为不变。
- 文档：更新 `rswfn-api/README.md`、`rswfn-cli/README.md`、`rswfn-api/docs/键相互作用能.typ`（重新导出 PDF）。测试命令：`cargo test --release -p rswfn-api --test becke_interaction`、`cargo test --release -p rswfn-cli --test interaction`；全工作区 `cargo test --release --workspace --no-fail-fast` 通过。

## 2026-12-26 发布 rswfn-api v0.5.0 到 crates.io

- 版本 0.4.0 → 0.5.0（根 `Cargo.toml`、`Cargo.lock`；CLI 共用同一版本号）。
- 本次包含 PR #4（`ec10571`）：`bond_interaction_energy` /
  `bond_interaction_energy_decom` 与 CLI `bondprop interaction` 支持开壳层
  （UHF/UKS、高自旋整数占据），并修正 Gaussian RO/U 占据读取。向后兼容的新功能，
  按 0.x 规则走 minor。
- 流程：仓库根 `cargo publish -p rswfn-api`（直连 crates.io，无需代理）。
  依赖未变（`rsxcs 0.3`、`rsint 0.1.2`）。
- 验证：`cargo test --workspace` 全部通过；`cargo publish --dry-run` 通过；
  发布后 crates.io 显示 `rswfn-api 0.5.0`。版本号与 `notes.md` 变更尚未提交到 git。

## 2026-12-26 Mulliken 键相互作用能支持开壳层

- `bond_interaction_energy`、`bond_interaction_energy_decom` 和 `bondprop interaction [--decom]` 支持 UHF/UKS（含非限制性单重态）及共用空间轨道的高自旋整数占据。原 `bondprop energy` 和 `moleprop pi-energy` 不切换到开壳层算法。
- 按总密度 D 计算静电、布居和核权重，自旋密度 Δ = Dα − Dβ 与 D 做相同的原子及 σ/π/δ/φ 投影。精确交换只计同自旋，保留 rsxcs 的全程及长程权重。受限闭壳层与纯泛函省去 Δ 收缩。
- Gaussian fch/fchk、log/out 根据系数表而非多重度区分 α/β 双块与共用轨道，修正 RO 单占及 U 单重态的占据数，支持作业行 `RO` 前缀。CLI 显示母体 α/β 电子数。
- 增加独立 α/β 三项差、闭壳层极限、异自旋交换为零、非连续占据、端点互换、RO/U 等价、非法占据与苯负离子 CLI 回归。更新两份 README 和 `rswfn-api/docs/键相互作用能.typ`、PDF。

## 2026-12-26 发布 rsxcs v0.3.0 与 rswfn-api v0.4.0 到 crates.io

- `rswfn-api` 依赖的 `rsxcs` 从 GitHub git 依赖改为 crates.io `0.3`：cargo 打包会剥离 git
  依赖并要求版本号，必须先发布 `rsxcs 0.3.0`。`rsxcs` 仓库（克隆在 `E:\code\rsxcs`）做了
  三处发布准备，提交为 `e62a3a4` 并推送到 GitHub `main`（tag `v0.3.0`）：
  - 版本 `0.2.0 → 0.3.0`（完整 c2rust libxc 7.1.2 后端，打包 4.3 MiB）。
  - 删除未使用的 `f128` 依赖（`src/lib.rs` 的 `extern crate f128;` 与 8 个生成文件里的
    `use ::f128;`），Windows/MSVC 不再需要 `[patch.crates-io] f128` stub。
  - crates.io 限制单 crate 最多 300 个 feature（原表 1423 个），仅 crates.io 发布包裁剪为
    rswfn 所需 10 个泛函/辅助 feature 及其传递依赖共 16 个（+ `default`/`all`）；
    GitHub 仓库保留完整 feature 表，并在 `Cargo.toml` 加注释说明发布包的裁剪。
- rswfn 根 `Cargo.toml`：版本 `0.3.0 → 0.4.0`；`rsxcs` 改为
  `{ version = "0.3", default-features = false, features = [...] }`；删除不再需要的
  `[patch.crates-io] f128` 与 `[workspace] exclude = ["vendor/f128"]`（`vendor/f128`
  目录仍在磁盘上，可删）；`Cargo.lock` 同步为 registry `rsxcs 0.3.0`。
- 本次 0.4.0 内容：泛函接口改为 5 个常用 DFT 泛函（B3LYP/PBE0/M06-L/M06-2X/wB97XD，
  XcFunc 封闭枚举）、支持 range-separated hybrid 与 meta-GGA `τ/vτ`、rsxcs 只启用必要
  features；对库使用者是破坏性变更，故 0.3 → 0.4 走 minor。
- 流程：`cargo publish --manifest-path E:/code/rsxcs/Cargo.toml --allow-dirty`，再在
  仓库根 `cargo publish -p rswfn-api --allow-dirty`。本次终端可直连 crates.io，无需代理
  （git 的全局 GitHub 代理仍指向已关闭的 10808）。
- 验证：`cargo test --workspace` 全部通过；`cargo publish --dry-run` 通过；发布后
  crates.io 显示 `rsxcs 0.3.0` 与 `rswfn-api 0.4.0`。
- 已把 rswfn 本轮改动提交并推送到 GitHub `main`；`vendor/f128`（已不再需要）与仓库根
  的 `键相互作用能.pdf` 未提交。
- 未同步更新 `rswfn-cli` 的安装文档/README 版本示例（那是二进制 Release/OSS 发布的事）。

## 2026-12-26 rsxcs 只启用必要 features

- 根 `Cargo.toml` 的 `rsxcs` 依赖从 `features = ["all"]` 改为只启用当前 5 个泛函所需的分量 feature：`hyb_gga_xc_b3lyp`（B3LYP，自动带入 `gga_c_lyp` / `gga_x_b88` / `lda_c_vwn_rpa` / `lda_x`）、`hyb_gga_xc_pbeh`（PBE0，自动带入 `gga_c_pbe` / `gga_x_pbe`）、`mgga_x_m06_l` + `mgga_c_m06_l`（M06-L）、`hyb_mgga_x_m06_2x` + `mgga_c_m06_2x`（M06-2X）、`hyb_gga_xc_wb97x_d`（wB97XD）。
- 额外启用 3 个 rsxcs 侧必需的 feature：`lda_c_pw_mod`（`mgga_c_m06l_init` 内部会初始化 `XC_LDA_C_PW_MOD` 辅助泛函，rsxcs 未在 `mgga_c_m06_l` / `mgga_c_m06_2x` 的 feature 依赖中声明；缺失时辅助 `func_aux.info` 为空，析构会 panic）、`mgga_x_br89` 与 `mgga_x_mbrxc_bg`（rsxcs 无条件编译的 `special_functions.rs` 引用 `xc_mgga_x_br89_get_x` / `xc_mgga_x_mbrxc_get_x`，不启用会链接失败）。
- 代码不依赖 `Xc::all_names()` / `all_ids()`，元数据只由这 5 个泛函的分量初始化。
- 文档同步改为“只启用必要 features”（不再启用 `all`）。
- 验证：`cargo test --workspace` 全部通过（含 wB97XD range-separated 与 M06-L/M06-2X 分量）。

## 2026-12-26 泛函接口改为常用 DFT 泛函（含 wB97XD range-separated）

- `rswfn-api/src/rsxcs/mod.rs`：去掉对外暴露的 libxc/rsxcs 短名与 702 个全量枚举、`x+y` 组合解析；`XcFunc` 改为封闭枚举 `HF | B3LYP | PBE0 | M06L | M062X | WB97XD`，`from_name` 只接受常用名与别名（忽略大小写/连字符/下划线）。内部仍映射到 libxc 分量：B3LYP=`hyb_gga_xc_b3lyp`，PBE0=`hyb_gga_xc_pbeh`，M06-L=`mgga_x_m06_l`+`mgga_c_m06_l`，M06-2X=`hyb_mgga_x_m06_2x`+`mgga_c_m06_2x`，wB97XD=`hyb_gga_xc_wb97x_d`。`supported()` / `supported_names()` / `func_infos()` 只返回这 5 个；`name()` 返回静态规范名（`B3LYP`、`PBE0`、`M06-L`、`M06-2X`、`wB97XD`）。
- 新增 `XcFunc::exchange_weights() -> (w_full, w_lr)`：精确交换算符为 `w_full * (1/r12) + w_lr * erf(ω r12)/r12`。全局杂化返回 `(cam_alpha, 0)`；range-separated 按 libxc CAM 约定返回 `(cam_alpha + cam_beta, -cam_beta)`（wB97XD：`α=1, β≈-0.778, ω=0.2`，即 `K_ex = 0.222 K_full + 0.778 K_erf`）。`range_separation_omega()` 在需要 erf 积分时返回 ω。
- `rswfn-api/src/rsint/engine.rs`：`Engine::new_with_omega` 把 libcint 的 `env[PTR_RANGE_OMEGA]` 设为 `ω>0`，计算 `erf(ω r12)/r12` 长程双电子积分（J 也带衰减，调用方只取其 K）。
- `qmcal/ks.rs`：移除 range-separated 拒绝；RKS/UKS 在需要时构建第二套 omega 引擎，得到加权 `K_ex = w_full K_full + w_lr K_lr`；新增 `rks_ele_eng_kex` / `uks_ele_eng_kex`，Fock 与能量均使用加权精确交换矩阵。
- `qmcal/lks.rs`、`qmcal/pi-ks.rs`：同样构建 omega 引擎的 π-π/σ 交换积分并与全程 K 加权（π-KS 的 `PiSetup` 新增 `emat_lr`、`v_k_sig_lr_a/b` 与 `w_full/w_lr`）；去掉 range-separated 拒绝。
- `props/moleprop/energy.rs`：能量分解对 π/σ 密度同样构造加权 `K_ex`，移除 range-separated 拒绝。`props/bondprop/energy.rs` 与 `energy/interaction.rs`：保存可选 omega 引擎与权重，交换项改用加权 `K_ex`。
- CLI：`qmcal dft list-funcs` 只列出 5 个常用泛函（名称/家族/精确交换/说明）；`dft`/`lks`/`pi-ks` 去掉 range-separated 拒绝；未知泛函提示列出 5 个名称；显示名不再强制大写（保留 `wB97XD` 写法）；帮助文本更新。
- 文档：重写 `密度泛函.md`；更新 `KS计算方法.typ`、`pi电子能量.typ/.md`、`能量分解接口.typ`、`键能量.typ`、`键相互作用能.typ`、`rswfn-api/README.md`、`rswfn-cli/README.md`，并重新编译相关 PDF。
- 测试：`rsxcs` 单测改为 5 个泛函（含 wB97XD 元数据与 `exchange_weights`、拒绝旧 libxc 短名）；`qmcalc` 的 meta-GGA 用例改用 M06-L，新增 `test_range_separated_wb97xd`（erf 交换积分、RKS 收敛、UKS/RKS 闭壳层一致）；`interaction` 的纯泛函用例改用 M06-L。wB97XD 为 XC+精确交换部分，不含经验色散 D2 修正。

## 2026-12-26 XcFunc 支持多分量组合泛函

- `rswfn-api/src/rsxcs/mod.rs`：`XcFunc` 新增 `Combined(XcCombo)` 分支；`XcCombo` 保存最多 4 个升序去重的 libxc 分量编号（`from_ids` / `ids`）。`from_name` 支持预设组合短名与任意 `x+y` 显式组合（如 `mgga_x_m06_l+mgga_c_m06_l`）；新增 `components()`、`is_combined()`、`family()`，`exact_x()` / `cam_alpha()` / `cam_beta()` 为各分量之和，`cam_omega()` 取首个非零分量，`is_hybrid()` / `needs_tau()` 为任一分量真值。`name()` 返回 `String`（组合返回预设短名或 `+` 连接的分量名）。
- 预设 18 个 M 系列多分量组合：`m06_l`（M06-L）、`m06`、`m06_2x`（M06-2X）、`m06_hf`、`m06_sx`、`m05`、`m05_2x`、`m08_hx`、`m08_so`、`m11`、`m11_l`、`mn15`、`mn15_l`、`revm06`、`revm06_l`、`revm11`、`pi_m06_2x`、`pi_m06_2x_dl`。名称归一化后高斯写法 `m06l`、`m06-2x` 等直接可用。
- `RsXcs::run` / `run_spin`：对组合逐一求值并逐项累加 `exc / vrho / vsigma / vtau`（UKS 8 项输出），需要 `τ` 时返回累加后的 `vτ`。
- `ExternalFunc` 的 `id: u32` 改为 `ids: Vec<u32>` 并新增 `is_combined()`；`external_funcs()` 现在同时返回 702 个独立 libxc 编号与 18 个预设组合。新增 `combined()` / `combined_names()`；`supported()` / `supported_names()` 仍只含 702 个单编号。
- CLI：`qmcal dft list-funcs` 列出 702 个独立编号 + 18 个组合（ID 列以 `+` 连接分量编号）；`qmcal dft/lks/pi-ks` 帮助文本补充组合用法。
- 文档：更新 `密度泛函.md`、`KS计算方法.typ`、`pi电子能量.typ/.md`、`rswfn-api/README.md`、`rswfn-cli/README.md`，并重新编译相关 PDF。
- 测试：新增 `rsxcs::tests::multi_component_combinations`（别名/`x+y` 解析、元数据、非法输入、RKS/UKS 组合求和一致性、外部清单包含组合）；既有有限差分与自旋一致性测试加入 `m06_l` / `m06_2x`。CLI 实测 `m06-2x`、`m06l` 在 C2H4/6-31G(d,p) 上 SCF 收敛。

## 2026-12-26 切换到 rsxcs GitHub 完整 c2rust libxc 后端

- 依赖改为 GitHub `https://github.com/qmlCoder/rsxcs` 的 `main` 完整 c2rust libxc 7.1.2 后端：
  `rsxcs = { git = "https://github.com/qmlCoder/rsxcs", default-features = false, features = ["all"] }`，
  锁文件 commit `1d3261c30de940683d34c90862b7a403d2491c9c`。上一条记录的 `rsxcs 0.2.0`（crates.io 安全子集 22 个泛函）为阶段性状态，现已升级到完整目录（702 个独立编号 / 712 个注册名）。
- `Cargo.toml`：`clap` 由 `4.6.x` 降到 `~4.5`（锁 `4.5.51`），因 `c2rust-bitfields-derive 0.22.1` 精确锁定 `proc-macro2 =1.0.103`，与 4.6 的 `^1.0.106` 冲突；新增 workspace 依赖 `cc = "1"`；`[workspace] exclude = ["vendor/f128"]` 并 `[patch.crates-io] f128 = { path = "vendor/f128" }`；`[profile.dev] debug = 0` 避免大体积 c2rust 源码触发 LLVM DWARF 栈溢出。
- Windows/MSVC 构建适配：
  - `vendor/f128/` 空 stub（原 `f128 0.2.9` 编译 C 代码需 MSVC 缺失的 `quadmath.h`；rsxcs 生成代码只有未使用的 `use ::f128;`，无实际符号引用）。
  - `rswfn-api/build.rs` + `rswfn-api/src/c2rust_shims.c`：补 `stderr`（`.CRT$XCU` 初始化到 `__acrt_iob_func(2)`）、`strcasecmp`/`strncasecmp`、空 `backtrace`/`backtrace_symbols_fd`，并链接 `legacy_stdio_definitions`（提供 `fprintf`/`printf`/`sprintf`/`sscanf`）。
- `rswfn-api/src/rsxcs/`：适配新 `Xc::new` / `Xc::from_name` / `Xc::eval(rho, sigma, lapl, tau, Order)` API（spin 在构造时指定）。`LazyLock<Registry>` 用 `Xc::all_names()` + `from_name` 枚举完整目录：702 个唯一 ID、702 个规范短名（712 个注册名中的其余记为别名）；同 ID 取排序后第一个短名为规范名，手动补充 `b3lyp -> 402`、`pbe0/pbeh/pbe1pbe -> 406`。注意新 `Xc::name()` 返回 libxc 长描述而非短名。
- `ExternalFunc` 字段改为 `id, name, aliases, family, hybrid, cam_alpha, cam_beta, cam_omega`；新增 `cam_alpha()` / `cam_beta()` / `cam_omega()` / `is_range_separated()`；`needs_tau()` 按 `family == Mgga`；`exact_x()`：HF=1，杂化返回 `cam_alpha`，否则 0。
- `rsxcs.rs` 重写为新 `eval` 后端（串行求值，`Xc` 含裸指针未实现 Send/Sync）；meta-GGA 暂按零 Laplacian 向量传入（格点路径未计算 `∇²ρ`，避免依赖 Laplacian 的泛函空指针风险；M06/TPSS 等不依赖）。
- M06-L / M06-2X 在 libxc 7.1.2 中是分量形式：`mgga_x_m06_l` + `mgga_c_m06_l`、`hyb_mgga_x_m06_2x` + `mgga_c_m06_2x`，没有单一复合短名。
- range-separated 杂化：`ks.rs` / `lks.rs` 入口 `assert!` 拒绝，`pi-ks.rs` 的 `build_setup` 返回 `Err`，`props/moleprop/energy.rs` 的 `prepare` 返回错误；CLI `dft_with` / `lks_with` / `pi_ks_func` 提前返回中文错误。
- CLI：`qmcal dft list-funcs` 列出 702 个独立编号（含别名、家族、精确交换；range-separated 显示 `α/β/ω`）；未知泛函错误改为指向 `qmcal dft list-funcs`，不再打印全部名字。
- 文档：更新 `密度泛函.md`、`KS计算方法.typ`、`pi电子能量.typ/.md`、`键能量.typ`、`键相互作用能.typ`、`能量分解接口.typ`、`rswfn-api/README.md`、`rswfn-cli/README.md`，并重新编译相关 PDF。
- 测试：`rsxcs` 单测遍历全部 702 个 ID 验证 RKS/UKS 有限求值；`qmcalc`、`pi_ks`、`energy`、`interaction`、CLI 测试全部通过。

## 2026-12-26 移除内置泛函，全部改为外部 rsxcs 0.2.0

- `rswfn-api/src/rsxcs/`：删除内置泛函实现（`XcComponent`、`RksEval`、`UksEval`、`eval_rks`/`eval_uks`、`vwn3.rs`）。`XcFunc` 只保留 `HF` 与 `External(u32)`（libxc 编号）；`supported()` / `supported_names()` / `external_funcs()` 直接映射 `rsxcs::Functional::ALL` 的全部 22 个泛函。`from_name` 支持 libxc 短名及别名 `b3lyp` → `hyb_gga_xc_b3lyp`、`pbe0`/`pbeh`/`pbe1pbe` → `hyb_gga_xc_pbeh`，保留 `XcFunc::B3LYP` / `XcFunc::PBE0` 常量；旧复合名 `svwn5`/`blyp`/`bp86`/`pbe` 不再接受。
- `rsxcs.rs`：重写为统一外部后端，按 4096 点分块用 rayon 并行求值；覆盖 LDA / GGA / meta-GGA / 杂化 GGA，自动决定是否需要 `sigma`、`tau`，返回 `(exc, vrho, vsigma, vtau)`。B3LYP 改为 libxc 的 `hyb_gga_xc_b3lyp`（VWN-RPA 局部相关，不再有旧 VWN3 修正），精确交换系数仍按 0.20 / 0.25 传入 KS。
- `qmcal/ks.rs`、`lks.rs`、`pi-ks.rs`：为 `mgga_x_tpss` 增加动能密度 `τ` 与势 `vτ` 支持：`rks_rho_eao`/`uks_rho_eao` 新增 `with_tau` 参数，`RksRho.tau`、`UksRho.tau_a/tau_b` 保存 `τ`；XC 矩阵增加 `½ Σ w vτ ∇χ_i·∇χ_j` 项；π-KS 冻结 σ 背景同时累计 `τ_σ`。`RsXcs::run`/`run_spin` 签名增加 `τ` 输入并返回 `vτ`。
- 能量分解与键相互作用：适配 `RsXcs` 新签名；`bondprop` 的键相互作用能移除对 `XcFunc::External` 的拒绝（现在所有 DFT 泛函都是外部泛函）；`reader/gjf.rs` 的泛函名允许下划线（libxc 短名）。
- CLI：`qmcal dft list-funcs` 只列 `rsxcs` 的 22 个泛函（含编号、别名、家族、类型、说明）；`qmcal dft/lks` 帮助文本改为 libxc 短名 + `b3lyp`/`pbe0` 别名。
- 文档：更新 `rswfn-api/docs/密度泛函.md`、`KS计算方法.typ`、`pi电子能量.typ/.md`、`键能量.typ`、`键相互作用能.typ`、`能量分解接口.typ`、`rswfn-api/README.md`、`rswfn-cli/README.md`，并重新编译相关 PDF。
- 测试：`rsxcs` 单测覆盖全部 22 个泛函、别名解析、meta-GGA 的 `τ`/`vτ` 有限差分及自旋闭壳层一致性；`qmcalc` 新增 `test_meta_gga_rks_uks_and_xcmat_gradient`（数值验证含 `vτ` 的 XC 矩阵与 RKS/UKS 一致性）；`interaction`、`energy`、`pi_ks`、CLI 既有测试均通过。

## 2026-12-25 把 moles 样例目录移回工作空间根目录

- 将 `rswfn-api/moles/` 整体移到工作空间根 `moles/`（示例分子数据供库与 CLI 示例共用，
  从仓库根目录运行命令时直接写 `moles/...`）。
- 同步引用：`rswfn-api` 单元/集成测试的 `moles/...` 改为 `../moles/...`
  （`src/base/basis.rs`、`src/rsint/engine.rs`、`tests/*.rs`）；`src/reader/log.rs` 与
  `rswfn-cli/tests/interaction.rs` 的 `CARGO_MANIFEST_DIR` 拼接改为 `/../moles/...`；
  `rswfn-cli/src/cli/viewer.rs` 测试改为 `../moles/C6H6.fch`（此前因路径不存在被跳过，
  现在实际运行）；`rswfn-cli/src/dev.rs` 绝对路径同步更新；
  `rswfn-api/docs/键相互作用能.typ` 的 `rswfn-api/moles/` 改为 `moles/`；
  `rswfn-api/Cargo.toml` 的 `exclude` 去掉 `"/moles"`。
- `rswfn-api/README.md` 与其余库文档里的 `"moles/..."` 示例现在对应工作空间根目录。
- 验证：`cargo test --workspace` 全部通过。

## 2026-12-25 发布 rswfn-api v0.3.0 到 crates.io

- 版本 0.2.1 → 0.3.0（根 `Cargo.toml`、`Cargo.lock`；CLI 共用同一版本号）。
- crates.io 首次发布 workspace 拆分后的库 crate `rswfn-api`（旧 `rswfn` crate 停在
  0.2.1）。本次内容包含 v0.2.1 之后的改动：workspace 拆分、π-KS、PISD 芳香性、
  MOCV 能量分解、Mulliken 键相互作用能等；按 0.x 语义化版本规则走 minor。
- 流程：根目录 `cargo publish -p rswfn-api`。本机直连 `index.crates.io` 超时，
  需设置 `HTTPS_PROXY`/`HTTP_PROXY=http://127.0.0.1:10808`（系统代理）后发布。
- 未同步更新 `rswfn-cli` 的安装文档/README 版本示例（那是二进制 Release/OSS 发布时的事）。

## 2026-12-24 Mulliken 键相互作用能及 MOCV 可加分解

- `bondprop::energy::Calculator` 新增 `bond_interaction_energy`、`bond_interaction_energy_decom`。原有 `bond_energy` 及其分解保持不变。
- 限制性闭壳层、全电子 s/p/d/f；总量为冻结三项差，半局域 XC 按原子归属并抵消。保留芯层、6D/10F 迹和所有混合项；输出核排斥、两向核吸引、库仑、加权精确交换、通道布居及 4×4 矩阵。
- CLI 新增 `rswfn bondprop interaction 1 4 C2H4.out [--decom] [--func b3lyp]`，支持 `--json`。详见 `rswfn-api/docs/键相互作用能.typ` 与同名 PDF。
- 测试覆盖三项差、交换比例、投影完备与横轴旋转、乙烯 6D 混合项、端点反转、7F/10F 非零 φ、非法输入及 CLI JSON。

## 2026-12-15 PISD 支持 MOCV 方法

- `rswfn-api/src/props/moleprop/aromacity.rs`：`Calculator::PISD(rings, method)` 直接接受方法参数，
  支持 `pocv` 与 `mocv`（使用 `order::Calculator::pi_mocv` 的 π 键级矩阵）；未知方法返回错误。
- `rswfn-cli`：`moleprop aromacity` 新增 `--method pocv|mocv`，输出/回退分支均按所选方法计算并显示方法名；
  `README.md` 补充 `--method mocv` 示例。
- 测试：`tests/aromacity.rs` 新增 MOCV 苯/苯酚与未知方法校验。

## 2026-12-15 修复芳香性 PISD 实现

- `rswfn-api/src/props/moleprop/aromacity.rs`：
  - PISD 改为环内 π 键级的总体标准差（`sqrt(mean((b_k - mean)^2))`），不再误用求和；
  - 按环的边取键：校验每个环是单个简单环（原子索引不重复、环内每原子恰有 2 条键且连通），
    不再把任意原子集合内的弦键/跨环键算入，也不再按 `0..natm-1` 遍历（消除空分子下溢与 O(natm²) 扫描）；
  - `rings=None` 的回退语义明确为全分子非氢键的 π 键级标准差（不再把全部原子当作一个环）；
  - 删除未使用的 `use rayon::vec;`。
- `rswfn-cli/src/cli/service/moleprop.rs`：无环回退字段改为“全分子π键级标准差”，并注明不属于环芳香性 PISD。
- 测试：新增 `tests/aromacity.rs`（苯环 PISD≈0、苯酚环 PISD>0、非法环/越界/重复原子报错）。

## 2026-12-15 移除 π-KS 的 Löwdin 正交 AO 参考

- `rswfn-api/src/qmcal/pi-ks.rs`：删除 `PiReference` 枚举及 Löwdin 正交化分支，
  定域参考只保留 AO6（非正交原子块、块内广义本征求解）；删除 `PiKs.reference` / `with_reference`、
  结果中的 `reference` 字段，以及仅 Löwdin 使用的 `PiSetup.xmat` / `s_half`（`build_setup` 内仍保留局部
  `s_half` 用于计算 MOCV 原子布居）。
- `rswfn-cli`：`qmcal pi-ks` 删除 `--reference` 选项与 `parse_pi_reference`，报告固定标注
  “定域参考: AO6（非正交原子块）”；`README.md` 移除 `--reference lowdin` 用例。
- 测试：`tests/pi_ks.rs` 移除 Löwdin 对照断言，其余 AO6 / Kekulé 多块 / 芯层 p 测试保留。

## 2026-12-15 π-KS 改用 AO6 定域参考、支持多块约束与芯层 p 过滤

- `rswfn-api/src/qmcal/pi-ks.rs`：
  - 定域参考新增 `PiReference::{Ao6, Lowdin}`（默认 `Ao6`）与 `PiKs::with_grid`/`with_reference`：
    AO6 在原始非正交 π AO 子空间内按块解广义本征 `F_b C_b = S_b C_b ε`（块内用块重叠 `S_b`），
    块间 Fock 耦合关闭、块间 AO 不必正交；Löwdin 仍保留 `--reference lowdin` 作正交轨道口径。
  - 新增 `PiBlock { atoms, electrons }`、`PiConstraint::Blocks(Vec<PiBlock>)` 与 `PiKs::run_blocks`：
    块内原子共享离域子空间；未列出的原子自动各自成块；`electrons: Some(e)` 为显式总电子数，
    总和必须与 MOCV π 电子总数一致（默认 1e-3 容差），`None` 用块内 MOCV 原子布居之和。
  - 多块/选择性约束（Blocks/Selective）SCF 改用阻尼混合（新密度权重 0.4，默认 200 次）；
    Free/Atomic 仍用 DIIS；迭代收敛时用最终密度重算一次能量与各分量。
  - AO6 下将初猜密度投影到块内；结果结构新增 `reference` 字段并新增 `PiBlocksResult`
    （含 `e_blocks`、`e_blocks_minus_mo`、`e_blocks_minus_ao`）。
- 芯层 p 过滤（参考《环状体系AO6多块离域能》）：
  - `base/mole.rs` 新增 `Mole::core_p_shell_mask`：按 `ELES/NLMS` 确定价层主量子数、occupied
    `n < n_val` 的 p 子层为芯层 p，按最大指数取最紧壳层并加 ECP(指数>=50、价层仍有 p)保护；
  - `props/orbtprop/mocv.rs::mocv_atos` 与 `qmcal/lks.rs` — 构造 π 基时均排除芯层 p 壳层。
- `rswfn-cli`：`qmcal pi-ks` 新增 `--blocks`（如 `"1-2:2;3-4:2;5-6:2"`）与 `--reference ao6|lowdin`；
  默认参考 AO6、默认 maxiter 200；`--blocks` 与 `--atoms/--localized-atoms` 互斥；报告展示块划分、
  全离域/全定域/多块能量、分量分解与 kcal/mol 差值；`README.md` 补充用例。
- 测试：`tests/pi_ks.rs` 新增 `test_pi_ks_c6h6_ao6_kekule`（AO6/Löwdin/多块/显式电子数及错误校验）
  与 `test_core_p_shell_mask_sulfur`；`cargo test -p rswfn-api --test pi_ks`（5/5）通过；
  CLI `qmcal pi-ks --blocks ...` / `--reference lowdin` 实测正常（苯 Kekulé−MO ≈ 22 kcal/mol）。

## 2026-12-15 π-KS 支持按原子指定 π 相互作用并接入 CLI

- `rswfn-api/src/qmcal/pi-ks.rs`：
  - `PiConstraint` 新增 `Selective(Vec<bool>)`，可逐原子指定“是否允许该原子的 π 电子与其他原子相互作用”
    （`true` 为离域型、`false` 为定域型）；`from_interact` 会在全 `true`/全 `false` 时自动归约为 `Free`/`Atomic`。
  - 新增 `PiKs::run_interact(&[bool])`：复用同一份冻结 σ 背景设置，计算指定相互作用状态与全定域参考态的能量及离域能；
    `PiKs::run()` 改为等价的“全离域 vs 全定域”调用。
  - 屏蔽逻辑改为通用逐原子开关（不同原子块仅在两原子都允许相互作用时保留），对角化按“离域子空间 + 各定域原子块”分组填充占据。
  - 修正泛函改为不再要求 `Copy`，并实现 `Display` 让日志中的选择性约束显示为 `Selective(on/total)`。
- `rswfn-cli`：新增 `rswfn qmcal pi-ks <FILE>` 子命令，支持 `-f/--func`（缺省从文件头读取）、
  `--atoms`（允许相互作用的原子列表）与 `--localized-atoms`（定域原子列表）以及格点/SCF 选项，
  输出离域态、全定域态、离域能与能量分量分解；`README.md` 补充用法示例。
- 测试：`rswfn-api/tests/pi_ks.rs` 新增 `test_pi_ks_selective_c2h4`（全 true/全 false 等价性、单原子退化、长度校验）；
  `cargo test -p rswfn-api --test pi_ks`（3/3）通过；CLI `qmcal pi-ks` 默认与原子选择用法实测正常。

## 2026-12-14 CLI 适配新 rswfn-api API 并移除 TUI

- 移除 TUI：删除 `rswfn-cli/src/cli/tui.rs`、`src/cli/mod.rs` 的 `tui` 模块与 `src/main.rs` 中的 TUI 分支（无参数或传入路径不再进入全屏界面，统一走 CLI）；保留终端分子预览命令 `rswfn view` 及其 `src/cli/viewer.rs`。
- 依赖清理：`rswfn-cli/Cargo.toml` 移除 `ratatui` 与 `chrono`；根 `Cargo.toml` 移除未再使用的 workspace 依赖 `ratatui`，并更新 `chrono` 注释。
- `viewer.rs` 去除 ratatui 依赖：删除 TUI 专用的 `Rgb::color_in`/`Rgb::color` 与 `Frame::lines`/`Frame::lines_in`，终端大小改为本地 `terminal_size()`（Windows `GetConsoleScreenBufferInfo` / Unix `ioctl(TIOCGWINSZ)`，取不到时回退 80×32）；相关单元测试改用 `Frame::plain()`，`rswfn view` 的渲染与输出保持不变。
- 适配 `rswfn-api` 新 API：
  - `props::bondprop::energy` 只保留 `bond_energy` 与 `bond_energy_decom`：`bondprop energy` 去掉 `--pair-nuc` / `--pi` / `--pi-mo` / `--pi-norm`，输出标量键能，并新增 `--decom` 输出 σ/π/δ/φ 键能分量。
  - `qmcal::ks` 统一为 `DFT`（`new_rks` / `new_uks`，结果为平铺的 `DftRes`，无 `ato_cut` 字段）：`qmcal dft` 合并 RKS/UKS 流程，改用 `res.total_eng()` / `res.basis` / `res.coefs`，移除 `--ao-cut` 选项与 `GridOptions.ato_cut`。
- 文档同步：`rswfn-cli/README.md`、`rswfn-cli/AGENTS.md`、`rswfn-cli/docs/终端分子预览.typ`（删除 TUI 截图与按键表）、根 `README.md` 与根 `AGENTS.md`；删除 `rswfn-cli/docs/preview/tui.png`。
- 验证：`cargo check -p rswfn-cli` 通过；`cargo test -p rswfn-cli`（18/18）通过；`rswfn --help`、`rswfn list`、`rswfn bondprop energy --help`、`rswfn qmcal dft --help`、`rswfn view`（默认终端尺寸与 `--json`）实测正常。
- 复测（库侧修复 `lsph`/点数语义后）：`cargo check/test -p rswfn-cli` 通过；`bondprop energy 1 2 C6H6.fch`、`bondprop energy 1 2 C6H6.fch --decom`、`moleprop pi-energy C6H6.out`、`qmcal dft -i C2H4.out --radial 20 --angular 50 --maxiter 15` 均正常运行。
## 2026-12-14 重组为 Cargo workspace（rswfn-api + rswfn-cli）

- 仓库根改为 Cargo workspace（虚拟清单，`resolver = "3"`），成员：
  - `rswfn-api/`：原库代码（`src/`、`tests/`、`moles/`、`protos/`、`docs/`、`config.json`、`test.py`、`TODO.md`、`README.md`、Cargo 清单）。包名改为 `rswfn-api`，`[lib] name = "rswfn_api"`，保留 `crate-type = ["cdylib", "rlib"]`。
  - `rswfn-cli/`：原 `E:\code\rswfn-cli` 整体迁入（源码、安装脚本、发布脚本、docs、`.env*`），二进制名保持 `rswfn`。
- 根 `Cargo.toml` 集中维护 `[workspace.package]`（版本、edition、license 等）与 `[workspace.dependencies]`；两个 crate 的依赖改用 `workspace = true`。版本号只需改根清单。
- 依赖与导入重命名：CLI 依赖由 `rswfn = { path = "../rswfn" }` 改为 `rswfn-api = { path = "../rswfn-api" }`；`use rswfn::` / `rswfn::` 全部改为 `rswfn_api::`（CLI 源码、库测试、doc 注释与 README）。`main.rs` 的 intra-doc 链接 ``[`rswfn`]`` 同步为 ``[`rswfn_api`]``。
- 项目文件归位：
  - 保留在仓库根：`.gitignore`、`.cargo/config.md`、`.idea/`、`.vscode/`、`AGENTS.md`、`Cargo.lock`、`LICENSE-*`、`notes.md`、`rustfmt.toml`、新的 workspace `README.md`。
  - 移到 `rswfn-api/`：库源码/测试、示例分子 `moles/`、研究原型 `protos/`、库文档 `docs/`。
  - 移到 `rswfn-cli/`：CLI 源码、`docs/`、`scripts/`、`install.*`、`prompts/cli.md`；不再单独保留 `rustfmt.toml`（统一用根的）。
- 脚本适配新布局：`scripts/release.sh` 与 `scripts/build-wsl.sh` 从 workspace 根读取版本号，并从 workspace 根的 `target/` 取构建产物；`scripts/upload_oss.py` 因脚本仍在 `rswfn-cli/scripts/` 下而无需改动。
- `.gitignore`：`src/rsbse/data/*.txt` 例外改为 `rswfn-api/src/rsbse/data/*.txt`，并补充 `__pycache__/`、`*.pyc`、`.env`、`.env.local`。
- 说明：库 crate 改名 `rswfn` → `rswfn-api` 会改变 crates.io 包名与 `cargo add`/`use` 路径；如需保留旧名可再调整。
- 已确认：原外部目录 `E:\code\rswfn-cli` 的内容已全部迁入 `rswfn-cli/`（空的旧目录因被某进程占用暂未能删除）。

## 2026-12-14 把 CLI 安装/发布资产迁移到 rswfn-cli

- 迁移到 `E:\code\rswfn-cli`（二进制/安装/发布相关）：
  - `install.sh`、`install.ps1`、`scripts/release.sh`、`scripts/build-wsl.sh`、`scripts/upload_oss.py`、`docs/install.md`。
  - CLI 功能文档 `docs/终端分子预览.typ` / `.pdf` 与图片目录 `docs/preview/`。
  - 旧发布产物 `dist/`。
  - 许可证 `LICENSE-MIT` / `LICENSE-APACHE`（`release.sh` 打包需要）。
  - 凭据模板 `.env.example` 与本地 `.env`（`upload_oss.py` 会读 `repo_root/.env`）。
  - 新写 `rswfn-cli/README.md`（CLI 版，不再建议 `cargo install rswfn`）、`AGENTS.md`（发布说明）与 `.gitignore`（`/target`、`/dist`、`/basis`、`.env` 等）。
- 本仓库（库）同步调整：
  - 删除上述安装/发布资产；`README.md` 改为纯库版（安装用 `cargo add rswfn`，去掉 CLI 安装与命令用法）。
  - `AGENTS.md` 的发布说明改为“库发布 = 改版本号 + `cargo publish`”，二进制/Release 指向 `rswfn-cli`。
  - `.gitignore` 去掉已迁走的 `__pycache__/`、`*.pyc`、`.env` 等条目。
- 校验：`cargo check --all-targets`（库）与 `cargo check --manifest-path E:/code/rswfn-cli/Cargo.toml`（CLI）通过；`sh -n` 检查 `install.sh`/`release.sh`/`build-wsl.sh`、PowerShell 解析 `install.ps1` 均通过。
- 待办：安装脚本与 `upload_oss.py` 中的 `qmlCoder/rswfn` 仓库、`oss://wmview/rswfn` 前缀，以及 CLI `Cargo.toml` 的 `rswfn = { path = "../rswfn" }`，若改用独立仓库/发布到 crates.io 需相应调整（已记在 `rswfn-cli/AGENTS.md`）。

## 2026-12-14 拆分 CLI 后修复库代码：恢复能量分解/LKS 并清理依赖

- CLI 已独立到 `E:\code\rswfn-cli`，本仓库回归纯库：
  - 删除 `src/main.rs`（二进制入口）与 `src/dev.rs`（开发调试脚本，已随 CLI 迁出）。
  - `Cargo.toml` 移除 CLI-only 依赖 `clap` / `ratatui` / `serde` / `serde_json` /
    `memmap2` / `mem_dbg` / `special`；`description` 去掉 “command-line tool”，
    `categories` 去掉 `command-line-utilities`；清理 release profile 里关于 TUI/bin 的注释。
  - 保留 `loger` 与 `simplelog`（`rswfn-cli` 仍调用 `rswfn::loger::init_stderr_log` /
    `init_log`）。
- 恢复拆分时被误删/清空的库模块（外部 CLI 依赖它们）：
  - `props/bondprop/energy.rs`、`energy_v1.rs`、`energy_v2.rs`（键能量 v1/v2 与 π 分解，
    含 `PiMethod`、`bond_parts_pi`）与 `props/moleprop/energy.rs`（π/σ 分解、`prepare`），
    并在 `bondprop/mod.rs`、`moleprop/mod.rs` 重新注册模块。
  - `qmcal/lks.rs`（局部坐标系 π-only Kohn-Sham）。
- 按当前（12-08 重构后的）API 适配恢复的代码：
  - 移除 `Basis::int_form()`/`unify_form()`，积分统一用 `"raw"`；`Engine::new(mole, screen, max_mem)`。
  - `RKS::new(mole, func, nrad, nsph, prune, guess)`；`xc_engs` 改用 `RKS::calc_rho` +
    `ks::rks_xc_eng` 计算格点 XC 能。
  - `LKS::with_grid(..., npi_elec, guess)` 增加 `Guess`，初猜走 `Guess::dmat`；`to_mole`
    自行构造 car 统一形式的基组（替代已移除的 `unify_form`）；新增本地 `grid_xcmat_ato`。
- 顺带修复恢复过程中暴露的两个 `ks.rs` 缺陷：
  - `rks_xcmat_eao`：`nato` 应为 `chi0.len() / ngrid`（原为 `chi0.len()`，会申请 TB 级内存）。
  - `GridBlock::calc_eaos`：显著 AO 判据应为 `min_d < ato_rad + cut`（原为
    `min_d < min(ato_rad, cut)`，几乎滤掉全部 AO，导致 XC 矩阵为 0、RKS/UKS 不收敛）。
- 验证：`cargo check --all-targets` 无错误；`cargo test` 全过（atomprop/bondprop/
  energy 10/gridprop 3/mocv 2/qmcalc 9/reader 2/doctest）。`test_rks_c2h4` 总能量
  -78.58758 Ha（Gaussian -78.5875）。

## 2026-12-08 `ks.rs` 去掉 `Deref`/`DerefMut`，改为显式 `.ks.` 访问

- `src/qmcal/ks.rs`：删除 `RksRes`/`UksRes`/`RKS`/`UKS` 的 `Deref`/`DerefMut`
  实现以及 `use std::ops::{Deref, DerefMut}`；`RKS`/`UKS` 的 `ks` 字段改为 `pub`。
- 保留 `KS`/`KsRes` 共享结构（避免重复约 120 行的 `KS::new` 建格点逻辑），但不再隐式
  转发：`RKS`/`UKS` 内部改用 `self.ks.xxx`，外部改用 `caler.ks.xxx` / `res.ks.xxx`
  （包括 `res.ks.total_eng()`）。
- 调用方：`src/cli/service/qmcal.rs::dft_with` 的 RKS/UKS 两个分支、`tests/qmcalc.rs`
  的 RKS/UKS 与球谐格点测试同步改为 `.ks.` 访问；`UksRes` 的 `spin_sq`/`multip()`
  仍在结果本身上，无需 `.ks.`。`props/moleprop/energy.rs` 只调用 `RKS::xc_eng` 方法，
  无需改动。
- 行为不变：仅字段访问方式变化，数值结果一致。
- 验证：`cargo check --all-targets` 无错误；`cargo test --lib`（40）、
  `--test qmcalc`（9）、`--test energy`（10）、`--test bondprop`（2）全过。

## 2026-12-08 重构 `hf.rs`（结构化结果 + `times` 数组，不用 Deref）

- `src/qmcal/hf.rs`：`RHFResult` 更名为 `RhfRes`，`calc_uhf` 改为 `run() -> UhfRes`，
  两者字段平铺（`ele_eng`/`nuc_eng`/`converged`/`niter`/`delta_eng`/`coefs`/`basis`/
  `form`），各自提供 `total_eng()`；`UhfRes` 额外有 `nela`/`nelb` 与 `multip()`。
- `src/qmcal/hf.rs`：4 个耗时字段合并为 `pub times: [Duration; 4]`，顺序
  `[int1e, int2e, scf, jk]`（与 `KsRes.times` 一致，只是没有格点项）。
- `src/qmcal/hf.rs`：`UHF` 由 `calc_uhf()` 返回元组改为 `run()` 返回 `UhfRes`，并像
  `UKS` 一样构建 raw 的 `Basis`/`Coefs`（α 块在前、β 块在后）；新增 α≥β 断言。
  `RHF`/`UHF` 保留原有直接字段（`pub mole` 等），未引入包装结构体，也没有
  `Deref`/`DerefMut`（字段直接访问：`res.ele_eng`、`caler.screen`）。
- 调用方：`src/cli/service/qmcal.rs::hf_with` 改为 `res.times` 解构；导出波函数继续
  直接移动 `res.basis`/`res.coefs`。`tests/energy.rs`、`tests/qmcalc.rs` 同步使用扁平
  字段（无需 `.hf.`）。
- 行为变化：RHF 数值不变；UHF 由返回 `(能量, 轨道能, 系数)` 元组改为返回结构化结果，
  并可输出可直接分析的基组/系数（内部仍为简单阻尼 SCF，50 次迭代）。
- 验证：`cargo check --all-targets` 无错误；`cargo test --test qmcalc --test energy`
  全过（9 + 10）。

## 2026-12-08 `qmcal dft --list-funcs` 改为子命令 `qmcal dft list-funcs`

- `src/cli/mod.rs`：新增 `DftCmds` 枚举（`list-funcs`，别名 `list`）；`QmcalCmds::Dft`
  增加可选子命令字段 `cmd: Option<DftCmds>`，移除原来的 `--list-funcs` 标志；
  `-i/--input` 去掉 `required_unless_present = "list_funcs"`，无输入时在 `run_qmcal`
  运行时提示。`run_qmcal` 中改为先匹配 `cmd`（`DftCmds::ListFuncs` 时调用
  `qmcal::func_list()`）。
- 行为变化：`rswfn qmcal dft list-funcs`（旧 `--list-funcs` / `--list` 不再作为标志，
  改为 `list` 子命令别名）；正常计算用法 `rswfn qmcal dft -i <文件> ...` 不变。
- 同步文案：`src/rsxcs/mod.rs` 两处 doc 注释、`README.md` 两处示例改为 `list-funcs`。
- 验证：`cargo build --bin rswfn` 通过；`qmcal dft --help` 显示 `list-funcs` 子命令；
  `qmcal dft list-funcs`、`qmcal dft list`（别名）均正常；无 `-i` 时提示缺少输入文件。

## 2026-12-08 `qmcal basis` 更名为 `qmcal list-basis`

- `src/cli/mod.rs`：`QmcalCmds::Basis` 变体更名为 `ListBasis`，命令名改为
  `list-basis`（`#[command(name = "list-basis", alias = "basis")]`），旧的
  `basis` 作为别名继续可用；`run_qmcal` 匹配分支同步更新。
- `-b` 帮助文案与 `Basis::from_name` / `load_calc_mole` 的提示此前已指向
  `rswfn qmcal list-basis`，无需改动。
- 验证：`cargo check --bin rswfn` 通过；`rswfn qmcal --help` 显示 `list-basis`，
  `rswfn qmcal list-basis` 与旧别名 `rswfn qmcal basis` 均可正常解析。

## 2026-12-08 SCF 初猜改为显式枚举 `Guess`，新增核心哈密顿量初猜

- `src/qmcal/guess.rs`：新增 `Guess` 枚举（`Sad` / `Hcore`）及其 `from_name`、
  `name`、`dmat`（闭壳层总密度）、`udmat`（开壳层 α/β 密度）；新增
  `hcore_cmat`（`C = X · eigh(X H X)`）与 `hcore_dmat`（`D = 2 C_occ C_occᵀ`）。
  `Guess::Sad` 在原子块无法正交化时自动退回 `Hcore`（与原 `sad_dmat` 行为一致）。
- `src/qmcal/hf.rs`：`RHF` 的 `use_sad: bool` 字段改为 `guess: Guess`；
  `RHF::new(mole, guess)` 必须显式指定初猜方法；`run` 改用 `self.guess.dmat`。
- `src/qmcal/ks.rs`：`KS` 的 `use_sad` 改为 `guess: Guess`；
  `KS::new` / `RKS::new` / `UKS::new` 增加 `guess` 参数。开壳层 UKS 用
  `self.guess.udmat`：`Hcore` 对 α、β 分别按电子数填充，`Sad` 按电子数比例拆分
  总密度（闭壳层极限各占一半）。
- `src/qmcal/lks.rs`：`LKS` 增加 `guess` 字段，`new` / `from_name` / `with_grid`
  增加 `guess` 参数；在 π 约化基上实现 SAD（只统计参与 π 轨道的原子核电荷，
  使 π 电子按比例分摊），`Hcore` 直接对角化 π 子块。
- `src/cli/service/qmcal.rs`：`ScfOptions` 增加 `guess`（默认 `Guess::Sad`），
  `hf_with` / `dft_with` / `lks_with` 传给对应计算器。
- `src/cli/mod.rs`：`qmcal hf` / `dft` / `lks` 新增 `--guess <sad|hcore>`（默认 `sad`），
  并在 `run_qmcal` 中用 `parse_guess` 解析。
- 同步调用点：`src/props/moleprop/energy.rs`（`RKS::new` 传 `Guess::Hcore`）、
  `tests/qmcalc.rs`、`tests/energy.rs`。
- 行为变化：此前 RHF 默认 SAD、DFT 因 `use_sad=false` 实际走核心哈密顿量；
  现在 CLI 统一默认 `--guess sad`（DFT 也会先用 SAD），可用 `--guess hcore` 恢复核心哈密顿量。
- 验证：`cargo check --all-targets` 无错误；`cargo test --test qmcalc --test energy` 全过（9 + 10）。

## 2026-12-08 新增 KS-DFT 计算方法文档（typst + pdf）

- 新增 `docs/KS计算方法.typ` 并导出 `docs/KS计算方法.pdf`（typst 0.15.1）：总结 KS 计算的方法流程、原理与各物理量公式：
  - 总体流程（准备/建格点/预计算基函数/初猜/SCF 循环/收尾）；
  - 数值积分格点（径向 Mura–Knowles、Lebedev 角向、径向-角向剪枝、Becke 分区权重）；
  - 格点上基函数值 $chi$ 与梯度 $nabla chi$（raw 布局、sph 壳层笛卡尔->球谐组合）；
  - 密度、梯度与 $sigma$（RKS/UKS）；交换关联能密度/势与 XC 矩阵（GGA、自旋极化）；
  - 库伦/交换矩阵 $J,K$（Schwarz 筛选）；Fock 矩阵与能量公式；
  - SCF 迭代（正交化 $S^(-1/2)$、初猜/SAD、DIIS/阻尼、收敛判据）；UKS 自旋量（$⟨S^2⟩$、多重度）；
  - 参数默认值表（nrad 99、nsph 590、prune、ato_cut 12、screen 1e-11、max_mem 8000 MB、conv 1e-8、max_iter 100）。
- 依据源码：`src/qmcal/ks.rs`、`src/props/gridprop/dftgrid.rs`、`src/rsxcs/`、`src/rsint/engine.rs`、`src/maths/mod.rs`、`src/qmcal/{guess,diis}.rs`。

## 2026-12-08 积分形式按每个壳层的 form 决定，移除 `Basis::int_form`

- `src/base/basis.rs`：不再提供整体的 `Basis::int_form()`；积分形式完全由
  `shls` 中各壳层自己的 `form` 决定。
- `src/rsint/engine.rs`：`Engine::new(mole, screen, max_mem)` 不再接收 `form`。
  每个壳层的分量数 `dims`、归一化因子 `fix`、序号置换 `gidx` 均按该壳层记录的
  `form` 取（raw 布局）。
- 混合形式（l>=2 同时有 sph 与 car，如 5D+10F）：libcint 单次调用只能统一后端，
  所以后端选笛卡尔（只要有 car 壳层），再把 sph 壳层逐轴投影到球谐：
  `to_raw_block` 对每个需要投影的轴做 `T[p,c] = P[c,p]·f_cart[c]/f_sph[p]`，其中
  `P = sph2car_tmat`（高斯分量顺序）并与 libcint↔高斯置换、归一化因子复合；纯 sph /
  纯 car 时 `any_tf=false`，直接调用对应后端，不额外拷贝。
- `src/rsint/rsint.rs`：`calc_int2e("raw")` 同样改为按壳层 form 选后端。
- `src/base/basis.rs`：删除 `unify_form`。`Atos` 本就同时提供 raw/sph/car 三种数据，
  `shl.form` 只是记录；需要其它形式时直接从 `atos` 取或自行设标签即可，不必重建基组。
  原 `unify_form("raw")` 的调用点（hf/ks/lks/writer 需要 owned `Basis`）改用
  `Basis::clone()`；测试需要球谐版基组时直接改 `shl.form` 再 `Basis::new`。
- `src/base/basis.rs`：新增 `Basis::from_name(name, atoms, form) -> Result<Basis, String>`：
  通过 `crate::rsbse::from_name` 按基组名/文件为 `atoms` 加载基组，再把 l>=2 壳层的
  `form` 设为 `sph`/`car`（`raw` 保留数据原样）；新增单测 `from_name_sets_l2_form`。
- 调用方：`Engine::new` 去掉 form 实参；`bondprop`/`moleprop` 能量分解、`UHF`
  统一改用 `"raw"`（与 KS/HF 一致）；`writer::{fch,mfn}` 与 CLI 表头用 `"raw"`。
- `src/qmcal/{hf,ks}.rs`：删除恒为 `"raw"` 的 `int_form` 字段（`RHF`、`RKS`、
  `UKS.base`）；积分统一用 `"raw"` 字面量（`mat1e`、`ao_owners`）。结果结构体的
  `form` 字段保留（固定填 `"raw"`，暂未删以免改 API）。
- `src/qmcal/ks.rs`：`RKSResult` / `UKSResult` 的 5 个耗时字段
  (`time_int1e/int2e/scf/jk/grid`) 合并为 `pub times: [Duration; 5]`，顺序为
  `[int1e, int2e, scf, jk, grid]`；调用方改用数组解构。`RHFResult`/`LKSResult`
  未在本次范围内，保持原字段。
- `src/qmcal/ks.rs`：新增公共结构体 `KS`（格点/积分字段 + `new` + `eao_stats`）；
  `RKS` 与 `UKS` 都持有 `ks: KS` 并 `Deref/DerefMut` 到它，`UKS` 不再用
  `base: RKS`（`self.base.*` → `self.*`）；CLI 的 `caler.base.*` 同步改为 `caler.*`。
- `src/qmcal/ks.rs`：新增 `KsRes`（DFT 结果公共字段 + `total_eng`）；`RksRes`/`UksRes`
  改为持有 `ks: KsRes` 并 `Deref/DerefMut` 到它（`UksRes` 额外保留 `nela`/`nelb`/
  `spin_sq`，`multip` 仍在其上）。读取用 `res.X`（Deref），移动 `basis`/`coefs`
  用 `res.ks.*`（CLI 与测试同步）。
- 新增单测：`engine::tests::cart_projection_matches_sph` 验证“笛卡尔后端 + 逐轴投影”
  与直接球谐后端在缓存/直接两条路径下都一致（<1e-8）；
  `engine::tests::mixed_form_store_matches_direct` 验证真正 sph+car 混合基组的缓存与
  直接路径一致。
- 验证：`cargo check --all-targets` 无错误无 warning；`cargo test` 全过（lib 39、
  atomprop 11、bondprop 2、energy 10、gridprop 3、mocv 2、qmcalc 9、reader 2、doctest 1）。

## 2026-12-08 KS 格点 `_ato` 函数不再按 χ 分块，仍用 rayon 并行

- `src/qmcal/ks.rs`：`rks_rho_ato`、`rks_xcmat_ato`、`uks_rho_ato`、`uks_xcmat_ato`
  不再用 `grid_batch` 把格点切成 χ 分块再做块内矩阵乘；仍用 rayon 并行：
  rho 按格点 `map`；xcmat 因为是对格点求和，改为**按 V 的行** `into_par_iter().map`
  （第 `i` 行只算 `j<=i`，利用对称性少算一半，算完镜像拼回矩阵，无需 `fold`/`reduce`）。分块/显著 AO 路径仍由对应的
  `*_eao` 函数负责（`grid_batch` 仍用于 `RKS::new` 构造分块）。
- 说明：`_ato` 与 `_eao` 都并行；区别是 `_ato` 用全部 AO、不剪枝，`_eao` 用显著 AO
  子块。
- 验证：`cargo check --all-targets` 无 warning；`cargo test --test qmcalc` 9 项全过
  （RKS/UKS/LKS 数值不变，耗时与原来相当）。

## 2026-12-08 双电子积分支持 raw，KS/HF 改用按壳层 form 的 raw 形式

- `src/rsint/engine.rs`：`Engine::new` 接受 `"raw"`，按统一 l>=2 形式解析（s/p 两
  种形式等价，等于 `int_form`），使双电子积分（含 Schwarz 筛选/直接 SCF）支持 raw。
- `src/rsint/rsint.rs`：`calc_int2e` 同样支持 `"raw"`（解析到统一形式）。
- `src/qmcal/guess.rs`：`ao_owners` 增加 `"raw"` 分支（用 `atos.raws`）。
- `src/base/basis.rs`：`unify_form("raw")` 改为不做统一（保留每壳层 form）。
- `src/qmcal/ks.rs`：`ato_wfn_form` 改为 `ato_wfn_raw`，逐壳层按 `shl.form` 求值
  （car 壳层直取笛卡尔分量，sph 壳层由笛卡尔组合）；`RKS`/`UKS` 的 `int_form` 固定
  为 `"raw"`，`nato`/`ato_list`/`ato_rads` 均按 raw 布局；结果 basis 用
  `unify_form("raw")` 即原基组，系数按 raw 存储。
- `src/qmcal/hf.rs`：`RHF` 同样改用 `"raw"`（`int_form="raw"`，ato_list 用 raws）。
- `src/qmcal/lks.rs`：π-only LKS 也改用 `"raw"`（`uplo/nato("raw")`、`atos().raws`、
  `Engine::new(mole, "raw", ..)`、`to_mole`/`expand_coefs` 用 raw；`mat1e_lcs` 与
  `get_tmat_car` 仍是笛卡尔的局部变换）。因 LKS 的 π 判据（局部 x 指数为奇）本就
  建立在笛卡尔分量上，仅对笛卡尔基（raw==car）有意义；球谐 l>=2 基组不适用。
- 说明：`Engine`/`calc_int2e` 的 raw 依赖“l>=2 同属一种形式”的前提；真正混合的
  l>=2 基组（如 5D+10F）在 `mat1e("raw")` 会走 `car_to_raw` 兜底，而块引擎仍按统一
  形式，两者布局会不一致（暂不支持）。
- 验证：`cargo check --all-targets` 无 warning；`cargo test` 全过（lib 78、atomprop
  11、bondprop 2、energy 10、gridprop 3、mocv 2、qmcalc 9、reader 2、doctest 1）。

## 2026-12-08 单电子积分 `raw` 形式改为按壳层 form 直接计算

- `src/rsint/rsint.rs`：`calc_int1e` 拆成 `calc_int1e_std`（"sph"/"car" 后端）与
  `calc_int1e_raw`。`"raw"` 不再手工从笛卡尔投影到球谐：当所有 l>=2 壳层同属一种
  形式时，直接调用该形式（sph 或 car）的 rsint 后端——s/p 壳层两种形式等价，
  raw 布局也与该形式布局一致；仅当 l>=2 同时存在 sph 与 car（如 5D+10F）时，
  才用新增的 `car_to_raw` 兜底逐壳层投影（单次后端无法给出混合块）。
- `src/rsint/mod.rs`：`mat1e`/`mat1e_atms` 直接调用 `calc_int1e(form, cals)`，
  删除不再需要的 `mat1e_sph`、`mat1e_raw`（以及 `btrans` 依赖）。
- `src/base/basis.rs`：`get_smat` 直接分别计算 raw/sph/car，不再从 car 派生。
- `src/qmcal/ks.rs`：修正一处引用已删方法的注释。
- 验证：`cargo check --all-targets` 无 warning；`cargo test --lib`（37）、
  `--test atomprop`（11）、`--test bondprop`（2）、`--test energy`（10）、
  `--test mocv`（2）、`--test qmcalc`（9）全过。

## 2026-12-07 完成 UKS 方法/自由函数拆分并修正 Lebedev 档位语义

- `src/qmcal/ks.rs`：补齐 UKS 各格点函数的自由函数化：
  - `uks_xcmat_eao` 去掉 `&self`，改为与 `uks_xcmat_ato` 一致的显式参数
    `(chi0, chi1, ngrid, weits, blocks, rho, vr_a, …, vs_ab)`；
  - `uks_rho_eao` 的 `blocks: &[Block]` 修正为 `&[GridBlock]`；
  - `uks_rho_ato` / `uks_xcmat_ato` / `uks_rho_eao` 中对 `chi0`/`chi1` 的切片补 `&`
    （否则得到未定长 `[f64]`）；
  - `UKS::calc_rho` 改为接收 `dmat_a`/`dmat_b`，`run` 里补 `use_ao`/`ngrid` 并改为
    直接调用上述自由函数。
- `src/qmcal/lks.rs`：跟随重命名 `grid_rho_ato → rks_rho_ato`、
  `grid_xcmat_ato → rks_xcmat_ato`。
- 修正 Lebedev 档位语义（重构遗留 bug）：`RKS::new`/`UKS::new` 第 4 个参数本应是
  **球面格点数**（与 HEAD 的 `with_grid(radial, angular)`、`energy.rs`、CLI 默认
  590、测试一致），却写成了 `NSPH[lsph]`（按档位索引）——默认 `--angular 590`
  会 `NSPH[590]` 越界 panic。现改为直接使用点数 `nsph`，删除 `NSPH` 依赖。
  - `GridOptions.lsph → nsph`（默认 16 → 590），`cli/mod.rs` 构造处同步；
  - `tests/qmcalc.rs` 恢复原点数：`1 → 74`（`test_rks_c2h4`、
    `test_uks_closed_shell_matches_rks` 的 RKS/UKS）、`5 → 50`
    （`test_spherical_basis_ks_grid`）；`test_uks_open_shell` 的 50 本就正确。
- 验证：`cargo check --all-targets`；`cargo test --lib`（37）、
  `--test qmcalc`（9）、`--test energy`（10）全过。

## 2026-12-07 `KS` 格点缓存的 AO 归属/半径字段改名

- `src/qmcal/ks.rs`：把 `KS` 的字段 `ao_atm` 改名为 `ato_atms`、`ao_r` 改名为
  `ato_rads`（与文件内已有的复数命名一致，含义为“每个原子轨道的归属原子 / 有效
  半径”）；同步修改 `with_grid_prune` 中的局部变量、结构体初始化与 `block_sig`
  中的 `self.ato_rads`。`ao_by_atm` 保持不变。
- 验证：`cargo check --lib` 通过，无 warning。


## 2026-12-07 移除 `use-rsxcs`/`use-dftxclib` 特性，统一走外部 `rsxcs`

- `Cargo.toml`：`rsxcs` 改为必选依赖（去掉 `optional`），删除 `dftxclib` 依赖与整个
  `[features]` 段（`default` / `use-rsxcs` / `use-dftxclib` 都不再需要）。
- `src/rsxcs/mod.rs`：删除 `compile_error!` 与全部 `#[cfg(feature = ...)]` 分支；
  `eval_rks`/`eval_uks` 固定由 `rsxcs.rs` 提供；`supported()`/`external_funcs()`
  只保留外部 `rsxcs` 的实现。
- 删除 `src/rsxcs/hand.rs`（`DFTxclib.F` 直译的内置后端），程序不再保留手写的
  备选后端。
- **VWN3 保留并移到 `src/rsxcs/vwn3.rs`**：`rsxcs` 的 `lda_c_vwn_3` 自旋插值与
  Gaussian 不一致（未极化极限退化为 VWN5），直接替换会让 B3LYP/6-31G(d) 乙烯总
  能量由 -78.5875 偏到约 -78.5294 Ha（约 58 mHa）。为保持 “B3LYP 与 Gaussian 一致”
  的既有行为与测试，VWN3 仍用原实现（`rsxcs.rs` 在 `Vwn3` 分量处调用它）。
- `src/cli/mod.rs`、`docs/密度泛函.md`、`docs/键能量.typ`、`README.md`：删去对
  `use-rsxcs`/特性开关的描述；`键能量.pdf` 重新导出。
- 验证：`cargo test --lib`（37）通过；`cargo test --test qmcalc`（9，含 B3LYP 乙烯、
  开壳层苯负离子）通过；`cargo check --all-targets` 无错误。

## 2026-12-04 修正 `ato_extent` 中的指数错误并理顺变量名

- `src/qmcal/ks.rs` 中 `ato_extent` 的径向包络在改名为 `sph_max` 时被误写成
  `(-alp * sph_max).exp()`，实际应为 `(-alp * r * r).exp()`：`sph_max` 是 `r^l`，
  代入后仅 `l = 2` 偶然正确，其余角动量都算成了 `e^{-α r^l}`，导致有效半径失真、
  进而影响格点剪枝。
- 恢复指数为 `-α r²`，并把 `r^l` 改名为语义准确的 `r_pow_l`（它是径向幂，真正的
  角向因子绝对值 ≤ 1 被隐式吸收），径向包络和 `rad_val` 改为 `rad_sum`。
- 保留 `ang` / `alp` / `coe` 改名（与 `Ato.ang`、`Ato.alps`、`coes` 字段一致）。
- 验证：`touch src/qmcal/ks.rs && cargo check` 通过，无 warning。

## 2026-12-04 修正 `ato_wfn_form` 中导数布局的注释

- `src/qmcal/ks.rs` 中 `wfn1` 的注释原写作 `[[x_1,y_1,z_1]^T, [x_2,y_2,z_2]^T, ...]`，
  对应的是按 AO 分组的 `i*3+r` 交错布局，与实际使用的方向优先布局 `r*nato+i` 相反。
- 改为说明：概念上是 `3×nato` 矩阵 `M[r][i] = ∂φ_i/∂x_r` 的行优先展开
  `[∂xφ_0..∂xφ_{n-1} | ∂yφ_0.. | ∂zφ_0..]`，`r = 0,1,2` 对应 `x,y,z`。
- 仅改注释，无行为变化。

## 2026-11-27 基组模块目录恢复为 `src/rsbse/`

- 按使用者要求，把 `src/basis/` 改回 `src/rsbse/`（`pub mod rsbse`）；运行时生成的基组
  目录仍叫 `basis/`，两者不同层级，不要混淆。
- 同步位置：`src/lib.rs` 模块声明与文档链接、`src/main.rs`（`mod rsbse;` / `rsbse::init();`）、
  `src/cli/service/qmcal.rs`、`src/props/moleprop/energy.rs`、`src/reader/{gjf,log}.rs`、
  `.gitignore`（`!src/rsbse/data/*.txt`）。
- 上一条记录中的 `src/basis/…` 路径现为 `src/rsbse/…`（功能与行为不变）。
- 验证：`cargo check --all-targets` 无 warning；`cargo test --lib`（37）与
  `cargo test --bin rswfn`（78）通过；`qmcal list-basis` 仍会自动创建 `basis/` 并列出 8 个基组。

## 2026-11-27 去掉 rsbse：内置基组 + 运行时可编辑的 basis/ 目录

- 删除 `rsbse` 依赖（以及仅为它引入的 Linux vendored OpenSSL）与 `use-rsbse` 特性，
  `default` 只剩 `use-rsxcs`。
- `src/rsbse/` 改名为 `src/basis/`（`pub mod basis`），不再依赖外部数据库：
  - 内置 8 个常用基组（`src/basis/data/*.txt`，`include_str!` 嵌入）：`6-31G`、
    `6-31G(d)`、`6-31G(d,p)`、`6-311G(d,p)`、`cc-pVDZ`、`def2-SVP`、`def2-TZVP`、`STO-3G`；
  - `basis_dir()`：可执行文件所在目录下的 `basis/`（`RSWFN_BASIS_DIR` 可覆盖）；
  - `init()`：程序入口调用，首次创建目录时把内置基组导出为 `<名字>.txt`；
  - 查找顺序：显式文件路径 → `basis/` 下的同名文件 → 内置基组（文件优先）；
  - `basis_entries()` / `supported_names()`：内置 ∪ 文件，按名字排序并合并同名项；
  - `basis_key()` 处理常见别名（`6-31G**`↔`6-31G(d,p)`、`def2svp`↔`def2-SVP` 等）。
- `rswfn qmcal list-basis`（`basis` 的别名）：列出「基组名 + 来源（内置 / 文件 / 内置 + 文件）」
  和当前 `basis/` 目录；不再有 BSE 全库目录与 ✓ 标记。
- `-b` 既接受基组名，也接受基组文件路径；错误提示同步。
- 删除 `src/basis/data/basis_names.txt`（776 行 BSE 名单）与全部下载/缓存代码。
- `.gitignore` 例外改为 `!src/basis/data/*.txt`；README、`docs/pi电子能量.{typ,md}` 同步，
  并重新导出 PDF。
- 测试：`src/basis` 用例改为内置基组 + 别名 + 文件优先 + 列表合并；
  `reader::log` 的作业行断言改为规范名 `6-31G(d)`。
- 验证：`cargo test --lib`（37）、`cargo test --bin rswfn`（78）通过；`list-basis` 首次运行
  创建 `basis/` 并导出 8 个 txt；`-b sto-3g` 与 `-b target/debug/basis/STO-3G.txt` 结果一致；
  将 `def2-SVP.txt` 覆盖为 STO-3G 数据后 `-b def2-SVP` 得到 36 个基函数（文件优先生效）；
  自定义 `my-test.txt` 会列为「文件」并可直接 `-b my-test` 使用。

## 2026-11-27 `qmcal basis` 列出 BSE 全库并标记本地可用

- 新增内置目录 `src/rsbse/data/basis_names.txt`（776 个基组名，来自 BSE
  `/api/metadata` 的 `display_name`，一行一个），因此无数据包、无网络也能列出全库。
- `src/rsbse/mod.rs`：
  - `all_basis_names()`：目录快照 ∪ 本地 BSE 数据，按归一化名排序去重；
  - `supported_names()` 改为 `all_basis_names()` 的兼容别名（顺带让 gjf 作业行能识别全库基组名）；
  - 新增 `LocalBasis` / `local_basis()`：判断某基组是否**本地可用**（内置 / 本地 BSE 数据 / 已下载缓存）；
  - 名字归一化统一走 `bse_name()`，所以 `6-31G**` 与 `6-31g(d,p)` 视为同一个基组；
  - 拆分 `cache_key` → `cache_prefix` + `sanitize`，供缓存扫描复用。
- `rswfn qmcal basis`（新增别名 `list-basis`）：输出两列——`✓ ` / 空格 + 基组名，
  标题给出“共 N 个，其中本地可用 M 个”，备注解释标记含义；未装 BSE 数据时额外提示如何安装。
- 测试：新增 `basis_catalog_lists_all_names`（目录需 >100 条、含 `def2-SVP`/`6-31G*`/`cc-pV5Z`、
  按归一化名有序且无重复、内置基组必须标记为本地可用）。
- 验证：`cargo test --lib`（37）、`cargo test --bin rswfn`（78）通过；
  `rswfn qmcal basis` 输出 776 行，10 行带 ✓（8 组内置数据覆盖 10 个 BSE 名字）；
  `rswfn qmcal list-basis` 别名可用。

## 2026-11-27 基组：内置常见基组 + 按需下载

- 回答“一定要下载完整数据包吗”：不用。改为三层查找：
  1. **内置常见基组**（随程序发布，离线可用）：`STO-3G`、`6-31G`、`6-31G(d)`、
     `6-31G(d,p)`、`6-311G(d,p)`、`cc-pVDZ`、`def2-SVP`、`def2-TZVP`（H–Kr，全电子）；
  2. 本地 BSE 数据（若用户装过 `bse fetch-data` / 设了 `BSE_DATA_DIR`）；
  3. **按需下载单个基组**：BSE REST API `…/api/basis/<name>/format/gaussian94?elements=…`，
     只下载分子涉及的元素，写到缓存目录（`RSWFN_BASIS_CACHE`，否则平台缓存目录）。
- 数据文件：`src/rsbse/data/*.txt`（Gaussian94 文本，来自 BSE v0.12），
  用 `include_str!` 嵌入；`.gitignore` 增加 `!src/rsbse/data/*.txt` 例外。
  （上一版曾把内嵌基组全部删除，本版按需求重新内置一组常用基组，
  但仍以 BSE 为唯一基组来源，不再维护自写基组文件。）
- `src/rsbse/mod.rs`：新增 `builtin_names()`、`builtin_basis()`、`downloaded_basis()`、
  `cache_dir()`、`cache_key()`、`element_list()`、`url_encode()`；
  `from_name` 改为三层回退；`supported_names()` = 内置 + 本地 BSE（不联网）。
  `6-311G**`（即 `6-311G(2df,2pd)` 的常见写法）也加入名字映射。
- `qmcal basis`：默认列出内置基组（无数据也可用），有本地 BSE 数据时并入全库；
  提示其他基组在 `-b` 首次使用时自动下载并缓存。`-b` 帮助文案同步。
- 测试：新增 `builtin_basis_sets_parse`（逐个解析内置基组，并验证 `from_name` 离线可用）；
  `reader::gjf::parse_basis_only_line` 去掉“无数据则跳过”，因为内置名已能识别。
- 验证：`cargo test --lib`（36）、`cargo test --bin rswfn`（77）通过；
  `rswfn qmcal hf -i moles/C6H6.fch -b sto-3g` 离线跑通；
  用预置缓存文件验证了缓存命中路径（本机直连 BSE 被网络策略阻断，
  但 API 端点/参数已用 curl 验证，内置数据就来自同一端点）。

## 2026-11-27 移除内嵌基组，基组统一走 BSE

- 按“只用 rsbse”的决定，删除 `src/rsbse/txts/`（6-31G(d,p) / def2-SVP / STO-3G 三个
  内嵌基组）以及生成它们的 `build.rs`；`include!(basis_sets.rs)`、内嵌后端分支与
  回退逻辑一并移除。
- `Cargo.toml`：`rsbse` 改为必选依赖，删除 `use-rsbse` 特性（`default` 只剩 `use-rsxcs`）。
- `src/rsbse/mod.rs`：`from_name` / `supported_names` / `bse_available` 只走 BSE；
  `bse_name` 仍把 `6-31g(d,p)`、`6-31g(d)` 映射到 BSE 的 `6-31G**` / `6-31G*`。
  使用前需要本地 BSE 数据（`bse fetch-data`，或 `BSE_DATA_DIR` 指向现有目录）。
- `rswfn qmcal basis`：未检测到 BSE 数据时直接报错并提示安装方式；有数据时标题
  标注 “Basis Set Exchange”，只列 BSE 全库（不再混入内嵌基组名）。
- `-b` 的帮助文案改为“来自 BSE 数据库 … 用 `rswfn qmcal basis` 查看全部”（hf/dft/lks 三处）。
- 测试：删除内嵌基组的 3 个用例；`test_read_gaussian_basis` 改为内联 STO-3G 文本，
  仍覆盖 `read_basis` / `from_text`；BSE 用例去掉 cfg、无数据时跳过；
  `reader::gjf::parse_basis_only_line` 需要基组清单才能识别“基组单独成词”的写法，
  无 BSE 数据时跳过。
- `.gitignore` 去掉 `!src/rsbse/txts/*.txt`；README 的 Feature flags 章节改为
  “Basis sets and functionals”，说明基组只来自 BSE 且需要安装数据。
- 验证：`cargo check --all-targets` 无 warning；`cargo test --lib`（35）、
  `cargo test --bin rswfn`（76）通过；用临时 `BSE_DATA_DIR` 验证 `rswfn qmcal basis`
  只列出 BSE 名字（4 个假条目），无数据时给出安装提示。

## 2026-11-27 修复 rsbse 后端未生效（`use-rsbase` → `use-rsbse`）

- 现象：默认启用 `use-rsbse`（BSE 数据库）时，`rswfn qmcal basis` 只列出内嵌
  `src/rsbse/txts` 的 3 个基组，与“BSE 全库”的预期不符。
- 根因：`src/rsbse/mod.rs` 的 cfg 判定写成了 `use-rsbase`，与 `Cargo.toml` 声明的
  `use-rsbse` 不一致，所以 BSE 分支从未参与编译；该分支引用的 `rsbse_ext` 别名也
  未定义。notes 里早先记的“遗留：`use-rsbase` 未声明”就是这个。
- 修复：
  - cfg 全部改为 `use-rsbse`，并补 `#[cfg(feature = "use-rsbse")] use ::rsbse as rsbse_ext;`；
  - `Options` 改用公开字段（0.12.1 没有 `header()` 方法）；
  - 改为“BSE 优先 + 内嵌回退”：`from_name` 先查 BSE，失败或缺元素时回退 `txts`；
    `supported_names` 返回两者并集（按归一化名去重、排序）；
  - 新增 `bse_available()`；`qmcal basis` 未装 BSE 数据时给出安装提示
    （`bse fetch-data` / `BSE_DATA_DIR`），装了则标注来源；
  - 内嵌数据改为无条件 include（作为回退后端），新增 `embedded_basis_fallback` 测试。
- 顺带修复 `Cargo.toml`：`use-rsint` 特性与已必选的 `rsint` 依赖冲突，导致清单
  无法解析（`dep:rsint` 要求 optional）；按 0.2.0 的既定设计删除该特性与 default 项。
- 验证：`cargo test --lib`（36）、`cargo test --bin rswfn`（77）全部通过；无
  `unexpected cfg` 告警；用临时 `BSE_DATA_DIR`（伪造 METADATA.json）验证并集与去重：
  列出 6 个基组并标注“内置 + BSE”；本机未装 BSE 数据时列出 3 个内置基组并提示安装方式。

## 2026-11-27 qmcal 增加基组/泛函清单

- 新增 `rswfn qmcal basis`：列出当前构建可用的全部基组（`rsbse::supported_names()`，
  内置后端即 `src/rsbse/txts` 下收录的基组）。
- `rswfn qmcal dft` 新增 `--list-funcs`（别名 `--list`）：列出内置名（svwn5/blyp/
  bp86/pbe/pbe0/b3lyp）与外部 libxc 泛函（名称/家族/类型/说明）。因为要能不带输入
  文件运行，`-i/--input` 改为 `required_unless_present = "list_funcs"`。
- 库层：`src/rsxcs/mod.rs` 新增 `XcFunc::describe()` 与 `ExternalFunc` /
  `external_funcs()`（内置后端下为空），供清单渲染复用。
- 服务层：`src/cli/service/qmcal.rs` 新增 `basis_list()` / `func_list()`，均为普通
  `Report`，所以 `--json` 也可用。
- README 补充两个发现性命令；TUI 菜单暂未加（与 `list` 一样只属于 CLI 辅助命令）。
- 验证：`rswfn qmcal basis`、`rswfn qmcal dft --list-funcs`、`rswfn qmcal dft --json`、
  `rswfn qmcal dft`（无 `-i` 时仍报缺少 `--input`）、`rswfn list`。

## 2026-12-02 能量分解直接吃自算波函数，并支持 HF

- `rsxcs`：`XcFunc` 新增 `HF` 变体——没有 DFT 分量（`parts()` 为空）、
  `exact_x() = 1`、`is_hybrid() = false`；`from_name` 识别 `hf`/`rhf`/`uhf`，
  高斯作业行里的 `RHF`、`UHF` 现在也能被识别（此前一率报「文件中未识别到交换相关泛函（可能为 HF）」）。
  `HF` 不进 `ALL`/`supported_names()`：它不是 DFT 泛函，`qmcal dft -f hf`
  虽能跑通但等于用格点做 RHF，SCF 仍应用 `qmcal hf`。
- `qmcal::ks::RKS::xc_eng` 在 HF 下直接返回 0，不再求格点密度；`qmcal dft -f hf`
  会被直接拒绝并提示用 `qmcal hf`（否则会白跑一遍格点）。
- `props/moleprop/energy.rs`：新增 `prepare(mole, func)` 作为唯一解析入口
  （显式泛函优先，否则按旧逻辑读 log/out/fch/fchk），以及 `xc_engs`
  （HF 下跳过 `RKS` 构造，其它泛函仍只建一次格点）。`Calculator` 新增
  `with_func`/`set_func` 与 `func: Option<XcFunc>` 字段。
- `props/bondprop/energy.rs` 同步新增 `with_func`/`set_func`；`energy_v1`、
  `energy_v2` 的 `bond_parts` 改为接收 `Option<XcFunc>` 并共用 `prepare`。
  核排斥能改由 `Atoms::nuc_eng()` 计算，HF 分解因此完全不碰格点。
- `writer/fch.rs`：`FchWriter` 新增 `route: Option<String>`；`qmcal hf` /
  `qmcal dft` 导出的 fch 头部写一行 `#p r{method}/{basis}`（开壳层用 `u`，
  基组名未知时写 `#p rhf`），读回即可被能量分解识别，不必再传 `--func`。
- CLI：`bondprop energy`、`moleprop pi-energy` 新增 `-f/--func`（`hf`、`b3lyp` 等）；
  TUI 对应表单新增「泛函（留空从文件读取，可填 hf）」文本框。README 示例同步。
- 测试（`tests/energy.rs`，4 个新用例）：RHF/6-31G(d) 乙烯的键分解与 π 分解
  闭合误差 < 1e-8、`E_cross_xc` 严格为 0、`E_total` 复现 SCF 总能量（< 1e-6）；
  写 fch 后不传 `--func` 也能分解；无来源文件且无泛函时报错提示 `--func`。
- 验证：`cargo check --all-targets --locked` 通过，`cargo test --locked` 全部
  通过（qmcalc 8/8、energy 8/8、bondprop 2/2、gridprop 3/3、mocv 2/2、
  reader 2/2、doc-test 1/1）；实机 `rswfn qmcal hf -i moles/C2H4.out -o c2h4.fch`
  后再 `rswfn bondprop energy 1 2 c2h4.fch`，总能量 -78.0310681053 Ha 与 SCF 的
  -78.0310681238 Ha 相差 1.8e-8，`ΔE_xc` 为 0；`qmcal dft`（B3LYP）导出的 fch
  头部为 `#p rb3lyp`，分解总能量 -78.5874477 与 SCF -78.5874593 相差 1.2e-5 Ha
  （数值格点误差，与旧行为一致）。
- 文档：新增 `docs/能量分解接口.typ`（含片段间 EDA 的路线图），并更新
  `docs/键能量.typ`、`docs/pi电子能量.typ` 中关于 `prepare_log` 与适用范围的描述。
- 已知问题（未在本次处理）：`props/fragprop/energy.rs::EIEBA` 仍是未接线的
  片段静电能雏形，第 29 行把 `fragB` 写成了 `fragA`，且电子-电子项是
  O(N_g²) 双循环，等做片段模块（EDA L0）时一并重写。


## 2026-12-03 π 片段支持“仅 π 分子轨道”（`--pi-mo`）与单原子 LKS 修复

- `bondprop energy --pi pocv|mocv --pi-mo`：在 π 投影后只保留 π 权重 > 0.9 的占据
  轨道（权重用 cᵀSc 计算），丢掉 σ 轨道的小 π 分量。对平面共轭分子（乙烯/苯）σ 的
  π 投影本来就是零，因此结果与不带 `--pi-mo` 相同；该开关用于把“只保留 π MO”
  的意图显式化，并便于处理有 σ–π 混合的体系。
- `bondprop energy --pi ... --pi-norm N`：把片段 π 密度按 λ = N / Tr(D·S) 归一化到
  N 个电子（形状不变）。用于“该片段只放 N 个 π 电子”的模型；注意块度规 Tr(D·S)
  与 Mulliken 布居不同（乙烯 C1：0.737 vs 0.995），归一化会改变密度幅度。
- 单原子 LKS 修复见下一条：`direction::LCS` 对空邻居返回 `None`，`tests/qmcalc.rs`
  新增 `test_lks_single_atom`。
- 实机：乙烯 C1–C2 `--pi pocv --pi-mo`：`E_bond=-10.652352` Ha、`E_nuc=+14.321480` Ha；
  只留两个 C 核做 LKS（C2 片段、2 π 电子、π 约化基 8/30）：`E_π=-12.639954` Ha、
  `E_nuc=+14.321480` Ha。两者差约 2 Ha，是 π MO 在 2 核场里的轨道弛豫。
- 测试：`cargo test --test energy` 10/10、`--test qmcalc` 9/9 通过。

## 2026-12-03 单原子 LKS：空邻居的局部坐标系保护

- `src/props/atomprop/direction.rs`：`LCS` 在 `atoms.nebs(atm)` 为空时直接返回 `None`。
  此前孤立原子会走到 `Atoms::cent(&[])`，空列表除零得到 NaN，在 `Vec3::from_arr`
  的断言处崩溃（`qmcal lks` 单原子输入必崩）。
- 行为：单原子没有平面可定义 π 方向，`LKS` 会按既有逻辑退回 `RLCS`（随机但确定的坐标系）；
  单原子体系旋转不变，能量可复现。
- 测试：`tests/qmcalc.rs::test_lks_single_atom`（C 原子、6-31G(d,p)、2 个 π 电子：
  π 约化基 4/15、SCF 收敛、轨道能有限），`cargo test --test qmcalc` 9/9 通过。
- 实机：`rswfn qmcal lks -i C.xyz -b 6-31G(d,p) --npi-elec 2` 给出
  `E_π = -7.504928 Ha`、占据 π 轨道 `-3.088182 Ha`（单核，E_nuc = 0）。
  注意这是 p_z² 的 2 电子闭壳层模型；孤立 C 原子的 π 成分只有 1 个电子，
  单电子能量由 `examples/atom_pi_1e.rs` 在 p_z 子空间解 `H c = ε S c` 给出：
  `ε = -4.127052 Ha`（单电子无 e-e，即裸核模型的 α）。

## 2026-12-02 键能量分解新增 π 版本（`--pi pocv|mocv`）

- `src/props/bondprop/energy_v2.rs`：新增 `PiMethod`、`bond_parts_pi`、`decompose_pi`。
  π 投影（POCV/MOCV）后只保留成键两原子的系数得到 `D_bond = P D_π P`，
  `D_rest = D_π − D_bond`；电子-核吸引与核-核排斥仍只保留两个原子，
  `E_bond + E_rest + E_cross = E_elec` 精确成立。
- `src/props/bondprop/energy.rs`：公开 `bond_parts_pi` / `bond_energy_pi`。
- CLI：`rswfn bondprop energy 1 2 x.fch --pi pocv|mocv`（自动启用两核模型）；
  两个原子序号相同时（`1 1`）表示单原子 π 片段：只保留一个原子的 π 系数与一个核，
  `E_nuc = 0`。TUI「键能量分解」新增「π 方法」文本框；README 示例同步。
- 说明：`E_bond` 是"两原子 π 密度块在它们自己的核场里"的能量，不做归一/重优化，
  与 BLW 的块内变分不是一回事；`E_total` 含两核排斥，是模型量，不是键能。
- 测试：`tests/energy.rs::test_bond_energy_pi_v2_c2h4`（乙烯 C1–C4：分解闭合、
  POCV 的 `E_rest` 为 0、`E_nuc` 只含两核）与
  `test_bond_energy_pi_atom_c2h4`（单原子：闭合、`E_nuc = 0`、`E_rest` 为另一碳的 π 密度）；
  `cargo test --test energy` 10/10 通过。
- 验证：苯 C1–C2 `--pi pocv`：`E_bond=-9.393468` Ha、`E_nuc=+13.643108` Ha；
  乙烯 C1–C2：`E_bond=-10.652352` Ha、`E_nuc=+14.321480` Ha；单原子苯 C1：
  `E_bond=-2.571316` Ha（0.7319 e），乙烯 C1：`E_bond=-2.572926` Ha（0.7367 e）。
  不带 `--pi` 的 `--pair-nuc` 结果不变（苯 C1–C2 `E_bond=-88.5209641603` Ha）。

## 2026-11-30 键级分解固定保留其余原子系数

- `bondprop::order::Calculator::decom` 去掉 `keep_other` 参数，固定保留其余原子的
  轨道系数（只对 `ai`、`aj` 两个原子做 σ/π/δ/φ 投影）。
- 服务层 `decom` 去掉 `pair_only` 参数；CLI 移除 `--pair-only`；TUI「键级分解」
  移除「仅保留这两个原子」开关。README 同步。
- 验证：乙烯 C1–H2 σ 键级固定为 `0.945161`（保留其余原子系数）；
  `cargo test --test bondprop` 通过。

## 2026-11-30 键级分解默认保留其余原子系数

- 默认行为改为 `keep_other = true`：`bondprop order decom` 现在默认保留其余原子的
  轨道系数（参与键级的环境贡献）。
- CLI 选项由 `--keep-other` 改为 `--pair-only`：指定后只保留这两个原子的系数，
  其余原子置零。TUI「键级分解」同步为「仅保留这两个原子」开关（默认关）。
- 服务层 `decom` 的参数改为 `pair_only`，内部取反后传给库函数
  `Calculator::decom`。

## 2026-11-30 键能量分解与 π 能量分解支持 fch/fchk 输入

- `props/moleprop/energy.rs`：`prepare_log` 从「仅支持 log/out」扩展到
  log/out/fch/fchk；fch/fchk 的泛函从头部作业行读取，log/out 仍走 route 行。
- `reader/fch.rs`：新增 `FchReader::read_gau_job`，在前 8 行中寻找含泛函的作业行
  （高斯 fchk 第 2 行形如 `SP RB3LYP ... 6-31G(d)`）；本程序写出的 fch 没有该行，
  此时返回 `None` 并给出提示。
- CLI 文档同步：`bondprop energy` 与 `moleprop pi-energy` 的 filepath/帮助文本。
- 验证：`rswfn bondprop energy 1 2 C6H6.fch`、`--pair-nuc` 与
  `moleprop pi-energy C6H6.fch` 均可运行；`E_total=-232.2473537` 与 log 的
  `-232.2473851` 一致。新增 `tests/energy.rs::test_bond_energy_fch_c6h6`。

## 2026-11-30 键级分解新增 keep-other 开关

- `props/orbtprop/obtmat.rs`：`Calculator::mocv` 新增 `keep_other` 参数。为真时
  `cmat_mocv` 从原始球谐系数拷贝，只覆盖 `stms` 中原子（即键级分解的两个原子）
  的系数，其余原子保持原值；为假时仍是原行为（其余原子系数置零）。
- `props/bondprop/order.rs`：`Calculator::mocv`、`decom` 透传 `keep_other`；
  `bound` 与 `dev` 中的调用传 `false`；`obtmat::pi_mocv` 与 `charge::mocv` 也传
  `false`，保持原有行为。
- CLI：`rswfn bondprop order decom ... --keep-other`；TUI「键级分解」新增
  「保留其他原子系数」开关。服务层标题与备注同步。
- 验证：乙烯 C1–H2，σ 键级在只保留两原子时为 `1.101891`，`--keep-other` 时为
  `0.945161`；`cargo check --all-targets` 通过。

## 2026-11-30 键能量分解 v2：核只保留成键两原子

- 新增 `src/props/bondprop/energy_v2.rs`：沿用 v1 的密度分解（`D_bond` / `D_rest`），
  但单电子哈密顿量的电子-核吸引只来自成键的两个原子，`E_nuc` 也只计这两个原子
  之间的核排斥。`E_bond + E_rest + E_cross = E_elec` 仍然精确成立。
- `src/rsint/mod.rs`：新增 `RsInt::mat1e_atms`，计算时把非指定原子的核电荷临时置零，
  从而只保留指定原子核的电子-核吸引（重叠/动能不受影响）。
- `props/bondprop/{mod,energy}.rs`：注册 `energy_v2`，公开
  `Calculator::bond_parts_v2` 与 `Calculator::bond_energy_v2`；`bond_parts` 仍走 v1。
- CLI：`rswfn bondprop energy ... --pair-nuc` 使用 v2；TUI「键能量分解」新增
  「仅保留成键两原子核 (v2)」开关。报告中 v2 的 `E_nuc` 标注为「仅两原子」。
- 测试：`tests/energy.rs` 新增 `test_bond_energy_v2_c2h4`，验证分解闭合、`E_nuc`
  等于两原子核排斥，且与 v1 的 `E_nuc` 不同。

## 2026-11-28 删除未使用的 `space` 模块

- 删除 `src/space.rs`（`get_grids` / `a2m_weits` / `calc_EIEBA`）。该模块经搜索全仓
  均无调用方，且相同功能已在 `props/gridprop/dftgrid.rs`（`Calculator::a2m_weits`）与
  `props/gridprop/topolog.rs`（`Calculator::get_grids`）中各自实现。
- `lib.rs`：移除 `pub mod space;` 及其模块文档列表中的对应条目，避免残留断链。
- 仅库受影响（二进制原本就不编译 `space`）；`cargo check --lib --all-features` 通过。

## 2026-11-28 将 `service/` 与 `report.rs` 也移入 `src/cli/`

- 目标：让 `src/cli/` 成为「整个终端应用」的边界——删除它即剩下去掉终端入口的纯库代码
  （`lib.rs` 里的 `base/datas/props/...`）。`service` 与 `report` 之前只参与二进制
  编译、不在 `lib.rs` 中，故归入 `cli/` 更符合这一分层。
- 移动：`src/service/` → `src/cli/service/`（含 8 个文件）；`src/report.rs` →
  `src/cli/report.rs`。
- `main.rs`：移除 `mod report; mod service;`（现在都挂在 `cli` 下）。
- `cli/mod.rs`：声明 `pub mod report; pub mod service;`；引入改为
  `use self::report::{...}`、`use self::service::{atomprop, ...}`（因 `pub mod` 已把
  `service` 带入作用域，`service::load_mole` 照常可用）。
- `cli/tui.rs`：`use super::report::Report;`、`use super::service::{...}`。
- `cli/viewer.rs`：`crate::service::load_mole` → `super::service::load_mole`。
- `cli/service/*.rs`：`crate::report` → `crate::cli::report`（9 处）。
- 注：`service`/`report` 本身与终端无关，只是当前仅服务于该应用；若将来要把分析
  API 暴露给其它前端，应将二者从 `cli/` 提到库（`lib.rs`）。
- `cargo check --bins` / `--all-targets` 通过。

## 2026-11-28 将 CLI / TUI 归入 `src/cli/` 目录

- 新建 `src/cli/`，把顶层 `cli.rs`、`tui.rs`、`viewer.rs` 移入为
  `cli/mod.rs`、`cli/tui.rs`、`cli/viewer.rs`。`viewer` 为 CLI 与 TUI 共用的
  终端分子查看/渲染逻辑，随二者一起归档。
- `main.rs`：移除 `mod tui; mod viewer;`，TUI 入口改为 `cli::tui::run(...)`；
  `cli::main()` 不变（`mod cli;` 现在解析到 `src/cli/mod.rs`）。
- `cli/mod.rs` 声明 `pub mod tui; pub mod viewer;`（`viewer` 因 `pub mod` 已在
  作用域内，删去多余的 `use self::viewer;`）；`cli/tui.rs` 的引入改为
  `use super::viewer::{self, View};`。
- `report.rs`、`service/`、`dev.rs` 当时留在顶层：`report` 与 `service` 被后端和
  前端共用，`dev` 为开发调试工具（后续已按需求把 `report`/`service` 移入 `cli/`，见上条）。
- `cargo check --bins` / `--all-targets` 通过。

## 2026-11-27 发布 v0.2.1

- 版本 0.2.0 → 0.2.1（`Cargo.toml`、`Cargo.lock`；README 与 `docs/install.md`
  里「已发布 / 最新版本」和示例命令同步为 0.2.1）。
- 本批发布包含此前未发布的改动：库文档注释补全（`missing_docs` 归零）、移除
  GitHub Actions workflows、球谐 5D/7F 基组的 KS 格点求值、TUI 运行层与 F3 结果弹窗
  改版、`list` 命令与 README 命令同步。
- 流程：`sh scripts/release.sh`（Windows 本机 + WSL 交叉编译，打 tag `v0.2.1`，
  上传 GitHub Release 与阿里云 OSS），随后 `cargo publish`。
- 修复 `dist/` 跨版本残留：首次上传时旧的 `rswfn-0.2.0-*` 归档还在 `dist/` 里，
  脚本按 `dist/*` 生成 `SHA256SUMS` 并全量上传，导致 v0.2.1 的 Release / OSS 目录
  混入 0.2.0 资产。现在 `release.sh` 打包前会删掉文件名不是 `rswfn-$VER-` 的旧归档。

## 2026-11-27 补全库文档注释（`cargo doc` 无缺失文档）

- 为公开 API 补充中文文档注释：模块、结构体及其字段、枚举及变体、常量、静态表、
  函数/方法（含 `# Parameters` / `# Returns`），覆盖 `base`、`datas`、`reader`、
  `writer`、`props`、`qmcal`、`rsbse`、`rsxcs`、`maths`、`editor` 及 `lib.rs`。
  以 `RUSTDOCFLAGS="-W missing_docs" cargo doc` 校验，缺失文档由 343 项降为 0。
- 修复文档告警：`Vec<f64>` 等未闭合 HTML 标签、裸 URL、指向私有项的坏链接。
  给 `pub mod` 加外层 `///` 会让该模块文件内 `//!` 的文档链接在父作用域解析（如
  `Reader`/`XcFunc`/`mc` 变为无法解析），故 `reader`、`rsxcs`、`maths::{march, optim}`
  只保留文件内 `//!` 说明模块，未再加外层 `///`，坏链接随之消除。
- `build.rs` 为生成的 `BASIS_SETS` 静态表补一行文档注释。
- 遗留：`src/rsbse/mod.rs` 中 `use-rsbase` 特性未在 `Cargo.toml` 声明，
  `cargo doc` 仍报 6 处 `unexpected cfg` 告警（与文档无关，未改动）。

## 2026-11-26 F3 改为独立结果弹窗（含历次全部结果）

- 新增 `Snapshot { label, cli, time, text }` 与 `App.history: Vec<Snapshot>`：
  每次任务成功后在 `poll_job` 里把结果快照存入，最新的在末尾。
- `Overlay` 新增 `Results { index, scroll }` 变体；`F3` 不再切 `Mode::Result`，
  而是打开这个弹窗（任意时刻可用，弹层里也可用）。
- 弹窗内容：标题 `F3 计算结果 2/5 · 时间 · 任务名`，首行 `等价命令: rswfn …`，
  正文为结果文本；按键 `↑↓/PgUp/PgDn` 滚动、`←/→`（或 `[`/`]`）切换历次结果、
  `c` 复制（OSC 52 + 文件兜底）、`s` 保存、`Esc/q` 关闭。
- `copy_result` 拆出 `copy_text` / `save_text`，供行内结果与弹窗共用。
- 新增测试 `f3_opens_results_popup`（检查弹窗标题与等价 CLI 行）；76 项全部通过。
- 遗留：旧的 `draw_form` / `draw_result` / `draw_running` 已无调用方，待清理。

## 2026-11-26 TUI 运行层改版（无边框分栏）

- 运行层不再用两个带边框的面板：改为「参数在上 / 一条横线 / 结果在下」，
  新增 `draw_run` / `draw_params` / `draw_result_plain` / `draw_running_plain`。
- 焦点区分：当前所在区域标题以 `▸` 开头并用青色，另一区域用暗灰；
  参数区的选中行只在聚焦时才高亮。
- 只剩文件参数（或没有参数）时，参数区标题右侧提示「不需要输入参数，按 Enter 执行计算」。
- 结果区首行给出等价 CLI（`rswfn <task.cli> <file>`）与快捷键提示。
- 旧的 `draw_form` / `draw_result` / `draw_running` 暂保留未用，待下一步改造 F3 时清掉。
- **尚未完成**：F3 改成独立弹窗 + 保存历次全部结果（需要新增 overlay 变体与结果历史
  `Vec<Report>`，本次未动）。

## 2026-11-26 TUI 层级化 + F1/F2/F3 全局 + 结果区增强

- 层级：文件选择 → 分析菜单 → 参数/结果。`Esc` 逐层回退（结果层→菜单层→文件层，最外层只提示不退出），
  `Enter` 逐层进入（文件→菜单→参数；参数区 Enter 开始计算并把焦点交给结果区）。
- 运行层改为同屏上下分栏：上 42% 参数表单、下 58% 结果；结果区标题直接显示等价 CLI
  （`rswfn <task.cli> <file>`），无结果时给出提示。
- `c` 复制结果：OSC 52（base64 自实现，不加依赖）让本地终端写剪贴板，同时落盘
  `rswfn_copy_<时间>.txt` 兜底；`s` 保存文本；`Tab` 由结果区回到参数区。
- F1/F2/F3 改为全局可用（弹层里也生效），F3 总是打开结果面板。
- 分析菜单里 `+`/`=` 展开全部、`-`/`_` 收起全部，并把选中行归零。
- 测试：`esc_in_menu_does_not_quit` 跟着改成层级语义；75 项全部通过。

## 2026-11-27 CLI 重组：dmo → qmcal dhmo，π 键级/键级分解归入 bondprop order

- `dmo` 改名为 `dhmo` 并移入 `qmcal`：`rswfn qmcal dhmo -i in.dmi -o out.dmo`
  （与 hf/dft/lks 统一用 `-i/--input`、`-o/--output`）。服务层实现随之从
  `service/file.rs::dmo` 移到 `service/qmcal.rs::dhmo`，`file.rs` 不再依赖 `crate::qmcal`。
- `pi-order`、`decom` 移入 `bondprop order`：`rswfn bondprop order pi-order`、
  `rswfn bondprop order decom`；`bondprop` 顶层只剩 `order` 与 `energy`。
- `absolute_str` 从 `service/file.rs` 上移到 `service/mod.rs`，供 file / qmcal 共用。
- `src/tui.rs`：菜单树同步（`order · 键级` 下新增 π 键级/键级分解，`qmcal` 下新增
  DHMO）；`TaskId::Dmo` 改名 `Dhmo`，CLI 提示路径同步。
- 顺带加固：`qmcal dhmo` 先校验输入是 `.dmi` 且含 `#atos` 段，缺失时返回中文错误，
  而不是在 faer 特征分解里 panic（旧 `dmo` 命令同样会 panic）。
- README 示例命令同步，并补充 `bondprop order pi-order` 与 `qmcal dhmo` 示例。
- *破坏性变更*：`rswfn dmo ...`、`rswfn bondprop pi-order|decom ...` 不再可用。
- 验证：`rswfn qmcal --help` / `bondprop --help` / `bondprop order --help`、`rswfn list`；
  实跑 `bondprop order decom`、`bondprop order pi-order`；`qmcal dhmo` 用无效 .dmi
  确认报错（仓库内没有含 `#atos` 的 .dmi 样本，未能端到端跑通正常路径）。
- `cargo check --all-targets`、`cargo test --bin rswfn`（75）、`cargo test --lib`（35）
  全部通过。

## 2026-11-27 CLI 层级对齐源码模块（atomprop charge / activity）

- `pi-pop` 移到 `atomprop charge` 下（实现位于 `props/atomprop/charge.rs`）。
- `fukui`、`fukui-pi`、`freev`、`freev-pi` 移到新的 `atomprop activity` 下
  （实现位于 `props/atomprop/activity.rs`）。
- `src/cli.rs`：`AtompropCmds` 精简为 `Charge` / `Activity` 两个子命令组；
  `ChargeCmds` 新增 `PiPop`，新增 `ActivityCmds` 承载福井函数与自由价；
  `run_atomprop` 相应改为两层 match。
- `src/tui.rs`：菜单树同步为 `charge · 电荷`（含 π 电子布居）与 `activity · 活性`
  两个分组；`TASKS` 中 5 条 CLI 提示路径随之更新。
- README 示例命令同步：`atomprop charge pi-pop`、`atomprop activity fukui`。
- *破坏性变更*：旧写法 `rswfn atomprop pi-pop ...`、`rswfn atomprop fukui ...` 等
  不再可用（未保留兼容别名）。
- 验证：`rswfn atomprop --help`、`rswfn list`；实跑 `atomprop charge mulliken`、
  `atomprop charge pi-pop`、`atomprop activity freev`、`atomprop activity fukui`。

## 2026-11-27 新增 `rswfn list` 功能树

- 新增 `list` 子命令：基于 clap 的 `CommandFactory` 反射命令定义，树状打印全部
  子命令及其中文说明（`├──` / `└──` / `│` 缩进）；`--args` 同时列出各命令的定位
  参数与选项（可选值写成 `<pocv|mocv>` 形式）。
- 命令树由 `Commands` 定义自动生成，以后新增子命令无需维护这份清单。
- 结果走服务层的 `Report`（树线写入 `notes`），因此 `--json` 也能拿到结构化输出；
  文本输出下的分隔线仍按标题宽度，不受长帮助文本影响。
- 细节：多行 help 只取第一行；`--json`、`--help`、`--version` 等全局/自动选项
  不在树中重复显示；同级条目的说明按显示宽度对齐（中文按 2 列）。
- 验证：`rswfn list`、`rswfn list --args`、`rswfn list --json`。

## 2026-11-26 修复 musl 发布产物（static-pie）并重传 v0.2.0

- 现象：v0.2.0 的 `x86_64-unknown-linux-musl` 产物在 Ubuntu/WSL 上启动即 segfault
  （连 `--version` 都崩），`file` 显示“dynamically linked”或“非 PIE 静态”。
- 根因：`scripts/build-wsl.sh` 的 musl 分支把 linker 覆盖成 `musl-gcc`（并加
  `+crt-static`），这会让 rustc 绕过自带的 self-contained musl 运行时，得到错误
  链接方式的二进制（TLS/GS 未初始化）。
- 修复：musl 分支不再覆盖 linker、不再设 crt-static，直接
  `cargo build --release --locked --target x86_64-unknown-linux-musl`，与 CI 的
  `.github/workflows/release.yml` 一致；rustc 会生成 static-pie。C 依赖（vendored
  `openssl-sys`）的编译器由 cc crate 自动找 `musl-gcc`（需 `musl-tools`）。
- 重新构建 musl 并重传 OSS / GitHub Release 的 v0.2.0 资产；crates.io 已发布的
  源码不受影响（无需也无法重发）。
- 验证：`file` 为 `static-pie linked`；WSL 里 `rswfn --version` 输出 `rswfn 0.2.0`。

## 2026-11-26 发布 v0.2.0

- 版本 0.1.3 → 0.2.0（`Cargo.toml`、`Cargo.lock`；README/docs 里「已发布 / 最新版本」
  与示例命令同步）。0.1 → 0.2 走 minor：本次删除了 `use-rsint` 特性、`rsint` 改为必选，
  对依赖 `--no-default-features` / `use-rsint` 的使用者是破坏性变更。
- `Cargo.toml` 的 `exclude` 与 `.gitignore` 增加 `/dist`：`scripts/release.sh` 的产物目录
  不再进入 crate 包，也让发布后的 `cargo publish` 能在干净工作区进行。
- 发布方式：本地交叉编译（Windows 本机 + WSL 三个 Linux 目标）→ OSS + GitHub Release
  → crates.io。

## 2026-11-26 把 upload_oss.py 从 .github/scripts 移到 scripts

- `.github/scripts/upload_oss.py` → `scripts/upload_oss.py`：OSS 上传脚本是本地发布
  流程的一部分（`scripts/release.sh` 调用它），不属于 GitHub Actions，放在顶层 `scripts/`
  更合理。
- 脚本内 `repo_root = Path(__file__).resolve().parents[2]` 改为 `parents[1]`（文件上移
  一层后仓库根少一级），`load_dotenv()` 与 `rewrite_installers()` 两处同步修改。
- 更新所有调用方与文档引用：`scripts/release.sh`、`.github/workflows/mirror-oss.yml`、
  `.github/workflows/release.yml`（含注释）、`.gitignore` 注释、`docs/install.md` §5/§11。
- 删除空的 `.github/scripts/` 目录；`.github` 现在只剩 workflows。
- 验证：`python scripts/upload_oss.py` 打印用法（rc=2）；`rewrite_installers()` 能正确
  读到仓库根的 `install.sh` / `install.ps1` 并改写基址。

## 2026-11-26 README 把阿里云 OSS 一行安装提升为独立小节

- `README.md` 英文安装部分原先把 OSS 镜像安装命令藏在 `Note` 里；现改为与 GitHub
  平级的两个 `####` 小节：「From GitHub Releases (default)」和「From the Aliyun OSS
  mirror (no GitHub access needed)」，各自给出 Windows / Linux 一行命令。
- `Note` 只保留「尚无 release / 用 `cargo install` / 各平台产物范围」，并指向
  `docs/install.md` §5 的镜像布局说明。
- 仅文档改动，未改安装脚本、上传脚本或发布流程；相关能力早已存在：`install.sh`
  的 `resolve_latest_from_mirror`、`install.ps1` 的 `Get-MirrorLatestVersion`、
  `.github/scripts/upload_oss.py`（发布时用 `--installers --latest` 刷新镜像）。

## 2026-11-26 手写积分后端存档为文档并从代码库移除

- 把手写高斯积分后端 `src/rsint/hand.rs` 全文存档到 `docs/手写积分后端.md`
  （作为曾经手写实现积分的历史记录），随后从代码库删除该文件。
- `rsint` crate 变为**必选**：`Cargo.toml` 中 `rsint = "0.1.2"` 去掉 `optional`，
  删除 `use-rsint` 特性；`default = ["use-rsxcs", "use-rsbse"]`。
- 清理所有 `#[cfg(feature = "use-rsint")]` / `cfg(not(...))` 双分支，统一走 `Engine`：
  - `src/rsint/mod.rs`：删除 `mod hand`、占位 `Engine`、手写 `mat1e`/`mat2e`/`mat2e_lcs`、
    `jk_mat_spin`；`Mat2e` 去掉 `nval`/`idxs`/`check`/`from_mat4`/`into_mat4`，只留
    `nato`/`vals` + `new`/`get`/`set`/`get_by_pair`。
  - `src/qmcal/hf.rs`：RHF/UHF 无条件用 `Engine::jk`/`jk_spin`，删除 `calc_ufork`、`legacy_emat`。
  - `src/qmcal/ks.rs`：RKS/UKS 同理，删除 `legacy_emat` 与 `jk_mat`/`jk_mat_spin` 回退分支。
  - `src/qmcal/lks.rs`：删除 `subemat` 与 `mat2e_lcs` 回退，只用 `Engine::mat2e_local_pi`。
  - `src/props/moleprop/energy.rs`、`src/props/bondprop/energy_v1.rs`：只保留 `Engine::jk`。
- `src/rsint/esp.rs`：删除依赖 `hand` 的两个对照单元测试（留 TODO）；
  `README.md` 与 `docs/静电势.md` 同步去掉 `use-rsint` / `--no-default-features` 相关说明。
- 保留 `Mat2e` 与 `jk_mat`：LKS 的 π 子块仍以 `Mat2e` 承载（`Engine::mat2e_local_pi`
  + `jk_mat`）；若要彻底删除需改成“π 块存储 + J/K 直接收缩”，本次不做。
- 验证：`cargo check --all-targets` 通过；`tests/qmcalc`（含 RKS≈UKS 差 ~1e-13、C6H6^-）、
  `tests/energy` 全过。

## 2026-11-26 删除 RHF 的 use_lstm 与全维 packed 双电子积分构造

- `RHF` 去掉 `use_lstm`（字段与局域坐标系分支），`RHF::run` 不再接收 `Option<Mat2e>`，
  默认构建恒走 `Engine`。涉及 `src/qmcal/hf.rs`、`src/service/qmcal.rs`、`tests/qmcalc.rs`。
- 删除 `RsInt::mat2e`（`use-rsint` 下的全维 packed 构造）与 `Rsint::calc_int2e_packed`；
  `mat2e_lcs` 改为仅手写后端可用（`cfg(not(use-rsint))`）。
- `ks.rs` 的 RKS/UKS 也改成 `cfg` 分支（去掉 `Option<Engine>` 占位与 `None => jk_mat`
  死分支），默认构建不再引用 `mat2e`/`jk_mat`；`hf.rs` 同理。
- 保留 `Mat2e` 与 `jk_mat`/`jk_mat_spin`：LKS 的 π 子块仍以 `Mat2e` 承载
  （`Engine::mat2e_local_pi` + `jk_mat`），手写后端也用它。
- `--no-default-features` 仍可用（手写积分 + `mat2e` + `mat2e_lcs`），已验证 H2/STO-3G。
- 验证：默认/无默认两种特性均编译；`tests/qmcalc` 7 项全过；
  `--no-default-features` 的 H2 测试通过。

## 2026-11-26 UKS / UHF / 能量分解接入 Engine（全部双电子走壳层块）

- **UKS**（`qmcal/ks.rs`）：双电子积分改用 `Engine::jk_spin`（总密度算 J，α/β 分别算 K），
  保留 `--no-default-features` 的 `jk_mat_spin` 回退；新增 `time_jk`/`time_grid`。
  同时把 RKS 的「显著 AO」分块筛选扩展到自旋情形
  （`calc_rho_spin_ao` / `calc_xcmat_spin_ao`），服务层给 UKS 也设置 `ao_cut`
  并输出「显著 AO」与「SCF 细分」。
- **UHF**（`qmcal/hf.rs` 的 `UHF`）：改用 `Engine::jk_spin`；顺手修正原实现
  “`nato` 取球谐而积分用笛卡尔”的不一致（统一为 `car`）；手写后端保留
  `calc_ufork` 回退。
- **能量分解**（`props/moleprop/energy.rs`、`props/bondprop/energy_v1.rs`）：J/K 改走
  `Engine::jk`，不再构造完整 `Mat2e`；手写后端回退 `jk_mat`。
- 至此，所有涉及双电子积分的计算（RHF、RKS、LKS、UKS、UHF、π/键能量分解）都复用
  同一套壳层块引擎（Schwarz 筛选 + 分块 J/K，闭壳层/开壳层分别 `jk`/`jk_spin`）。
- 验证：默认特性与 `--no-default-features` 均编译通过；`tests/qmcalc` 7 项全过
  （闭壳层 UKS 与 RKS 总能量差 1.1e-13；开壳层 C6H6^- 正常）；`tests/energy` 2 项全过
  （从 93 s 降到 35 s）。release 实测苯酚阳离子（117 基函数，UKS，99×590 剪枝 +
  显著 AO）：双电子 0.35 s、J/K 累计 5.4 s、总 40 s（格点 33.7 s，共 45 轮）。

## 2026-11-26 LKS 改用 KS 的积分引擎 + 抽出共享格点函数

- `src/qmcal/ks.rs` 抽出共享函数：`grid_rho` / `grid_xcmat` / `rdmat`（`pub(crate)`），
  RKS 的 `calc_rho`/`calc_xcmat`/`calc_rdmat` 改为薄封装；LKS 复用同一套 GEMM 化的
  格点积分，不再各自维护一份 ρ/∇ρ/XC 矩阵实现。
- 新增 `Engine::mat2e_local_pi`（`src/rsint/engine.rs`）：复用已 Schwarz 筛选的壳层块，
  逐块按归一化因子 + libcint→高斯置换还原，再沿 4 个方向做
  `(Ti⊗Tj) G (Tk⊗Tl)ᵀ` 的小矩阵变换，最后只取 π 分量写入 `nπ` 维 `Mat2e`；
  s 壳层（无 π 分量）整块跳过。**不再做全维 4 指标变换**，也不再构造完整 `Mat2e`。
- `LKS` 结构改为扁平 `chi0`/`chi1`（`[p*npi+i]` / `[p*3*npi+r*npi+i]`），并保存
  `ts`（每壳层局部变换）与 `pi_comp`；`run()` 用 `Engine` 构建 π 双电子积分，单电子
  仍用 `mat1e_lcs` + `submat`，SCF 逻辑不变。
- `--no-default-features`（手写积分后端）保留回退：LKS 用旧的 `mat2e_lcs` + `subemat`，
  保证可编译、可运行。
- CLI `qmcal lks` 新增 `--screen --max-mem --conv --maxiter`；`service::qmcal` 新增
  `lks_with(..., &ScfOptions)`，`lks` 保留为默认参数包装。
- 删除 `mat2e` 里遗留的 `println!("使用rsint")`（会污染 stdout / `--json`）。
- 效果（release）：ph2（22 原子 / 230 基函数 / nπ=58）LKS 从“长时间无响应
  （旧全维变换：小时级 + 约 6 GB）”降到 **4.9 s**（双电子 3.2 s、SCF 1.1 s、格点 0.4 s）；
  乙烯 LKS 的能量与系数与旧变换路径逐项一致（差 ~1e-12，迭代数相同）。

## 2026-11-26 采纳 sxf 服务器的加速计算改造

把 `sxf:/home/fly/rswfn-work` 上做的 HF/DFT 加速尝试并入主线（原性能报告见该目录的
`docs/性能优化与G16对比.md`）。迁移时按主线已有的 `props::gridprop` / `service`
分层做了路径与日志适配，没有整树覆盖。

- **壳层块双电子积分引擎**（新增 `src/rsint/engine.rs`，`use-rsint` 下导出 `Engine`）：
  按壳层四元组连续存储、Schwarz 筛选、并行填充；J/K 用稠密分块点积（闭壳层 6 次点积、
  简并时枚举 8 个置换去重）；筛选后仍超过 `--max-mem` 时自动退化为直接 SCF。
  实测 C12H26 HF 从 O(N⁴) 9.3 GB 降到 3.08 GB，C18H38 从 45 GB 降到 7.63 GB。
- **HF**（`qmcal/hf.rs`）：优先走 `Engine`；局域坐标系、调用方给 `Mat2e`、或未启用
  `use-rsint` 时退回旧的 `Mat2e` 路径。新增 `screen`/`max_mem` 字段与 `time_jk`。
- **KS**（`qmcal/ks.rs`）：格点由 `Vec<Vec<f64>>` 压平为连续 `chi0`/`chi1`；ρ、∇ρ、
  XC 矩阵改为按格点分块 GEMM；新增径向-角向剪枝（`with_grid_prune`，默认开启）；
  新增「显著原子轨道」按格点块筛选（`ao_cut`，RKS）；新增 `time_jk`/`time_grid`。
  顺带补了 `UKS::with_grid_prune`。
- **SAD 初猜**（新增 `src/qmcal/guess.rs`）：逐原子求核心哈密顿量块并叠加电子密度；
  失败时退回核心哈密顿量。`RSWFN_GUESS=core` 可强制退回（A/B 对照用）。
- **并行 XC 求值**（`src/rsxcs/mod.rs`）：按 4096 点分块用 rayon 并行求泛函，
  数值与串行逐位一致。
- **格点模块**（`props/gridprop/dftgrid.rs`）：新增 `mol_grids_meta` / `atm_grids_meta` /
  `prune_nang_r`，返回每个格点的所属原子与半径；`RSWFN_RAD_SCALE` 可调径向缩放。
- **CLI / service**：`qmcal hf` 增加 `--screen --max-mem --conv --maxiter`；
  `qmcal dft` 增加 `--radial --angular --no-prune --ao-cut --screen --max-mem --conv --maxiter`。
  `service/qmcal` 新增 `ScfOptions`/`GridOptions`（默认 99×590 剪枝 + `ao-cut 12`），
  保留 `hf`/`dft` 旧签名作为 `hf_with`/`dft_with` 的默认参数包装。报告里补充
  「显著 AO」字段和「SCF 细分（J/K、格点）」耗时。
- **修正原实现的调试断言**：`Engine::call_cint` 原按 libcint 习惯断言返回值为 0，但
  rsint 的 `cint2e_sph` 返回的是 `(empty == 0)`（正常算出为 1），只在 release（
  `debug_assert` 被编译掉）下才没暴露；现改为忽略返回值。
- 注意默认格点从 100×74 改为 99×590 + 剪枝（对齐 Gaussian UltraFine）；单点能会与旧
  版本有差异（乙烯 B3LYP/6-31G(d)：旧 ~-78.5875 → 新 -78.5874593）。
- 验证：`cargo check --all-targets`（默认特性与 `--no-default-features` 均通过）；
  `cargo test --test qmcalc` 7 项全过（含 SAD/引擎路径）；
  `qmcal hf -i moles/C2H4.out` 总能量 -78.0310681238；
  `qmcal dft -i moles/C2H4.out` 总能量 -78.5874592519（Gaussian -78.5875），
  格点 99×590 剪枝后 121212 点。

## 2026-11-26 安装到 sxf 服务器（192.168.31.200）+ musl 静态链接修复

- 目标机：`sxf`（192.168.31.200, `fly`），Ubuntu 24.04 / x86_64，无 Rust 工具链。
- 做法：从**已提交的 HEAD**（含预览配色修复）导出干净源码（`git archive`）到
  `target/rel-src`，避免混入工作区里未完成的 qmcal/mfn 改动；在 WSL 里交叉编译
  `x86_64-unknown-linux-musl` 的 release 版（fat LTO，约 15–17 分钟），
  `scp` 到服务器后 `install -m 755` 到 `~/.local/bin/rswfn`。
- 验证：`command -v rswfn` → `/home/fly/.local/bin/rswfn`；`rswfn --version` →
  `rswfn 0.1.3`；`TERM=xterm-256color rswfn view ~/gfile/lin-Co-lianben.gjf` 输出
  0 处 `38;2;`、10 处 `38;5;`，说明配色降级在服务器上生效（Xshell 不会再满屏彩条）。
- **发现并修复一个发布链路的真实 bug**：`scripts/build-wsl.sh` 编 musl 时只设了
  `LINKER`/`CC`，没有强制 `crt-static`，结果产出**动态链接 musl** 的二进制
  （`interpreter /lib/ld-musl-x86_64.so.1`），在 Ubuntu 上直接 segfault；CI 的产物是
  `static-pie linked` 所以没暴露。现已加上
  `CARGO_TARGET_X86_64_UNKNOWN_LINUX_MUSL_RUSTFLAGS='-C target-feature=+crt-static'`，
  只影响 musl 目标，不影响 gnu/aarch64。
- 备注：非交互 `ssh`（不读 login shell 启动文件）的 PATH 不包含 `~/.local/bin`，
  需要用 `ssh sxf "bash -lc 'rswfn --version'"` 验证；Xshell 交互登录会话里
  Ubuntu 默认 `~/.profile` 会把它加进 PATH，所以直接输 `rswfn` 即可。

## 2026-11-26 预览兼容不支持真彩色的终端（Xshell）

- 现象：在 Xshell 里结构预览整屏变成随机彩色横条，看不出分子。
- 原因：`Frame::ansi()` / `Frame::lines()` 无条件输出 24 位真彩色 SGR
  （`38;2;r;g;b;48;2;r;g;b`），并做了游程压缩；终端不支持真彩色时这些参数会被当成
  普通 SGR / 256 色索引重新解释，于是每条色带/色块都变成随机的调色板颜色。
  TUI 主题用的是命名色（Cyan/Green/…），所以只有预览区域崩坏。
- 新增 `viewer::Depth`（True / Ansi256 / Mono）与 `Depth::detect()`：读
  `COLORTERM`、`TERM`、`TERM_PROGRAM`、`WT_SESSION` 判断能力，TERM 为空时按平台兜底。
- 新增 `Rgb::ansi256()`（6×6×6 色立方 + 24 级灰阶取最近色）与 `Rgb::color_in(depth)`。
- `Frame` 新增 `ansi_in(depth)` / `lines_in(depth)`；`ansi()` / `lines()` 保留为真彩色版本。
  Mono 模式复用 `plain()` 的 ASCII 灰度斜坡（抽出为 `mono_char`）。
- CLI `run()` 根据检测结果选择：真彩色 → `ansi_in(True)`，256 色 → `ansi_in(Ansi256)`，
  无色 → `plain()`。
- TUI 预览：新增 `c` 键在 真彩色 → 256 色 → ASCII 之间循环，弹层底色与页脚同步跟随；
  打开预览时默认用 `Depth::detect()`。
- 验证：`TERM=xterm-256color` 时输出 12 行 `38;5;`、0 处 `38;2;`；`TERM=dumb` 时 0 个
  转义序列；新增 `ansi256_quantizes_to_palette` 测试，75 项全部通过。

## 2026-11-26 OSS 一行安装（latest.txt + 镜像版安装脚本）

- `install.sh` / `install.ps1`：新增「镜像 `latest.txt` 解析最新版本」。
  - `install.sh`：`resolve_latest_from_mirror()`，remote 模式下先取 `${BASE_URL}/latest.txt`
    （一行版本号），取不到再退回 GitHub 的 releases/latest。
  - `install.ps1`：对应 `Get-MirrorLatestVersion`（`$remoteBase/latest.txt`）。
  - 只影响「未显式指定版本」的情况，`--version` / `-Version` 行为不变，CI 的安装器
    自测（本地目录 + 显式版本）不受影响。
- `.github/scripts/upload_oss.py`：
  - 新增 `--installers`：把仓库里的 `install.sh` / `install.ps1` 改写成「默认下载基址
    指向本镜像」后上传到 `{prefix}/install.sh`、`{prefix}/install.ps1`（同时改写脚本内
    的示例 raw.githubusercontent URL；sh 强制 LF、ps1 强制 CRLF）。
  - 新增 `--latest`：上传 `{prefix}/latest.txt`（一行版本号）。
  - 版本目录用 immutable 长缓存，根部文件用 `max-age=60`，避免 `latest.txt` 被缓存住。
  - 位置参数改为 `<version> [dist-dir]`：dist 可省，只发 installers / latest.txt。
- `scripts/release.sh` 与 `.github/workflows/release.yml` 调用时加 `--installers --latest`；
  `mirror-oss.yml` 刻意只补版本目录（回填旧版本不应把 `latest.txt` 退回）。
- 已实测（两个平台都跑通）：
  - Linux（WSL）：`curl -fsSL https://wmview.oss-cn-hangzhou.aliyuncs.com/rswfn/install.sh | sh`
    → 解析到 0.1.3、下载 musl 包、SHA256 校验、自检通过。
  - Windows：同源 `install.ps1` 同样解析到 0.1.3、下载 zip、校验、自检、安装。
- 记录一个与本改动无关的环境坑：从 Zed/Git Bash 调 `powershell`（5.1）时，
  `PSModulePath` 继承了 PS7 的 `C:\Program Files\PowerShell\7\Modules`，PS 5.1 会先
  命中版本不兼容的模块，导致 `Get-FileHash` / `Expand-Archive` 报「无法识别为 cmdlet」。
  用标准 PSModulePath 运行即正常；正常开一个 PowerShell 窗口不受影响。

## 2026-11-26 局部坐标系 π-only Kohn-Sham（`qmcal lks`）

- 新增 `qmcal::lks`（`src/qmcal/lks.rs`）：`LKS` / `LKSResult`。
  - 为每个原子构造局部坐标系（`atomprop::direction::Calculator::LCS`，无坐标系时退回 `RLCS`）。
  - 用 `RsInt::mat1e_lcs` / `mat2e_lcs` 在局部坐标系（笛卡尔）下计算单/双电子积分，
    再按「局部 x 指数为奇数」挑出 π 成分（`p_x`、`d_xy`、`d_xz`、`f_xxx`、`f_xyz`、…），
    截取得到 `nπ × nπ` 的 S/H/双电子积分；Fock、DIIS、对角化、格点 XC 都在 `nπ` 维上进行。
  - 格点上的 π 原子轨道取值/梯度由全局笛卡尔 AO 值经各壳层 `get_tmat_car` 旋转后取 π 列，
    与 `mat1e_lcs` 的变换约定（`v^l = T·v^g`）一致。
  - π 电子数：`LKS::npi_elec` 可显式指定；缺省按「拥有 p 壳层的原子数」估计（乙烯→2、苯→6），
    对吡咯等含孤对杂原子体系可能偏少，应显式指定。
  - `LKSResult::expand_coefs` 将 π 系数展开回全局笛卡尔基（`C_glob = P·C_π`）。
  - `LKSResult::local_labels` / `mo_table_local`：打印 **局部坐标系下** 的 π 分子轨道系数表，
    行标签只含 π 成分（如 `C1:PX`、`C3:XY`），列为 π 分子轨道并附轨道能。
  - `LKSResult::to_mole`：构造一个「全局笛卡尔基 + π 占据数」的 `Mole`（系数为展开后的正常
    全局轨道系数，`nπ` 个 MO，电子数=π 电子数），供 `FchWriter` / `MfnWriter` 导出。
- CLI 新增 `rswfn qmcal lks -i <file> [-b <basis>] [-f <func>] [--npi-elec N] [-o out.fch|out.mwfn] [--print-mo]`
  （`src/cli.rs` 的 `QmcalCmds::Lks`、`src/service/qmcal.rs::lks`），输出 π 约化基大小、
  π 电子数、π 电子能量、π 分子轨道能量与耗时；`--print-mo` 打印局部 π 系数表，
  `-o` 导出 `.fch/.fchk` 或 `.mwfn`（系数已展开回全局基，便于 Multiwfn 等可视化程序查看）。
- 新增 `writer::MfnWriter`（`src/writer/mfn.rs`）：生成与 `MfnReader` 兼容的 Multiwfn 波函数文件；
  `Nbasis` 为基函数数、`Nindbasis` 为轨道数（π-only 时前者大于后者）。
- 注意导出文件描述的是 **π 子体系**：`Nindbasis = nπ < Nbasis`，电子数写作 π 电子数，
  故与核电荷总数不自洽（仅供可视化 π 轨道）；能量写入的是 π 模型电子能量。
- 注意：这是 **π 子系统模型**，能量不含 σ 电子与核内层，*不是* 分子总能量
  （原理与坑见 `docs/pi电子能量.md`）。积分变换仍复用 `mat2e_lcs`（全维四级变换后再截断），
  因此双电子积分耗时未减少；真正变小的是 Fock/系数/DIIS/本征求解与格点 XC。
- 新增集成测试 `tests/qmcalc.rs::test_lks_c2h4`（乙烯 B3LYP/6-31G(d)：nπ=8、π 电子数 2、
  SCF 收敛、`expand_coefs` 形状正确、局部系数表含 `PX` 标签、fch / mwfn 导出回读
  轨道数与 π 电子数一致）。实测苯 STO-3G 的 π 轨道能级次序与简并
  （a2u < e1g 双重简并 < e2u 双重简并 < b2g）与理论一致。

## 2026-11-26 核-核排斥能下沉到 `Atoms`

- `base::atoms::Atoms` 新增 `nuc_eng()`：按 `Σ_{i<j} Z_i Z_j / r_ij` 计算核-核排斥能，
  距离用 `dist(i, j)` 现算（与 `dmat()` 一致，避免 `add()` 后 `dists` 变陈旧）。
- `qmcal::ks::RKS::nuc_eng` 与 `qmcal::hf::RHF::nuc_eng` 改为直接调用 `self.mole.atoms.nuc_eng()`，
  删除两份重复实现；`UKS` 原已委托给 `RKS`，无需改动。
- 仍沿用原子序数 `nuc` 而非有效核电荷 `crg`，数值与改动前完全一致；
  CLI 的 `qmcal hf/dft` 已输出核排斥能，无需新增命令。

## 2026-11-26 发行改为本地交叉编译（Windows + WSL）

- 新增 `scripts/release.sh`：一条命令完成「编译 → 打包 → 分别上传 OSS 与 GitHub」。
  - Windows 目标（`x86_64-pc-windows-msvc`）本机编译，
    `RUSTFLAGS=-C target-feature=+crt-static`（与 CI 一致，不依赖 vcruntime140.dll）；
  - 3 个 Linux 目标通过 `wsl -d <distro>` 交给 `scripts/build-wsl.sh` 编译；
  - 打包结构与 CI 一致：zip 为扁平结构（`rswfn.exe` + README/LICENSE），tar.gz 带顶层目录；
  - `SHA256SUMS` 改用 Python 生成：Git Bash 的 `sha256sum` 在 Windows 上输出
    `hash *name`（星号 + 单空格），不符合 `<64hex><两空格><name>` 的契约；
  - 默认创建并推送 `v<version>` tag；`--skip-build` / `--no-oss` / `--no-github` /
    `--no-tag` / `--targets` / `--wsl` / `--wsl-target-dir` 可选。
- 新增 `scripts/build-wsl.sh`：在 WSL 里逐目标设置
  `CC_*` / `CARGO_TARGET_*_LINKER`（`musl-gcc`、`aarch64-linux-gnu-gcc`，vendored OpenSSL 也用它），
  编译后把 tar.gz 打到 `dist/`；默认 `CARGO_TARGET_DIR=~/.cache/rswfn-target`
  （Linux 原生文件系统，比 `/mnt/e` 快很多）。
- `.github/workflows/release.yml`：去掉 `push: tags` 触发，改为仅 `workflow_dispatch`，
  避免与本地发布同时写同一份 Release 资产；组件保留作为本地工具链不可用时的兜底。
- 环境侧准备（已在本机执行）：WSL 里 `rustup target add aarch64-unknown-linux-gnu` 与
  `apt install gcc-aarch64-linux-gnu`。
- 验证范围：aarch64 交叉编译（`cargo build --locked --target aarch64-unknown-linux-gnu`）
  成功，产物为 `ELF 64-bit LSB pie executable, ARM aarch64`；Windows 打包与
  `SHA256SUMS` 格式通过契约校验 `^[0-9a-f]{64}  [^/]+$`；WSL 委派链路（路径映射、
  参数与 env 传递）已验证。未跑完整的 4 目标发布（首次全量构建每目标约 10–20 分钟）。
- 两个坑：
  - Git Bash 把 `E:\code\rswfn` 传给原生程序时反斜杠被 MSYS 吃掉（`wslpath` 返回
    `E:coderswfn`），所以改用 `REPO_WSL=/mnt$PWD`；
  - 脚本必须是 LF：CRLF 会让 WSL 的 dash 在 `set -eu` 上报 `Illegal option -`，
    release.sh 调用前会先 `sed -i 's/\r//g' scripts/*.sh` 兜底（`.gitattributes`
    已有 `*.sh text eol=lf`）。

## 2026-11-26 把 OSS 凭据收到 .env

- 新增 `.env`（仓库根，已加入 `.gitignore`）记录 `OSS_ACCESS_KEY_ID` /
  `OSS_ACCESS_KEY_SECRET` / `OSS_ENDPOINT` / `OSS_BUCKET` / `OSS_PREFIX`；
  另加可提交的模板 `.env.example`。
- `.github/scripts/upload_oss.py`：新增 `load_dotenv()`，取值顺序为
  **进程环境变量 > 仓库根 `.env`**，因此 CI 里靠 GitHub Secrets 注入的环境变量
  优先，本地直接跑脚本则自动读 `.env`（支持 `export ` 前缀、引号、BOM/CRLF）。
- `Cargo.toml` 的 `exclude` 增加 `/.env` 与 `/.env.*`，防止凭据误入 crates.io 包。
- 文档：`docs/install.md` 第 11 节补充 `.env` 用法——
  `gh secret set -f .env --repo qmlCoder/rswfn` 一次性同步到 Actions secrets，
  以及本地用 `gh release download` + `upload_oss.py` 回填。
- 实测：在未导出环境变量的子进程里跑脚本，成功回填 `oss://wmview/rswfn/v0.1.3/`。

## 2026-11-26 发布资产同步到阿里云 OSS

- 新增 `.github/scripts/upload_oss.py`：用官方 `oss2` SDK 把 `dist/` 里的发布资产上传到
  `oss://wmview/rswfn/v<version>/`（4 个归档 + `SHA256SUMS`）。
  - 目录名用 `v<version>`，与 `install.sh` / `install.ps1` 的镜像约定
    `<base-url>/v<version>/<asset>` 一致，所以 OSS 地址可以直接当 `--base-url` 用。
  - 按扩展名设置 `Content-Type`，并带 `Cache-Control: public, max-age=31536000, immutable`
    （版本目录内容不会再变）。
- `.github/workflows/release.yml`：`release` job 补上 `actions/checkout`（拿脚本），
  并在创建 GitHub Release 后多一步 `Upload to Aliyun OSS`。
  - 因为 GitHub 不允许在 step 的 `if` 里直接引用 secrets，凭据放在 job 级 `env`
    （`OSS_ACCESS_KEY_ID` / `OSS_ACCESS_KEY_SECRET` / `OSS_ENDPOINT`，可选
    `OSS_BUCKET` / `OSS_PREFIX`），再用 `env` 判断：没配置就静默跳过，不影响
    GitHub Release 与分叉仓库。
- 新增 `.github/workflows/mirror-oss.yml`：`workflow_dispatch` 手动把某个已有 Release
  镜像到 OSS（填 tag，留空则取 latest），用于回填 v0.1.3 这类之前没镜像的版本；
  重跑幂等。手动触发时缺凭据直接报错，不静默跳过。
- 文档：`docs/install.md` 第 5 节新增「官方阿里云 OSS 镜像」（目录结构、公共读与
  “必须显式给版本”的限制），第 11 节发布清单加入 OSS 校验与 secrets 说明；README 补一行。

## 2026-11-26 发布 v0.1.3（修复 Linux/musl 构建）

- v0.1.2 已上传 crates.io，但 GitHub Release 的构建在 `x86_64-unknown-linux-musl`
  失败：`rsbse 0.12.1` 硬依赖 `native-tls`，Linux 上落到 `openssl-sys`，需要系统 libssl
  开发包（`musl link check` 也在同一个地方挂）。
- 修复：`Cargo.toml` 增加 Linux 专属依赖
  `openssl-sys = { version = "0.9", features = ["vendored"] }`，让 OpenSSL 从源码编译，
  `cargo install` 和 musl 发布构建都不再依赖目标机上的 OpenSSL。`Cargo.lock` 新增
  `openssl-src 300.6.1+3.6.3`。
- 版本号 0.1.2 → 0.1.3：crates.io 上的 0.1.2 不可覆盖，且缺少上述修复。
- `cargo install rswfn` 取最高版本，所以 0.1.3 自动取代 0.1.2，无需 yank。
- README 里的版本示例同步更新为 0.1.3。

## 2026-11-26 发布 v0.1.2

- 版本号 `0.1.1` → `0.1.2`（crates.io 上 0.1.1 已于 2026-11-21 发布，不能重复发布）。
- crates.io 包的 `exclude` 新增 `/*.pdf`，避免仓库根目录的临时 PDF 被打进 crate。
- README 里 crates.io 与安装脚本示例的版本号（0.1.0 / 0.1.1）统一更新为 0.1.2。
- 发布前校验：`cargo package --list` 确认不含 `docs/`、`moles/`、PDF；
  `cargo test --offline --bin rswfn` 74 项全部通过。
- GitHub Release 由 `.github/workflows/release.yml` 在推送 `v0.1.2` tag 时自动构建
  四个平台产物（Windows x64、Linux x64 gnu/musl、Linux aarch64）并上传。

## 2026-11-26 预览旋转缩放稳定性排查（release 二进制滞后）

- 用户反馈“横向旋转时分子仍忽大忽小”。排查发现代码修复本身正确，问题在于 `which rswfn`
  指向的 `target/release/rswfn.exe`（构建于 11:55）早于缩放修复，而含修复的 debug 二进制
  构建于 12:03，两者表现不同：
  - debug（含修复）：yaw 0/30/60/89° 时渲染高度恒为 24，宽度 57/53/44/32 自然收窄。
  - 旧 release：高度 24/28/28/28，即旧的投影二维包围盒自适应，高度随 yaw 变化。
- 处理：`cargo clean -p rswfn --release` 后重建 release（耗时约 15m35s，仅剩既有的
  lib/bin 同名 `rswfn.pdb` 冲突警告）。新 release（12:23）实测高度恒为 24，确认修复生效。
- 结论：无需再改代码；重启 TUI 使用新二进制即可。`q`/`Ctrl+C` 退出，`Esc` 不退出。
  若运行的是别处已安装的二进制，用 `cargo install --path .` 或直接运行 `target/release/rswfn.exe`。

## 2026-11-25 终端分子结构预览（`rswfn view` / TUI `F4`）

- 新增 `src/viewer.rs`：把分子坐标投影成"每个字符格两个像素"的半块字符画。
  - 投影：先用坐标协方差矩阵的主轴（自带的 Jacobi 旋转，不引入线代依赖）把分子摆正，
    再按四元数 Trackball 旋转（绕屏幕轴累加、无俯仰限制）并做正交投影；自适应缩放把球半径也算进外廓，旋转时不越界。
  - 着色：球面法线做 Lambert 漫反射 + 少量高光，化学键按圆柱着色并裁剪到球面，
    远处原子向背景雾化（景深）；元素颜色取 `datas::elems` 里的 CPK 十六进制值。
  - 遮挡：画家算法按深度排序，键的深度取两端平均值。
  - 输出：`Frame::lines()` 给 ratatui，`Frame::ansi()` 给 CLI，`Frame::plain()`
    给无色终端或重定向输出，三者共用同一份像素数据。
- 新增 CLI 子命令 `rswfn view <file>`，参数：`--size 宽x高`、`--style ball|space|wire`、
  `--rotate yaw,pitch`、`--zoom`、`--no-labels`、`--no-depth`、`--color auto|always|never`；
  `--json` 输出原子坐标（Å）与成键关系。
- TUI：`F4`（或菜单/结果页的 `p`）打开全屏结构预览；方向键旋转、`+/-` 缩放、
  `s` 切换球棍/空间填充/线框、`t` 元素标签、`d` 景深、`1/2/3` 正视/侧视/俯视、`r` 复位、
  `Esc` 关闭预览（不会退出程序）。弹层只覆盖内容区，不再压住顶部信息条和底部状态栏。
- 旋转改为四元数 Trackball：`View` 不再保存 yaw/pitch，而是累积四元数；方向键/`hjkl`
  绕当前屏幕轴旋转，越过 90° 后可继续翻转（参考 three.js TrackballControls），不会再卡在极点。
  新增 `trackball_rotation_passes_poles`、`quat_rotation_preserves_length` 测试。
- 自适应缩放改用旋转不变的包围球（质心到原子 + 绘制半径），不再用投影后的二维包围盒。
  之前横向旋转时投影宽度变化会带着整体比例变，看起来忽大忽小；现在 `fit_scale` 只依赖包围球、
  画布尺寸和 zoom，旋转时大小完全稳定。新增 `auto_scale_is_rotation_invariant` 测试。
- 读取分子信息的后台线程顺带缓存 `viewer::Molecule` 快照，打开预览不再二次读文件；
  `Header::from_path` 收敛了这段读取逻辑。
- `src/base/atoms.rs`：新增 `Atoms::bonds()`，返回构造时按距离判据生成的成键列表。
- 测试：14 个 viewer 单元测试（投影不越界、元素标签、真彩色转义、缩放/旋转/模型差异、
  从 `moles/C6H6.fch` 读取）+ TUI 预览窗口渲染测试；设置 `RSWFN_SHOT=<路径>` 时
  `tui::tests::dumps_viewer_screenshot` 会把真实终端缓冲导出成 ANSI，供文档截图用。

## 2026-11-25 CLI/TUI 结果结构化与 JSON 输出

- 新增 `src/report.rs`：`Report` / `Table` / `Column` / `Field` 结果模型。文本渲染实现
  `Display`（按 CJK 显示宽度对齐），并支持 `to_json()` / `to_json_compact()`。
- 新增 `src/service/`：`atomprop`、`bondprop`、`moleprop`、`orbtprop`、`gridprop`、
  `qmcal`、`file` 任务层，统一返回 `Result<Report, String>`；CLI 与 TUI 共用同一份实现。
- `src/cli.rs`：原有 `print_*` 与计算逻辑移入 service；CLI 只负责参数映射与输出。
  新增全局 `--json` 开关（`rswfn <命令> ... --json` 或 `rswfn --json <命令> ...`）。
- `src/tui.rs`：改用 service，修复 `input()` 不打印提示导致的“假死”；加载一次分子后可
  反复分析，计算出错只提示不退出。
- 计算过程中的 SCF 迭代、拓扑格点、读取进度等输出从 stdout 改到 stderr，保证 `--json`
  的 stdout 只包含 JSON（`qmcal/hf.rs`、`qmcal/ks.rs`、`props/gridprop/topolog.rs`、
  `props/orbtprop/obtmat.rs`、`qmcal/dhmo.rs`、`reader/{mde,out}.rs`、`base/atoms.rs`）。
- 可预期错误改为返回错误信息并以退出码 1 结束（文件不存在/类型不支持/原子或轨道序号越界/
  缺少基组或轨道系数等）。
- 新增 `Report` 的 JSON 往返与文本渲染单元测试。

说明：

- 文本输出格式有小幅调整（表格宽度自适应、总电子数等移入字段区），数值本身不变。
- `Report` 目前是二进制端的模块；若后续需要给库使用者或 Python 绑定复用，可平移到
  `src/lib.rs` 导出。
- `[profile.release] panic` 当时仍为 `abort`（后续改为 `unwind`，见下一节）；计算器内部的
  `panic!` 尚未全部改为 `Result`。

## 2026-11-25 全屏 TUI（ratatui）

- `src/tui.rs` 重写为全屏界面：顶部分子信息条，左侧任务菜单，右侧欢迎页/参数表单/计算进度/
  结果视图，底部状态栏与按键提示。
- 表单由 `field_specs()` 元数据生成，覆盖 CLI 的全部 30 个分析/文件任务；必填文件、数字、
  选项在提交前校验，错误以弹窗显示。
- 计算在后台线程执行，`catch_unwind` 兜底；`Esc` 可把长任务转入后台继续跑，完成后按 `F3`
  查看结果，`F2` 查看运行日志（SCF 迭代等）。
- 新增文件浏览器（`o` / 表单内 `Ctrl+O`）、帮助（`F1`）、日志（`F2`）、错误弹窗；结果可导出
  文本 / JSON（`e` / `j`）。
- 进度输出统一改用 `log`：CLI 安装 stderr 日志器（stdout 保持纯结果/JSON），TUI 收集到内存
  日志面板，避免后台线程写屏幕破坏界面。
- `Cargo.toml`：新增 `ratatui = "0.29"`；release profile 从 `panic = "abort"` 改为 `unwind`，
  否则 worker 线程的 panic 会直接终止整个进程。
- `src/main.rs`：无参数启动时调用 `tui::run()`。
- 新增测试：文本输入编辑、表单默认值与文件校验、任务表唯一性，以及用 `TestBackend` 对欢迎页
  和全部 30 个表单做无终端渲染。

说明：

- 进程内计算无法真正中止，`Esc` 只是把任务转入后台；若要彻底取消，需要给 SCF/格点循环加取消令牌。
- TUI 与 CLI 共用 `src/service/`，新增分析任务时只需在 `TASKS` / `field_specs()` / `build_task()`
  各加一条，即可同时出现在命令线和界面中。

## 2026-11-25 release 构建崩溃排查

- 现象：`cargo build --release` 编译 bin 时 rustc 以 `0xc0000005`（STATUS_ACCESS_VIOLATION）
  退出。这是**编译器/LLVM 崩溃**，不是代码错误；同一条命令重试可以成功，属于非确定性故障。
- 原因判断：lib 与 bin 同名 `rswfn`，release 同时开了 `debug = true` 和 `strip = true`，两者都会写
  `target/release/deps/rswfn.pdb`；在 `lto = true` + `codegen-units = 1` 下，这个 PDB 同名冲突
  容易表现为 rustc 访问违例（构建日志里一直有 “output filename collision ... rswfn.pdb” 警告）。
  而且 `strip = true` 本来就会剥掉调试信息，`debug = true` 没有意义。
- 处理：release profile 改为 `debug = false`，消除 PDB 同名冲突；重新构建成功，PDB 警告消失，
  产出的 `rswfn.exe`（8.8 MB）运行正常。
- 备选：若仍偶发崩溃，把 `lto = true` 改为 `lto = "thin"`、`codegen-units = 16`，构建时间会显著
  下降（fat LTO + 单 CGU 约 17–20 分钟），性能差异通常很小。
- 需要性能剖析时：临时改为 `debug = true` + `strip = false`，但要注意 lib/bin 同名 PDB 的问题。

## 2026-11-25 TUI：文件列表、CLI 层级树、弹出层边框

- 左侧新增文件列表面板（与 `o` 弹出的浏览器共用 `FilePanel`）：显示目录与支持的格式，
  `Enter` 打开文件/进入目录，`Backspace` 上级，当前文件高亮。
- 分析菜单改为真正的树：层级严格对应 `src/cli.rs` 的子命令结构
  （atomprop → charge → mulliken/lowdin/…；bondprop → order → …；qmcal → hf/dft 等）。
  `←/→` 或 `h/l` 折叠/展开，`Enter/空格` 展开或打开任务，默认折叠。
- 每个任务增加 `cli` 字段，表单底部和状态栏会显示对应的命令行，例如
  `rswfn atomprop charge mulliken <file>`。
- `Tab` 在文件列表与分析菜单之间切换，当前面板边框高亮。
- 弹出层（文件浏览器）改为带边框的窗口，内容放在边框内部；帮助/日志/错误原本已有边框。
- `rswfn <文件>` / `rswfn <目录>` / `rswfn --tui [路径]` 直接进入 TUI；目录作为文件列表根目录。
  其他参数仍走 CLI；`--help`、`--json` 等以 `-` 开头的参数不受影响。
- 新增测试：树覆盖全部任务、折叠/展开、文件列表、初始目录/文件、浏览器边框、文件面板渲染。
- `view`（`src/viewer.rs`，F4/p 结构预览）也作为树中的顶级节点「结构预览（view）」；Enter 打开
  预览，状态栏显示 `rswfn view <file>`。该模块与 `E:\code\rswfn-viewer` 工作树逐字节一致，
  14 个 viewer 测试全部通过。
- 菜单中 `Esc` 不再退出程序（只提示退出方式），退出用 `q` 或 `Ctrl+C`；弹窗/表单/结果的
  `Esc` 仍只关闭或返回。新增 `esc_in_menu_does_not_quit` 测试。
- 工作树 `E:\code\rswfn-viewer` 里的 `demo/`（PNG 截图 + `render.py`）没有并入主仓库；
  README/notes 未引用这些图片。

## 2026-11-27 移除 GitHub Actions workflows

- 删除 `.github/workflows/` 下的 4 个 workflow（`ci.yml`、`install-smoke.yml`、`release.yml`、
  `mirror-oss.yml`）以及空的 `.github/` 目录。起因是 CI 每次 push 失败都会给触发者发邮件，
  而发布早已改为本地脚本 `scripts/release.sh`（本机 + WSL 交叉编译），云端构建不再必要。
- 代价：不再有云端编译检查、安装脚本自测、Release 后的安装冒烟验证。提交前请在本地跑
  `cargo check --all-targets --locked`，必要时在 Windows 与 WSL 各跑一次。
- 文档/注释同步：`docs/install.md` §11 去掉 `release.yml`、`Actions`、`gh secret` 相关说法；
  `scripts/release.sh`、`scripts/build-wsl.sh` 的注释不再引用 `release.yml`。
- 需要恢复时：`git checkout <commit> -- .github/workflows`。

## 2026-11-27 球谐（5D/7F）基组支持 KS 格点求值

- 之前 `qmcal/ks.rs::ato_wfn_form` 对球谐壳层直接调用 `Ato::lmn()`，而 `sym2lmn`
  只收录笛卡尔符号，遇到 `"D 0"` 等会 panic（`未知角动量分量`）。现在 l >= 2 的
  球谐壳层先按笛卡尔分量求值，再用 `btrans::car2sph_tmat` 组合成球谐分量，
  与 `RsInt::mat1e_sph` 的变换（`S_sph = Tᵀ S_car T`）一致；s/p 仍直接求值。
- 同一构造函数里的 `ao_r`（原子轨道有效半径）之前对球谐 `Ato` 调用 `coes_norm()`，
  也会触发同一个 panic；现在改用该壳层笛卡尔分量的最大有效半径作为上界。
- 影响：`bondprop.energy`、`moleprop.energy` 的 π 分解、`qmcal::ks::{RKS, UKS}`
  等所有需要 DFT 格点数值积分的功能，现在可以直接读 Gaussian 默认的 5D/7F 日志，
  不必再在路由里写 `6d 10f`；积分层与系数转换（`Coefs::from_raw`/`into_raw`）
  本来就已经支持球谐。
- 测试：`tests/qmcalc.rs::test_spherical_basis_ks_grid` 把 6D 的 C2H4 基组统一成
  球谐形式，校验格点上的 χ 与 ∂χ 等于 `car2sph_tmat · χ_car`，并检查 `S_sph`
  的 d 块对角为 1（基函数归一化，修复前会 panic）。
- 实机验证：`rswfn bondprop energy 1 2 sp5d_s4.log`（6-311++G(d,p)，5D/7F，144 个
  基函数）现在能正常输出键能分解；对应的 6D 日志结果相差在纯/笛卡尔 d 的
  预期范围内。

## 2026-11-28 内置 DFTxclib 后端拆成独立 crate `dftxclib`

- 新目录 `E:\code\DFTxclib`（crate `dftxclib 0.1.0`，与 rswfn 分离，尚无 git 仓库）：
  - `src/DFTxclib.rs`：原 `src/rsxcs/DFTxclib.rs`（16,677 行 Fortran 直译）整体迁入，
    函数签名与 `DFTxclib.F` 一一对应，未做逻辑修改；
  - `fortran/DFTxclib.F`：原 `protos/26.04.01/DFTxclib.F` 原样迁入（SHA-256 一致）；
  - `fortran/*.f90`（22 个）与 `scripts/split_fortran.py`：原 `protos/26.04.01/` 的
    切分产物与 `26.04.01_生成泛函代码.py` 一并迁入，脚本改为读 `fortran/DFTxclib.F`；
  - 新增 `src/lib.rs`（crate 文档 + re-export）、`tests/lda_x.rs`（LDA 交换解析值 +
    2^(1/3) 自旋标度）、`NOTICE`（CCLRC 版权/引用条款）、README 与 MIT/Apache 许可；
    原 `src/rsxcs/README.md`（参数说明）移到 `docs/接口说明.md`。
- `Cargo.toml`：新增可选依赖 `dftxclib = { version = "0.1.0", optional = true }`（走
  crates.io；本地同时改库时可用 `.cargo/config.toml` 的 `[patch.crates-io]` 指回
  `E:\code\DFTxclib`）与特性 `use-dftxclib = ["dep:dftxclib"]`；默认特性不变（仍走外部 `rsxcs`）。
- `src/rsxcs/hand.rs`：删除 `#[path = "DFTxclib.rs"] mod DFTxclib`，改为在 backend
  模块内 `use dftxclib as DFTxclib`；backend 模块与导出改为
  `#[cfg(all(feature = "use-dftxclib", not(feature = "use-rsxcs")))]`。
- `src/rsxcs/mod.rs`：新增“两个后端都未启用”的 `compile_error!`，模块文档同步。
- 行为变化：`--no-default-features` 不再单独可用，内置后端要显式写出
  `cargo build --no-default-features --features use-dftxclib`；README 已同步。
- 发布：`dftxclib 0.1.0` 已发布到 crates.io
  （<https://crates.io/crates/dftxclib>）并推送到
  <https://github.com/qmlCoder/DFTxclib>；rswfn 侧依赖改回 registry 版本，
  不再引用 `../DFTxclib` 路径，克隆本仓库可直接构建。
- 验证：
  - 新 crate `cargo test`：2 个集成测试 + 1 个 doctest 全过；
    `scripts/split_fortran.py` 重跑后 22 个 `.f90` 哈希不变；
  - `cargo check --lib`（默认 `use-rsxcs`）通过；
  - `cargo check --lib --no-default-features --features use-dftxclib` 通过；
  - `cargo test --test qmcalc`（默认 `use-rsxcs`）：8/8 通过；
  - `cargo test --test qmcalc --no-default-features --features use-dftxclib`：8/8 通过
    （RHF/RKS/UKS/LKS 能量与格点测试，说明拆分未改变数值行为）；
  - `cargo check --lib --no-default-features` 按预期报出 compile_error。

## 2026-12-07 补全 Lebedev `sph_grids` 高阶格点

- `src/datas/lebedev.rs`：`sph_grids` 之前只映射到 590 点，770–5810 的 `ldXXXX`
  函数虽已实现却不可达；现补全 match 分支（770, 974, 1202, 1454, 1730, 2030,
  2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810），并同步把 `NSPH` 从
  17 项扩到 32 项、更新文档注释与非法值提示。
- `NSPH` 作为“档位索引”使用（`RKS::new` 里 `NSPH[lsph]`），新增档位 17–31，
  原有 0–16 语义不变。
- 备注（未处理，属既有未完成重构）：`GridOptions` 字段已改名为 `lsph`，但
  `cli/mod.rs`、`cli/service/qmcal.rs` 仍写 `nsph`，`cargo check` 报 3 处字段名
  不匹配；且 `--angular` 默认值 590 被直接当作档位索引传给 `NSPH[..]`。

