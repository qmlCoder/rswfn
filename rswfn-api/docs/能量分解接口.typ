#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: ("Libertinus Serif", "Microsoft YaHei"), size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 0.85em)
#show raw.where(block: true): set text(size: 8.5pt)
#show table: set text(size: 9pt)

= 能量分解的泛函入口：自算波函数与 HF

#block(fill: luma(242), inset: 10pt, radius: 3pt, width: 100%)[
  *对应代码*：`src/rsxcs/mod.rs`（`XcFunc::HF`、`is_hf`）、`src/props/moleprop/energy.rs`（`prepare`、`xc_engs`、`Calculator::with_func`）、`src/props/bondprop/energy.rs`（`Calculator::with_func`）、`src/writer/fch.rs`（`route`）\
  *命令行*：`src/cli/mod.rs`（`bondprop energy -f/--func`、`moleprop pi-energy -f/--func`）、`src/cli/service/{bondprop,moleprop}.rs`\
  *集成测试*：`tests/energy.rs`（`test_bond_energy_from_rhf`、`test_bond_energy_from_written_fch`、`test_pi_energy_from_rhf`）
]

== 0. 结论速览

- 单点 HF / DFT 给出的是*一个总能量*，能量分解要在它之上再拆项，因而还缺「片段」这一层概念。
- 本程序里已有的*键能量分解*（bond / rest / cross）与 *π 电子能量分解*（π / σ / πσ）不是片段间 EDA，而是*同一密度的加法划分*；它们只依赖 `Mole`（基组 + 系数）与一个泛函。
- 因此「能不能分解」此前卡在*两处*而非 SCF：泛函只能从 log/out/fch/fchk 头部解析，且 HF 无处表示。本文档记录的改动把这两处打通：
  - `XcFunc` 新增 `HF`（无 DFT 分量、$a_x = 1$）；
  - 两个 `Calculator` 支持 `with_func` 显式泛函，不再强制读文件；
  - 本程序导出的 fch 头部写一行 `#p r{hf|泛函}/{基组}`，读回即可分解。
- 片段间 EDA（ALMO-EDA / EDA-NOCV / SAPT）仍需*片段 `Mole`、ghost 基组、约束 SCF、局域化/NOCV*，见第 6 节的路线图。

== 1. 先分清两种「能量分解」

#table(
  columns: 3,
  align: (left, left, left),
  inset: 5pt,
  stroke: 0.5pt + luma(170),
  [*类型*], [*拆什么*], [*本程序现状*],
  [密度划分（键 / π）], [把*同一个* $D$ 拆成 $D_X + D_"其余"$，保证 $E_X + E_"其余" + E_"cross" = E_("elec")$], [已实现：`bondprop energy`、`moleprop pi-energy`],
  [片段间相互作用（EDA）], [$Delta E_("int") = E_(A B) - E_A - E_B$，再拆 Pauli / 静电 / 极化 / 电荷转移 / 色散], [*未实现*；缺片段与约束 SCF 基础设施],
)

两者的共同前提都是「有一套波函数 + 知道它属于哪个泛函」；区别在于前者不需要片段，后者没有片段就无从谈起。

== 2. 为什么单点 SCF 还不够

片段间 EDA 的每一项都要求*非超分子的参考态*：

- *静电 / Pauli*：需要把两个片段的密度按 promolecule 叠加，或把片段轨道正交化；
- *极化*：需要在超分子基组里做*片段内* SCF（片段间不混轨道），即约束 SCF；
- *电荷转移*：需要从「片段块对角密度」到「超分子密度」的那部分弛豫；
- *BSSE 校正*：需要在对方基组（ghost 基）下重算单体。

对应的基础设施缺口：

#table(
  columns: 3,
  align: (left, left, left),
  inset: 5pt,
  stroke: 0.5pt + luma(170),
  [*能力*], [*现状*], [*位置*],
  [片段 `Mole`（原子子集 + 基组切片 + 索引重映射）], [无；`Mole` 只有全分子], [`src/base/mole.rs`],
  [ghost 原子 / ghost 基组], [无；`Atom::new` 依赖元素符号，电子数由核电荷数推出], [`src/base/atoms.rs`],
  [约束 / 分块 SCF（ALMO）], [无；`RHF::run`、`RKS::run` 都是全分子 Fock], [`src/qmcal/hf.rs`、`src/qmcal/ks.rs`],
  [几何局域化（Boys / Pipek–Mezey）], [无（POCV/MOCV 是 π 轨道改造，不是几何局域化）], [`src/props/orbtprop`],
  [NOCV / ETS], [无；缺 $Delta D$ 的正确构造与片段轨道正交化], [—],
)

#block(fill: luma(248), inset: 8pt, radius: 2pt, width: 100%)[
  *附带发现*：`src/props/fragprop/energy.rs` 里的 `EIEBA` 是一个未接线的片段静电能雏形，第 29 行把 `fragB` 写成了 `fragA`（B 片段格点取自 A），电子–电子项还是 $O(N_g^2)$ 双循环，当前不可用；留待片段模块（第 6 节 L0）一并处理。
]

== 3. 本次改动：把「泛函」从文件里解耦出来

=== 3.1 `XcFunc::HF`

`HF` 不是 DFT 泛函，但很多分析路径需要一个「这套波函数是什么方法」的标签。它的语义被定义为：

#table(
  columns: 3,
  align: (left, center, left),
  inset: 5pt,
  stroke: 0.5pt + luma(170),
  [*成员*], [*值*], [*说明*],
  [`exact_x()`], [`1.0`], [全部交换都是精确交换],
  [`is_hybrid()`], [`false`], [「杂化」仅指含精确交换的 DFT 泛函],
  [`from_name`], [`hf` / `rhf` / `uhf`], [高斯作业行里的 `RHF`、`UHF` 也能识别],
  [`supported()` / `supported_names()`], [不含 HF], [`dft -f hf` 会被直接拒绝并提示用 `qmcal hf`],
)

于是闭壳层电子能量

$
  E[D] = op("Tr")(D H) + 1/2 op("Tr")(D J) - a_x/4 op("Tr")(D K) + E_("xc")[rho]
$

在 `HF` 下退化为

$
  E[D] = op("Tr")(D H) + 1/2 op("Tr")(D J) - 1/4 op("Tr")(D K),
$

与 `RHF` 的 $1/2 op("Tr")(D(H+F))$ 完全一致。这不是「近似 HF」，而是*同一个式子*。

=== 3.2 显式泛函入口

`moleprop::energy::prepare(mole, func)` 是唯一的解析入口，两个 `Calculator` 共用：

- `func = Some(f)`：直接使用，*不再读文件*；只要求分子自带基组与轨道系数；
- `func = None`：维持旧行为，从 log/out/fch/fchk 的作业行解析泛函（必要时按基组名补基组）。

两个 `Calculator` 都新增了 `with_func` / `set_func`：

```rust
use rswfn::base::Mole;
use rswfn::props::bondprop::energy::Calculator;
use rswfn::rsxcs::XcFunc;

// 承接 qmcal hf 的结果：Mole 没有来源文件也能分解
let mole = Mole::new(atoms, Some(basis), Some(coefs));
let caler = Calculator::with_func(&mole, XcFunc::HF);
let b = caler.bond_parts(0, 1)?;
```

细节：

- HF 下 `xc_engs` 直接返回 0，*不构造 `RKS`*，因此不付出格点初始化的时间；
- 其它泛函仍共用一个 `RKS`，格点只建一次（行为不变）；
- 开壳层仍在 `prepare` 处拒绝：$alpha != beta$ 的密度划分需要另一套公式，不在本次范围。

=== 3.3 fch 头部作业行

`FchWriter` 新增 `route: Option<String>`。`qmcal hf` / `qmcal dft` 导出时写入

```text
generate by rswfn
#p r{method}/{basis}
```

（开壳层用 `u` 前缀；基组名未知时退化为 `#p rhf`。）这样 `rswfn bondprop energy 1 2 x.fch` 读回的波函数自带方法信息，无需 `--func`。

=== 3.4 命令行与 TUI

```bash
# 自算 → 导出 → 分解，全程不依赖高斯
rswfn qmcal hf  -i moles/C2H4.out -o c2h4.fch
rswfn bondprop energy 1 2 c2h4.fch
rswfn moleprop pi-energy c2h4.fch

# 显式指定泛函（覆盖文件头）
rswfn bondprop energy 1 2 c2h4.fch --func hf
```

`--func` 接受常用 DFT 泛函名（B3LYP、PBE0、M06-L、M06-2X、wB97XD，不区分大小写与连字符/下划线；wB97XD 的 range-separated 精确交换已支持，不含经验色散项）以及 `hf`/`rhf`/`uhf`。TUI 的「键能量分解」「π 电子能量」表单各增加一项「泛函（留空从文件读取，可填 hf）」。

== 4. 正确性

HF 没有交换相关项，因此分解中的

$
  E_("cross,xc") = E_("xc")[rho] - E_("xc")[rho_("bond")] - E_("xc")[rho_("rest")]
$

恒为 0，分解只剩线性项：

$
  E_("bond") = op("Tr")(D_b H) + 1/2 op("Tr")(D_b J_b) - 1/4 op("Tr")(D_b K_b), quad
  E_("rest") = op("Tr")(D_r H) + 1/2 op("Tr")(D_r J_r) - 1/4 op("Tr")(D_r K_r),
$

$
  E_("cross") = op("Tr")(D_b J_r) - 1/2 op("Tr")(D_b K_r).
$

三者相加严格等于 $E_("elec")$——不再有 XC 残差这一项近似，误差只剩浮点与积分筛选。这也是把 HF 作为新入口第一块试金石的原因：*闭合误差应当降到机器精度量级*，而 DFT 下只能到 $10^(-6)$ 量级（来自三者不相加的 $E_("xc")$）。

== 5. 数值验证

=== 5.1 集成测试

`tests/energy.rs` 新增 4 个用例（全部通过，整套 `energy` 8/8）：

#table(
  columns: 2,
  align: (left, left),
  inset: 5pt,
  stroke: 0.5pt + luma(170),
  [*用例*], [*断言*],
  [`test_bond_energy_from_rhf`], [RHF/6-31G(d) 乙烯：闭合 $< 10^(-8)$、$E_("cross,xc") = 0$、$E_("total")$ 复现 SCF（$< 10^(-6)$）],
  [`test_bond_energy_from_written_fch`], [写出带 `#p rhf/6-31g(d)` 的 fch，读回后*不传* `--func` 也能分解],
  [`test_pi_energy_from_rhf`], [同一入口做 π/σ 分解：闭合、$E_("cross,xc") = 0$、$E_(pi) < 0$],
  [`test_energy_decomposition_needs_func_without_path`], [既无来源文件又无 `--func` 时，错误提示必须提到 `--func`],
)

=== 5.2 实机串联

```bash
rswfn qmcal hf -i moles/C2H4.out -o c2h4.fch
rswfn bondprop energy 1 2 c2h4.fch
```

`qmcal hf` 输出 $E_("total") = -78.0310681238$ Ha；分解给出 $E_("elec") = -111.3641127811$、$E_("nuc") = +33.3330446758$、$E_("total") = -78.0310681053$，差 $1.8 times 10^(-8)$ Ha，且 `ΔE_xc` 一栏为 0。π 分解同一套数字下给出 $E_pi = -12.9477$、$E_sigma = -110.2044$、$E_(pi sigma) = +11.7880$。

== 6. 路线图：从单点走向片段间 EDA

按投入产出排序，建议分四步：

+ *L0（约 1 天）* 片段 `Mole`（原子子集 + 基组切片 + 索引重映射）、$Delta E_("int") = E_(A B) - E_A - E_B$（同基组），顺手修 `EIEBA` 的 `fragB` 笔误并换成格点块积分。产出：可靠的结合能。
+ *L1（小–中）* ghost 原子 / ghost 基组 → counterpoise BSSE 校正。产出：可与文献对比的 $Delta E_("int")$。
+ *L2（中–大）* ALMO-EDA：约束 SCF 让密度按片段块对角，得到 $E_("frz")$（含 Pauli）、$E_("pol")$、$E_("ct")$。产出：化学解释。
+ *L3* EDA-NOCV（ETS + NOCV 对，需 $Delta D$ 在正交化基下对角化）或 SAPT0（dimer 基组下的单体 SCF + 张量缩并）。各自 2–4 周量级。

就当前代码结构而言，L0/L1 是自然延伸（都能复用 `RsInt`、`Engine::jk`、`Atoms::nuc_eng`）；L2 需要动 SCF 主循环，建议在 `qmcal` 下新增独立的 `almo` 模块，而不是改写 `RKS`。
