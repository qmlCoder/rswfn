#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: ("Libertinus Serif", "Microsoft YaHei"), size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 0.85em)
#show raw.where(block: true): set text(size: 8.5pt)
#show table: set text(size: 9pt)

= Kohn–Sham（KS-DFT）计算方法与公式总结

#block(fill: luma(242), inset: 10pt, radius: 3pt, width: 100%)[
  *计算器*：`src/qmcal/ks.rs`（公共结构体 `KS`、闭壳层 `RKS`、开壳层 `UKS`；结果 `KsRes` / `RksRes` / `UksRes`）\
  *数值积分格点*：`src/props/gridprop/dftgrid.rs`（径向 Mura–Knowles 变换、Lebedev 角向、Becke 分区、径向-角向剪枝）、`src/datas/lebedev.rs`\
  *基函数在格点的取值*：`src/qmcal/ks.rs`（`ato_wfn_raw`）、`src/props/gridprop/wfnfunc.rs`、`src/datas/btrans.rs`\
  *交换关联泛函*：`src/rsxcs/`（`XcFunc`、`RsXcs::run` / `run_spin`）\
  *双电子积分 J/K*：`src/rsint/engine.rs`（`Engine::jk` / `jk_spin`，Schwarz 筛选 + 缓存/直接 SCF）\
  *单电子积分与正交化*：`src/rsint/`（`mat1e`）、`src/maths/mod.rs`（`matrix_nhalf` 即 $S^(-1/2)$、`eigh`）\
  *初猜与 DIIS*：`src/qmcal/guess.rs`（`sad_dmat`）、`src/qmcal/diis.rs`\
  *命令行*：`src/cli/service/qmcal.rs`（`qmcal dft`）
]

== 0. 记号与单位

全程使用*原子单位*（Bohr、Hartree；电子质量与电荷取 1）。指标 $mu, nu, lambda, sigma$ 为原子轨道（AO）指标，$p$ 为格点指标，$A, B$ 为原子指标。

#table(
  columns: 2,
  align: (left, left),
  inset: 5pt,
  stroke: 0.5pt + luma(170),
  [*符号*], [*含义*],
  [$phi_mu (bold(r))$], [原子轨道（基函数）；本项目按每个壳层记录的 `form`（sph/car）求值],
  [$S_(mu nu) = ⟨phi_mu | phi_nu⟩$], [重叠矩阵],
  [$T_(mu nu), V_(mu nu)^"ne"$], [动能、电子-核吸引矩阵],
  [$H = T + V^"ne"$], [核心哈密顿量],
  [$D_(mu nu)$], [密度矩阵；闭壳层 $D = 2 C_"occ" C_"occ"^top$，开壳层 $D = D_alpha + D_beta$],
  [$J, K$], [库仑矩阵、精确交换矩阵],
  [$rho, nabla rho, sigma = |nabla rho|^2$], [电子密度、密度梯度及其内积],
  [$epsilon_"xc", v_rho, v_sigma$], [每粒子交换关联能、能量密度对 $rho$ 与 $sigma$ 的导数],
  [$a_x$], [泛函的精确（HF）交换混合系数（B3LYP 0.20，PBE0 0.25，M06-2X 0.54，纯泛函 0）],
  [$w_p$], [格点 $p$ 的积分权重（含 Becke 分区）],
  [$E_"ele", E_"nuc", E_"tot"$], [电子能量、核-核排斥能、总能量],
)

== 1. 总体流程

KS 计算把“解析高斯积分（$S, T, V^"ne", J, K$）”与“原子中心数值格点积分（$E_"xc", V^"xc"$）”结合，迭代求解自洽场：

+ *准备*：读入分子与基组，计算 $S$、$T$、$V^"ne"$，得 $H = T + V^"ne"$；由 $S$ 得正交化矩阵 $X = S^(-1/2)$。
+ *建格点*：每个原子生成 径向 $times$ 球面 的 Lebedev 格点，用 Becke 分区把原子权重分配到分子格点上，得到 $\{bold(r)_p, w_p\}$。
+ *预计算基函数*：在所有格点上求每个 AO 的值 $phi_mu (bold(r)_p)$ 与梯度 $nabla phi_mu (bold(r)_p)$（按 raw 布局）。
+ *初猜*：默认用核心哈密顿量本征向量作为初始系数（可选叠加原子密度 SAD），得到初始密度矩阵 $D$。
+ *SCF 循环*（见第 9 节）：
  - 由 $D$ 求格点密度 $rho, nabla rho, sigma$（闭壳层一套，开壳层 α/β 两套）；
  - 泛函求 $epsilon_"xc", v_rho, v_sigma$，积出 $E_"xc"$ 与交换关联矩阵 $V^"xc"$；
  - 由 $D$ 求库仑/交换矩阵 $J, K$（Schwarz 筛选，缓存或直接 SCF）；
  - 组 Fock 矩阵 $F$，求电子能量 $E_"ele"$；
  - DIIS/阻尼外推，解广义本征方程得新系数，更新 $D$；
  - 若 $|E_"ele"^(k) - E_"ele"^(k-1)| < "tol"$，收敛退出。
+ *收尾*：总能量 $E_"tot" = E_"ele" + E_"nuc"$，导出系数、轨道能、占据数（fch/mwfn）。

闭壳层用 `RKS`，开壳层（自旋极化）用 `UKS`；二者共用 `KS` 中的格点、基函数取值与积分设置。

== 2. 分子、基组与单电子积分

单电子积分由 `RsInt::mat1e([1,1,1], "raw")` 给出 $S, T, V^"ne"$。`"raw"` 表示按每个壳层记录的 `form` 逐壳层计算（s/p 两种形式等价；l $>= 2$ 的 sph 壳层用球谐、car 壳层用笛卡尔），与后续格点上基函数的求值布局一致。

核心哈密顿量与核排斥能：

$ H = T + V^"ne", quad E_"nuc" = sum_(A<B) (Z_A Z_B) / R_(A B) $

== 3. 数值积分格点

交换关联能需要在三维空间做数值积分。`dftgrid::Calculator` 为每个原子生成“径向 $times$ 球面”格点，再用 Becke 分区合并成分子格点。

=== 3.1 径向格点（Mura–Knowles）

径向用 $N_"rad"$ 点的 Mura–Knowles 变换，把 $(0, infinity)$ 映到有限区间：

$ x_i = cos((i pi) / (N_"rad" + 1)), quad r_i = R (1 + x_i)/(1 - x_i) quad (i = 1, dots, N_"rad") $

$ w_i = 4 pi dot (2 pi)/(N_"rad" + 1) dot R^3 dot ((1 + x_i)^(2.5))/((1 - x_i)^(3.5)) $

其中 $R$ 取该原子的（共价）半径乘放大因子（环境变量 `RSWFN_RAD_SCALE` 可覆盖，默认 1.0）；$R$ 只影响格点分布。

=== 3.2 角向格点（Lebedev）

每个径向壳层 $r_i$ 上取 Lebedev 球面格点 $\{bold(u)_j, omega_j\}$（单位球面，$sum_j omega_j = 4 pi$），格点与初权重为

$ bold(r)_(i j) = r_i bold(u)_j + bold(R)_A, quad w_(i j)^"atom" = w_i dot omega_j $

=== 3.3 径向-角向剪枝

可按径向位置减少球面点数（`prune=true`）：近核（$r <= 0.4$）与远核（$r > 10$）用 50 点，内层价区（$0.4 < r <= 1.5$）用 194 点，其余用完整 $N_"sph"$ 点，并在 $[50, N_"sph"]$ 内截断。这样在几乎不改变积分精度（约 $10^(-6)$ Hartree）的前提下把格点数降到约 $1 slash 4$。

=== 3.4 Becke 分区（原子权重 → 分子权重）

分子中每个格点按 Becke 方案归属到各原子：定义格点到原子 $I$ 的距离 $r_I$，原子间距 $R_(I J)$，比较函数

$ mu_(I J) = (r_I - r_J) / R_(I J), quad nu_(I J) = mu_(I J) + a_(I J)(1 - mu_(I J)^2) $

其中 $a_(I J)$ 由两原子半径比修正（$|a_(I J)| <= 0.5$）。再做三次光滑化 $nu arrow.l 3/2 nu - 1/2 nu^3$，得格点属于原子 $I$ 的份额 $S_(I J) = 1/2(1 - nu_(I J))$。原子 $A$ 的权重为

$ W_A (bold(r)) = (product_(J != A) S_(A J)) / (sum_I product_(J != I) S_(I J)) $

最终分子格点权重 $w_p = w_p^"atom" dot W_(A(p))(bold(r)_p)$（$A(p)$ 为格点 $p$ 所属原子）。每个格点还记录所属原子与到该原子中心的距离，供“显著 AO”筛选使用。

== 4. 格点上的基函数：值 $chi$ 与梯度 $nabla chi$

`ato_wfn_raw` 在每个格点求所有 AO 的值与一阶导数，按 raw 布局（每个壳层按自身 `form` 排列）：

- *car 壳层*（以及 s、p，两种形式逐分量相同）：直接由收缩高斯（`cgf`）求笛卡尔分量 $phi$ 与 $nabla phi$；
- *sph 壳层*（l $>= 2$）：先算该壳层全部笛卡尔分量 $phi^"car"$，再按球谐变换矩阵组合

$ phi^"sph" = T^"c2s" phi^"car", quad nabla phi^"sph" = T^"c2s" nabla phi^"car" $

其中 $T^"c2s"$ 为笛卡尔到球谐变换矩阵（`btrans::car2sph_tmat`）。结果拼成矩阵

$ chi_(p mu) = phi_mu (bold(r)_p), quad (nabla chi)_(p mu, r) = partial_r phi_mu (bold(r)_p) quad (r = x, y, z) $

== 5. 密度、梯度与 $sigma$

=== 5.1 闭壳层（RKS）

占据数 2，$D = 2 C_"occ" C_"occ"^top$。格点 $p$ 的密度与梯度：

$ rho_p = sum_(mu nu) D_(mu nu) chi_(p mu) chi_(p nu) = chi_p^top D chi_p $

$ nabla rho_p = 2 sum_(mu nu) D_(mu nu) chi_(p mu) (nabla chi)_(p nu), quad sigma_p = |nabla rho_p|^2 $

实现上先算 $T = chi D$（一次矩阵乘），再逐点用 $T$ 与 $chi$、$nabla chi$ 点积得到 $rho$ 与 $nabla rho$：

$ rho_p = sum_mu T_(p mu) chi_(p mu), quad nabla rho_p = 2 sum_mu T_(p mu) (nabla chi)_(p mu) $

=== 5.2 开壳层（UKS）

α/β 两套密度 $D_alpha, D_beta$（各占据数 1），分别求

$ rho_sigma (bold(r)) = sum_(mu nu) D_(mu nu)^sigma phi_mu phi_nu, quad nabla rho_sigma = 2 sum_(mu nu) D^sigma_(mu nu) phi_mu nabla phi_nu $

以及三个内积

$ sigma_(alpha alpha) = |nabla rho_alpha|^2, quad sigma_(beta beta) = |nabla rho_beta|^2, quad sigma_(alpha beta) = nabla rho_alpha dot nabla rho_beta $

meta-GGA 还需要动能密度（闭壳层用总密度矩阵 $D$，开壳层用 $D_alpha, D_beta$）：

$ tau_p = 1/2 sum_(mu nu) D_(mu nu) (nabla chi)_mu dot (nabla chi)_nu, quad tau_(sigma,p) = 1/2 sum_(mu nu) D_(mu nu)^sigma (nabla chi)_mu dot (nabla chi)_nu $

闭壳层 $D = 2 C C^T$ 时 $tau = sum_("occ") abs(nabla phi_i)^2$，与 libxc 的 $tau = 1/2 sum_i abs(nabla psi_i)^2$（含 α/β 两个自旋）口径一致。

== 6. 交换关联：能量密度、势与 XC 矩阵

泛函由 `XcFunc` 指定（常用泛函 B3LYP、PBE0、M06-L、M06-2X、wB97XD，由外部 `rsxcs` 的完整 libxc 7.1.2 c2rust 后端求值；名称不区分大小写与连字符/下划线），由 `RsXcs::run`（闭壳层）/ `run_spin`（开壳层）逐格点求值（M06-L/M06-2X 为交换/相关分量之和）。精确交换算符：全局杂化为 $a_x K_("full")$，wB97XD 为 $(alpha+beta) K_("full") - beta K_("erf")(omega)$（$K_("erf")$ 为 $"erf"(omega r_12) / r_12$ 长程交换积分，$omega = 0.2$）；能量不含经验色散项。meta-GGA（M06-L、M06-2X）还需要 $tau$（当前格点路径未计算 Laplacian，后端按 0 传入）。约定：

$ epsilon_"xc" = z_k, quad v_rho = (partial e_"xc")/(partial rho), quad v_sigma = (partial e_"xc")/(partial sigma), quad v_tau = (partial e_"xc")/(partial tau), quad e_"xc" = rho epsilon_"xc" $

交换关联能与 XC 矩阵（闭壳层，GGA 形式；meta-GGA 再加 $v_tau$ 项）：

$ E_"xc" = sum_p w_p rho_p epsilon_"xc" (rho_p, sigma_p, tau_p) $

$ V_(mu nu)^"xc" = sum_p w_p [ chi_(p mu) chi_(p nu) v_rho + 2 v_sigma (nabla rho dot (chi_(p mu) nabla chi_(p nu) + chi_(p nu) nabla chi_(p mu))) + 1/2 v_tau nabla chi_(p mu) dot nabla chi_(p nu) ] $

其中第二项内括号在 $bold(r)_p$ 处取值；因子 2 来自 $sigma = |nabla rho|^2$ 对 $nabla rho$ 的求导，$tau$ 项的因子 $1/2$ 来自 $tau = 1/2 sum_i abs(nabla psi_i)^2$。对非 meta-GGA 泛函 $v_tau = 0$。

开壳层（自旋极化），令 $G^sigma_(mu nu) = nabla rho_sigma dot (phi_mu nabla phi_nu + phi_nu nabla phi_mu)$，则

$ E_"xc" = sum_p w_p (rho_(alpha,p) + rho_(beta,p)) epsilon_"xc" $

$ V_(mu nu)^(alpha) = sum_p w_p [ phi_mu phi_nu v_(rho alpha) + 2 v_(sigma alpha alpha) G^alpha_(mu nu) + v_(sigma alpha beta) G^beta_(mu nu) ] $

$ V_(mu nu)^(beta) = sum_p w_p [ phi_mu phi_nu v_(rho beta) + 2 v_(sigma beta beta) G^beta_(mu nu) + v_(sigma alpha beta) G^alpha_(mu nu) ] $

== 7. 库仑矩阵与精确交换矩阵

$ J_(mu nu) = sum_(lambda sigma) (mu nu | lambda sigma) D_(lambda sigma) $

$ K_(mu nu) = sum_(lambda sigma) (mu lambda | nu sigma) D_(lambda sigma) $

双电子积分由 `rsint::Engine` 以壳层块形式计算，用 Schwarz 不等式筛选：

$ |(mu nu | lambda sigma)| <= Q_(mu nu) Q_(lambda sigma), quad Q_(mu nu) = sqrt(max |(mu nu | mu nu)|) $

- *闭壳层*：`Engine::jk(D)` 返回 $(J, K)$；
- *开壳层*：`Engine::jk_spin(D, D_alpha, D_beta)`，库仑项用总密度 $D = D_alpha + D_beta$，交换项分别用 $D_alpha$、$D_beta$。

积分可缓存复用（内存足够时），否则退化为*直接 SCF*（每轮重算通过 Schwarz + 密度筛选的块）。J/K 的结果与 raw 布局的 $chi$ 一致。

== 8. Fock 矩阵与能量

=== 8.1 闭壳层（RKS）

$ F = H + J - (a_x)/2 K + V^"xc" $

$ E_"ele" = op("Tr")(D H) + 1/2 op("Tr")(D J) - (a_x)/4 op("Tr")(D K) + E_"xc" $

$ E_"tot" = E_"ele" + E_"nuc" $

（$F$ 即 $E_"ele"$ 对 $D$ 的导数，$K$ 对称，故 $F$ 中系数为 $a_x/2$。）

=== 8.2 开壳层（UKS）

$ F_alpha = H + J - a_x K_alpha + V^"xc",alpha, quad F_beta = H + J - a_x K_beta + V^"xc",beta $

$ E_"ele" = op("Tr")(D H) + 1/2 op("Tr")(D J) - (a_x)/2 [ op("Tr")(D_alpha K_alpha) + op("Tr")(D_beta K_beta) ] + E_"xc" $

== 9. 自洽场迭代

=== 9.1 正交化与本征方程

由重叠矩阵的对称本征分解 $S = U op("diag")(bold(s)) U^top$ 得

$ X = U op("diag")(bold(s)^(-1/2)) U^top, quad bold(s)_i < 0 arrow.r 0 $

把广义本征方程 $F C = S C epsilon$ 化为标准形式：

$ F' = X^top F X, quad F' C' = C' epsilon, quad C = X C' $

$C$ 的列即分子轨道系数；占据列组成密度矩阵（第 5 节）。

=== 9.2 初猜

默认用核心哈密顿量近似 $F approx H$ 求本征向量作为初猜，构造初始密度。若开启 `use_sad`，则用*叠加原子密度*（SAD）：逐原子块 $S_A, H_A$ 正交化后对角化，按核电荷比例分摊总电子数得到原子密度块，再拼成分子 $D$（`guess::sad_dmat`）。SAD 不可用（基组近线性相关）时退回核心哈密顿量初猜。

=== 9.3 DIIS 与阻尼

逐步构造误差向量（Fock 与密度的交换子）

$ bold(e)_k = F_k D_k S - S D_k F_k $

DIIS 求组合系数 $bold(c)$ 使 $|sum_k c_k bold(e)_k|$ 最小且 $sum_k c_k = 1$（解 $[(e_i dot e_j), bold(1); bold(1)^top, 0][bold(c), lambda] = [bold(0), 1]$），外推 $F^* = sum_k c_k F_k$。历史不足或条件数过差时退回 0.5 阻尼：

$ D arrow.l 1/2 D + 1/2 D_"new" $

=== 9.4 收敛判据

每轮由当前密度算电子能量 $E_"ele"^(k)$，若

$ |E_"ele"^(k) - E_"ele"^(k-1)| < "tol" $

则收敛退出（默认 `tol` $= 10^(-8)$ Hartree，`max_iter` 次上限）。

== 10. UKS 的自旋量

开壳层除能量外还给出自旋信息。总自旋 $z$ 分量 $s_z = (n_alpha - n_beta)/2$，$⟨S^2⟩$ 与多重度：

$ ⟨S^2⟩ = s_z (s_z + 1) + n_beta - op("Tr")(D_alpha S D_beta S) $

$ "multip" = n_alpha - n_beta + 1 $

自旋极化泛函用 `RsXcs::run_spin`（全部由 `rsxcs` 求值），其势对 $rho_sigma$、$sigma_(sigma sigma')$ 以及 meta-GGA 的 $tau_sigma$ 分别求导（第 6 节）。

== 11. 结果与后处理

`RKS::run` 返回 `RksRes`、`UKS::run` 返回 `UksRes`，二者共享公共结果 `KsRes`：电子能量、交换关联能、核排斥能、收敛标志与迭代数、能量变化、分子轨道系数 $C$、对应基组、积分形式、格点数、各阶段耗时 `times`。`total_eng()` 给出 $E_"tot"$；`UksRes::multip()` 给出多重度。系数可导出为 `.fch` / `.mwfn` 供后续分析（能量分解、电荷、轨道可视化等）。

== 12. 参数与默认值

`qmcal dft` 的默认参数（`ScfOptions`、`GridOptions`）：

#table(
  columns: 3,
  align: (left, left, left),
  inset: 5pt,
  stroke: 0.5pt + luma(170),
  [*参数*], [*默认值*], [*含义*],
  [`nrad`], [99], [每原子径向格点数],
  [`nsph`], [590], [Lebedev 球面格点数（不剪枝时的上限）],
  [`prune`], [true], [是否做径向-角向剪枝],
  [`ato_cut`], [12.0], [显著 AO 截断半径（Bohr）；0 表示关闭],
  [`screen`], [1e-11], [双电子积分 Schwarz 筛选阈值],
  [`max_mem`], [8000 MB], [积分块缓存上限，超过则直接 SCF],
  [`conv`], [1e-8], [能量收敛阈值（Hartree）],
  [`max_iter`], [100], [最大 SCF 迭代次数],
  [`use_sad`], [false], [是否用 SAD 初猜（否则核心哈密顿量初猜）],
)

== 13. 实现要点与性能

- *分块矩阵乘*：密度与 XC 矩阵按格点块写成 $chi D$、$chi^top op("diag")(w v) chi$ 等矩阵乘，交 BLAS 级内核，访存连续。
- *显著 AO 截断*：`ato_cut > 0` 时把格点按原子分块，每块只保留与块内格点距离小于截断的 AO（`GridBlock`），把 $O(N_"grid" N_"ato"^2)$ 降到 $O(N_"grid" m^2)$。
- *缓存 vs 直接 SCF*：积分块缓存在内存上限内则复用 J/K；超出则每轮重算通过 Schwarz（及密度）筛选的块，内存回到 $O(N^2)$。
- *raw 布局*：$chi$、J/K 与基组按每个壳层的 `form`（sph/car）一致排列，混合形式由积分引擎的逐轴投影处理。

== 14. 参考

- W. Kohn, L. J. Sham, *Self-Consistent Equations Including Exchange and Correlation Effects*, Phys. Rev. 140, A1133 (1965).
- R. G. Parr, W. Yang, *Density-Functional Theory of Atoms and Molecules*, Oxford University Press (1989).
- P. J. Stephens, F. J. Devlin, C. F. Chabalowski, M. J. Frisch, *Ab Initio Calculation of Vibrational Absorption and Circular Dichroism Spectra Using Density Functional Force Fields*, J. Phys. Chem. 98, 11623 (1994).（B3LYP）
- C. W. Murray, N. C. Handy, G. J. Laming, *Quadratic configuration interaction…*, Mol. Phys. 78, 997 (1993).（PBE0 参考）
- A. D. Becke, *A multicenter numerical integration scheme for polyatomic molecules*, J. Chem. Phys. 88, 2547 (1988).（Becke 分区）
- V. I. Lebedev, D. N. Laikov, *A quadrature formula for the sphere of the 131st algebraic order of accuracy*, Dokl. Math. 59, 477 (1999).（Lebedev 格点）
- P. Pulay, *Improved SCF convergence acceleration*, J. Comput. Chem. 3, 556 (1982).（DIIS）
