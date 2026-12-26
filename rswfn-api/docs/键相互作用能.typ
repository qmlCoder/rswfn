#set document(title: "Mulliken 键相互作用能与局部角向分解", author: "rswfn")
#let braket(x,y) = $⟨#x, #y⟩$
#let ink = rgb("#193b51")
#let accent = rgb("#006f67")
#let sans = ("Noto Sans", "Noto Sans CJK SC")
#set page(paper: "a4", margin: (x: 18mm, y: 19mm),
  header: text(font:sans,size:9pt,fill:accent)[rswfn-api　/　bondprop #h(1fr) Mulliken　·　MOCV],
  footer: text(font:sans,size:8.6pt,fill:ink)[props::bondprop::energy::Calculator #h(1fr) #context counter(page).display("1 / 1", both:true)])
#set text(font:("Noto Serif","Noto Serif CJK SC"),size:12pt,lang:"zh",fill:ink)
#set par(leading:.9em,spacing:1.14em,justify:true)
#show heading:it=>block(above:13pt,below:7pt)[#text(font:sans,weight:700,size:if it.level==1 {18pt} else {12.8pt},fill:if it.level==1 {ink} else {accent},it.body)]
#show raw: set text(font:("DejaVu Sans Mono","Noto Sans CJK SC"),size:9.4pt)
#let note(body)=block(width:100%,inset:9pt,fill:rgb("#edf6f5"),stroke:(left:2pt+accent),body)
#let tab(cols,header,rows)=block(above:8pt,below:8pt)[
  #set text(font:sans,size:10.5pt)
  #table(columns:cols,stroke:none,inset:5pt,align:(x,y)=>if x==0 {left} else {right},
    fill:(x,y)=>if y==0 {ink} else if calc.odd(y) {rgb("#eff5f8")} else {white},
    table.header(..header.map(h=>text(weight:700,fill:white,h))),..rows.flatten().map(x=>text(x)))
]
= 键相互作用能：固定母体的原子对分析
#note[计算目的：在一个已求解的限制性闭壳层分子内，量化两个原子所分得的电荷分布之间的静电与加权精确交换作用。*负值表示这一约定下的稳定化，不是键解离能。*]
== 1　先按 Mulliken 规则分密度
在原始实原子轨道（AO）基中，$D$ 是含两个自旋的密度矩阵，$S$ 是重叠矩阵。$P_A$ 为选择原子 A 上 AO 的对角矩阵，$T$ 上标表示转置，$op("Tr")$ 表示迹。
$ D_A = (P_A D + D P_A^T)/2, quad N_A = op("Tr")(D_A S), quad sum_A D_A = D. $
同中心元素全部归该原子，跨中心元素由两端各分一半。$N_A$ 是 A 的电子数。$D_A$ 不一定半正定，不将它代入密度泛函。B 端同理。
== 2　冻结三项差，不做片段自洽
$ M = E(A+B)-E(A)-E(B). $
$E(A)$ 用 A 核与 $D_A$，$E(A+B)$ 用两个核与 $D_A+D_B$。动能对密度线性。半局域交换相关能在完整分子上求值后归属各原子，并集取两份之和。这两项因此抵消。后者是定义，不是说泛函对密度线性。实际实现不需要重新积分网格。

记 $braket(X,Y)=sum_(mu,nu) X_(mu nu)Y_(mu nu)$，$mu,nu$ 是 AO 下标。$V_A$ 是仅由 A 核产生的电子吸引矩阵，$J(D)$ 和 $K(D)$ 是库仑与交换矩阵。设核电荷数为 $Z_A,Z_B$，核间距 $R$ 用 bohr，$U=Z_A Z_B/R$。展开三项差得
$ M = U + braket(D_A,V_B)+braket(D_B,V_A) + braket(D_A,J(D_B)) - a_x/2 braket(D_A,K(D_B)). $
闭壳层自能中交换系数为 $-a_x/4$，两向交叉收缩相等，故此处为 $-a_x/2$。全局杂化的 $a_x$ 为精确交换比例：HF 为 1，B3LYP 为 0.20，PBE0 为 0.25，M06-2X 为 0.54，M06-L 为 0。对 range-separated 的 wB97XD，交换矩阵为 $K_x = (alpha+beta)K_("full") - beta K_("erf")(omega)$，实际计算使用该加权矩阵。换泛函通常也换了母体密度，不能仅按系数缩放。
== 3　与原有命令的区别
`bondprop energy` 使用原子上两个指标同时受限的对角密度块，计算扣除前后的四项差，核排斥抵消；`bondprop interaction` 使用跨中心平分的密度，核排斥保留。前者的 `--decom` 也不是下页的加法分解。两个接口并存，不要混合比较。
#note[适用范围：全电子、限制性闭壳层、实系数、s/p/d/f 基函数，HF 或常用泛函 B3LYP、PBE0、M06-L、M06-2X、wB97XD（wB97XD 的 range-separated 精确交换已支持，但能量不含经验色散项）。没有自旋分辨、赝势或额外色散项。分量可用于同一计算协议下的比较；换基组或改分摊规则后必须重新评估。]
#pagebreak()
= 如何把原子对分成 σ、π、δ、φ
== 1　单指标投影，不能丢掉迹空间
以 A→B 为局部 $z$ 轴，用正交的 $x,y$ 补齐右手系。按 MOCV 键级规则以磁量子数绝对值 $abs(m)=0,1,2,3$ 分类，成对保留正负 $m$。这里需要完整密度，故不剔除芯层 p。笛卡尔 6D 补回 $r^2$（归 σ）；10F 补回 $r^2(x,y,z)$（横向归 π，轴向归 σ），$r$ 为相对本核的径向距离。

$G$ 的列是局部谐函数及其迹在原始 AO 中的系数；$L_g$ 只保留类别 $g$。在 A 的壳内用 $G L_g G^(-1)$，其余中心为零，组成 $P_(A g)$。一般不能用转置替代逆。定义
$ D_(A g)=(P_(A g) D + D P_(A g)^T)/2, quad sum_g D_(A g)=D_A. $
若改用 $P_(A g)D P_(A g)^T$，跨通道、跨中心的项会丢失，不能保证还原原值。
== 2　先保留所有通道对，再汇总
记 $a_g=op("Tr")(D_(A g) S)/N_A$，$b_h$ 是 B 端相同定义的权重，$g,h$ 是通道下标。按它们分摊各端核电荷。权重是代数量，不强制非负；端点总布居不超过 $10^(-10)$ 个电子时拒绝分解。行代表 A，列代表 B：
$ W_(g h) = a_g b_h U + b_h braket(D_(A g),V_B) + a_g braket(D_(B h),V_A) + J_(g h) + X_(g h), $
$ J_(g h)=braket(D_(A g),J(D_(B h))), quad X_(g h)=-a_x/2 braket(D_(A g),K(D_(B h))). $
$J,K$ 对密度线性，且每端权重之和均为 1，故矩阵全和为 $M$。同类格计一次，异类格两类各得一半；第 $g$ 行与第 $g$ 列的和取平均即为通道能 $E_g$：
$ E_g=1/2 sum_h (W_(g h)+W_(h g)), quad sum_g E_g=M. $
#note[可加性不代表归属唯一。$X_(g h)$ 与如何分配核电荷无关，但依赖密度划分和基组。若 $M$ 接近零，不宜将每个 $E_g$ 除以 $M$ 报百分比。]
== 3　检查结果
`energy.total()` 是不经通道投影、独立计算的总量。`matrix[g][h]` 给出每格的五个有符号项；`components()` 返回四个总分量，`exchange_components()` 返回其中加权精确交换。`closure_error()` 返回分量和减去 $M$，绝对值超过 $10^(-7)$ Ha 或非有限值时报错。交换端点应使矩阵转置而分量不变。
#pagebreak()
= 用仓库中的乙烯复算
下面从工作空间根目录运行。`C2H4.out` 的两个碳是 1 和 4，不是 1 和 2。CLI 原子编号从 1 开始，Rust 下标从 0 开始。泛函默认从文件头读取；`--func` 只指定分析所用的泛函，不会重新求解波函数。
```sh
cargo build --release --locked
target/release/rswfn bondprop interaction 1 4 moles/C2H4.out
target/release/rswfn --json bondprop interaction 1 4 \
    moles/C2H4.out --func b3lyp --decom
```
```rust
use rswfn_api::{base::Mole, props::bondprop::energy::Calculator};
let m = Mole::from_file("moles/C2H4.out");
let calc = Calculator::new(&m);
let e = calc.bond_interaction_energy(0, 3).unwrap();
let p = calc.bond_interaction_energy_decom(0, 3).unwrap();
assert!((e.total() - p.components().iter().sum::<f64>()).abs() < 1e-9);
println!("W(sigma, pi) = {} Ha", p.matrix[0][1].total());
```
== 结果怎么读
#tab((1fr,1.25fr,1.25fr,1.2fr,1.3fr),("通道","A 电子数","B 电子数","能量 / Ha","kcal/mol"),(
("σ","4.249898","4.249898","−0.359750","−225.7463"),("π","2.030624","2.030624","−0.148352","−93.0923"),("δ","0.004893","0.004893","−0.000226","−0.1417"),("φ","0","0","0","0"),("总计","6.285416","6.285416","−0.508327","−318.9803")))
本例为 B3LYP/6-31G(d)，6D。1 Ha = 627.5094740631 kcal/mol。各项独立舍入。π–π 格仅为 −0.018032 Ha，σ–π 格约为 −0.130368 Ha；多数 π 贡献来自混合格。这个量是*横向轨道参与的相互作用*，不是孤立 π 键的能量。φ 为零是由于没有 f 基函数。
== 测试与使用建议
```sh
cargo test --release --locked --workspace --test interaction
cargo test --release --locked -p rswfn-api --lib complete_projectors
```
小模型用三个独立子集能量检验总量，用同一人工 φ 态的 7F 与 10F 表示检验非零通道。另测横轴旋转、乙烯的混合项、端点互换与 CLI。测试保证实现符合定义，不能替代真实体系的基组与方法敏感性检验。
#note[建议固定基组和几何协议，沿构象扫描同时报告 $M$、各 $E_g$、混合格、精确交换与整分子能量。局部变化可能彼此抵消；整分子势垒或解离能必须另算。]
