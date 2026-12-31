//! 终端前端层：命令行（CLI）。
//!
//! [`mod@self`] 负责解析命令行参数并分发到 [`service`] 的分析任务；
//! [`viewer`] 是终端分子结构预览/渲染逻辑。

pub mod report;
pub mod service;
pub mod viewer;

use std::path::PathBuf;

use clap::{CommandFactory, Parser, Subcommand, command};

use self::report::{Report, disp_width};
use self::service::{atomprop, bondprop, file, gridprop, moleprop, orbtprop, qmcal};
use crate::dev;

#[derive(Parser, Debug)]
#[command(author = "Xiaofei Shi", version, about = "Weave Function Analysis Tool")]
struct Cli {
    /// 以 JSON 输出结构化结果（便于脚本处理）
    #[arg(long, global = true)]
    json: bool,
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// 原子属性分析
    #[command(subcommand)]
    Atomprop(AtompropCmds),
    /// 键属性分析
    #[command(subcommand)]
    Bondprop(BondpropCmds),
    /// 分子属性分析
    #[command(subcommand)]
    Moleprop(MolepropCmds),
    /// 轨道属性分析
    #[command(subcommand)]
    Orbtprop(OrbtpropCmds),
    /// 格点属性分析，导出 cub 文件
    #[command(subcommand)]
    Gridprop(GridpropCmds),

    /// 提取分子坐标（打印到屏幕，或导出 .xyz 文件）
    Coord {
        /// 输入文件路径（支持 log/out/fch/fchk/gjf/xyz/mol/sdf/molden/dmo/inp 等格式）
        input: PathBuf,
        /// 输出 .xyz 文件路径（可选，默认只打印坐标）
        output: Option<PathBuf>,
        /// 打印坐标单位: ang（埃） | bohr（原子单位），默认 ang
        #[arg(long, default_value = "ang", value_parser = ["ang", "bohr"])]
        unit: String,
    },

    /// 文件格式转换
    Trans { input: PathBuf, output: PathBuf },

    /// 量子化学计算（根据坐标与基组求解波函数）
    #[command(subcommand)]
    Qmcal(QmcalCmds),

    /// 提取支持信息（Supporting Information），汇总能量、频率与结构
    Si {
        /// 输入 Gaussian 输出文件路径（.log/.out），可指定多个
        inputs: Vec<PathBuf>,
        /// 输出文本文件路径（可选，默认打印到屏幕）
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },

    /// 在终端预览分子结构（球棍 / 空间填充 / 线框）
    View {
        /// 输入文件路径（支持 xyz/mol/sdf/gjf/log/out/fch/fchk/mwfn/dmo 等格式）
        input: PathBuf,
        /// 画布尺寸，如 100x40；默认取当前终端大小
        #[arg(long, value_parser = parse_size)]
        size: Option<(u16, u16)>,
        /// 绘制模型: ball（球棍） | space（空间填充） | wire（线框）
        #[arg(long, default_value = "ball", value_parser = ["ball", "space", "wire"])]
        style: String,
        /// 初始视角（度）: yaw,pitch，如 20,12
        #[arg(long, default_value = "20,12", value_parser = parse_rotate)]
        rotate: (f64, f64),
        /// 缩放倍数（1.0 为自动铺满画布）
        #[arg(long, default_value_t = 1.0)]
        zoom: f64,
        /// 不显示元素符号
        #[arg(long)]
        no_labels: bool,
        /// 关闭景深雾化
        #[arg(long)]
        no_depth: bool,
        /// 颜色输出: auto（仅终端上色） | always | never
        #[arg(long, default_value = "auto", value_parser = ["auto", "always", "never"])]
        color: String,
    },

    /// 树状列出全部功能（命令树）
    List {
        /// 同时列出各命令的参数与选项
        #[arg(short = 'a', long = "args")]
        with_args: bool,
    },

    /// 开发时测试
    Dev,
}

/// 解析 `100x40` 形式的画布尺寸
fn parse_size(value: &str) -> Result<(u16, u16), String> {
    let (w, h) = value.split_once(['x', 'X']).ok_or_else(|| format!("尺寸格式应为 宽x高，例如 100x40：{value}"))?;
    let w: u16 = w.trim().parse().map_err(|_| format!("宽度不是有效数字: {w}"))?;
    let h: u16 = h.trim().parse().map_err(|_| format!("高度不是有效数字: {h}"))?;
    if w < 4 || h < 2 {
        return Err("画布至少需要 4 列 × 2 行".to_string());
    }
    Ok((w, h))
}

/// 解析 `34,-18` 形式的初始视角（度）
fn parse_rotate(value: &str) -> Result<(f64, f64), String> {
    let (yaw, pitch) = value.split_once(',').ok_or_else(|| format!("角度格式应为 yaw,pitch，例如 34,-18：{value}"))?;
    let yaw: f64 = yaw.trim().parse().map_err(|_| format!("yaw 不是有效数字: {yaw}"))?;
    let pitch: f64 = pitch.trim().parse().map_err(|_| format!("pitch 不是有效数字: {pitch}"))?;
    Ok((yaw, pitch))
}

// ===== atomprop 子命令 =====

#[derive(Subcommand, Debug)]
enum AtompropCmds {
    /// 原子电荷/布居分析（对应 `props/atomprop/charge.rs`）
    #[command(subcommand)]
    Charge(ChargeCmds),
    /// 原子活性分析：福井函数与自由价（对应 `props/atomprop/activity.rs`）
    #[command(subcommand)]
    Activity(ActivityCmds),
}

#[derive(Subcommand, Debug)]
enum ChargeCmds {
    /// Mulliken 布居分析
    Mulliken {
        /// 波函数文件路径（支持 .log/.out/.fch/.fchk/.gjf）
        filepath: PathBuf,
    },
    /// Löwdin 布居分析
    Lowdin {
        /// 波函数文件路径
        filepath: PathBuf,
    },
    /// Hirshfeld 电荷分析
    Hirshfeld {
        /// 波函数文件路径
        filepath: PathBuf,
    },
    /// 自旋密度布居分析
    Spin {
        /// 波函数文件路径
        filepath: PathBuf,
        /// 电荷类型: mulliken | lowdin | hirshfeld
        #[arg(long, default_value = "mulliken", value_parser = ["mulliken", "lowdin", "hirshfeld"])]
        ctype: String,
    },
    /// RESP（限制性静电势）电荷分析
    Resp {
        /// 波函数文件路径（支持 .log/.out/.fch/.fchk）
        filepath: PathBuf,
        /// MK 拟合点密度（点/Å²）
        #[arg(long, default_value_t = 6.0)]
        pt_density: f64,
        /// 只执行第一阶段（弱限制）拟合
        #[arg(long, default_value_t = false)]
        one_stage: bool,
    },
    /// 原子π电子布居（POCV/MOCV 轨道改造方法）
    PiPop {
        /// 波函数文件路径（支持 .log/.out/.fch/.fchk/.gjf）
        filepath: PathBuf,
        /// 布居方法: mulliken | lowdin | hirshfeld
        #[arg(long, default_value = "mulliken", value_parser = ["mulliken", "lowdin", "hirshfeld"])]
        ctype: String,
        /// 轨道改造方法: pocv | mocv
        #[arg(long, default_value = "pocv", value_parser = ["pocv", "mocv"])]
        method: String,
    },
}

#[derive(Subcommand, Debug)]
enum ActivityCmds {
    /// 福井函数与双描述符（需要 N、N+1、N-1 三个波函数文件）
    Fukui {
        /// 中性分子文件（N 电子）
        filepath: PathBuf,
        /// 阴离子文件（N+1 电子）
        anion: PathBuf,
        /// 阳离子文件（N-1 电子）
        cation: PathBuf,
        /// 布居方法: mulliken | lowdin | hirshfeld
        #[arg(long, default_value = "mulliken", value_parser = ["mulliken", "lowdin", "hirshfeld"])]
        ctype: String,
    },
    /// π轨道的福井函数与双描述符（POCV/MOCV 方法）
    FukuiPi {
        /// 中性分子文件（N 电子）
        filepath: PathBuf,
        /// 阴离子文件（N+1 电子）
        anion: PathBuf,
        /// 阳离子文件（N-1 电子）
        cation: PathBuf,
        /// 布居方法: mulliken | lowdin | hirshfeld
        #[arg(long, default_value = "mulliken", value_parser = ["mulliken", "lowdin", "hirshfeld"])]
        ctype: String,
        /// 轨道改造方法: pocv | mocv
        #[arg(long, default_value = "pocv", value_parser = ["pocv", "mocv"])]
        method: String,
    },
    /// 自由价分析（free valence）
    Freev {
        /// 波函数文件路径
        filepath: PathBuf,
        /// 键级类型: mayer | wiberg
        #[arg(long, default_value = "mayer", value_parser = ["mayer", "wiberg"])]
        otype: String,
    },
    /// π自由价分析（POCV 方法）
    FreevPi {
        /// 波函数文件路径
        filepath: PathBuf,
        /// 键级类型: mayer | wiberg
        #[arg(long, default_value = "mayer", value_parser = ["mayer", "wiberg"])]
        otype: String,
    },
}

// ===== bondprop 子命令 =====

#[derive(Subcommand, Debug)]
enum BondpropCmds {
    /// 键级分析（Mayer / Wiberg / 轨道键级 / π 键级 / 键级分解）
    #[command(subcommand)]
    Order(OrderCmds),
    /// 键相互作用能（冻结原子对，非解离能）
    ///
    /// Mulliken 与 Becke 加权占据空间投影均支持闭壳层、UHF/UKS 及高自旋
    /// 共用轨道。两者均为全电子 s/p/d/f，静电使用总密度，精确交换只计同
    /// 自旋。与 energy 子命令的密度扣除四项差不同。
    Interaction {
        /// 原子 A 序号（从 1 开始）
        atm1: usize,
        /// 原子 B 序号（从 1 开始）
        atm2: usize,
        /// 输出 σ/π/δ/φ 的可加分解、混合矩阵和闭合误差
        #[arg(long)]
        decom: bool,
        /// 泛函名（B3LYP、PBE0、M06-L、M06-2X、wB97XD 或 hf）；缺省时从文件头读取
        #[arg(short = 'f', long)]
        func: Option<String>,
        /// 原子分区方法: mulliken | becke（Becke 使用 110 × 1454 未裁剪网格）
        #[arg(long, default_value = "mulliken", value_parser = ["mulliken", "becke"])]
        method: String,
        /// 高斯 log/out/fch/fchk 文件路径
        filepath: PathBuf,
    },
    /// 键能（闭壳层）
    ///
    /// 泛函默认从 log/out/fch/fchk 头部读取；用 --func 可显式指定，
    /// 此时也能直接计算 `qmcal hf` / `qmcal dft` 导出的波函数（HF 用 --func hf）。
    Energy {
        /// 原子1 序号（从1开始）
        atm1: usize,
        /// 原子2 序号（从1开始）
        atm2: usize,
        /// 同时输出 σ/π/δ/φ 四种键型对应的键能分量
        #[arg(long = "decom")]
        decom: bool,
        /// 泛函名（如 b3lyp、pbe0、hf）；缺省时从文件头读取
        #[arg(short = 'f', long = "func")]
        func: Option<String>,
        /// 高斯 log/out/fch/fchk 文件路径（需含泛函与基组信息）
        filepath: PathBuf,
    },
}

#[derive(Subcommand, Debug)]
enum OrderCmds {
    /// Mayer 键级
    Mayer {
        /// 波函数文件路径
        filepath: PathBuf,
    },
    /// Wiberg 键级
    Wiberg {
        /// 波函数文件路径
        filepath: PathBuf,
    },
    /// 指定分子轨道对键级的贡献
    Obt {
        /// 分子轨道序号（从1开始）
        obt: usize,
        /// 波函数文件路径
        filepath: PathBuf,
        /// 键级类型: mayer | wiberg
        #[arg(long, default_value = "mayer", value_parser = ["mayer", "wiberg"])]
        otype: String,
    },
    /// π键级分析（POCV/MOCV 方法）
    PiOrder {
        /// 波函数文件路径
        filepath: PathBuf,
        /// 轨道改造方法: pocv | mocv
        #[arg(long, default_value = "pocv", value_parser = ["pocv", "mocv"])]
        method: String,
        /// 键级类型: mayer | wiberg
        #[arg(long, default_value = "mayer", value_parser = ["mayer", "wiberg"])]
        otype: String,
    },
    /// 键级分解，将两个原子间的键级分解为 σ、π、δ、φ 分量
    Decom {
        /// 原子1 序号（从1开始）
        atm1: usize,
        /// 原子2 序号（从1开始）
        atm2: usize,
        /// 波函数文件路径
        filepath: PathBuf,
    },
}

// ===== moleprop 子命令 =====

#[derive(Subcommand, Debug)]
enum MolepropCmds {
    /// 芳香性分析（基于 π 键级标准差，PISD 方法）
    Aromacity {
        /// 波函数文件路径
        filepath: PathBuf,
        /// 环原子列表（序号从1开始，如 "1-6" 或 "1,2,3,4,5,6"），可重复指定；未指定时自动检测分子中的环
        #[arg(long = "ring")]
        rings: Vec<String>,
        /// π 轨道改造方法: pocv | mocv
        #[arg(long, default_value = "pocv", value_parser = ["pocv", "mocv"])]
        method: String,
    },
    /// π 电子能量分解（POCV/MOCV）
    ///
    /// 泛函默认从 log/out/fch/fchk 头部读取；用 --func 可显式指定，
    /// 此时也能直接分解 `qmcal hf` / `qmcal dft` 导出的波函数（HF 用 --func hf）。
    PiEnergy {
        /// 高斯 log/out/fch/fchk 文件路径（需含泛函与基组信息）
        filepath: PathBuf,
        /// 轨道改造方法: pocv | mocv
        #[arg(long, default_value = "pocv", value_parser = ["pocv", "mocv"])]
        method: String,
        /// 泛函名（如 b3lyp、pbe0、hf）；缺省时从文件头读取
        #[arg(short = 'f', long = "func")]
        func: Option<String>,
    },
}

// ===== orbtprop 子命令 =====

#[derive(Subcommand, Debug)]
enum OrbtpropCmds {
    /// 每个分子轨道的π电子数（POCV 方法）
    PiElesPocv {
        /// 波函数文件路径
        filepath: PathBuf,
    },
    /// 每个分子轨道的π电子数（MOCV 方法）
    PiElesMocv {
        /// 波函数文件路径
        filepath: PathBuf,
    },
    /// 指定分子轨道的原子电子布居（轨道成分分析）
    Composition {
        /// 分子轨道序号（从1开始）
        obt: usize,
        /// 波函数文件路径
        filepath: PathBuf,
        /// 布居方法: mulliken | lowdin | hirshfeld
        #[arg(long, default_value = "mulliken", value_parser = ["mulliken", "lowdin", "hirshfeld"])]
        ctype: String,
    },
}

// ===== qmcal 子命令 =====

#[derive(Subcommand, Debug)]
enum DftCmds {
    /// 列出所有支持的交换相关泛函后退出
    #[command(name = "list-funcs", alias = "list")]
    ListFuncs,
}

#[derive(Subcommand, Debug)]
enum QmcalCmds {
    /// 闭壳层 Hartree-Fock（RHF）计算
    Hf {
        /// 输入文件路径（需包含坐标；基组可由文件提供，或用 -b 指定）
        #[arg(short, long)]
        input: PathBuf,
        /// 基组名或基组文件路径（如 6-31G(d,p)，或 basis/xxx.txt；用 `rswfn qmcal list-basis` 查看可用基组），指定后忽略文件中的基组
        #[arg(short = 'b', long = "basis")]
        basis: Option<String>,
        /// 输出 .fch 波函数文件路径（可选）
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// 双电子积分 Schwarz 筛选阈值（越大越快、精度越低）
        #[arg(long = "screen", default_value = "1e-11")]
        screen: f64,
        /// 双电子积分块内存上限（MB），超过后自动退化为直接 SCF
        #[arg(long = "max-mem", default_value = "8000")]
        max_mem: usize,
        /// SCF 能量收敛阈值（Hartree）
        #[arg(long = "conv", default_value = "1e-8")]
        conv: f64,
        /// 最大 SCF 迭代次数
        #[arg(long = "maxiter", default_value = "100")]
        maxiter: usize,
        /// SCF 初猜方法：sad（叠加原子密度，默认）或 hcore（核心哈密顿量 / 1e）
        #[arg(long = "guess", default_value = "sad", value_parser = ["sad", "hcore"])]
        guess: String,
    },
    /// 密度泛函计算（默认 b3lyp，全部由外部 rsxcs 求值）
    ///
    /// 闭壳层体系用 RKS，开壳层体系（α ≠ β 电子数）自动切换到 UKS。
    Dft {
        /// 列出所有支持的交换相关泛函后退出（`qmcal dft list-funcs` 子命令）
        #[command(subcommand)]
        cmd: Option<DftCmds>,
        /// 输入文件路径（需包含坐标；基组可由文件提供，或用 -b 指定）
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// 基组名或基组文件路径（如 6-31G(d,p)，或 basis/xxx.txt；用 `rswfn qmcal list-basis` 查看可用基组），指定后忽略文件中的基组
        #[arg(short = 'b', long = "basis")]
        basis: Option<String>,
        /// 交换相关泛函：B3LYP、PBE0、M06-L、M06-2X、wB97XD（不区分大小写与连字符/下划线；
        /// 用 `list-funcs` 子命令可列出完整说明）
        #[arg(short = 'f', long = "func", default_value = "b3lyp")]
        func: String,
        /// 输出 .fch 波函数文件路径（可选）
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// 径向格点数（默认 99，对应 Gaussian 的 UltraFine）
        #[arg(long = "radial", default_value = "99")]
        radial: usize,
        /// 球面（Lebedev）格点数（默认 590，对应 Gaussian 的 UltraFine）
        #[arg(long = "angular", default_value = "590")]
        angular: usize,
        /// 关闭径向-角向剪枝（默认开启：格点数约为不剪枝的 1/4）
        #[arg(long = "no-prune", default_value = "false")]
        no_prune: bool,
        /// 双电子积分 Schwarz 筛选阈值（越大越快、精度越低）
        #[arg(long = "screen", default_value = "1e-11")]
        screen: f64,
        /// 双电子积分块内存上限（MB），超过后自动退化为直接 SCF
        #[arg(long = "max-mem", default_value = "8000")]
        max_mem: usize,
        /// SCF 能量收敛阈值（Hartree）
        #[arg(long = "conv", default_value = "1e-8")]
        conv: f64,
        /// 最大 SCF 迭代次数
        #[arg(long = "maxiter", default_value = "60")]
        maxiter: usize,
        /// SCF 初猜方法：sad（叠加原子密度，默认）或 hcore（核心哈密顿量 / 1e）
        #[arg(long = "guess", default_value = "sad", value_parser = ["sad", "hcore"])]
        guess: String,
    },
    /// 局部坐标系下的 π-only 密度泛函计算（MOCV，π 约化基，矩阵显著变小）
    ///
    /// 仅保留局部坐标系中 π 对称的原子轨道，得到的能量是 π 子系统模型值，
    /// 不是分子总能量。
    Lks {
        /// 输入文件路径（需包含坐标；基组可由文件提供，或用 -b 指定）
        #[arg(short, long)]
        input: PathBuf,
        /// 基组名或基组文件路径（如 6-31G(d,p)，或 basis/xxx.txt；用 `rswfn qmcal list-basis` 查看可用基组），指定后忽略文件中的基组
        #[arg(short = 'b', long = "basis")]
        basis: Option<String>,
        /// 交换相关泛函：B3LYP、PBE0、M06-L、M06-2X、wB97XD（不区分大小写）
        /// 或常用别名 pbeh / pbe1pbe
        #[arg(short = 'f', long = "func", default_value = "b3lyp")]
        func: String,
        /// π 电子数（缺省时按参与共轭的 p 轨道数量估计）
        #[arg(long = "npi-elec")]
        npi_elec: Option<usize>,
        /// 输出波函数文件路径（.fch/.fchk 或 .mwfn；系数已展开回全局基）
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// 打印局部坐标系下的 π 分子轨道系数表
        #[arg(long = "print-mo")]
        print_mo: bool,
        /// 双电子积分 Schwarz 筛选阈值（越大越快、精度越低）
        #[arg(long = "screen", default_value = "1e-11")]
        screen: f64,
        /// 双电子积分块内存上限（MB），超过后自动退化为直接模式
        #[arg(long = "max-mem", default_value = "8000")]
        max_mem: usize,
        /// SCF 能量收敛阈值（Hartree）
        #[arg(long = "conv", default_value = "1e-8")]
        conv: f64,
        /// 最大 SCF 迭代次数
        #[arg(long = "maxiter", default_value = "60")]
        maxiter: usize,
        /// SCF 初猜方法：sad（叠加原子密度，默认）或 hcore（核心哈密顿量 / 1e）
        #[arg(long = "guess", default_value = "sad", value_parser = ["sad", "hcore"])]
        guess: String,
    },
    /// 冻结 σ 背景下的 π 电子 Kohn-Sham 自洽场（MOCV），计算定域/离域 π 能量
    ///
    /// 只让 π 电子在 π 约化基中自洽（σ 背景冻结）。定域参考采用 AO6
    /// （非正交原子块）；同时计算全离域与全定域两种状态的能量。
    /// 可用 --blocks 指定多个离域块（块内离域、块间 Fock 耦合关闭），
    /// 或 --atoms / --localized-atoms 指定部分原子的相互作用。
    PiKs {
        /// 波函数文件路径（需含基组与轨道系数）
        filepath: PathBuf,
        /// 交换相关泛函（B3LYP、PBE0、M06-L、M06-2X、wB97XD 或 hf）；缺省时从文件头读取
        #[arg(short = 'f', long = "func")]
        func: Option<String>,
        /// 允许与其他原子发生 π 相互作用的原子列表（1 基，如 "1-6" 或 "1,3,5"）；
        /// 其余原子定域。缺省时全部原子相互作用（全离域）
        #[arg(long = "atoms")]
        atoms: Option<String>,
        /// 指定定域的原子列表（1 基，如 "1-6"）；其余原子保持离域。与 --atoms 二选一
        #[arg(long = "localized-atoms", conflicts_with = "atoms")]
        localized_atoms: Option<String>,
        /// 多块约束，形如 "1-2:2;3-4:2;5-6:2"（分号分隔块，原子 1 基，`:` 后为可选总电子数）；
        /// 未列出的原子自动各自成块。与 --atoms / --localized-atoms 互斥
        #[arg(long = "blocks", conflicts_with_all = ["atoms", "localized_atoms"])]
        blocks: Option<String>,
        /// 径向格点数
        #[arg(long = "radial", default_value = "100")]
        radial: usize,
        /// 球面（Lebedev）格点数
        #[arg(long = "angular", default_value = "74")]
        angular: usize,
        /// 双电子积分 Schwarz 筛选阈值（越大越快、精度越低）
        #[arg(long = "screen", default_value = "1e-11")]
        screen: f64,
        /// 双电子积分块内存上限（MB）
        #[arg(long = "max-mem", default_value = "8000")]
        max_mem: usize,
        /// SCF 能量收敛阈值（Hartree）
        #[arg(long = "conv", default_value = "1e-8")]
        conv: f64,
        /// 最大 SCF 迭代次数
        #[arg(long = "maxiter", default_value = "200")]
        maxiter: usize,
    },
    /// DHMO 计算（读入 `.dmi` 局部坐标系数据，输出 `.dmo`）
    Dhmo {
        /// 输入 .dmi 文件路径
        #[arg(short, long)]
        input: PathBuf,
        /// 输出 .dmo 文件路径（缺省时与输入同名）
        #[arg(short, long)]
        output: Option<PathBuf>,
    },
    /// 列出可用基组（内置 + `basis` 目录）
    #[command(name = "list-basis", alias = "basis")]
    ListBasis,
}

// ===== gridprop 子命令 =====

#[derive(Subcommand, Debug)]
enum GridpropCmds {
    /// 计算实空间函数格点值，输出 cub 文件
    Density {
        /// 波函数文件路径（支持 .log/.out/.fch/.fchk）
        filepath: PathBuf,
        /// 输出 cub 文件路径（默认: 输入文件名_{func}.cub）
        output: Option<PathBuf>,
        /// 格点步长，单位 Bohr（默认 0.2）
        #[arg(default_value = "0.2", long = "step")]
        step: f64,
        /// 实空间函数名: density | pro_rho | spin | rho_a | rho_b | del_rho | pi_pocv | pi_mocv
        /// | rdg | iri | laplace | signl2rho | ked | lagkin | hamkin | elf | lol
        /// | infoentro | activate | curvature | fukui_plus | fukui_minus | fukui_zero | fukui_df
        #[arg(default_value = "density", long = "func")]
        func: String,
        /// fukui_* 函数需要: 阴离子(N+1)波函数文件
        #[arg(long = "mole-n")]
        mole_n: Option<PathBuf>,
        /// fukui_* 函数需要: 阳离子(N-1)波函数文件
        #[arg(long = "mole-p")]
        mole_p: Option<PathBuf>,
    },
    /// 静电势（原子单位，核项 + 电子项），输出 cub 文件
    Potential {
        /// 波函数文件路径（支持 .log/.out/.fch/.fchk）
        filepath: PathBuf,
        /// 输出 cub 文件路径（默认: 输入文件名_potential.cub）
        output: Option<PathBuf>,
        /// 格点步长，单位 Bohr（默认 0.2）
        #[arg(default_value = "0.2", long = "step")]
        step: f64,
    },
    /// 拓扑分析，寻找临界点
    Topology {
        /// 函数名: mol_rho_dm | pi_rho_pocv | pi_rho_mocv
        #[arg(short = 'f')]
        func: String,
        /// 波函数文件路径（支持 .log/.out/.fch/.fchk）
        filepath: PathBuf,
    },
}

/// CLI 模式入口函数，解析命令行参数执行对应操作
pub fn main() {
    rswfn_api::loger::init_stderr_log();
    let cli = Cli::parse();
    // 结构预览输出的是终端字符画而不是分析报告，因此不经过 Report
    if let Commands::View {
        input,
        size,
        style,
        rotate,
        zoom,
        no_labels,
        no_depth,
        color,
    } = &cli.command
    {
        let opts = viewer::RenderOptions {
            size: *size,
            style: viewer::Style::parse(style).unwrap_or_default(),
            rotate: *rotate,
            zoom: *zoom,
            labels: !*no_labels,
            depth_cue: !*no_depth,
            color: viewer::ColorMode::parse(color).unwrap_or_default(),
            json: cli.json,
        };
        if let Err(err) = viewer::run(input, &opts) {
            eprintln!("错误: {err}");
            std::process::exit(1);
        }
        return;
    }
    match run(&cli.command) {
        Ok(report) => {
            if cli.json {
                println!("{}", report.to_json());
            } else {
                print!("{report}");
            }
        }
        Err(err) => {
            eprintln!("错误: {err}");
            std::process::exit(1);
        }
    }
}

/// 把命令行参数映射为服务层任务，文本/JSON 输出由前端统一处理
fn run(command: &Commands) -> Result<Report, String> {
    match command {
        Commands::Atomprop(cmd) => run_atomprop(cmd),
        Commands::Bondprop(cmd) => run_bondprop(cmd),
        Commands::Moleprop(cmd) => run_moleprop(cmd),
        Commands::Orbtprop(cmd) => run_orbtprop(cmd),
        Commands::Gridprop(cmd) => run_gridprop(cmd),
        Commands::Coord { input, output, unit } => file::coord(input, output.as_deref(), unit),
        Commands::Trans { input, output } => file::trans(input, output),
        Commands::Qmcal(cmd) => run_qmcal(cmd),
        Commands::Si { inputs, output } => file::si(inputs, output.as_deref()),
        Commands::View { .. } => Err("view 由 CLI 入口直接处理".to_string()),
        Commands::List { with_args } => Ok(list_report(*with_args)),
        Commands::Dev => {
            dev::test();
            Ok(Report::new("开发测试").note("dev 测试已执行"))
        }
    }
}

/// 功能树中的一个节点：子命令或参数/选项
enum TreeItem<'a> {
    Cmd(&'a clap::Command),
    Arg(&'a clap::Arg),
}

impl TreeItem<'_> {
    /// 树中显示的标签：命令名，或参数/选项的用法
    fn label(&self) -> String {
        match self {
            TreeItem::Cmd(cmd) => cmd.get_name().to_string(),
            TreeItem::Arg(arg) => arg_label(arg),
        }
    }

    /// 标签后的说明文字（只取第一行）
    fn about(&self) -> String {
        match self {
            TreeItem::Cmd(cmd) => first_line(cmd.get_about()),
            TreeItem::Arg(arg) => first_line(arg.get_help()),
        }
    }
}

/// 取 clap 说明文本的第一行
fn first_line(text: Option<&clap::builder::StyledStr>) -> String {
    text.map(|text| text.to_string()).and_then(|text| text.lines().next().map(|line| line.trim().to_string())).unwrap_or_default()
}

/// 参数/选项在树中的写法，如 `<filepath>`、`--method <pocv|mocv>`
fn arg_label(arg: &clap::Arg) -> String {
    let possible: Vec<String> = arg.get_possible_values().iter().map(|value| value.get_name().to_string()).collect();
    let value = if possible.is_empty() { format!("<{}>", arg.get_id().as_str()) } else { format!("<{}>", possible.join("|")) };
    if arg.is_positional() {
        return value;
    }
    let Some(long) = arg.get_long() else {
        return value;
    };
    if arg.get_action().takes_values() { format!("--{long} {value}") } else { format!("--{long}") }
}

/// 按显示宽度左对齐补齐
fn pad_right(text: &str, width: usize) -> String {
    let w = disp_width(text);
    if w >= width { text.to_string() } else { format!("{text}{}", " ".repeat(width - w)) }
}

/// 递归收集命令树文本行
fn collect_tree(cmd: &clap::Command, prefix: &str, with_args: bool, out: &mut Vec<String>) {
    let mut items: Vec<TreeItem> = cmd.get_subcommands().filter(|sub| !sub.is_hide_set() && sub.get_name() != "help").map(TreeItem::Cmd).collect();
    if with_args {
        items.extend(
            cmd.get_arguments()
                .filter(|arg| !arg.is_hide_set() && !arg.is_global_set())
                .filter(|arg| !matches!(arg.get_id().as_str(), "help" | "version"))
                .map(TreeItem::Arg),
        );
    }

    let width = items.iter().map(|item| disp_width(&item.label())).max().unwrap_or(0);
    let total = items.len();
    for (i, item) in items.iter().enumerate() {
        let last = i + 1 == total;
        let branch = if last { "└── " } else { "├── " };
        let line = format!("{prefix}{branch}{}  {}", pad_right(&item.label(), width), item.about());
        out.push(line.trim_end().to_string());
        if let TreeItem::Cmd(sub) = item {
            let next = format!("{prefix}{}", if last { "    " } else { "│   " });
            collect_tree(sub, &next, with_args, out);
        }
    }
}

/// 由 clap 命令定义生成功能树报告（新增子命令后自动出现，无需改这里）
fn list_report(with_args: bool) -> Report {
    let cmd = Cli::command();
    let version = cmd.get_version().unwrap_or_default();
    let about = first_line(cmd.get_about());
    let title = if about.is_empty() {
        format!("rswfn {version} 功能列表")
    } else {
        format!("rswfn {version} — {about}")
    };

    let mut lines = Vec::new();
    collect_tree(&cmd, "", with_args, &mut lines);

    let mut report = Report::new(title);
    for line in lines {
        report = report.note(line);
    }
    if !with_args {
        report = report.note("").note("提示: 加 `--args` 可同时列出各命令的参数与选项");
    }
    report
}

fn run_atomprop(cmd: &AtompropCmds) -> Result<Report, String> {
    match cmd {
        AtompropCmds::Charge(cmd) => match cmd {
            ChargeCmds::Mulliken { filepath } => atomprop::mulliken(&service::load_mole(filepath)?),
            ChargeCmds::Lowdin { filepath } => atomprop::lowdin(&service::load_mole(filepath)?),
            ChargeCmds::Hirshfeld { filepath } => atomprop::hirshfeld(&service::load_mole(filepath)?),
            ChargeCmds::Spin { filepath, ctype } => atomprop::spin(&service::load_mole(filepath)?, ctype),
            ChargeCmds::Resp { filepath, pt_density, one_stage } => atomprop::resp(&service::load_mole(filepath)?, *pt_density, *one_stage),
            ChargeCmds::PiPop { filepath, ctype, method } => atomprop::pi_pop(&service::load_mole(filepath)?, ctype, method),
        },
        AtompropCmds::Activity(cmd) => match cmd {
            ActivityCmds::Fukui { filepath, anion, cation, ctype } => {
                let mole = service::load_mole(filepath)?;
                let mole_n = service::load_mole(anion)?;
                let mole_p = service::load_mole(cation)?;
                atomprop::fukui(&mole, &mole_n, &mole_p, ctype)
            }
            ActivityCmds::FukuiPi { filepath, anion, cation, ctype, method } => {
                let mole = service::load_mole(filepath)?;
                let mole_n = service::load_mole(anion)?;
                let mole_p = service::load_mole(cation)?;
                atomprop::fukui_pi(&mole, &mole_n, &mole_p, ctype, method)
            }
            ActivityCmds::Freev { filepath, otype } => atomprop::freev(&service::load_mole(filepath)?, otype),
            ActivityCmds::FreevPi { filepath, otype } => atomprop::freev_pi(&service::load_mole(filepath)?, otype),
        },
    }
}

fn run_bondprop(cmd: &BondpropCmds) -> Result<Report, String> {
    match cmd {
        BondpropCmds::Order(cmd) => match cmd {
            OrderCmds::Mayer { filepath } => bondprop::mayer(&service::load_mole(filepath)?),
            OrderCmds::Wiberg { filepath } => bondprop::wiberg(&service::load_mole(filepath)?),
            OrderCmds::Obt { obt, filepath, otype } => bondprop::order_obt(&service::load_mole(filepath)?, *obt, otype),
            OrderCmds::PiOrder { filepath, method, otype } => bondprop::pi_order(&service::load_mole(filepath)?, method, otype),
            OrderCmds::Decom { atm1, atm2, filepath } => bondprop::decom(&service::load_mole(filepath)?, *atm1, *atm2),
        },
        BondpropCmds::Energy { atm1, atm2, decom, func, filepath } => bondprop::bond_energy(&service::load_mole(filepath)?, *atm1, *atm2, *decom, func.as_deref()),
        BondpropCmds::Interaction {
            atm1,
            atm2,
            decom,
            func,
            method,
            filepath,
        } => bondprop::interaction(&service::load_mole(filepath)?, *atm1, *atm2, *decom, func.as_deref(), method),
    }
}

fn run_moleprop(cmd: &MolepropCmds) -> Result<Report, String> {
    match cmd {
        MolepropCmds::Aromacity { filepath, rings, method } => moleprop::aromacity(&service::load_mole(filepath)?, rings, method),
        MolepropCmds::PiEnergy { filepath, method, func } => moleprop::pi_energy(&service::load_mole(filepath)?, method, func.as_deref()),
    }
}

fn run_orbtprop(cmd: &OrbtpropCmds) -> Result<Report, String> {
    match cmd {
        OrbtpropCmds::PiElesPocv { filepath } => orbtprop::pi_eles_pocv(&service::load_mole(filepath)?),
        OrbtpropCmds::PiElesMocv { filepath } => orbtprop::pi_eles_mocv(&service::load_mole(filepath)?),
        OrbtpropCmds::Composition { obt, filepath, ctype } => orbtprop::composition(&service::load_mole(filepath)?, *obt, ctype),
    }
}

fn run_gridprop(cmd: &GridpropCmds) -> Result<Report, String> {
    match cmd {
        GridpropCmds::Density {
            filepath,
            output,
            step,
            func,
            mole_n,
            mole_p,
        } => {
            let mole = service::load_mole(filepath)?;
            let mole_n = match mole_n {
                Some(path) => Some(service::load_mole(path)?),
                None => None,
            };
            let mole_p = match mole_p {
                Some(path) => Some(service::load_mole(path)?),
                None => None,
            };
            gridprop::density(&mole, output.as_deref(), *step, func, mole_n.as_ref(), mole_p.as_ref())
        }
        GridpropCmds::Potential { filepath, output, step } => gridprop::potential(&service::load_mole(filepath)?, output.as_deref(), *step),
        GridpropCmds::Topology { func, filepath } => gridprop::topology(&service::load_mole(filepath)?, func),
    }
}

fn parse_guess(name: &str) -> Result<rswfn_api::qmcal::guess::Guess, String> {
    rswfn_api::qmcal::guess::Guess::from_name(name).ok_or_else(|| format!("未知的初猜方法: {name}（可用: sad, hcore）"))
}

fn run_qmcal(cmd: &QmcalCmds) -> Result<Report, String> {
    match cmd {
        QmcalCmds::Hf {
            input,
            basis,
            output,
            screen,
            max_mem,
            conv,
            maxiter,
            guess,
        } => {
            let opts = service::qmcal::ScfOptions {
                screen: *screen,
                max_mem_mb: *max_mem,
                conv: *conv,
                max_iter: *maxiter,
                guess: parse_guess(guess)?,
            };
            qmcal::hf_with(input, basis.as_deref(), output.as_deref(), &opts)
        }
        QmcalCmds::Dft {
            cmd,
            input,
            basis,
            func,
            output,
            radial,
            angular,
            no_prune,
            screen,
            max_mem,
            conv,
            maxiter,
            guess,
        } => {
            if let Some(DftCmds::ListFuncs) = cmd {
                return qmcal::func_list();
            }
            let input = input.as_deref().ok_or_else(|| "dft 缺少输入文件，请用 -i 指定".to_string())?;
            let opts = service::qmcal::ScfOptions {
                screen: *screen,
                max_mem_mb: *max_mem,
                conv: *conv,
                max_iter: *maxiter,
                guess: parse_guess(guess)?,
            };
            let grid = service::qmcal::GridOptions {
                nrad: *radial,
                nsph: *angular,
                prune: !*no_prune,
            };
            qmcal::dft_with(input, basis.as_deref(), func, output.as_deref(), &opts, &grid)
        }
        QmcalCmds::Lks {
            input,
            basis,
            func,
            npi_elec,
            output,
            print_mo,
            screen,
            max_mem,
            conv,
            maxiter,
            guess,
        } => {
            let opts = service::qmcal::ScfOptions {
                screen: *screen,
                max_mem_mb: *max_mem,
                conv: *conv,
                max_iter: *maxiter,
                guess: parse_guess(guess)?,
            };
            qmcal::lks_with(input, basis.as_deref(), func, *npi_elec, output.as_deref(), *print_mo, &opts)
        }
        QmcalCmds::PiKs {
            filepath,
            func,
            atoms,
            localized_atoms,
            blocks,
            radial,
            angular,
            screen,
            max_mem,
            conv,
            maxiter,
        } => {
            let opts = service::qmcal::PiKsOptions {
                screen: *screen,
                max_mem_mb: *max_mem,
                conv: *conv,
                max_iter: *maxiter,
                nrad: *radial,
                lsph: *angular,
            };
            qmcal::pi_ks(filepath, func.as_deref(), atoms.as_deref(), localized_atoms.as_deref(), blocks.as_deref(), &opts)
        }
        QmcalCmds::Dhmo { input, output } => qmcal::dhmo(input, output.as_deref()),
        QmcalCmds::ListBasis => qmcal::basis_list(),
    }
}
