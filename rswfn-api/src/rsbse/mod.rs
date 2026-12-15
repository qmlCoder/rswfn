//! 基组库：内置几个常用基组，并支持从程序根目录的 `basis/` 目录读取基组文件。
//!
//! - 基组文件为 Gaussian94 格式，文件名（去掉 `.txt`）即基组名；
//! - 程序运行时会在可执行文件所在目录创建 `basis/`，首次创建时把内置基组写成
//!   `<名字>.txt`，方便查看、编辑和添加新的基组；
//! - 查找顺序：显式文件路径 → `basis/` 中的同名文件 → 内置基组（文件优先）。

use crate::base::Atoms;
use crate::base::Basis;
use crate::base::Shl;
use crate::datas::elems::ELEMS;
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

/// 内置基组（随程序发布）：(基组名, Gaussian94 文本)
///
/// 覆盖 H–Kr（个别基组只到 H–Ar / H–Ca，受基组本身限制）。
static BUILTIN: &[(&str, &str)] = &[
    ("6-31G", include_str!("data/6-31G.txt")),
    ("6-31G(d)", include_str!("data/6-31G(d).txt")),
    ("6-31G(d,p)", include_str!("data/6-31G(d,p).txt")),
    ("6-311G(d,p)", include_str!("data/6-311G(d,p).txt")),
    ("cc-pVDZ", include_str!("data/cc-pVDZ.txt")),
    ("def2-SVP", include_str!("data/def2-SVP.txt")),
    ("def2-TZVP", include_str!("data/def2-TZVP.txt")),
    ("STO-3G", include_str!("data/STO-3G.txt")),
];

/// 基组文件扩展名
pub const BASIS_EXT: &str = "txt";

/// 基组目录：可执行文件所在目录下的 `basis` 子目录
///
/// 可用环境变量 `RSWFN_BASIS_DIR` 覆盖（也便于测试）。
pub fn basis_dir() -> PathBuf {
    if let Some(dir) = std::env::var_os("RSWFN_BASIS_DIR") {
        return PathBuf::from(dir);
    }
    let base = std::env::current_exe().ok().and_then(|exe| exe.parent().map(Path::to_path_buf)).unwrap_or_else(|| PathBuf::from("."));
    base.join("basis")
}

/// 初始化基组目录：创建 `basis/`，并在首次创建时导出内置基组
///
/// 程序入口调用一次即可；返回基组目录（创建失败时返回 `None`）。
pub fn init() -> Option<PathBuf> {
    let dir = basis_dir();
    let fresh = !dir.is_dir();
    if let Err(error) = std::fs::create_dir_all(&dir) {
        log::warn!("创建基组目录 {} 失败: {error}", dir.display());
        return None;
    }
    if fresh {
        for (name, text) in BUILTIN {
            let path = dir.join(format!("{name}.{BASIS_EXT}"));
            if let Err(error) = std::fs::write(&path, text) {
                log::warn!("写入基组文件 {} 失败: {error}", path.display());
            }
        }
        log::info!("已创建基组目录 {}（内置基组已导出，可编辑或添加新的 .txt 基组）", dir.display());
    }
    Some(dir)
}

/// 确保基组目录存在（不导出内置基组）
fn ensure_dir() -> Option<PathBuf> {
    let dir = basis_dir();
    match std::fs::create_dir_all(&dir) {
        Ok(()) => Some(dir),
        Err(error) => {
            log::warn!("创建基组目录 {} 失败: {error}", dir.display());
            None
        }
    }
}

/// 内置基组名（按字母序）
pub fn builtin_names() -> Vec<String> {
    let mut names: Vec<String> = BUILTIN.iter().map(|(name, _)| (*name).to_string()).collect();
    names.sort();
    names
}

/// 从内置基组文本解析（名字未收录或元素超出内置数据范围时返回 `None`）
fn builtin_basis(name: &str, atoms: &Atoms) -> Option<Basis> {
    let key = basis_key(name);
    let text = BUILTIN.iter().find(|(basis, _)| basis_key(basis) == key).map(|(_, text)| *text)?;
    from_text(text, atoms)
}

/// `basis` 目录中的基组文件：`(归一化名, 基组名, 路径)`，按名字排序
fn basis_files(dir: &Path) -> Vec<(String, String, PathBuf)> {
    let mut files = Vec::new();
    let Ok(entries) = std::fs::read_dir(dir) else {
        return files;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if !path.is_file() || path.extension().and_then(|ext| ext.to_str()) != Some(BASIS_EXT) {
            continue;
        }
        let Some(stem) = path.file_stem().and_then(|stem| stem.to_str()) else {
            continue;
        };
        files.push((basis_key(stem), stem.to_string(), path));
    }
    files.sort_by(|left, right| left.0.cmp(&right.0));
    files
}

/// 一个可用基组：名字、是否内置、对应的文件（若有）
#[derive(Debug, Clone)]
pub struct BasisEntry {
    /// 基组名（`basis` 目录中为文件名去掉 `.txt`，否则为内置基组的名字）
    pub name: String,
    /// 是否为内置基组
    pub builtin: bool,
    /// 对应的基组文件（若存在）
    pub file: Option<PathBuf>,
}

/// 列出全部可用基组（内置 + `basis` 目录中的文件），按名字排序
///
/// 同名时以文件为准：`file` 会被填上，`builtin` 仍为 `true`。
pub fn basis_entries() -> Vec<BasisEntry> {
    basis_entries_in(ensure_dir().as_deref())
}

/// 列出可用基组（`dir` 为 `None` 时只列内置基组）
fn basis_entries_in(dir: Option<&Path>) -> Vec<BasisEntry> {
    let mut entries: BTreeMap<String, BasisEntry> = BTreeMap::new();
    for (name, _) in BUILTIN {
        entries.insert(
            basis_key(name),
            BasisEntry {
                name: (*name).to_string(),
                builtin: true,
                file: None,
            },
        );
    }
    if let Some(dir) = dir {
        for (key, name, path) in basis_files(dir) {
            match entries.get_mut(&key) {
                Some(entry) => entry.file = Some(path),
                None => {
                    entries.insert(key, BasisEntry { name, builtin: false, file: Some(path) });
                }
            }
        }
    }
    entries.into_values().collect()
}

/// 全部可用的基组名（内置 + `basis` 目录），可直接用于 `-b`
pub fn supported_names() -> Vec<String> {
    basis_entries().into_iter().map(|entry| entry.name).collect()
}

/// 根据基组名或基组文件路径获取基组对象
///
/// 查找顺序（后者仅在前者失败时使用）：
/// 1. `name` 本身是一个已存在的文件路径（任意 `.txt` 基组文件）；
/// 2. `basis` 目录中的同名文件（`<name>.txt`）；
/// 3. 内置基组。
pub fn from_name(name: &str, atoms: &Atoms) -> Option<Basis> {
    let dir = ensure_dir();
    from_name_in(dir.as_deref(), name, atoms)
}

/// 在指定基组目录中查找（`dir` 为 `None` 时只查文件和内置基组）
fn from_name_in(dir: Option<&Path>, name: &str, atoms: &Atoms) -> Option<Basis> {
    // 1) 直接指定的基组文件
    if Path::new(name).is_file() {
        if let Some(basis) = from_file(name, atoms) {
            return Some(basis);
        }
    }
    // 2) basis 目录中的同名文件（优先于内置基组）
    if let Some(dir) = dir {
        let key = basis_key(name);
        if let Some((_, _, path)) = basis_files(dir).into_iter().find(|(file_key, _, _)| *file_key == key) {
            if let Some(text) = path.to_str() {
                if let Some(basis) = from_file(text, atoms) {
                    return Some(basis);
                }
            }
        }
    }
    // 3) 内置基组
    builtin_basis(name, atoms)
}

/// 基组名统一为小写并去掉空白字符
fn normalize_name(name: &str) -> String {
    name.chars().filter(|char| !char.is_whitespace()).collect::<String>().to_lowercase()
}

/// 基组名比较用的键：归一化后再把常见别名映射到内置基组名
///
/// 例如 `6-31G**` → `6-31G(d,p)`、`def2svp` → `def2-SVP`。
fn basis_key(name: &str) -> String {
    match normalize_name(name).as_str() {
        "6-31g**" => "6-31g(d,p)".to_string(),
        "6-31g*" => "6-31g(d)".to_string(),
        "6-311g**" => "6-311g(d,p)".to_string(),
        "def2svp" => "def2-svp".to_string(),
        "def2tzvp" => "def2-tzvp".to_string(),
        "ccpvdz" => "cc-pvdz".to_string(),
        "sto3g" => "sto-3g".to_string(),
        other => other.to_string(),
    }
}

/// 从基组文件读取基组对象
///
/// 读取 `path` 处的文本后交由 [`from_text`] 解析。
///
/// # Parameters
/// - `path`: 基组文件路径
/// - `atoms`: 分子原子数据，用于筛选并映射基组中的元素
///
/// # Returns
/// 成功时返回与原子数据对应的基组；文件读取或解析失败时返回 `None`
pub fn from_file(path: &str, atoms: &Atoms) -> Option<Basis> {
    let text = std::fs::read_to_string(path).ok()?;
    from_text(&text, atoms)
}

/// 从基组文本解析基组对象
///
/// 文本格式为 Gaussian94 基组格式（元素头 + 壳层头 + 指数/收缩系数数据行），
/// 解析出各元素的壳层后按 `atoms` 中的原子顺序展开，并将元素索引映射为原子索引。
///
/// # Parameters
/// - `text`: 基组文本内容
/// - `atoms`: 分子原子数据，用于筛选基组覆盖的元素并建立映射
///
/// # Returns
/// 成功时返回基组；基组不含分子中某个元素或解析失败时返回 `None`
pub fn from_text(text: &str, atoms: &Atoms) -> Option<Basis> {
    let lines: Vec<String> = text.lines().map(|line| line.to_string()).collect();
    let datas = read_basis(&lines)?;

    // 基组数据覆盖的元素有限, 分子中含有未覆盖的元素时返回None
    let nucs = atoms.nucs();
    for nuc in nucs.iter() {
        let index = nuc.checked_sub(1)?;
        if !datas.iter().any(|data| data.0 == index) {
            log::error!("基组不支持元素 {}", nuc);
            return None;
        }
    }

    // 基组数据按元素记录, 这里按分子中的原子筛选, 并将元素索引映射为原子索引
    let mut shls: Vec<Shl> = Vec::new();
    for (atm, &nuc) in nucs.iter().enumerate() {
        let nuc = nuc - 1;
        let mut keys: Vec<(usize, usize)> = Vec::new(); // (shl, ang)
        let mut atm_shls: Vec<Shl> = Vec::new();
        for &(bnuc, bshl, bang, alp, coe) in datas.iter() {
            if bnuc != nuc {
                continue;
            }
            let key = (bshl, bang);
            if let Some(idx) = keys.iter().position(|&k| k == key) {
                atm_shls[idx].alps.push(alp);
                atm_shls[idx].coes.push(coe);
            } else {
                keys.push(key);
                atm_shls.push(Shl::new(atm, bshl, bang, "car".to_string(), vec![alp], vec![coe]));
            }
        }
        shls.extend(atm_shls);
    }
    Some(Basis::new(shls, None))
}

/// 解析 Gaussian94 格式的基组文本，返回逐条原始数据
///
/// 逐行识别元素头（如 `H 0` 或原子序数）、壳层头（如 `S 3 1.00`、`SP 3 1.00`）
/// 与数据行（指数 + 各角动量对应的收缩系数），最后按（元素、壳层、角动量）排序。
///
/// # Parameters
/// - `lines`: 基组文本按行切分得到的各行字符串
///
/// # Returns
/// 每条数据为 `(元素索引, 壳层序号, 角动量, 指数, 收缩系数)` 的元组列表；
/// 目前总是返回 `Some`
// nuc, shl, ang, alp, coe
pub fn read_basis(lines: &[String]) -> Option<Vec<(usize, usize, usize, f64, f64)>> {
    let mut ang_map: HashMap<char, usize> = HashMap::new();
    for (ang, sym) in ['S', 'P', 'D', 'F', 'G', 'H', 'I'].iter().enumerate() {
        ang_map.insert(*sym, ang);
    }
    let mut datas = Vec::new();
    let mut angs: Vec<usize> = Vec::new();
    let mut shl: usize = 0;
    let mut nuc: usize = 0;
    for line in lines.iter() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('!') || line.starts_with('#') {
            continue;
        }
        // 元素块结束
        if line.starts_with("****") {
            shl = 0;
            angs.clear();
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();

        // 元素头, 例如 "H 0" (Gaussian基组文件) 或 "1 0" (Gaussian日志)
        if tokens.len() == 2 {
            if let Ok(flag) = tokens[1].parse::<i64>() {
                if let Ok(atm) = tokens[0].parse::<usize>() {
                    // 日志中以原子序数开头
                    nuc = atm - 1;
                    shl = 0;
                    angs.clear();
                    continue;
                }
                // 单字母元素符号与角动量符号(S/P/F)有歧义, 因此要求第二个数为0
                if let Some(index) = elem_index(tokens[0]) {
                    if flag == 0 || tokens[0].len() > 1 {
                        nuc = index;
                        shl = 0;
                        angs.clear();
                        continue;
                    }
                }
            }
        }

        // 壳层头, 例如 "S 3 1.00" 或 "SP 3 1.00", 日志中末尾还带一列零
        if tokens.len() >= 2 && tokens[1].parse::<usize>().is_ok() {
            let shell = tokens[0].to_ascii_uppercase();
            if !shell.is_empty() && shell.chars().all(|sym| ang_map.contains_key(&sym)) {
                angs = shell.chars().map(|sym| ang_map[&sym]).collect();
                shl += 1;
                continue;
            }
        }

        // 数据行: 指数 + 各角动量对应的收缩系数
        if tokens.len() >= 2 {
            let nums: Option<Vec<f64>> = tokens.iter().map(|each| parse_float(each)).collect();
            if let Some(nums) = nums {
                if !angs.is_empty() && shl > 0 {
                    let alp = nums[0];
                    for (idx, ang) in angs.iter().enumerate() {
                        if let Some(&coe) = nums.get(idx + 1) {
                            datas.push((nuc, shl - 1, *ang, alp, coe));
                        }
                    }
                }
                continue;
            }
        }

        // 无法识别的内容, 认为基组数据已结束
        break;
    }
    datas.sort_by_key(|data| (data.0, data.1, data.2));
    Some(datas)
}

/// 根据元素符号返回从0开始的元素索引
fn elem_index(sym: &str) -> Option<usize> {
    ELEMS.iter().find(|elm| elm.idx > 0 && elm.sym.eq_ignore_ascii_case(sym)).map(|elm| elm.idx as usize - 1)
}

/// 解析基组中的浮点数, 兼容Fortran的D指数
fn parse_float(text: &str) -> Option<f64> {
    text.replace('D', "e").replace('d', "e").parse::<f64>().ok()
}

#[cfg(test)]
mod tests {
    use super::{basis_entries_in, builtin_basis, builtin_names, from_name, from_name_in, read_basis};
    use crate::base::Atoms;

    /// 构造一个临时基组目录，并返回 (目录, 清理用路径)
    fn temp_dir(tag: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("rswfn-basis-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("创建临时基组目录失败");
        dir
    }

    /// 构造 H2 分子，用于基组解析
    fn h2() -> Atoms {
        let atms = vec![1, 1];
        let xyzs = vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.4]];
        let crgs = vec![1.0, 1.0];
        Atoms::new(&atms, &xyzs, &crgs)
    }

    /// 解析 Gaussian94 格式文本（基组文件用的就是这种格式）
    #[test]
    fn test_read_gaussian_basis() {
        // H 的 STO-3G：一个 S 壳层，3 个原始高斯
        let text = "\
H     0
S    3   1.00
      3.42525091             0.15432897
      0.62391373             0.53532814
      0.16885540             0.44463454
****
";
        let lines: Vec<String> = text.lines().map(|line| line.to_string()).collect();
        let datas = read_basis(&lines).expect("解析基组失败");
        assert_eq!(datas.len(), 3);
        assert!(datas.iter().all(|data| data.0 == 0 && data.1 == 0 && data.2 == 0));
        assert!((datas[0].3 - 3.42525091).abs() < 1e-10);
        assert!((datas[0].4 - 0.15432897).abs() < 1e-10);

        // 按分子中的原子构造基组：两个 H 各一个壳层
        let atoms = h2();
        let basis = super::from_text(text, &atoms).expect("H2 基组构造失败");
        assert_eq!(basis.shls.len(), 2);
        assert_eq!(basis.shls.nato("car"), 2);
    }

    /// 内置基组（随程序发布）都能离线解析
    #[test]
    fn builtin_basis_sets_parse() {
        let atms = vec![6, 6, 1, 1, 1, 1];
        let xyzs = vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.4], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]];
        let crgs = vec![6.0, 6.0, 1.0, 1.0, 1.0, 1.0];
        let atoms = Atoms::new(&atms, &xyzs, &crgs);

        let names = builtin_names();
        assert!(!names.is_empty(), "内置基组列表为空");
        for name in names {
            let basis = builtin_basis(&name, &atoms).unwrap_or_else(|| panic!("内置基组 {name} 解析失败"));
            assert!(!basis.shls.shls.is_empty(), "内置基组 {name} 没有壳层");
            assert!(basis.shls.nato("car") > 0, "内置基组 {name} 没有基函数");
            // 公开入口：名字大小写不敏感，且能拿到内置数据
            assert!(from_name(&name, &atoms).is_some(), "from_name 无法取得内置基组 {name}");
        }
    }

    /// 基组名兼容大小写、括号与星号写法
    #[test]
    fn basis_name_aliases() {
        let atoms = h2();
        for name in ["STO-3G", "sto-3g", "Sto-3G", "def2-SVP", "def2svp", "6-31G(d,p)", "6-31g(d,p)", "6-31G**"] {
            assert!(from_name(name, &atoms).is_some(), "基组名 {name} 无法解析");
        }
        assert!(from_name("not-a-basis", &atoms).is_none(), "不存在的基组不应解析成功");
    }

    /// `basis` 目录中的文件优先于内置基组，且可以直接用文件路径指定
    #[test]
    fn basis_dir_file_priority() {
        let dir = temp_dir("priority");
        let atoms = h2();

        // 内置 STO-3G：每个 H 的 S 壳层有 3 个原始高斯
        let builtin = builtin_basis("STO-3G", &atoms).expect("内置 STO-3G 解析失败");
        assert_eq!(builtin.shls.shls[0].alps.len(), 3);

        // 目录里放一个同名的「简化版」STO-3G（每个壳层只有 1 个原始高斯）
        let path = dir.join("STO-3G.txt");
        std::fs::write(&path, "H     0\nS    1   1.00\n      0.5000000   1.0000000\n****\n").expect("写入基组文件失败");

        // 文件优先：应当用文件里的数据（1 个原始高斯）
        let from_dir = from_name_in(Some(&dir), "STO-3G", &atoms).expect("从基组目录加载失败");
        assert_eq!(from_dir.shls.shls[0].alps.len(), 1);
        // 大小写不同也能匹配到同一个文件
        let lower = from_name_in(Some(&dir), "sto-3g", &atoms).expect("大小写不敏感匹配失败");
        assert_eq!(lower.shls.shls[0].alps.len(), 1);

        // 直接给文件路径也可以
        let by_path = from_name_in(Some(&dir), path.to_str().expect("路径转字符串失败"), &atoms).expect("按路径加载失败");
        assert_eq!(by_path.shls.shls[0].alps.len(), 1);

        // 其他名字仍然回退到内置基组
        let other = from_name_in(Some(&dir), "def2-SVP", &atoms).expect("回退内置基组失败");
        assert!(other.shls.nato("car") > 0);

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// 列表：内置 + 目录文件，同名时合并为一条（文件覆盖内置）
    #[test]
    fn basis_entries_merges_files() {
        let dir = temp_dir("entries");

        // 目录里加一个自定义基组
        std::fs::write(dir.join("my-basis.txt"), "H     0\nS    1   1.00\n      0.5000000   1.0000000\n****\n").expect("写入基组文件失败");

        let entries = basis_entries_in(Some(&dir));
        assert!(entries.iter().any(|entry| entry.name == "def2-SVP" && entry.builtin && entry.file.is_none()));
        assert!(entries.iter().any(|entry| entry.name == "my-basis" && !entry.builtin && entry.file.is_some()));

        // 再放一个与内置同名的文件：合并为一条，builtin 与 file 都置位
        std::fs::write(dir.join("def2-SVP.txt"), "H     0\nS    1   1.00\n      0.5000000   1.0000000\n****\n").expect("写入基组文件失败");
        let entries = basis_entries_in(Some(&dir));
        let merged: Vec<_> = entries.iter().filter(|entry| entry.name == "def2-SVP").collect();
        assert_eq!(merged.len(), 1, "同名基组应合并为一条");
        assert!(merged[0].builtin && merged[0].file.is_some());

        // 按名字排序
        let mut names: Vec<String> = entries.iter().map(|entry| entry.name.to_lowercase()).collect();
        let sorted = {
            let mut sorted = names.clone();
            sorted.sort();
            sorted
        };
        names.sort();
        assert_eq!(names, sorted);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
