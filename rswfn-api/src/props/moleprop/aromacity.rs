use ndarray::Array2;

use crate::base::Mole;
use crate::props::bondprop::order;

/// 芳香性计算器
pub struct Calculator<'m> {
    /// 分子信息
    pub mole: &'m Mole,
}

impl<'m> Calculator<'m> {
    /// 创建一个新的 Calculator 实例
    pub fn new(mole: &'m Mole) -> Self {
        Calculator { mole }
    }

    /// 使用环内 π 键级的总体标准差计算芳香性（PISD）
    ///
    /// 对每个环，收集环内各键（`method` 指定的 POCV 或 MOCV 投影 Mayer π 键级）`b_k`，
    /// 返回总体标准差 `sqrt(mean((b_k - mean(b))^2))`：环内 π 键级越均匀，PISD 越小。
    ///
    /// `method` 为 `"pocv"` 或 `"mocv"`。
    ///
    /// `rings` 为 `None` 时统计全分子所有非氢键的 π 键级标准差（无环回退，
    /// 不代表某个环的芳香性）。给定的每个环必须是单个简单环：原子索引不重复、
    /// 环内每个原子恰有两条环内键且环内键连通；否则返回错误。
    pub fn PISD(&self, rings: Option<&Vec<Vec<usize>>>, method: &str) -> Result<Vec<f64>, String> {
        let atoms = self.mole.atoms();
        let natm = atoms.len();
        let caler = order::Calculator::new(self.mole);
        let omat = match method.to_ascii_lowercase().as_str() {
            "pocv" => caler.pi_pocv("mayer")?.1,
            "mocv" => caler.pi_mocv("mayer").2,
            other => return Err(format!("未知的轨道改造方法: {other}（可用: pocv | mocv）")),
        };
        let bonds = atoms.bonds();

        let Some(rings) = rings else {
            let syms = atoms.syms();
            let mut edges: Vec<(usize, usize)> = bonds
                .iter()
                .filter(|&[i, j]| *i < natm && *j < natm && syms[*i] != "H" && syms[*j] != "H")
                .map(|&[i, j]| if i < j { (i, j) } else { (j, i) })
                .collect();
            edges.sort_unstable();
            edges.dedup();
            return Ok(vec![std_of_bond_orders(&edges, &omat)?]);
        };

        let mut vals = Vec::with_capacity(rings.len());
        for ring in rings {
            let edges = ring_edges(ring, &bonds, natm)?;
            vals.push(std_of_bond_orders(&edges, &omat)?);
        }
        Ok(vals)
    }
}

/// 校验 `ring` 是单个简单环，并返回环内键列表（原子索引升序对）
fn ring_edges(ring: &[usize], bonds: &[[usize; 2]], natm: usize) -> Result<Vec<(usize, usize)>, String> {
    let n = ring.len();
    if n < 3 {
        return Err(format!("环至少需要 3 个原子，当前 {n}"));
    }
    let mut pos = vec![usize::MAX; natm];
    for (k, &atm) in ring.iter().enumerate() {
        if atm >= natm {
            return Err(format!("环原子索引 {atm} 越界（分子共有 {natm} 个原子）"));
        }
        if pos[atm] != usize::MAX {
            return Err(format!("环原子 {} 重复出现", atm + 1));
        }
        pos[atm] = k;
    }

    let mut adj = vec![Vec::<usize>::new(); n];
    let mut edges = Vec::new();
    for &[u, v] in bonds {
        if u >= natm || v >= natm {
            continue;
        }
        if pos[u] != usize::MAX && pos[v] != usize::MAX {
            adj[pos[u]].push(pos[v]);
            adj[pos[v]].push(pos[u]);
            edges.push(if u < v { (u, v) } else { (v, u) });
        }
    }
    if edges.len() != n {
        return Err(format!("环原子集合不构成简单环：原子数 {n}，环内键数 {}", edges.len()));
    }
    for (k, nb) in adj.iter().enumerate() {
        if nb.len() != 2 {
            return Err(format!("环原子 {} 在环内有 {} 条键（简单环应为 2 条），请按单个环指定原子集合", ring[k] + 1, nb.len()));
        }
    }
    // 每个顶点度均为 2 时还需检查连通性，排除多个互不相连的环拼在一起
    let mut visited = vec![false; n];
    let mut stack = vec![0usize];
    visited[0] = true;
    let mut count = 1usize;
    while let Some(i) = stack.pop() {
        for &j in &adj[i] {
            if !visited[j] {
                visited[j] = true;
                count += 1;
                stack.push(j);
            }
        }
    }
    if count != n {
        return Err("环原子集合包含多个不相连的环，请分别指定每个环".to_string());
    }
    edges.sort_unstable();
    Ok(edges)
}

/// 给定键列表，计算这些键 π 键级的总体标准差
fn std_of_bond_orders(edges: &[(usize, usize)], omat: &Array2<f64>) -> Result<f64, String> {
    if edges.is_empty() {
        return Err("没有可用于计算 PISD 的环内 π 键".to_string());
    }
    let vals: Vec<f64> = edges.iter().map(|&(i, j)| omat[(i, j)]).collect();
    let mean = vals.iter().sum::<f64>() / vals.len() as f64;
    let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / vals.len() as f64;
    Ok(var.sqrt())
}
