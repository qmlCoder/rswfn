//! rswfn 命令行工具入口。
//!
//! 实际的分析逻辑在 [`cli`] 模块中，底层数据结构与算法来自 [`rswfn_api`] 库。

mod cli;
mod dev;

/// 程序入口
fn main() {
    // 初始化基组目录（首次运行时导出内置基组）
    rswfn_api::rsbse::init();
    cli::main();
}
