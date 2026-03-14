# xcms2pmd

把 mzML 原始质谱数据用 `xcms` 提取特征（m/z、RT、强度矩阵），并基于 `pmd` 做 PMD / reactomics 分析，输出 PMD 统计、注释与图表。

## 目录约定

- `run_xcms2pmd.R`：统一入口脚本（命令行参数）
- `localdata/`：本地数据与输出（见 `localdata/README.md`）
- `legacy/`：历史脚本（仅保留参考）

## 快速开始

1) 把你的 `.mzML` 放到 `localdata/raw/`（例如 `localdata/raw/DA/`）
2) 复制 `localdata/samples.example.csv` 为 `localdata/samples.csv` 并改成真实文件名
3) 运行：

```bash
Rscript run_xcms2pmd.R --samples localdata/samples.csv --outdir localdata/out/run1
```

查看帮助：

```bash
Rscript run_xcms2pmd.R --help
```

