# localdata

这个目录用于放置本仓库里的“数据类文件”（原始质谱数据、样本表、以及本地跑出来的结果），避免和代码混在一起。

建议结构：

- `raw/`：原始数据（例如 `.mzML`），通常不提交到版本库。
- `out/`：脚本运行输出（`upmd.csv/xlsx`、图、`result.rds` 等），通常不提交到版本库。
- `example/`：示例输出/中间结果（默认已在 `.gitignore` 里忽略，避免误把真实数据提交）。

运行脚本需要一个样本表（CSV/TSV），至少两列：

- `sample_name`：mzML 文件路径（可以写相对路径，相对 `samples.csv` 所在目录）。
- `sample_group`：分组标签（control/KO 或其它）。

你可以从 `samples.example.csv` 复制并改成自己的 `samples.csv`。

## 示例（CSV）

最小可用示例（两列）：

```csv
sample_name,sample_group
raw/DA/DA_01.mzML,control
raw/DA/DA_02.mzML,control
raw/DA/DA_03.mzML,control
raw/DA/DA_04.mzML,KO
raw/DA/DA_05.mzML,KO
raw/DA/DA_06.mzML,KO
```

也可以把不同批次/类型的数据放在不同子目录（脚本不关心目录名，只按表格读文件）：

```csv
sample_name,sample_group
raw/DA/DA_01.mzML,control
raw/DA/DA_02.mzML,control
raw/PLA/PLA_01.mzML,control
raw/PLA/PLA_02.mzML,KO
```

注意：

- `sample_name` 支持绝对路径或相对路径；相对路径会以样本表所在目录为基准解析。
- 除了上述两列以外，你可以额外加其它列（例如批次、注释信息等），会随 `sampleData` 一起带入，但本脚本只强制要求这两列存在。
