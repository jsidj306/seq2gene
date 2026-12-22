# seq2gene 技术报告

> 版本：v0.1.0　·　作者：Duan Junshan　·　项目性质：从核酸序列到基因注释的自动化证据链评估工具

---

## 1. 项目概述

`seq2gene` 是一个命令行工具，目标是把「一段候选核酸序列」自动化地转化为「一条带证据等级的可信基因注释」。核心流程为：

```
输入 FASTA → 序列质控 (QC) → 同源性比对 (BLAST) → 数据库注释 (Ensembl) → 证据等级评估 → 证据表 (TSV)
```

它解决的是一个常见的生物信息学场景：当拿到一批来自测序 / 组装 / 实验的候选序列时，需要快速判断「哪些序列是可靠的、它们最可能对应哪个基因、以及这个结论有多可信」。工具通过阈值过滤 + 证据分级，把这一过程标准化、可追溯化。

---

## 2. 系统架构

### 2.1 目录结构

```
seq2gene/
├── config.yaml                     # 阈值与物种配置
├── data/
│   └── candidate_sequences.fasta   # 输入：候选序列（7 条测试数据）
├── results/                        # 输出（动态生成，已被 .gitignore 忽略）
│   ├── clean.fasta                 # QC 通过的序列
│   ├── temp_blast.tsv              # BLAST tabular 原始结果（当前为 Mock 数据）
│   └── evidence_table.tsv          # 最终证据表
├── seq2gene/                       # 核心包
│   ├── __init__.py                 # 包导出（暴露 run_pipeline）
│   ├── __main__.py                 # CLI 入口（argparse）
│   ├── pipeline.py                 # 主流程编排
│   ├── qc.py                       # 输入序列质控
│   ├── align.py                    # BLAST 比对与结果解析
│   └── annotate.py                 # 注释查询与证据等级评估
└── tests/
    └── test_pipeline.py            # 单元测试（smoke test）
```

### 2.2 模块职责

| 模块 | 职责 | 关键函数 |
|------|------|----------|
| `qc.py` | 校验 FASTA 合法性，统计 GC 含量，输出合格序列 | `validate_and_parse_fasta` |
| `align.py` | 执行 BLAST / 解析 tabular 结果，按阈值过滤取 Top1 | `parse_blast_tab`、`run_blast` |
| `annotate.py` | 查询 Ensembl 注释，评估证据等级 | `fetch_ensembl_annotation`、`assess_evidence_status` |
| `pipeline.py` | 串联以上三步并生成最终证据表 | `run_pipeline` |
| `__main__.py` | 命令行入口，参数校验与异常捕获 | `main` |

---

## 3. 详细设计

### 3.1 输入序列质控（QC）

入口 `validate_and_parse_fasta`（`seq2gene/qc.py:16`）逐条解析 FASTA 记录，按两条规则判定：

1. **长度过滤**：`seq_len < min_length`（默认 50 bp）→ 判为 `FAIL`；
2. **碱基合法性**：序列中出现了 `allowed_bases`（默认 `ATGCN`）之外的字符 → 判为 `FAIL`，并记录非法字符集合。

每条序列都会统计 **GC 含量**（`(G + C) / 长度 × 100%`），并生成一条 `qc_stats` 记录，包含 `query_id / length / gc_content / qc_status / reason` 五个字段。通过质控的序列写入 `results/clean.fasta` 供下游使用，未通过的序列也会保留在统计表中（最终以 `QC_FAIL` 状态进入证据表），保证「被拒绝」是可追溯的，而非静默丢弃。

> 注意：GC 含量目前只打印到控制台，未写入任何输出文件，后续如需审计建议一并落盘。

### 3.2 同源性比对（BLAST）

模块提供两条路径：

- **真实比对** `run_blast`（`seq2gene/align.py:54`）：调用系统 `blastn`，指定 `-outfmt 6` 的 12 列输出格式，在临时文件上解析，最后清理临时文件。
- **结果解析** `parse_blast_tab`（`seq2gene/align.py:22`）：读入 tabular 结果，计算 **Query Coverage**（`qcov`），并施加三重过滤：

  ```text
  pident ≥ min_identity   (80.0)
  qcov   ≥ min_coverage   (70.0)
  evalue ≤ max_evalue     (1e-5)
  ```

  过滤后按 `bitscore` 降序，对每个 query 取 **Top 1** hit（`drop_duplicates`）。

`qcov` 的计算方式为 `(|qend - qstart| + 1) / qlen × 100`，即比对覆盖的查询序列比例。

### 3.3 数据库注释（Annotation）

`fetch_ensembl_annotation`（`seq2gene/annotate.py:17`）调用 **Ensembl REST API**（`https://rest.ensembl.org`）的 `/lookup/id/` 接口，返回 `gene_symbol / ensembl_id / chromosome / start / end / strand / description`。设计上包含：

- 按 `id_source`（`symbol` 或 `ensembl.gene`）动态选择接口路径；
- 5 秒超时 + 异常静默捕获；
- **离线回退（Fallback）机制**：当网络异常或超时时，返回一组写死的 Mock 注释（TP53 坐标），保证流程不中断。

`run_annotation`（`seq2gene/annotate.py:72`）额外实现了 **annotation_cache 缓存**（同一基因不重复请求）与 **版本号清理**（`ENST000001.1 → ENST000001`）、礼貌性延时（0.2s）等工程细节。

### 3.4 证据等级评估

`assess_evidence_status`（`seq2gene/annotate.py:59`）定义了四级证据体系：

| 证据等级 | 判定条件 | 含义 |
|----------|----------|------|
| `Confident_Ortholog` | `pident ≥ 98` 且 `qcov ≥ 90` 且 `evalue < 1e-20` | 高度可信同源基因 |
| `Partial_Domain_Match` | `pident ≥ 85` 且 `qcov < 60` | 仅结构域匹配，不足以证明功能相同 |
| `Putative_Homolog` | `pident ≥ 80` | 远缘同源 / 疑似旁系同源 |
| `Ambiguous_Low_Quality` | 其他 | 模糊低质量匹配 |

在最终证据表中，每行还会叠加一个 **状态字段（Status）**，与证据等级配合表达「序列走到了流程的哪一步」：

| Status | 含义 | 对应 Evidence_Level |
|--------|------|---------------------|
| `QC_FAIL` | 质控未通过 | `Rejected` |
| `NO_HIT` | 质控通过但无达标的比对命中 | `Unmapped` |
| `MATCHED` | 命中并完成注释 | 四级证据之一 |

---

## 4. 配置说明（config.yaml）

```yaml
qc:
  min_length: 50          # 最小序列长度 (bp)
  allowed_bases: "ATGCN"  # 允许的碱基集合

blast:
  min_identity: 80.0      # 最低一致度 (%)
  min_coverage: 70.0      # 最低查询覆盖度 (%)
  max_evalue: 1e-5        # 最大 E 值

annotation:
  species: "human"        # 物种
```

---

## 5. 运行结果与分析

### 5.1 输入数据

`data/candidate_sequences.fasta` 共 7 条序列，覆盖了各种边界场景：

| Query ID | 长度 (bp) | 设计意图 |
|----------|-----------|----------|
| `seq_01_tp53` | 300 | 高质量 TP53 匹配（应通过） |
| `seq_02_egfr_domain` | 250 | EGFR 局部结构域，覆盖率不足（应被过滤） |
| `seq_03_too_short` | 37 | 长度过短（应被 QC 拒绝） |
| `seq_04_illegal_chars` | ~330 | 含非法字符 `X/-/数字`（应被 QC 拒绝） |
| `seq_05_multi_tp53` | 300 | 重复 TP53，验证注释缓存 |
| `seq_06_unknown_gene` | 300 | 未知基因，验证 Fallback 机制 |
| `seq_07_no_hit` | 100 | 低 E 值比对（应被过滤） |

### 5.2 最终证据表

运行后生成的 `results/evidence_table.tsv` 如下：

| Query_ID | Status | Reason | Gene_Symbol | Ensembl_ID | Coordinates | Identity% | Coverage% | Evidence_Level |
|----------|--------|--------|-------------|------------|-------------|-----------|-----------|----------------|
| seq_01_tp53 | MATCHED | Hit found | TP53 | MOCK_ENSG000001 | Chr17:7668402-7687550(-) | 99.5 | 100.0 | Confident_Ortholog |
| seq_02_egfr_domain | NO_HIT | No match above threshold | NA | NA | NA | NA | NA | Unmapped |
| seq_03_too_short | QC_FAIL | 长度过短 (37 < 50) | NA | NA | NA | NA | NA | Rejected |
| seq_04_illegal_chars | QC_FAIL | 包含非法字符: X,1,3,2,- | NA | NA | NA | NA | NA | Rejected |
| seq_05_multi_tp53 | MATCHED | Hit found | TP53 | MOCK_ENSG000001 | Chr17:7668402-7687550(-) | 98.0 | 100.0 | Confident_Ortholog |
| seq_06_unknown_gene | MATCHED | Hit found | UNKNOWN_GENE_XYZ | MOCK_ENSG000001 | Chr17:7668402-7687550(-) | 99.0 | 100.0 | Confident_Ortholog |
| seq_07_no_hit | NO_HIT | No match above threshold | NA | NA | NA | NA | NA | Unmapped |

### 5.3 结果解读

- **7 条输入 → 5 条通过 QC，2 条被拒**（`seq_03` 长度不足、`seq_04` 含非法字符），QC 逻辑按预期工作。
- **5 条通过 QC 的序列 → 3 条 MATCHED、2 条 NO_HIT**：
  - `seq_02_egfr_domain` 的 `qcov = 121/350 ≈ 34.6% < 70%`，被覆盖度阈值正确拦截；
  - `seq_07_no_hit` 的 `evalue = 0.1 > 1e-5`，被 E 值阈值正确拦截。
- **3 条 MATCHED 全部判为 `Confident_Ortholog`**：均满足 `pident ≥ 98 且 qcov ≥ 90 且 evalue < 1e-20` 的严格条件。

---

## 6. 使用方法

```bash
# 以包方式运行（推荐）
python -m seq2gene -i data/candidate_sequences.fasta -c config.yaml -o results

# 参数说明
-i, --input   输入的候选序列 FASTA 文件路径（必需）
-c, --config  YAML 配置文件路径（默认 config.yaml）
-o, --output  输出结果文件夹路径（默认 results）
```

运行结束后在输出目录生成三个文件：`clean.fasta`（质控后序列）、`temp_blast.tsv`（比对原始结果）、`evidence_table.tsv`（最终证据表）。

---

## 7. 局限性与改进建议

结合代码与实际输出，当前版本存在以下问题，按优先级列出：

1. **主流程仍走 Mock 数据，未接入真实比对与在线注释。**
   `pipeline.py` 硬编码写入了 `temp_blast.tsv` 的模拟数据（运行时打印 `[PROTOTYPE MOCK MODE]` 提示）；`run_blast` 和 `run_annotation` 已实现但未被 `run_pipeline` 调用。当前输出（含 `MOCK_ENSG000001`、`Chr17` 坐标）是演示性质的结果，并非真实生物学结论。

2. **证据等级后两个分支在当前阈值下不可达。**
   `assess_evidence_status` 中的 `Partial_Domain_Match`（要求 `qcov < 60`）与 `Ambiguous_Low_Quality`（要求 `pident < 80`）两个分支，在 BLAST 过滤已强制 `qcov ≥ 70`、`pident ≥ 80` 的前提下永远无法命中。建议让证据评估函数独立于 BLAST 阈值工作，或在更上游（过滤前）做分级。

3. **证据等级未考虑「注释是否真正解析成功」。**
   `seq_06_unknown_gene` 命中了不存在的 `UNKNOWN_GENE_XYZ`，却因 Fallback 机制返回了 TP53 的坐标（`MOCK_ENSG000001`），最终仍被标记为 `Confident_Ortholog`。这会造成**高置信度的错误注释**。建议将「注释来源是否为 Fallback」纳入证据评估，例如命中失败时降级为 `Ambiguous_Low_Quality` 或单独标记 `NO_ANNOTATION`。

4. **配置中的 `species` 未生效。**
   `config.yaml` 写的是 `species: human`，但 `pipeline.py` 调用 `fetch_ensembl_annotation(hit_id)` 时未传物种参数，实际使用了函数默认值 `homo_sapiens`；且 `human` 也不是 Ensembl API 的合法物种名。建议统一为 `homo_sapiens` 并真正透传配置值。

5. **测试与依赖声明有待加强。**
   `tests/test_pipeline.py` 仅覆盖 QC 的 smoke test，尚未覆盖比对解析与证据分级；`requirements.txt` 已补充依赖（`biopython`、`pandas`、`pyyaml`、`requests`），但缺少 `pyproject.toml`，不利于打包发布与 CI 集成。

6. **GC 含量等 QC 统计未落盘**，仅打印到控制台，不利于批量运行的审计与汇总。

---

## 8. 总结

`seq2gene` 搭建了一个结构清晰、模块边界明确的「序列 → 基因注释 → 证据分级」流程骨架：QC、比对解析、注释查询、证据评估四个环节各司其职，配置外置、缓存与回退机制齐备，输入输出可追溯。作为教学 / 原型项目，它的设计与注释质量是合格的。

其当前定位更接近「流程演示」，距离「可直接用于真实数据分析」还有一段距离——核心差距集中在：主流程尚未切换到真实 BLAST 与在线注释、证据分级逻辑与阈值存在耦合、以及注释失败时缺少置信度降级。补齐上述问题后，即可作为一个真正可用的注释评估工具。
