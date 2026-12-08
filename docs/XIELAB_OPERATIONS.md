# XieLab 集群部署与运维手册

本手册描述 Ultimate 在 XieLab HPC（`xielab`）上的唯一部署形态、环境矩阵、Slurm 参数与存储维护规范。

## 1. 单源目录（唯一真相源）

| 用途 | 路径 | 说明 |
| --- | --- | --- |
| 唯一代码根 | `/dshare/xielab/analysisdata/TFC/shennq/ultimate` | 只放代码与模板，**不放假数据、不放环境** |
| 唯一运行时根 | `/dshare/xielab/analysisdata/TFC/shennq/ultimate_runtime` | `envs/`、`micromamba/`、`micromamba-root/`、`cache/`、`logs/`、`manifests/`、`validations/` |
| 原始数据根 | `/dshare/xielab/rawdata/TFC/shennq` | **绝对只读**（`/dshare/rawdata` 全树同理），任何脚本不得写入或拷贝 |

规则：
- 代码根与运行时根是**同级目录**，`paths.runtime_root()` 会自动解析 `<code>/../ultimate_runtime`。
- 禁止把项目或环境建在 `/dshare/dhome`（家目录配额小且不被备份）。
- 登录节点只做轻量检查（`ultimate doctor`、`handoff-check`、`preflight`），重计算一律 `sbatch`。

## 2. 环境矩阵（5 套）

所有环境由 `$ULTIMATE_RUNTIME_ROOT/micromamba/bin/micromamba` 创建，落在 `$ULTIMATE_RUNTIME_ROOT/envs/`：

| 环境名 | 定义文件 | 用途 | 关键内容 |
| --- | --- | --- | --- |
| `ultimate-core` | `envs/xielab.core.yml` | 主流程 / CLI / 轻量统计 | python 3.11、numpy/pandas/scipy/matplotlib、lifelines、r-base、limma/DESeq2/edgeR、r-survival |
| `ultimate-scrna` | `envs/xielab.scrna.py.yml` | 单细胞 | scanpy、anndata、harmonypy、celltypist、scrublet、leidenalg、squidpy、gseapy、decoupler、liana |
| `ultimate-bio-r` | `envs/xielab.bio.r.yml` | R 生物信息后端 | limma、DESeq2、edgeR、tximport、clusterProfiler、fgsea、WGCNA、survival、survminer |
| `ultimate-scrna-r` | `envs/xielab.scrna.r.yml` | 肿瘤单细胞 CNV | R 4.4、CopyKAT 1.2.5、inferCNV 1.22.0、org.Hs.eg.db 3.20.0、org.Mm.eg.db |
| `ultimate-upstream` | `envs/xielab.upstream.yml` | 开源上游定量 | fastqc、multiqc、fastp、salmon、star、subread、samtools、alevin-fry |

### 环境解析顺序

`src/ultimate/paths.py` 与 `src/ultimate/env_router.py` 共同决定运行时位置：

1. `ULTIMATE_ENV_ROOT`（显式覆盖）→ 否则 `$ULTIMATE_RUNTIME_ROOT/envs`
2. `resolve_rscript(module)`：`module_cfg.rscript` → `ULTIMATE_R_ENV_<MODULE>` / `ULTIMATE_RSCRIPT` → `environment_root()/<env>/bin/Rscript` → `PATH`
3. `resolve_packaged_asset(*parts)`：`ULTIMATE_ASSET_ROOT` → `ULTIMATE_ROOT` → 源码检出 → `sys.prefix/share/ultimate`

**显式配置了无效路径会直接报错，不会静默换用别的解释器。**

### 建环境（人工提交，不自动执行）

```bash
# 4 套分析环境（core / scrna / bio-r / scrna-r）
ULTIMATE_ROOT=/dshare/xielab/analysisdata/TFC/shennq/ultimate \
  sbatch --account=xielab --partition=compute_pro --qos=normal --nodelist=node70 \
  slurm/xielab_setup_runtime_envs.sbatch core scrna bio-r scrna-r

# 开源上游环境（fastp/salmon/STAR/...）
ULTIMATE_ROOT=/dshare/xielab/analysisdata/TFC/shennq/ultimate \
  sbatch --account=xielab --partition=compute_pro --qos=normal --nodelist=node70 \
  slurm/xielab_setup_upstream_env.sbatch
```

`node65` 和 `node68` 无法解析外网域名。需要联网拉包的建环境作业指定 `--nodelist=node70`，离线分析作业可由 Slurm 调度到任意符合条件的节点。

## 3. Slurm 参数（固定）

| 参数 | 值 |
| --- | --- |
| `account` | `xielab` |
| `partition` | `compute_pro` |
| `qos` | `normal` |
| sbatch 二进制 | 原生 `/usr/bin/sbatch`（`ULTIMATE_SBATCH` 可覆盖） |

- 集群**没有** `hpc-sbatch` / `hpc-run`；相关历史脚本已全部改为原生 `sbatch`。
- nextflow 模板的队列读 `System.getenv('ULTIMATE_SLURM_PARTITION') ?: 'compute_pro'`，不再硬编码 `comp`/`cpu`。
- 线程一律绑定 `$SLURM_CPUS_PER_TASK`：`ultimate run --threads`、生成脚本的 `#SBATCH --cpus-per-task`、`THREADS` 变量三者一致。

## 4. 开源上游路线（无 nextflow/apptainer）

`compute_pro` 未预装 nextflow / apptainer / cellranger，改走开源路线：

```bash
# 1) 生成可复核作业包（不会自动提交）
ultimate prepare-upstream --route salmon \
  --samplesheet <fastq_samplesheet.tsv> \
  --index <salmon_index_dir> \
  --output-dir jobs/<job_id>/config/upstream

# 2) 人工审阅后提交
sbatch jobs/<job_id>/config/upstream/run_upstream.sbatch
```

- `--route salmon`：`fastp` → `salmon quant` → `counts_raw.tsv` + `import_config.yaml` + `raw_qc_manifest.json`
- `--route starsolo`：`STAR --soloType CB_UMI_Simple` → 标准 10x `filtered/` + `import_config.yaml`
- 只读校验：FASTQ 必须存在且可读、扩展名为 `.fastq(.gz)/.fq(.gz)`；索引目录必须含 salmon `info.json` 或 STAR `SAindex`
- 缺 samplesheet / 缺 FASTQ / 缺索引 → 明确 `blocked` 并给出原因，不生成脚本

## 5. 存储维护规范（500 GB 预算）

运行时根总预算为 500 GB。2026-11 基线约 43 GiB。旧环境须先核查仓库和集群脚本引用，再决定是否清理。

| 目录 | 建议上限 | 清理策略 |
| --- | --- | --- |
| `envs/` | 120 GB | 只保留 5 套在用环境；旧版环境确认无引用后 `micromamba env remove -p` |
| `cache/`（含 `public_data/`、`conda_pkgs/`、`nextflow/`） | 200 GB | 按访问时间清理；`conda_pkgs` 可安全删除后重下 |
| `validations/` | 120 GB | 保留最近 3 次 `xielab_e2e_*`；其余归档为报告后删除中间产物 |
| `logs/` | 20 GB | 保留 90 天，按 job id 轮转 |
| `manifests/` | 5 GB | 长期保留（体积小，是审计依据） |

日常检查：

```bash
ultimate audit-tools --root /dshare/xielab/analysisdata/TFC/shennq/ultimate   # 含存储估算
ultimate prune-tools --root ... --budget-gb 500                               # 生成清理计划（默认只出计划）
```

## 6. 端到端验收

```bash
ULTIMATE_ROOT=/dshare/xielab/analysisdata/TFC/shennq/ultimate \
  sbatch --account=xielab --partition=compute_pro --qos=normal \
  slurm/xielab_e2e_regression_suite.sbatch
```

九阶段套件在 `$ULTIMATE_RUNTIME_ROOT/validations/xielab_e2e_<timestamp>/` 下运行
doctor、Bulk RNA-seq、scRNA、非转录组 Bulk 和生存分析、验证索引与审计、Salmon/tximport、
CopyKAT/inferCNV、空间与染色质多组学，以及离线预后。分析矩阵均采用合成基准。
结果见 `stage_results.tsv` 和中文报告 `xielab_e2e_report.md`。

判定规则（M6 起为严格契约）：
- 任一阶段不是 `ready`（含 `failed` / `blocked` / `skipped`）→ 套件**退出非 0**。
  仅在刻意演练时可用 `ULTIMATE_E2E_ALLOW_SKIP=1` 临时放行。
- M6 的独立上游验收使用以下命令：

```bash
ultimate check-upstream-acceptance \
  --package-dir <prepare-upstream 生成的包目录> \
  --downstream-manifest <下游 run_manifest.json>
```

验收器逐项检查：作业包产物、`upstream_out/` 实际矩阵路径、样本列与规范化样本表
一致、特征 ID 唯一、数值有限非负、非零信号、STARsolo 的 `filtered/` 目录维度与
feature/barcode 数相符、以及**下游确实消费了本次产物**。任一必需检查缺失、
跳过、阻塞或失败，整体退出非 0，并写出 `M6_ACCEPTANCE.json`。

### 计数语义（不得夸大）

- `--route salmon` 的 `counts_raw.tsv` 是 **salmon 转录本级 `NumReads` 四舍五入后的整数**，
  **不是基因级原始整数计数**；原始 `quant/<sample>/quant.sf` 必须保留，做基因级差异
  分析前需先做转录本→基因汇总。
- `--route starsolo` 输出的是 **STARsolo UMI 计数**（非负整数），格式为标准 10x
  `filtered/matrix.mtx(.gz)`。

### Salmon 基因级汇总与肿瘤单细胞 CNV

```bash
ultimate tximport-salmon --quant-dir "$QUANT_DIR" --gtf "$GTF" \
  --output-dir "$OUTPUT_DIR" \
  --rscript "$ULTIMATE_RUNTIME_ROOT/envs/ultimate-bio-r/bin/Rscript"
```

Salmon 的 `quant.sf` 与 GTF 需使用一致的转录本 ID。保留 `counts_gene.tsv` 和
`tximport_object.rds`，并从 `de_backend_status.tsv` 确认 `backend_method=DESeq2_tximport`。

肿瘤单细胞在 `modules.tumor_sc` 中显式启用 `run_copykat` 和 `run_infercnv`。
三层闸分别检查分析级别（生产运行另需路径匹配的审批）、显式启用开关和非负整数计数。
通过 `ULTIMATE_R_ENV_TUMOR_SC` 可指定 `ultimate-scrna-r/bin/Rscript`。
按 Slurm CPU 分配设置 `ultimate run --threads`，两套 R 后端由统一线程预算传入
`--ncores`。检查两份后端状态表和 `infercnv_heatmap.png`，并保留表达推断的解释边界。

常态回归从源码检出目录提交。CellTypist 使用
`cache/public_data/scrna/Immune_All_Low.pkl`，可通过 `ULTIMATE_E2E_CELLTYPIST_MODEL`
指向已经审核的离线模型。第 3 阶段执行 CellTypist、Harmony 和配对 edgeR 回归。
第 6 阶段使用 `validations/tximport_real/multi_isoform_e2e/` 中的合成多转录本 Salmon
定量、GTF 和样本表。第 7 阶段生成整数和浮点合成单细胞矩阵，分别验证两个真实引擎和
整数计数门禁。合成 CNV 使用 `smoke_backend`。

### 内部订单演练

```bash
sbatch slurm/xielab_order_rehearsal.sbatch --module rnaseq
sbatch slurm/xielab_order_rehearsal.sbatch --module tumor_sc \
  --cell-line-input "$ULTIMATE_RUNTIME_ROOT/cache/public_data/sc_mixology/fixture_v1/sc_mixology_10x.h5ad"
```

肿瘤单使用 scMixology 公开培养细胞系。准备数据时，先取得上游
`sc_10x.count.csv.gz` 和 `sc_10x.metadata.csv.gz`，再在 Slurm 中用
`ultimate-scrna/bin/python scripts/prepare_xielab_cellline_fixture.py <source_dir> <output_dir>
--rscript <ultimate-scrna-r/bin/Rscript>` 核验归档 SHA-256 并转换成小型 H5AD。
H1975 为培养癌细胞系参照，CNV 表达结果仅表示相对于该参照的差异。
[scMixology 数据来源](https://github.com/LuyiTian/sc_mixology)

两单审批使用 `delivery_scope=internal_rehearsal`。重跑脚本可在原运行目录重建报告。
肿瘤单执行复现脚本时，设置 `ULTIMATE_ENV="$ULTIMATE_RUNTIME_ROOT/envs/ultimate-scrna"`。
生产全量重跑另外要求 Slurm、`ULTIMATE_ALLOW_OVERWRITE=1`，以及
`ULTIMATE_RERUN_APPROVAL` 指向与配置快照和输出目录匹配的审批 JSON。

### 离线单细胞通讯与活性先验

预先在 node70 获取先验和健康供者 PBMC 的过滤计数。分析作业仅读取本地文件。

```bash
sbatch slurm/xielab_cache_scrna_priors.sbatch --mouse
sbatch --account=xielab --partition=compute_pro --qos=normal --nodelist=node70 \
  --cpus-per-task=4 --mem=16G --time=00:25:00 scripts/cache_healthy_pbmc.sh
```

先验缓存位于 `$ULTIMATE_RUNTIME_ROOT/cache/public_data/priors/`。
`priors_manifest.json` 记录来源、decoupler 版本、时间、Slurm 作业号、行数、源数和
SHA-256。更新先验时按该清单核对文件。归档交付时保留原先验及 `input_checksums.tsv`。

```yaml
project:
  organism: human
resources:
  progeny: ./priors/progeny_human_top500.tsv
  collectri: ./priors/collectri_human.tsv
modules:
  scrna:
    enabled: true
    preset: communication
    liana_groupby: reviewed_cell_type
    liana_expr_prop: 0.2
    liana_min_cells: 10
    liana_n_perms: 100
report:
  embed_images: true
```

`modules.scrna.progeny_resource` 和 `collectri_resource` 可覆盖 `resources` 中的路径。
未配置时按物种读取缓存。只支持本地 TSV/CSV，至少含 `source`、`target`、`weight`。
远程 URL 记录为 `remote_url_not_allowed`。显式文件缺失时跳过，默认缓存缺失时可生成
标明 `curated_fallback` 的探索结果。每个真实先验源至少需匹配 5 个表达基因。
`functional_backend_status.tsv` 分别记录两套先验的状态、来源和内容哈希。
活性表的 `p_adj` 来自 decoupler 2.2，通路使用 MLM，TF 使用 ULM。MLM 数值失败时记录
ULM 回退。两类活性以全基因 log 表达的细胞组均值拟合。

LIANA 默认使用随包提供的 `consensus`（人）或 `mouseconsensus`（鼠）。
`liana_resource` 只接受随包资源名，线程数受 `ultimate run --threads` 和 Slurm 的预算约束。
至少需要两个符合最小细胞数的注释组。未配置 `liana_groupby` 时可采用经过审阅的标注或
本地 CellTypist 的预测标签。用 `communication_backend_status.tsv` 核对资源、组数、置换数和
状态。基因覆盖低于 LIANA 资源要求时记录 `insufficient_gene_overlap` 并跳过。
通讯、通路和 TF 热图纳入内嵌 HTML 报告。表达推断可用于提出假设，需结合独立证据解释。

第 3 阶段优先读取 `cache/public_data/scrna/healthy_pbmc_10x.h5ad`，缓存缺失时生成合成
计数。第 4 阶段默认使用合成生存表。专项内部演练可提交
`slurm/xielab_scrna_comm_activity.sbatch --case pbmc|cell_lines|negative`。

### Spatial、scATAC 与 Multiome 离线基准

在 node70 人工提交准备作业。两份 `manifest.json` 记录下载地址、Slurm 作业号、
维度及 SHA-256。重新下载后可核对清单和原始配套文件。E2E 第 8 阶段使用可用的公开缓存，
缓存缺失时用合成夹具运行 smoke 并记录 `validation_input=synthetic_fixture`。

```bash
sbatch slurm/xielab_cache_public_multiomics.sbatch --dataset spatial
sbatch slurm/xielab_cache_public_multiomics.sbatch --dataset multiome --subset-cells 1200
sbatch slurm/xielab_multiomics_real.sbatch --case spatial
sbatch slurm/xielab_multiomics_real.sbatch --case scatac
sbatch slurm/xielab_multiomics_real.sbatch --case multiome
sbatch slurm/xielab_multiomics_real.sbatch --case negative
```

- `cache/public_data/spatial/visium_hne_adata.h5ad` 是 Squidpy 的 10x 成年小鼠脑冠状切片，
  保留 H&E 图像、空间坐标和区域注释。可显式指定 `modules.spatial.input_h5ad`、
  `visium_dir` 或配套 `expression_matrix` 与 `coordinates`。Visium 目录可使用 v1
  无表头或 v2 有表头的 tissue positions。图像缩放从 `scalefactors_json.json` 读取。
  `publication` 预设对最多 300 个按总表达量排序的已检测基因计算置换 Moran's I。
  设置 `report.figure_format: svg` 会另存空间域和 Top Moran's I 的 SVG，HTML 可内嵌对应 PNG。
- `cache/public_data/multiome/` 保存 10x 健康供者 PBMC ARC 2.0 的
  `filtered_feature_bc_matrix.h5` 和 `atac_fragments.tsv.gz`。专项 scATAC 使用固定随机种子
  23 选择的 `validation_feature_bc_matrix.h5` 和配对 `validation_fragments.tsv.gz`。
  `fragment_qc.tsv` 以 10x BED 每项唯一片段为统计单位，单独保留 read support。
  FRiP 使用片段与 peak 区间重叠。长度分箱以 147、294 和 441 bp 为界。
  `max_fragment_records` 只保留文件顺序最先匹配的记录，达到截断条件时记录 `fragments_sampled`。
- `multiome/tss_hg38.tsv` 由 GENCODE v32 的 GRCh38 gene 区间转换为 0-based、链方向感知的
  TSS。可由模块的 `tss_reference` 指定同坐标体系的本地 TSV。scATAC TSS 分数为
  ±2,000 bp 剖面中间 ±50 bp 与两边各 100 bp 的每碱基插入均值之比。
  Multiome 在配对条形码上分别归一化两种模态并取 `log1p`，默认筛选距 TSS ±250 kb 的
  同染色体 peak 中点，输出 Pearson r、精确双侧 p 值和该次检验集合的 BH FDR。
  缺少坐标时记录 `trans_top_features_no_coords`，结果用于探索。配对条形码缺失时跳过。
- `export-repro` 核对 H5AD、10x H5、H5MU、片段文件和 TSS 表的 SHA-256，也分别记录
  Visium 目录中的矩阵、坐标、缩放因子和组织图像。针对大于默认哈希上限的缓存文件增加
  `--checksum-max-mb`。输入与先验均使用本地路径。位置统计和同细胞相关性需结合独立实验解释。

## 离线临床预后

临床表必须含唯一的 `sample_id`，并与表达矩阵列名一致。随访使用非负 `survival_time` 和二元 `event`。表达矩阵每行一个特征，首列为 `feature_id`。同一项目的所有队列应使用一致的时间和表达单位。默认使用原始表达，可显式设置 `expression_transform: log2p1`。数值编码的类别在 `categorical_covariates` 中声明。

```yaml
modules:
  publicdb:
    enabled: true
    target_feature: SYNTH_RISK
    covariates: [age, stage, treatment]
    reference_levels: {stage: early, treatment: control}
    time_horizons: [12, 30, 54]
    cohorts:
      - {cohort_id: discovery, role: discovery, expression: discovery_expression.tsv, clinical: discovery_clinical.tsv}
      - {cohort_id: external_a, expression: external_a_expression.tsv, clinical: external_a_clinical.tsv}
      - {cohort_id: external_b, expression: external_b_expression.tsv, clinical: external_b_clinical.tsv}
    raw: {enabled: false}
```

可使用 `counts` 替代 `expression`，也可在 `inputs.validation_cohorts` 中声明相同结构。配置 `signature_genes` 时可提供 `signature_weights`，省略权重时按基因标准分数等权平均。发现队列冻结表达变换、标准化、签名权重和模型系数，用于外部判别能力验证。跨队列表中外部区分度使用冻结模型，各队列独立拟合所得的 ROC 明细标记为 `apparent`。Meta-HR 汇总各队列按发现队列标准差计量的单因素 log-HR。单队列汇总标记为 `single_cohort_only`。

`clinical_assoc` 可另外配置 `subgroup_variables`、`cutpoint_method` 和 `cutpoint_minprop`。默认中位数截断，`optimal` 会同步计算中位数参照，`both` 保持中位数主分析。探索性最佳阈值至少要求每组 10 个样本和 10% 样本占比。同一队列的最佳阈值检验 p 值偏乐观，应在独立队列按固定阈值验证。IPCW 病例权重使用删失生存函数左极限，预测分数并列计半分。对 `single_gene` 指定 `gene`，可用 `expression_group` 指定分组，`resources.msigdb` 应指向本地 GMT。

从仓库根目录提交预后内部验收。验收脚本按固定种子生成纯合成输入。正例完成中文报告、内部验收客户包、交付检查和可复现导出。反例检查 URL 阻断、缺失及低事件数据和 R fallback。第九阶段把三个正例纳入整套回归。

```bash
for case_name in clinical_assoc single_gene publicdb negative; do
  sbatch --account=xielab --partition=compute_pro --qos=normal \
    slurm/xielab_prognosis.sbatch "$case_name"
done
sbatch --account=xielab --partition=compute_pro --qos=normal \
  slurm/xielab_e2e_regression_suite.sbatch
```

验收摘要位于 `$ULTIMATE_RUNTIME_ROOT/validations/prognosis_<case>_<job_id>/prognosis_verification.json`。重新运行报告和输入校验可使用导出的 `rerun.sh report`。完整离线复跑使用 `rerun.sh full`，在 Slurm 内设置 `ULTIMATE_ALLOW_OVERWRITE=1`。生产级复跑仍需有效审批，`ULTIMATE_RERUN_APPROVAL` 指向绑定导出配置快照与输出目录的审批文件。


## 方向 3C 非转录组 Bulk 验收

从代码检出目录提交四个作业。脚本使用已有 `ultimate-core` 与 `ultimate-bio-r`，
在计算节点生成固定种子的 `synthetic_benchmark` 矩阵、样本表、真值、本地 GMT 和探针注释。

```bash
for case_name in proteomics methylation wgcna negative; do
  sbatch slurm/xielab_nonrna_bulk.sbatch "$case_name"
done
```

每个作业在 `$ULTIMATE_RUNTIME_ROOT/validations/nonrna_<case>_<job_id>/` 记录日志与
`verification.json`。正例用 `publication` 预设和经过内部验收审批的 `production_backend`
执行，从 R 后端结果核对真值，再检查中文 HTML、客户包、交付门禁、内嵌 PNG 和输入 SHA-256。
WGCNA 还使用 `rerun.sh full` 复跑，并对比模块、性状、Hub 和富集结果表。
反例作业覆盖远程路径、越界 beta、注释缺失、样本或重复数不足、共线及无审批门禁。

- `modules.proteomics` 可设置 `input_scale: intensity` 或 `log2`、`zero_as_missing`、
  `normalization: median_center|quantile|none` 和 `imputation: none|minprob|knn`。
  `batch_column`、`covariates` 和 `block_column` 分别指定批次、校正协变量和重复测量的配对 ID。
  查阅 `proteomics_design_covariates.tsv`、`method_summary.tsv` 和填补敏感性表。
- `modules.methylation.probe_annotation` 使用本地 TSV，必填 `probe_id`、`chr`、`pos`，
  可选 `gene`、`relation_to_island`、`feature_group`。轻微越界值只有在明确设置
  `out_of_range_policy: filter` 后才作为缺测过滤。默认 DMR 相邻间距上限 1,000 bp，
  至少 3 个探针。缺有效注释时保留 DMP，DMR 表记录跳过原因。
- `modules.wgcna.trait_columns` 指定性状列。`trait_levels` 可为有序性状指定从低到高的类别。
  二分类参考组与正类写入 `wgcna_trait_encoding.tsv`。至少需要 15 个有效样本。
- `resources.msigdb` 指向本地 GMT。矩阵、样本表、探针注释和 GMT 的 HTTP、HTTPS、FTP、
  S3、GS 路径会在预检阶段阻断。跑完整回归使用本地参考资源与已存在的环境。
