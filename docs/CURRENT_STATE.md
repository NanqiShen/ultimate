# Ultimate 当前状态基线

更新时间：2026-12-08

## 服务器基线

- 正式代码根：`/dshare/xielab/analysisdata/TFC/shennq/ultimate`（当前合流同步至 `NanqiShen/ultimate:main`，保留集群本地未跟踪 `AGENTS.md`）
- 运行时根：`/dshare/xielab/analysisdata/TFC/shennq/ultimate_runtime`（2026-11 基线总占用约 `43G`，预算 `500G`）
- 五套 `micromamba` 环境全部 `ready`：
  - `ultimate-upstream`（`213484`：`fastp 1.4.0`、`salmon 2.12.0`、`STAR 2.7.10b`、`samtools 1.25`、`fastqc 0.13.0`、`multiqc 1.35`、`featureCounts`、`alevin-fry` + `3M-february-2018.txt`）
  - `ultimate-core`（`213485`：Python `3.11.16` + `ultimate-bioinfo 0.1.1rc1` + `lifelines`/`scipy`）
  - `ultimate-bio-r`（`DESeq2 1.46.0`/`edgeR 4.4.0`/`limma 3.62.1`/`tximport 1.34.0`/`fgsea 1.32.2`/`WGCNA`/`clusterProfiler`/`survival`/`survminer`）
  - `ultimate-scrna`（`213494`：`scanpy 1.11.5`、`anndata 0.12.19`、`harmonypy 2.1.0`、`squidpy 1.8.2`、`gseapy 1.3.2`、`celltypist 1.7.1`、`decoupler 2.2.0`、`liana 1.10.0`）
  - `ultimate-scrna-r`（`infercnv 1.22.0`、`copykat 1.2.5`、`org.Hs.eg.db 3.20.0`、`org.Mm.eg.db`、`dlm`、`MCMCpack`、`mixtools`、`transport`、`kernlab`）
  - 集群运维提示：计算节点 `node65`/`node68` 存在外网 DNS 解析故障，建环境等需要拉取远端包时应指定 `--nodelist=node70`（或排除无外网节点）
- GitHub Actions CI：已跑通 `hardcoded path scan`、`pytest (py3.11/py3.12)`、`wheel install smoke (py3.11/py3.12)`
- 已完成 validation guard 标准化：`${ULTIMATE_ROOT}/audits/validation_guard_latest/validation_guard_check.tsv`
- 验证总索引：`${ULTIMATE_ROOT}/reports/validation_index/validation_index.tsv`
- 生产审计：`${ULTIMATE_ROOT}/audits/production_readiness_latest/production_audit.json`
- 肿瘤单细胞专项验证：`${ULTIMATE_ROOT}/validations/slurm_tumor_sc_maynard_raw_counts`

## 已通过状态

- 22 个模块标准外壳均为 `ready`。
- 严格 guard 后 production audit 当前为 `ready_basic=22`，无模块级 `partial`。
- `genotype_demux` 已用 vireo/cellSNP 公开示例矩阵完成 validated_backend；`hto_demux` 已用 Seurat 12-HTO 公开示例矩阵完成 validated_backend；`perturb_seq` 已用 Adamson 2016 public Perturb-seq h5ad fixture 完成 validated_backend。
- validation guard 当前无 non-ready 项；validation-index 当前汇总 34 个验证 run。
- final acceptance 当前通过 14 项，上一轮由 Perturb-seq synthetic/demo evidence 造成的 partial 已关闭。
- `tumor_sc` 已完成 NSCLC raw-count Slurm 专项验证，`analysis_level=validated_backend`，`delivery_allowed=false`。
- `slurm_tumor_sc_maynard_raw_counts` 基于 Maynard raw h5ad 抽样 3000 细胞，输出 16 个表、4 张图、1 个 h5ad 对象，并纳入 validation index 和 production audit。
- inferCNV、CopyKAT、Seurat 在 `ultimate-scrna-r` 中可用；Maynard 输入通过 raw integer count gate，CopyKAT/inferCNV 完整后端当前被人工放行 gate 阻断，阻断原因写入 `backend_attempts.tsv`。
- inferCNV gene order 已通过 Lambrechts 参考 h5ad 映射，29634 个基因中 22138 个完成染色体坐标映射。
- 单细胞能力矩阵仍保留授权工具边界：Cell Ranger、Space Ranger、CIBERSORT 等只做路径检测或 adapter，不默认声明为 fully automatic。

## 当前边界

- `validated_backend` 只代表公开数据或内部验证数据跑通，不等于客户正式交付。
- `production_backend` 必须经过 approval gate。
- demo/synthetic/smoke 结果不得作为正式交付证据。
- 高级工具若只完成输入准备或可用性检测，必须写成 `handoff`、`optional backend` 或 `adapter`。

## M1–M5 合并后能力状态（2026-11）

- **谱系与路径层（M1）**：XieLab TFC 7 个提交已合入统一基线；`paths.py` 同时提供
  `project_root/resource_root/external_root` 与 `runtime_root/environment_root/cache_root`，
  `default_platform_root`/`default_environment_root` 保留为别名。代码根与 `ultimate_runtime`
  同级，环境不再硬编码 `.conda/envs`。
- **运行底座（M2）**：`env_router.resolve_rscript` 四层优先级（模块配置 → `ULTIMATE_R_ENV_*`/
  `ULTIMATE_RSCRIPT` → `environment_root()/<env>/bin/Rscript` → `PATH`）；显式配置无效时报错
  而非静默换解释器。wheel 打包已覆盖 `scripts/R/*.R`、`config/default.yaml`、Slurm 模板与环境定义。
- **统计严谨性（M3）**：所有固定指数生存曲线已删除，改由 `survival_backend` 计算真实
  KM/Log-rank/Cox（lifelines 或 R `survival`，两者皆缺时显式 `skipped`）。Python 侧两样本检验
  改为 Welch t（`scipy.stats.ttest_ind(equal_var=False)` + Welch df + BH FDR），缺 scipy 时标注
  `normal_approx_fallback_not_for_production`。伪 WGCNA 四分位分箱已删除，改为真实
  `pickSoftThreshold` + `blockwiseModules`（样本 < 15 或缺包显式 `skipped`）。Python 不再向
  `.rds`/`.RData` 写 JSON。`report.html` 增加顶部摘要卡片、`<img>` 图表网格、Top 10 预览与
  解释边界框，并支持 `report.embed_images: true` 单文件内嵌。
- **单细胞与多组学纵深（M4）**：Harmony 批次校正（`X_pca_harmony` + `batch_integration_metrics.tsv`
  含 kNN 批次熵/iLISI 近似与 cluster 保持度 + `umap_batch_before_after.png`，缺 harmonypy 显式
  `skipped`）；配对 `edgeR` pseudobulk DE 已进入 `ultimate run` 主流水线并注册到
  `advanced_backend_execution.tsv`；CopyKAT 具备**三层闸**（显式开关 + raw integer count 门禁 +
  `thread_budget` 传 `--ncores`）；新增本地 GMT 富集 `enrichment_backend`（拒绝远程 URL，
  无 GMT 显式 `skipped`，不联网）；空间邻域统计优先真实 `squidpy.gr`（记录真实版本与
  `execution_mode=real_squidpy_gr`），缺失时降级并标注 `fallback_no_permutation_pvalue`。
- **开源上游与回归套件（M5）**：新增 `ultimate prepare-upstream --route salmon|starsolo`，生成
  `run_upstream.sbatch` / `expected_import_project.yaml` / `checksum_manifest.tsv` /
  `job_package_manifest.json` 四件产物（只生成、不自动提交），六类输入/索引问题明确 `blocked`；
  `envs/xielab.upstream.yml` 与 `slurm/xielab_setup_upstream_env.sbatch` 支持在
  `compute_pro` 上自建 fastp/salmon/STAR 工具链；`slurm/xielab_e2e_regression_suite.sbatch`
  串联 doctor → bulk → scRNA → 蛋白/生存 → validation-index/audit-production 并输出中文
  `xielab_e2e_report.md`。部署细节见 `docs/XIELAB_OPERATIONS.md`。
- **M6 集群端到端上游与全栈闭环验收（M6-P0 + M6-P1 + 全栈闭环 `PASS`）**：
  - P0：`expected_import_project.yaml` 与 `run_manifest.json` 公共 CLI 闭环及多样本独立校验、三元组 SHA-256 绑定与 4 类反例回归全部通过；
  - P1：在 `xielab compute_pro` 完成 Bulk Salmon（`213488` → `213490`，80 特征 × 4 样本）与 scRNA STARsolo（`213489` → `213491`，`SC_S1` 80×125 与 `SC_S2` 80×40）全链路实跑，并由 `ultimate check-upstream-acceptance` 输出 `status=pass`，结果记录于 `deliverables/m6/M6_ACCEPTANCE.json`；
  - **集群真环境 `pytest` 全量验证（`213751`，`node66`，耗时 `00:25:16`，退出码 `0:0`）**：`ultimate-core` + `ultimate-bio-r` **`629 passed, 25 skipped, 0 failed`**；`ultimate-scrna` + `pseudobulk-edger`（`SingleCellExperiment`/`edgeR`/`scanpy`/`anndata`/`h5py`）**`86 passed, 0 skipped, 0 failed`**。
  - **5 阶段公开基准 E2E 闭环实跑（`213750`，`node65`，耗时 `00:03:35`，退出码 `0:0`）**：在 `${ULTIMATE_RUNTIME_ROOT}/cache/public_data/` 就绪公开基准集（`rnaseq_airway` 17,108 基因×8、`h.all.v7.5.1.symbols.gmt`、`kang18_8vs8.h5ad` 29,065 细胞 + `Immune_All_Low.pkl`、`UbiLength` 蛋白组 1,784×6、`survival::lung` 228 例），运行 `slurm/xielab_e2e_regression_suite.sbatch` 产出 `validations/xielab_e2e_20261128T093447Z/xielab_e2e_report.md`：**`ready=17, skipped=0, blocked=0, failed=0`**（真 R `DESeq2` + 离线 R `fgsea`、`CellTypist` + `paired_edgeR`、真 R `limma::lmFit+eBayes (R)`、真 `survival`、`report.html`、`validation-index`、`audit-production` 全通）。
  - 闭环修复（已合入主线并复测通过）：`bulk.py` 修复蛋白组 `limma` 结果列名映射（`feature_id`/`log2FC` → `protein_id`/`log2_abundance_delta`）并将局部 GMT 富集移至形式化 DE 后端之后执行；新增 `scripts/R/enrichment_fgsea_backend.R` 并更新 `enrichment_backend.py` 支持无 `gseapy` 时离线调用 R `fgsea` 与识别 `DESeq2` `log2FoldChange`/`stat`；`config.py:load_samples` 支持回落读取已启用模块的 `samplesheet`；修正单测假 `Rscript` 在有 `ULTIMATE_ENV_ROOT` 时的环境隔离。
- **CopyKAT/inferCNV 真实执行与 Salmon `tximport` 全链路验收（2026-11，Slurm `213762` / `213765` / `213768`）**：
  - **`CopyKAT v1.2.5` + `inferCNV v1.22.0` 集群实跑（`213765`，`node68`，耗时 `00:04:46`，退出码 `0:0`）**：
    - `src/ultimate/env_router.py` 为 `tumor_sc` 优先路由 `ultimate-scrna-r`；`src/ultimate/tumor_sc_backend.py` 打通 `.h5ad` 稀疏/稠密矩阵与命名 `var.attrs["_index"]`/坐标读取并接入实跑 `inferCNV`（`scripts/R/tumor_cnv_infercnv.R`、`01_tools/validate_tumor_sc_nsclc.py`、`scrna.tumor.infercnv`）；同步修正 `spatial_backend.py` 在真实 `squidpy` 路径下的 `moran_i` 列映射。
    - `CopyKAT` 在公开 UMI 矩阵 `exp.rawdata`（302 细胞）经 `ultimate run` 实跑 `ready`（`229 aneuploid / 73 diploid`，`ncores=4`）；`inferCNV` 在 `oligodendroglioma` 整数化矩阵（184 细胞 / 9,197 基因）实跑 `ready` 并输出 `infercnv_heatmap.png`（参照组 `Microglia/Macrophage` 平均残差 `0.030` vs 恶性组 `0.089–0.123`，`ncores=4`）；`validate_tumor_sc_nsclc.py --approve-full-cnv-backend --run-copykat --run-infercnv --ncores 4` 双后端同时 `ready`；反例确认归一化浮点矩阵被 integer count gate 明确 `blocked`、未开开关明确 `skipped`。
  - **Salmon `tximport` 转录本→基因汇总与 `DESeqDataSetFromTximport` 实跑（`213762`，`node67`，耗时 `00:01:59`，退出码 `0:0`）**：
    - 新增 `scripts/R/salmon_tximport.R`、`src/ultimate/tximport_backend.py`、`ultimate tximport-salmon` CLI、`rnaseq_de_backend.py`/`.R` `--tximport-rds`（`DESeqDataSetFromTximport`）、`bulk.py` 对 `salmon_quant_dir`+GTF 的前置聚合及 `slurm/upstream_bulk_rnaseq_salmon.sbatch` 可选 `TX2GENE`/`GTF` 汇总；
    - 复用 `m6_p1` 真实 Salmon `quant.sf`（4 样本 × 80 特征）验证 `--quant-dir` 与 `--quant-files` 均产出 `counts_gene.tsv` 与 `tximport_object.rds`（`ready`）；多转录本人源测试集（300 转录本 → 160 基因）贯通 `ultimate run`（`tximport` → `DESeq2_tximport` → 本地 `fgsea`，50 个基因集 `ready`）。
  - **更新后集群真环境 `pytest` 复测通过（`213768`，`node68`，耗时 `00:17:45`，退出码 `0:0`）**：`ultimate-core` + `ultimate-bio-r` **`637 passed, 25 skipped, 0 failed`**；`ultimate-scrna` + `ultimate-scrna-r` **`118 passed, 1 skipped, 0 failed`**。

## 2026-12-01 内部订单演练与常态回归

- **Bulk 订单**：Slurm `213801`（`node69`，`00:01:04`，退出码 `0:0`）在
  `validations/order_rehearsal_20261201T111842Z_213801/` 完成。安装环境为
  `ultimate-core` 与 `ultimate-bio-r`，使用合成多转录本定量。已验证
  `counts_gene.tsv`、`tximport_object.rds`、`DESeq2_tximport` 和 R `fgsea`。
  待审批模板阻断生产运行，`validated_backend` 的 `delivery_allowed=false`。
  内部审批通过后 `delivery-check` 为 `ready`（61 项通过、0 项失败）。
  原始报告、客户包报告与 `rerun.sh report` 重建报告各验证了 8 张可解码的内嵌 PNG。
  `order-readiness` 生成 22 模块矩阵，RNA-seq 为 `order_ready_customer_rehearsed`。
- **肿瘤单细胞订单**：Slurm `213804`（`node71`，`00:05:50`，退出码 `0:0`）在
  `validations/order_rehearsal_20261201T112043Z_213804/` 完成。用 Slurm `213803` 从
  scMixology 公开培养细胞系构建 240 细胞 × 15,800 基因的计数输入。
  `validated_backend` 实跑两个 CNV 后端并保持 `delivery_allowed=false`。
  待审批模板阻断生产运行。内部审批后两个引擎均为 `ready`，
  输出 `infercnv_heatmap.png`，`delivery-check` 61 项通过、0 项失败。
  原始、客户包和重建报告各验证了 5 张可解码的内嵌 PNG。浮点反例对两个后端都返回
  `blocked`。`order-readiness` 生成 22 模块矩阵。
- **独立复现**：Slurm `213807`（`node68`，`00:02:55`，退出码 `0:0`）在
  `validations/order_repro_replay_213807/` 实际执行两单的 `rerun.sh full`。
  两份配置快照只调整运行标识、审批和输出位置。新输出两单均通过 `delivery-check`，
  并复核后端和内嵌图表。
- **常态 E2E**：Slurm `213802`（`node68`，`00:04:40`，退出码 `0:0`）生成
  `validations/xielab_e2e_20261201T111842Z/xielab_e2e_report.md`。
  `ready=19, skipped=0, blocked=0, failed=0`。第 3 阶段实际运行 CellTypist、
  Harmony 与配对 edgeR 回归。第 6 阶段验证 Salmon/tximport/DESeq2_tximport/fgsea。
  第 7 阶段使用合成矩阵实跑 CopyKAT 与 inferCNV，验证 `infercnv_heatmap.png`，
  并验证两个后端都拒绝非整数计数。单细胞与生存默认输入使用合成数据。
- **回归测试**：本地 Python 3.12 全量 `627 passed, 30 skipped, 0 failed`（`00:06:10`）。
  集群核心全量 Slurm `213805`（`node69`，`00:13:22`，退出码 `0:0`）为
  `639 passed, 25 skipped, 0 failed`。
  集群单细胞、肿瘤、空间及 tximport 套件 Slurm `213806`（`node70`，`00:04:33`，
  退出码 `0:0`）为 `129 passed, 1 skipped, 0 failed`。
- **旧环境排查**：本地与集群代码仓的 `src/`、`slurm/`、`01_tools/`、`docs/`、
  `tests/` 扫描零命中。集群历史验证脚本仍引用三个旧环境，按顺序分别命中
  8、2、28 个脚本文件。三个旧目录均保留，五套在用环境保留，未产生删除前后空间差值。

## 2026-12-02 单细胞通讯与活性离线验收

- Slurm `213808`（`node70`，`00:01:03`，退出码 `0:0`）写入
  `cache/public_data/priors/priors_manifest.json` 及 4 份先验。
  人/鼠 PROGENy 分别 6,463/6,398 行，各 14 个通路。人/鼠 CollecTRI 分别
  42,990/43,226 行，1,185/1,165 个 TF。各表 SHA-256 与清单一致。
- Slurm `213811` 将两批 10x 健康供者过滤计数合并为 7,472 × 54,872 的 H5AD，
  并保存上游校验和。Kang18 的患者输入与 `survival::lung` 患者队列排除在本次验收之外。
- Slurm `213815`（`node60`，`00:01:28`，退出码 `0:0`）以 `publication` 预设
  实跑 CellTypist、Harmony、LIANA 1.10.0 和 decoupler 2.2.0。用 25,535 个 QC 后基因
  得到 3,466 条 LIANA 候选、7 个符合阈值的通讯组、14 条 PROGENy 通路和 669 个
  CollecTRI TF。内部交付检查 61 通过、0 失败。原始和客户包各含 17 张可解码内嵌 PNG。
- Slurm `213816`（`node62`，`00:01:15`，退出码 `0:0`）用 scMixology 培养细胞系
  与 `communication` 预设得到 5,287 条候选、14 条通路和 637 个 TF。
  内部交付检查 61 通过、0 失败。两份报告各含 13 张可解码内嵌 PNG。
- Slurm `213817`（`node63`，`00:00:47`，退出码 `0:0`）核验远程先验明确阻断，
  本地先验缺失、无注释、每组 8 细胞的反例按预期跳过。
- 两笔订单均通过 `export-repro` 的先验 SHA-256 核对，并验证重跑脚本通过 Bash
  语法检查。专项产物位于 `validations/scrna_comm_activity_20261202T090135Z_{213815,213816}/`。
- Slurm `213821`（`node60`，`00:01:05`，退出码 `0:0`）在独立目录执行健康 PBMC 的
  `rerun.sh full`。完成交付检查后逐行比对，3,466 条互作排名、98 条通路分数和
  4,683 条 TF 分数均在 `rtol=1e-5, atol=1e-12` 下与原运行一致。

## 2026-12-05 单细胞离线后端复验

- 健康供者 PBMC `213822`（`node63`，`00:02:51`）和 scMixology `213823`
  （`node64`，`00:01:02`）均退出 `0:0`，内部交付检查各通过 61 项。
  各自的 LIANA、PROGENy 和 CollecTRI 结果表与 12 月 2 日逐字节一致，
  复现包先验 SHA-256 与运行状态表一致。两份客户包分别扫描 66 和 57 个文本文件，
  六类内部路径前缀均零命中。
- 反例 `213824`（`node65`，`00:01:11`，退出 `0:0`）确认远程先验被阻断，
  缺失的本地先验、无细胞类型注释、细胞不足和基因重叠不足均明确跳过。
- 新版 E2E `213825`（`node59`，`00:05:43`，退出 `0:0`）共
  `ready=19, skipped=0, blocked=0, failed=0`，报告位于
  `validations/xielab_e2e_20261205T125357Z/xielab_e2e_report.md`。
- 本地 Python 3.12 全量为 `632 passed, 33 skipped, 0 failed`（`00:08:49`）。
  集群核心全量 `213826`（`node60`，`00:20:09`）为
  `644 passed, 28 skipped, 0 failed`。集群单细胞、肿瘤、空间及 tximport 套件
  `213827`（`node62`，`00:06:33`）为 `135 passed, 1 skipped, 0 failed`。
  两个集群测试作业均退出 `0:0`。

## 2026-12-05 方向 3B 离线多组学验收

- 在 node70，作业 `213828`（`00:00:36`）缓存 2,688 spots × 18,078 genes 的成年小鼠脑
  Visium H&E。作业 `213829`（`00:02:20`）缓存健康供者 PBMC Multiome 的 2,711 个条形码、
  36,601 个 RNA 特征和 98,319 个 ATAC peaks，及 44,109,954 条原始片段。
  同作业生成 60,609 行 hg38 TSS 参考和 1,200 个条形码的配套回归子集。
- Spatial `213848`（`node62`，`00:00:55`）使用真实 Squidpy 图、Moran's I 和邻域富集。
  `Nrgn`、`Mbp`、`Camk2n1` 的 Moran's I 分别为 0.8754、0.8685、0.8676。
  报告和客户包各有 6 张内嵌 PNG，另有两份可解析 SVG。
- scATAC `213831`（`node60`，`00:01:25`）读取 17,259,719 条真实片段。
  中位细胞 FRiP 0.6984，NFR 48.76%，单核小体 35.09%，全库 TSS 富集 18.56。
  原报告和客户包各有 5 张内嵌 PNG。
- Multiome `213832`（`node62`，`00:01:00`）以稀疏矩阵测试 ±250 kb 内的 12,049 对，
  5,468 对达到 BH FDR < 0.05。首位为 `chr2:88838007-88838912` 和 `IGKC`，
  Pearson r 0.5064，BH FDR 1.97×10⁻¹⁷²。原报告和客户包各有 4 张内嵌 PNG。
- 三组正例各通过 61 项内部交付检查，87 个客户包文本文件扫描零内部路径命中。
  `export-repro` 的输入 SHA-256 与缓存清单一致。
- 反例 `213833`（`00:00:15`）核验远程 URL 阻断、缺少 fragments 与 TSS 的降级、
  无坐标的探索相关和无共同条形码的跳过。合成回落 `213843`（`00:01:51`）验证三个
  模块均可用 smoke 模式出报告，并保持交付门禁关闭。两作业退出 `0:0`。
- E2E `213849`（`node60`，`00:08:30`，退出 `0:0`）为
  `ready=22, skipped=0, blocked=0, failed=0`。第 8 阶段三项均使用真实公开缓存。
  报告位于 `validations/xielab_e2e_20261205T141249Z/xielab_e2e_report.md`。

- 本地全量 pytest 为 `642 passed, 35 skipped, 0 failed`（`00:08:14`）。
  集群核心全量 `213857`（`node59`，`00:19:03`）为 `654 passed, 30 skipped, 0 failed`。
  集群单细胞及多组学专项 `213858`（`node60`，`00:06:40`）为
  `190 passed, 2 skipped, 0 failed`。两个集群测试作业均退出 `0:0`。

## 下一推进点

- 多组学回归使用固定种子的合成数据，内部交付验收经过生产审批与 `delivery-check`。
- 备选深化方向为 CellChat/NicheNet 通讯专项和 clinical association/survival 模板。
- 真实或较重计算继续通过 Slurm 提交，不在登录节点运行。

## 方向 3A 离线临床预后

- `clinical_assoc` 支持样本 ID 对齐后的 Pearson、Spearman、Mann–Whitney、Welch 和 Kruskal–Wallis 检验。关联分析排除结局和样本标识，亚组 Cox 森林图提供交互项似然比检验。
- `single_gene` 的表达、共表达、GMT 富集和生存分析共用同一个显式目标。不存在的基因记录 `target_gene_not_found`，报告保留状态及原因。有效目标提供表达分组检验和 Pearson、Spearman 共表达与 BH FDR。
- `publicdb` 读取本地发现及外部队列。基因签名的中心、尺度、权重以及预测模型系数在发现队列冻结，外部 C-index 与 IPCW AUC 按冻结模型评估。各队列独立估计 HR。跨队列合并采用相同发现队列标准差下的单因素效应，同时报告固定效应、DerSimonian–Laird 随机效应与异质性。
- 连续、分组和协变量校正 Cox 使用 lifelines 或 R survival。分析报告包含 HR、95% CI、Schoenfeld 逐项及全局检验、KM 置信区间及在险人数，以及累计病例／动态对照的 IPCW ROC。最佳截断值带同队列搜索的乐观偏差提示和中位数参照。
- 预后验收基准由固定随机种子生成，包含三个彼此独立的 `synthetic_benchmark` 队列。离线路径门禁、生产审批、报告内嵌图、客户包清洗和输入 SHA-256 都纳入验收。

2026-12-07 XieLab 合成数据实跑记录

| 作业 | Slurm ID | 耗时 | 交付检查通过/失败 | 内嵌 PNG | 输入 SHA-256 |
| --- | ---: | --- | ---: | ---: | ---: |
| 临床关联 | 213870 | 00:01:46 | 61/0 | 12 | 5/5 |
| 单基因 | 213871 | 00:00:40 | 61/0 | 13 | 5/5 |
| 多队列 | 213872 | 00:03:05 | 61/0 | 15 | 9/9 |

生成机制设定表达每原始单位真值 HR 为 3.669，年龄每年为 1.046，晚分期为 1.699，治疗为 0.638。将已知风险分数的四组正态混合密度按事件概率与生存概率加权，再对累计病例和动态对照做一维积分，发现队列 12/30/54 月的总体真值 AUC 为 0.852/0.873/0.892，两外部队列分别为 0.849/0.869/0.887 和 0.847/0.866/0.883。

三个内部验收包的路径扫描均为 0 命中。发现队列校正 HR 为 4.114（每发现队列 SD，95% CI 3.637–4.655），C-index 为 0.800，12/30/54 月 IPCW AUC 为 0.868/0.887/0.883，全局 Schoenfeld p 为 0.0921。多队列随机效应 Meta-HR 为 3.269（95% CI 3.011–3.549），I² 为 38.65%。完整离线复跑复现了跨队列结果表。

反例作业 `213873` 于 `00:08:59` 完成。HTTP/对象存储远程输入被阻断，缺失基因、缺失结局、低事件和过小亚组均明确跳过。R fallback 产出多变量全局 Schoenfeld p 为 0.04772，常量及共线协变量的剔除原因已留档。无生产审批的交付检查保持阻断。

九阶段 E2E 作业 `213874` 于 `00:10:33` 完成，`ready=25, skipped=0, blocked=0, failed=0`。本地全量 pytest 为 `659 passed, 36 skipped, 0 failed`（`00:08:36`）。

集群全量 pytest 在 `ultimate-core` 作业 `213875` 为 `672 passed, 30 skipped, 0 failed`（Slurm `00:30:33`），在 `ultimate-scrna` 作业 `213876` 为 `702 passed, 6 skipped, 0 failed`（Slurm `00:32:10`）。M6 纳管源文件 SHA-256 校验为 11/11。


## 方向 3C 非转录组 Bulk 与共表达

- 蛋白组保留原始缺测，报告逐样本和逐蛋白缺失率、组内检出及丰度–缺失率 Spearman 诊断。
  归一化可选中位数、分位数或原尺度。limma 拟合保留观测，支持批次、协变量和配对
  `duplicateCorrelation`。启用 MinProb 或 KNN 时报告无填补对照、显著集重叠和填补依赖命中。
  `ppi_export.tsv` 来源于实测共丰度显著边，其分值为相关系数。
- 甲基化以观测 beta 计算组均值和 beta 差值，以保留缺测的 M 值拟合 limma。
  有效本地坐标支持 DMP 注释、按连续探针窗口合并的有符号 Stouffer DMR、区域分布及基因集富集。
  报告注明相邻探针自相关与基因探针覆盖密度对推断的影响。
- WGCNA 使用有符号共表达网络、1–20 候选软阈值、多性状关联和 BH FDR。
  逐基因表提供 kME、主性状 GS 和 Hub 排名，各非灰模块可与本地 GMT 做超几何富集。
- 运行报告记录实际算法、表图、状态和方法限制。复现包包含本地探针注释 SHA-256。
  运行和交付仍经过各自的生产审批与交付门禁。

| XieLab 合成验收 | Slurm ID | 耗时 | 交付检查通过/失败 | 内嵌 PNG | 输入 SHA-256 |
| --- | ---: | --- | ---: | ---: | ---: |
| 蛋白质组 | 213902 | 00:05:34 | 61/0 | 12 | 4/4 |
| 甲基化 | 213903 | 00:04:18 | 61/0 | 10 | 5/5 |
| WGCNA | 213904 | 00:00:31 | 61/0 | 9 | 4/4 |
| 反例和门禁 | 213905 | 00:00:50 | — | — | — |

- 蛋白质组原始缺测率 14.41%，丰度–缺测 Spearman ρ = −0.7663，P = 3.66 × 10⁻³²。
  MinProb 检出真值蛋白 26/28，检出的方向全部正确。与无填补模型相比，logFC r = 0.9509，
  显著交集 26，Jaccard = 0.9286。None、KNN、MinProb 的显著总数分别为 28、30、26，
  同种子 MinProb 重跑结果一致。
- 甲基化检出 24/24 个真值 DMP 和 4/4 个真值 DMR。四个区域的平均 Δβ 分别为
  +0.4494、+0.4450、−0.4598、−0.4609，方向与真值一致，全部通过区域 BH FDR 0.05 门槛。
  极小的区域 P 值在双精度表中下溢为 0。CpG 岛内检出 12 个高甲基化 DMP，
  Shore 与 Open sea 分别检出 8 和 4 个低甲基化 DMP。
- WGCNA 使用回退软阈值 6，识别 3 个非灰模块。真值 turquoise 模块与 `condition`
  的 r = 0.9851、FDR = 6.55 × 10⁻²⁷，与连续性状的 r = 0.9994、FDR = 1.84 × 10⁻⁵⁰。
  Top Hub 命中 `G000`、`G001`、`G002`，真值通路 FDR = 2.99 × 10⁻³⁵。
  `rerun.sh full` 复现四个核心结果表。
- 三个正例的 HTML 和客户包内部路径扫描均为 0 命中。反例验证了远程输入、非法 beta、
  缺注释、重复及样本数不足、共线批次和无审批状态。

九阶段 E2E 作业 `213906` 于 `00:10:28` 完成，`ready=27, skipped=0, blocked=0, failed=0`。
报告位于 `validations/xielab_e2e_nonrna_3c_candidate5/xielab_e2e_report.md`。
M6 纳管文件 SHA-256 校验 11/11 一致。

本地全量 pytest 按测试文件分四组执行，共收集 716 项，`684 passed, 32 skipped, 0 failed`。

集群全量 pytest 在 `ultimate-core` 作业 `213907`（`00:19:32`）为
`687 passed, 30 skipped, 0 failed`，在 `ultimate-scrna` 作业 `213908`
（`00:20:11`）为 `717 passed, 6 skipped, 0 failed`。离线门禁随后补测了原始矩阵和内联
样本路径。最终专项在本地 16 项通过，集群双环境专项作业 `213909`（`00:00:24`）
在每个环境各 16 项通过。
