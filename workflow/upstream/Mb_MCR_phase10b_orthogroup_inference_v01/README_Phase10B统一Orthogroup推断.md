# Phase 10B：447个瘤胃Methanobrevibacter统一orthogroup推断

## Phase 10A已经确认

```text
447 target genomes
146 ANI99/AF50 clusters
701,799 valid proteins
27,574 proteins shorter than 50 aa
0 duplicate protein IDs
0 FAA/GFF/genes count mismatches
```

五套队列及输入文件均通过。

## 为什么只运行一次OrthoFinder

五套队列不能独立运行orthogroup聚类，否则会得到互不兼容的家族编号。Phase 10B只在：

```text
R447_ALL_TARGET
```

上定义一次家族宇宙，再从同一矩阵提取：

```text
R263_HQMQ
R146_CLUSTER_REP
R78_CLUSTER_REP_HQMQ
R146_MCR_CONTEXT_REP
```

并额外构建：

```text
R146 all-member cluster-collapsed matrix
R85 HQ/MQ cluster-collapsed matrix
```

其中R85表示85个ANI簇至少含一个HQ/MQ基因组，比仅使用78个HQ/MQ genome representatives更充分。

## 短蛋白处理

27,574条<50 aa蛋白占全部蛋白的3.93%。

主分析不预先删除它们，原因是直接删除会同时丢失真实的古菌小蛋白。脚本会：

1. 保留全部有效蛋白；
2. 建立短蛋白单独注册表；
3. 在后续Phase 10C中标记短蛋白主导、无注释的家族；
4. 对核心结论进行排除短蛋白家族的敏感性分析。

## OrthoFinder模式

使用：

```text
OrthoFinder 2.5.5
DIAMOND
MCL inflation 1.5
-og：只运行至orthogroup推断
-X：保留全局唯一蛋白ID
```

不在本阶段推断全部基因树。关键MCR关联家族将在后续单独构建基因树。

## 安装

```bash
unzip Mb_MCR_phase10b_orthogroup_inference_v01.zip
cd Mb_MCR_phase10b_orthogroup_inference_v01

cp 129_prepare_orthofinder_R447_input_v01.py \
   130_run_phase10b_orthofinder_nohup_v01.sh \
   131_summarize_orthofinder_R447_v01.py \
   132_package_phase10b_orthogroups_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/129_prepare_orthofinder_R447_input_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/130_run_phase10b_orthofinder_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/131_summarize_orthofinder_R447_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/132_package_phase10b_orthogroups_v01.sh
```

## 先确保泛基因组环境存在

Phase 10A包已提供环境安装脚本。尚未创建时运行：

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/126_create_mb_mcr_pangenome_env_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/conda \
  <HOST_PATH_REDACTED>/mb_mcr_pangenome \
  > 99_logs/126_create_mb_mcr_pangenome_env_v01.log 2>&1 &

echo $! > \
  99_logs/126_create_mb_mcr_pangenome_env_v01.pid
```

检查：

```bash
bash 90_scripts/127_check_mb_mcr_pangenome_env_v01.sh \
  <HOST_PATH_REDACTED>/mb_mcr_pangenome
```

## nohup运行Phase 10B

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/130_run_phase10b_orthofinder_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  <HOST_PATH_REDACTED>/mb_mcr_pangenome \
  16 \
  4 \
  diamond \
  > 99_logs/130_run_phase10b_orthofinder_v01.log 2>&1 &

echo $! > \
  99_logs/130_run_phase10b_orthofinder_v01.pid
```

查看：

```bash
tail -f \
  99_logs/130_run_phase10b_orthofinder_v01.log
```

OrthoFinder详细进度也在同一个nohup日志中。

## 线程设计

```text
16 DIAMOND search threads
4 OrthoFinder internal analysis threads
```

`-a`对应RAM需求较高的内部步骤，因此不应与`-t`设置成相同值。内存不足时优先将`-a`降为2，而不是降低DIAMOND线程。

## 预期输入QA

```text
input_proteomes: 447
input_ANI99_clusters: 146
input_proteins: 701799
proteins_lt50aa: 27574
proteins_lt50aa_fraction: 0.03929045
within_proteome_duplicate_IDs: 0
staged_FAA_files: 447
short_proteins_retained: True
minimum_length_filter_applied: False
```

## 核心输出

```text
20_rumen_pangenome/04_orthogroups/
├── 00_input_QA/
├── 01_orthofinder_run/
│   └── R447_OG_v01/
├── 01_orthofinder_key_outputs/
├── 02_family_matrices/
│   ├── R447_family_gene_count_matrix_v01.tsv.gz
│   ├── R447_family_presence_absence_matrix_v01.tsv.gz
│   ├── R263_HQMQ_*.tsv.gz
│   ├── R146_CLUSTER_REP_*.tsv.gz
│   ├── R78_CLUSTER_REP_HQMQ_*.tsv.gz
│   ├── R146_MCR_CONTEXT_REP_*.tsv.gz
│   ├── R146_all_member_cluster_collapsed_presence_v01.tsv.gz
│   ├── R85_HQMQ_cluster_collapsed_presence_v01.tsv.gz
│   └── protein_to_family_map_v01.tsv.gz
└── 03_summary/
    ├── orthogroup_family_summary_v01.tsv.gz
    ├── per_genome_orthogroup_assignment_v01.tsv
    ├── descriptive_family_class_counts_by_cohort_v01.tsv
    ├── phase10b_orthogroup_QA_v01.tsv
    └── phase10b_expected_checks_v01.tsv
```

## 关键QA逻辑

最终必须满足：

```text
orthofinder_species_columns = 447
represented_proteins = 701799
duplicate_protein_family_assignments = 0
all_member_ANI_clusters = 146
ANI_clusters_with_HQMQ_member = 85
```

`complete_family_universe`包括：

```text
OrthoFinder assigned orthogroups
+
每个未分配蛋白对应的singleton family
```

不能忽略`Orthogroups_UnassignedGenes.tsv`，否则会低估cloud genome。

## 下一阶段

Phase 10B完成后进入：

```text
Phase 10C
质量感知的core / soft-core / shell / cloud
pangenome openness
基因组完整度校正
短蛋白敏感性分析
species和ANI-cluster采样平衡
```
