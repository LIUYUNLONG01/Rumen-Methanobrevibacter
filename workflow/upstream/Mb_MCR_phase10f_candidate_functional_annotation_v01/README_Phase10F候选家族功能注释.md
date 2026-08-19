# Phase 10F：候选家族功能注释

## Phase 10E的决定性发现

全部388个候选家族中：

```text
DIRECT_MCR_FAMILY_CONTROL                 3
REPEATED_MCRII_NEIGHBORHOOD_LINKED        1
DISTAL_OR_LINEAGE_ASSOCIATED             20
C452A_DISTAL_PATTERN                     34
FUSION_LINEAGE_PATTERN                  330
```

唯一同时具备统计关联和跨谱系反复物理连锁的非MCR家族为：

```text
OG0002535
```

其特征为：

```text
Tier 1
MCRII present vs MCRI-only
dual vs MCRI-only
8/8 MCRII-positive ANI clusters位于MCRII位点5 kb内
跨6个GTDB species
中位距离约1,262 bp
0个MCRI-only簇
在两个mcrDG融合簇中均存在
不出现在三个C452A簇中
```

OG0002535代表蛋白约121 aa，富含半胱氨酸并具有多个紧密Cys pair motif。不能仅凭序列外观将其命名为金属结合蛋白，必须经过KOfam、Pfam和Reviewed Swiss-Prot注释。

## 三路注释

### KOfam

使用固定数据库归档：

```text
2026-05-01
```

只把通过KO专属score threshold的结果视为高置信KO。

### Pfam

使用当前Pfam-A HMM，`hmmscan --cut_ga`，以Pfam gathering threshold筛选结构域。

### UniProtKB/Swiss-Prot

使用Reviewed Swiss-Prot数据库进行DIAMOND搜索。该结果用于人工同源证据，而不是替代KO或domain证据。

## 为什么同时注释388个代表

数据库下载和建库完成后，388条短序列的实际搜索成本很低。结果仍按优先级分层解释：

```text
P0  3个MCR controls
P1  12个Tier-1
P2  9个Tier-2 nominal
P3  34个C452A patterns
P4  330个fusion lineage patterns
```

正文优先关注P0–P2和OG0002535。

## 安装

```bash
unzip Mb_MCR_phase10f_candidate_functional_annotation_v01.zip
cd Mb_MCR_phase10f_candidate_functional_annotation_v01

cp 143_create_mb_mcr_annotation_env_nohup_v01.sh \
   144_check_mb_mcr_annotation_env_v01.sh \
   145_setup_candidate_annotation_databases_nohup_v01.sh \
   146_run_phase10f_candidate_annotation_nohup_v01.sh \
   147_parse_phase10f_candidate_annotations_v01.py \
   148_package_phase10f_candidate_annotation_v01.sh \
   environment_mb_mcr_annotation_v01.yml \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/143_create_mb_mcr_annotation_env_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/144_check_mb_mcr_annotation_env_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/145_setup_candidate_annotation_databases_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/146_run_phase10f_candidate_annotation_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/147_parse_phase10f_candidate_annotations_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/148_package_phase10f_candidate_annotation_v01.sh
```

## 1. 创建独立注释环境

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/143_create_mb_mcr_annotation_env_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/conda \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  > 99_logs/143_create_mb_mcr_annotation_env_v01.log 2>&1 &

echo $! > \
  99_logs/143_create_mb_mcr_annotation_env_v01.pid
```

检查：

```bash
tail -f \
  99_logs/143_create_mb_mcr_annotation_env_v01.log
```

## 2. 后台下载和构建数据库

预计需要约10–15 GB可用磁盘空间。

```bash
nohup bash 90_scripts/145_setup_candidate_annotation_databases_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_annotation_v01 \
  8 \
  > 99_logs/145_setup_candidate_annotation_databases_v01.log 2>&1 &

echo $! > \
  99_logs/145_setup_candidate_annotation_databases_v01.pid
```

查看：

```bash
tail -f \
  99_logs/145_setup_candidate_annotation_databases_v01.log
```

完成标志：

```text
<HOST_PATH_REDACTED>/mb_mcr_annotation_v01
DATABASES_READY_v01
```

## 3. 运行候选注释

```bash
nohup bash 90_scripts/146_run_phase10f_candidate_annotation_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_annotation_v01 \
  8 \
  > 99_logs/146_run_phase10f_candidate_annotation_v01.log 2>&1 &

echo $! > \
  99_logs/146_run_phase10f_candidate_annotation_v01.pid
```

查看：

```bash
tail -f \
  99_logs/146_run_phase10f_candidate_annotation_v01.log
```

## 输出

```text
20_rumen_pangenome/08_candidate_functional_annotation/
├── 00_environment/
├── 00_tmp/
├── 01_raw/
│   ├── kofam_detail_v01.tsv
│   ├── pfam_domtblout_v01.tsv
│   └── swissprot_hits_v01.tsv
└── 02_parsed/
    ├── candidate_family_integrated_annotations_v01.tsv
    ├── formal_candidate_integrated_annotations_v01.tsv
    ├── candidate_KOfam_all_hits_v01.tsv
    ├── candidate_Pfam_all_domains_v01.tsv
    ├── candidate_SwissProt_all_hits_v01.tsv
    ├── OG0002535_integrated_annotation_v01.tsv
    ├── OG0002535_MCRII_neighborhood_instances_v01.tsv
    ├── annotation_confidence_counts_v01.tsv
    └── phase10f_candidate_annotation_QA_v01.tsv
```

## 后续决策

Phase 10F之后：

1. 若OG0002535获得明确KO/Pfam/Swiss-Prot支持，直接进入家族基因树、结构预测和MCRII邻域保守性图；
2. 若仅有Pfam metal-binding或zinc-ribbon类domain，保守命名为domain-containing MCRII-linked protein；
3. 若三路均无显著注释，命名为conserved cysteine-rich MCRII-associated protein，并开展AlphaFold/ColabFold结构预测和结构同源搜索；
4. 其余20个formal候选根据注释结果区分能量代谢模块和纯谱系背景。
