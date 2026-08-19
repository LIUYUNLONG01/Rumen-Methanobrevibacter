# Phase 10A：瘤胃Methanobrevibacter泛基因组队列冻结

## 本阶段为什么不能省略

当前447个目标基因组包括：

```text
HQ       61
MQ      202
Below-MQ 184
```

如果直接把447个MAG投入普通core/accessory统计，会同时受到：

- 低完整度造成的假缺失；
- 256个同一GTDB species基因组造成的过度加权；
- 59个基因组大ANI簇造成的菌株冗余；
- 普通基因组代表遗漏MCR位点；
- genome representative与MCR-context representative混用

的影响。

因此先冻结五套角色不同、但共享同一个orthogroup体系的队列。

## 五个队列

### R447_ALL_TARGET

全部447个GTDB确认的Methanobrevibacter。

用途：

- 后续只运行一次Orthofinder；
- 建立唯一、统一的orthogroup编号体系；
- 全数据敏感性分析。

不能直接用它定义严格core genome。

### R263_HQMQ

61 HQ + 202 MQ，共263个基因组。

用途：

- 主要基因频率分析；
- MCR状态关联分析；
- completeness影响较小的主结果。

下游仍需控制ANI簇、系统发育和来源不平衡。

### R146_CLUSTER_REP

每个ANI99/AF50簇一个最佳质量genome representative。

用途：

- cluster-balanced pangenome；
- 物种树与基因模块展示；
- 避免大簇被重复计数。

### R78_CLUSTER_REP_HQMQ

146个代表中的21 HQ + 57 MQ。

用途：

- 严格core的敏感性分析；
- 检查Below-MQ代表造成的基因缺失。

### R146_MCR_CONTEXT_REP

每个ANI簇一个MCR-context representative。

用途：

- MCR位点邻域；
- MCR相关功能模块；
- MCRI/MCRII、融合、C452A机制分析。

不能替代R146_CLUSTER_REP做普通泛基因组频率统计。

## 安装

```bash
unzip Mb_MCR_phase10a_rumen_pangenome_cohort_prep_v01.zip
cd Mb_MCR_phase10a_rumen_pangenome_cohort_prep_v01

cp 124_prepare_rumen_pangenome_cohorts_v01.py \
   125_run_phase10a_cohort_prep_nohup_v01.sh \
   126_create_mb_mcr_pangenome_env_nohup_v01.sh \
   127_check_mb_mcr_pangenome_env_v01.sh \
   128_package_phase10a_rumen_pangenome_cohorts_v01.sh \
   environment_mb_mcr_pangenome_v01.yml \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/124_prepare_rumen_pangenome_cohorts_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/125_run_phase10a_cohort_prep_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/126_create_mb_mcr_pangenome_env_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/127_check_mb_mcr_pangenome_env_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/128_package_phase10a_rumen_pangenome_cohorts_v01.sh
```

## 运行Phase 10A

该步骤读取现有Pro\-digal FAA/GFF/genes，不重复预测蛋白。

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/125_run_phase10a_cohort_prep_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  8 \
  symlink \
  > 99_logs/125_run_phase10a_cohort_prep_v01.log 2>&1 &

echo $! > \
  99_logs/125_run_phase10a_cohort_prep_v01.pid
```

查看：

```bash
tail -f \
  99_logs/125_run_phase10a_cohort_prep_v01.log
```

## 预期核心QA

```text
target_genomes: 447
target_ANI99_clusters: 146

target_HQ_genomes: 61
target_MQ_genomes: 202
target_BELOW_MQ_genomes: 184

R447_ALL_TARGET_genomes: 447
R263_HQMQ_genomes: 263
R146_CLUSTER_REP_genomes: 146
R78_CLUSTER_REP_HQMQ_genomes: 78
R146_MCR_CONTEXT_REP_genomes: 146

genome_rep_context_rep_identical_clusters: 119
genome_rep_context_rep_different_clusters: 27

audited_genomes: 447
genomes_with_protein_gene_count_mismatch: 0
genomes_with_protein_gff_count_mismatch: 0
within_genome_duplicate_protein_ids: 0
within_genome_duplicate_gene_ids: 0
global_duplicate_protein_ids: 0
invalid_protein_sequences: 0
```

`proteins_lt50aa`可以大于0，属于描述性QA，不作为失败条件。

## 输出结构

```text
20_rumen_pangenome/
├── 00_manifest/
│   ├── rumen447_master_manifest_v01.tsv
│   ├── cohort_membership_matrix_v01.tsv
│   ├── pangenome_cohort_registry_v01.tsv
│   ├── pangenome_analysis_design_v01.md
│   └── 各队列manifest
├── 01_cohorts/
│   ├── R447_ALL_TARGET/
│   ├── R263_HQMQ/
│   ├── R146_CLUSTER_REP/
│   ├── R78_CLUSTER_REP_HQMQ/
│   └── R146_MCR_CONTEXT_REP/
└── 02_audit/
```

每个队列目录内包括指向现有文件的软链接：

```text
proteomes/
genes/
gff/
genomes/
```

不会复制大文件。

## 泛基因组环境

Phase 10A通过后再安装，避免先耗时配置环境后才发现输入问题。

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01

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

## 后续顺序

Phase 10A通过后：

```text
Phase 10B  全447基因组统一orthogroup推断
Phase 10C  质量感知的core/shell/cloud与开放性
Phase 10D  系统发育控制的MCR状态关联
Phase 10E  MCR邻域、功能模块及共演化网络
Phase 10F  结构代表筛选
```

不要在五个队列中分别运行Orthofinder。后续只在`R447_ALL_TARGET`上定义一次orthogroup体系，再从同一矩阵提取其他队列。
