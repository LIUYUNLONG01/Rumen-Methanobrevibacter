# Phase 6A：统一质量评估与质量感知代表基因组

## Phase 5C最终判断

### McrABG系统发育

- 464个严格McrABG位点；
- 170个完全一致的McrABG位点单倍型；
- McrA、McrB、McrG修剪后拼接长度为1302 aa；
- 最优模型为`LG+F+I+R4`；
- IQ-TREE完成1000次UFBoot和1000次SH-aLRT；
- 无根树存在4个可精确区分培养株MCRII与MCRI锚点的边分割；
- 最优精确分割包括全部3个MCRII锚点、排除全部4个MCRI锚点；
- 节点支持率为SH-aLRT 98.3、UFBoot 98。

因此可将该分支升级为：

```text
reference-anchored MCRII/MrtA-like lineage
```

该分支包含：

- 46个McrABG单倍型；
- 121个严格McrABG位点；
- 117个普通MCRII样BDGA位点；
- 2个McrD–McrG融合位点；
- 2个CORE_ABG位点。

仍有29个位点结构—最近锚点不一致记录，需要在统一分类后解释。

### ANI去冗余

代表中心法在99% ANI、50% AF下得到：

- 398个簇；
- 243个单基因组簇；
- 最大簇61个基因组；
- 每个成员与簇中心的ANI均≥99%；
- 每个成员与簇中心的AF均≥50%；
- 19个旧单连通簇被拆分。

398个中心目前尚未按统一质量选择，因此仍为暂定代表。

## Phase 6A目标

1. 使用CheckM2统一评价1119个基因组；
2. 使用已预测且protein ID唯一的1119个FAA文件，避免重复contig ID问题；
3. 计算统一assembly统计；
4. 分析MCR恢复率与基因组完整度的关系；
5. 在每个ANI簇的所有有效中心中，选择质量最高的最终代表；
6. 生成下一阶段GTDB-Tk输入目录。

CheckM2的HQ/MQ仅作为本研究分析层级：

```text
HQ_ANALYSIS_90_5: completeness ≥90%, contamination ≤5%
MQ_ANALYSIS_70_10: completeness ≥70%, contamination ≤10%
```

不直接称为正式MIMAG HQ/MQ。

## 安装

```bash
unzip Mb_MCR_phase6a_quality_representatives_v01.zip
cd Mb_MCR_phase6a_quality_representatives_v01

cp environment_mcr_quality.yml \
   47_create_mcr_quality_environment.sh \
   48_prepare_checkm2_database.sh \
   49_run_checkm2_proteins_nohup.sh \
   50_merge_quality_assembly_mcr.py \
   51_select_quality_aware_representatives.py \
   52_package_phase6a_results.sh \
   53_run_phase6a_postcheckm2_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/47_create_mcr_quality_environment.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/48_prepare_checkm2_database.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/49_run_checkm2_proteins_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/52_package_phase6a_results.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/53_run_phase6a_postcheckm2_nohup.sh
```

## 1. 后台创建环境

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/47_create_mcr_quality_environment.sh \
  <HOST_PATH_REDACTED>/conda \
  <HOST_PATH_REDACTED>/mb_mcr_quality \
  > 99_logs/47_create_mcr_quality_environment.log 2>&1 &

echo $! > 99_logs/47_create_mcr_quality_environment.pid
```

## 2. 后台准备CheckM2数据库

如服务器已有CheckM2数据库，可将第二个参数改为现有数据库目录。

```bash
nohup bash 90_scripts/48_prepare_checkm2_database.sh \
  <HOST_PATH_REDACTED>/mb_mcr_quality \
  ~/liuyunlong/databases/checkm2_v1.1.0 \
  > 99_logs/48_prepare_checkm2_database.log 2>&1 &

echo $! > 99_logs/48_prepare_checkm2_database.pid
```

查看：

```bash
tail -f 99_logs/48_prepare_checkm2_database.log
```

## 3. 后台运行CheckM2

建议16线程：

```bash
nohup bash 90_scripts/49_run_checkm2_proteins_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_quality \
  ~/liuyunlong/databases/checkm2_v1.1.0 \
  16 \
  normal \
  > 99_logs/49_run_checkm2_proteins_nohup.log 2>&1 &

echo $! > 99_logs/49_run_checkm2_proteins_nohup.pid
```

内存不足时将最后一个参数改为：

```text
lowmem
```

查看：

```bash
tail -f 99_logs/49_run_checkm2_proteins_nohup.log
```

完成标准：

```text
08_quality_taxonomy/01_checkm2_all1119/quality_report.tsv
```

包含1119行数据。

## 4. 后台整合质量并重选代表

```bash
nohup bash 90_scripts/53_run_phase6a_postcheckm2_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_quality \
  > 99_logs/53_run_phase6a_postcheckm2_nohup.log 2>&1 &

echo $! > 99_logs/53_run_phase6a_postcheckm2_nohup.pid
```

查看：

```bash
tail -f 99_logs/53_run_phase6a_postcheckm2_nohup.log
```

## 主要输出

```text
08_quality_taxonomy/
├── 01_checkm2_all1119/
│   └── quality_report.tsv
├── 02_quality_master/
│   ├── genome_quality_MCR_master_v01.tsv
│   ├── quality_tier_counts_v01.tsv
│   ├── mcr_status_by_quality_tier_v01.tsv
│   ├── MCR_recovery_by_completeness_bin_v01.tsv
│   ├── NO_MCR_HIT_genomes_with_quality_v01.tsv
│   └── quality_MCR_QA_summary_v01.tsv
└── 03_final_representatives/
    ├── ANI99_AF50_final_representatives_v01.tsv
    ├── ANI99_AF50_final_cluster_members_v01.tsv
    ├── ANI99_AF50_final_representative_QA_v01.tsv
    ├── GTDB_input_manifest_v01.tsv
    ├── final_representative_selection_summary_v01.tsv
    └── ANI99_AF50_quality_aware_genomes/
```

最终结果：

```text
00_docs/Mb_MCR_phase6a_quality_representatives_<timestamp>.tar.gz
```

Phase 6A完成后再对质量感知的398个最终代表运行GTDB-Tk，并建立基因组物种树。
