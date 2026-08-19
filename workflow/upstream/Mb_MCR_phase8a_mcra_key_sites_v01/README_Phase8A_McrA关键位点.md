# Phase 8A：McrA活性位点/PTM关键残基变异

## Phase 7B结论

目标属系统发育与MCR基因树显示：

- MCRI与MCRII/MrtA样序列在McrA69和McrABG84树上均形成100/100支持的精确无根分割；
- MCRI基因距离与物种树距离相关系数约0.79，说明整体以垂直继承为主；
- 17个ANI簇含MCRII/MrtA样McrA；
- 2个ANI簇含mcrD–mcrG融合；
- 属内物种树分辨率有限，因此不能仅凭Fitch变化次数直接宣称大规模水平转移。

## 本阶段目的

回到项目题目中的“MCR关键位点变异”，对McrA活性位点附近的PTM母体残基进行参考结构锚定分析。

参考结构：

```text
PDB 1MRO
Methanothermobacter marburgensis MCR
McrA chain A/D
1.16 Å
```

参考PTM位点：

```text
MHS257  1-N-methylhistidine
AGM271  5-(S)-methylarginine
MGN400  2-(S)-methylglutamine
GL3 445 thioglycine
DYA450  didehydroaspartate
SMC452  S-methylcysteine
```

PDB授权编号与RCSB FASTA序列索引相差1，因此脚本显式保存两套编号，并通过M. olleyae培养株MCRI序列`MCRA_HAP0112`映射到当前569 aa比对。

## 主要分析

1. 69个目标McrA单倍型的逐位点熵；
2. 49个MCRI与14个MCRII/MrtA样单倍型的固定差异；
3. ≥90%频率的谱系诊断位点；
4. 六个PTM母体残基的保守性；
5. PTM位点±10个比对列的谱系变异；
6. 242条McrA蛋白的PTM替换追踪；
7. MCRII、双拷贝、mcrDG融合和PTM变异簇的实验优先级。

## 安装

```bash
unzip Mb_MCR_phase8a_mcra_key_sites_v01.zip
cd Mb_MCR_phase8a_mcra_key_sites_v01

cp 1MRO_McrA_reference_v01.fasta \
   McrA_reference_PTM_sites_v01.tsv \
   73_analyze_McrA_key_sites_v01.py \
   74_run_phase8a_McrA_key_sites_nohup_v01.sh \
   75_package_phase8a_McrA_key_sites_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/73_analyze_McrA_key_sites_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/74_run_phase8a_McrA_key_sites_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/75_package_phase8a_McrA_key_sites_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/74_run_phase8a_McrA_key_sites_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  > 99_logs/74_run_phase8a_McrA_key_sites_nohup_v01.log 2>&1 &

echo $! > 99_logs/74_run_phase8a_McrA_key_sites_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/74_run_phase8a_McrA_key_sites_nohup_v01.log
```

## 预期关键结果

当前数据预检显示：

- MHS257、AGM271、MGN400、GL3 445和DYA450的母体残基在69个单倍型中完全保守；
- SMC452的Cys母体残基在66/69个单倍型中保守；
- 3个单倍型发生Cys→Ala：
  - `MCRA_HAP0021`
  - `MCRA_HAP0025`
  - `MCRA_HAP0054`
- 这3个均属于MCRII/MrtA样谱系；
- MCRI与MCRII之间存在67个完全固定的氨基酸差异。

上述结果需由正式脚本再次完成蛋白级和ANI簇级追踪后再用于正文。

## 输出

```text
11_mcra_key_sites/
├── 01_tables/
│   ├── McrA_reference_PTM_site_mapping_v01.tsv
│   ├── McrA69_alignment_column_statistics_v01.tsv
│   ├── McrA69_MCRI_MCRII_fixed_differences_v01.tsv
│   ├── McrA69_MCRI_MCRII_diagnostic_sites_v01.tsv
│   ├── McrA69_PTM_site_conservation_v01.tsv
│   ├── McrA69_PTM_site_variant_haplotypes_v01.tsv
│   ├── McrA242_PTM_variant_proteins_v01.tsv
│   ├── McrA69_PTM_neighborhood_variation_v01.tsv
│   ├── McrA_candidate_functional_variants_ranked_v01.tsv
│   ├── Methanobrevibacter_experimental_priority_clusters_v01.tsv
│   └── phase8a_McrA_key_site_QA_summary_v01.tsv
├── 02_figures/
└── 03_itol/
```

最终包：

```text
00_docs/Mb_MCR_phase8a_McrA_key_sites_<timestamp>.tar.gz
```
