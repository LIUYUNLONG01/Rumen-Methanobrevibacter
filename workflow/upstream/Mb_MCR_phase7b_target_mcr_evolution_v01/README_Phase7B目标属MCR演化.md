# Phase 7B：目标属MCR谱系演化与物种树映射

## Phase 7A结论

Phase 7A已经完整成功：

```text
398个最终代表完成GTDB-Tk identify + align
32个基因组存在原始重复contig ID
全部398个输入经统一编号后序列内容保持不变
ar53 user MSA：398条、4369 aa
Methanobacteriaceae：294条
Methanobrevibacter：146条
```

三棵物种树均完成1000次UFBoot和1000次SH-aLRT。

### 系统发育边界

- Methanobacteriaceae在398代表树上形成强支持单系群：SH-aLRT/UFBoot = 100/100；
- Methanobrevibacter在398代表树和294代表科背景树上均形成强支持单系群：100/100；
- 146代表目标树中只有531个简约信息位点，存在较多近零内部枝；因此适合解释属内大谱系与MCR状态分布，不宜过度解释所有菌株级细枝。

### 目标属MCR数据

```text
McrA蛋白                    242
McrA精确单倍型               69
McrABG严格位点              222
McrABG精确单倍型             84
MCRI-like McrA蛋白          209
MCRII/MrtA-like McrA蛋白     27
McrDG融合位点                 2
```

## Phase 7B内容

1. 从现有全数据比对中直接提取69个目标McrA单倍型和84个目标McrABG单倍型；
2. 不重新运行MAFFT或ClipKIT；
3. 构建目标属专用McrA69和分区McrABG84基因树；
4. 从Methanobacteriaceae科树的100/100属干分支提取并根定146代表物种树；
5. 将MCRI、MCRII/MrtA、双拷贝、McrDG融合和MCR缺失状态映射到物种树；
6. 审计GTDB species标签是否构成无根排他分支；
7. 统计相同MCR单倍型跨ANI簇和跨GTDB species的物种树扩散；
8. 对主MCRI-like McrA和McrABG计算基因距离—物种树距离Spearman/Mantel置换相关；
9. 使用Fitch简约法估计各MCR性状的最少状态变化次数；
10. 生成物种树和基因树的iTOL注释文件。

以上分析用于量化“基因树—物种树不一致”和谱系分布，但不直接把不一致等同于水平转移。明确的HGT结论仍需结合基因邻域、组成偏差和供体谱系证据。

## 安装

```bash
unzip Mb_MCR_phase7b_target_mcr_evolution_v01.zip
cd Mb_MCR_phase7b_target_mcr_evolution_v01

cp 68_prepare_target_mcr_evolution_v01.py \
   69_run_target_mcr_gene_trees_nohup_v01.sh \
   70_analyze_target_mcr_species_tree_v01.py \
   71_package_phase7b_results_v01.sh \
   72_run_phase7b_target_mcr_evolution_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/68_prepare_target_mcr_evolution_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/69_run_target_mcr_gene_trees_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/70_analyze_target_mcr_species_tree_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/71_package_phase7b_results_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/72_run_phase7b_target_mcr_evolution_nohup_v01.sh
```

## 后台运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/72_run_phase7b_target_mcr_evolution_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  999 \
  > 99_logs/72_run_phase7b_target_mcr_evolution_nohup_v01.log 2>&1 &

echo $! > 99_logs/72_run_phase7b_target_mcr_evolution_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/72_run_phase7b_target_mcr_evolution_nohup_v01.log
```

## 主要输出

```text
10_target_mcr_evolution/
├── 01_inputs/
│   ├── Methanobrevibacter_McrA69_aligned_v01.faa
│   ├── Methanobrevibacter_McrABG84_aligned_v01.faa
│   ├── Methanobrevibacter_McrABG84_partitions_v01.nex
│   ├── Methanobrevibacter146_cluster_MCR_states_v01.tsv
│   ├── Methanobrevibacter_McrA69_haplotype_summary_v01.tsv
│   ├── Methanobrevibacter_McrABG84_haplotype_summary_v01.tsv
│   └── Methanobrevibacter146_rooted_from_family_stem_v01.treefile
├── 02_gene_trees/
│   ├── McrA69/
│   └── McrABG84/
├── 03_audit/
│   ├── species_tree_support_summary_v01.tsv
│   ├── GTDB_species_unrooted_clade_audit_v01.tsv
│   ├── target_species_and_gene_tree_support_v01.tsv
│   ├── target_MCRI_MCRII_lineage_separation_v01.tsv
│   ├── McrA69_haplotype_species_tree_dispersion_v01.tsv
│   ├── McrABG84_haplotype_species_tree_dispersion_v01.tsv
│   ├── MCR_species_tree_distance_concordance_v01.tsv
│   ├── MCR_trait_Fitch_parsimony_v01.tsv
│   └── phase7b_target_MCR_evolution_QA_summary_v01.tsv
└── 04_itol/
```

最终结果包：

```text
00_docs/Mb_MCR_phase7b_target_mcr_evolution_<timestamp>.tar.gz
```
