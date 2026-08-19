# Phase 5C：稳健ANI去冗余与McrABG拼接树

## Phase 5B结果结论

候选MrtA样参考分支：

- 39个McrA单倍型；
- 136条蛋白/136个基因组；
- SH-aLRT 73.8；
- UFBoot 79；
- 无培养株MCRI锚点混入；
- 但有28条MCRII样位点落在参考分支之外。

因此仍只能称为`provisional MrtA-like reference clade`。

## 当前ANI聚类存在的问题

旧方法按阈值边构建单连通分量：

- 99% ANI、50% AF得到293个簇；
- 30个簇不是全连接簇；
- 最大簇含219个基因组；
- 最大簇内存在ANI/AF为0的基因组对；
- 30个非全连接簇共涉及690个基因组。

这属于单链传递效应，不能把293直接解释为最终非冗余基因组数。

## Phase 5C的两项校正

### 1. 代表基因组中心化ANI聚类

每个成员必须同时满足：

```text
ANI(member, representative) >= 99%
AF(member, representative)  >= 50%
```

算法优先选择当前未分配基因组中覆盖邻居最多的候选作为中心，再以培养株、GCA记录、MCR完整性和McrA拷贝作为并列优先级。

结果仍标记为`provisional`，最终代表选择需加入统一完整度和污染度。

### 2. McrA–McrB–McrG拼接树

- 只保留含单拷贝严格McrA/McrB/McrG的位点；
- McrD–McrG融合位点提取McrG结构域；
- 三个亚基分别MAFFT和ClipKIT；
- 进行分区拼接；
- IQ-TREE使用`MFP+MERGE`、1000次UFBoot和1000次SH-aLRT；
- 与McrA单基因树直接比较。

## 安装

```bash
unzip Mb_MCR_phase5c_robust_derep_mcrabg_v01.zip
cd Mb_MCR_phase5c_robust_derep_mcrabg_v01

cp 40_build_representative_centered_ani_clusters.py \
   41_prepare_mcrabg_locus_haplotypes.py \
   42_concatenate_mcrabg_alignments.py \
   43_run_mcrabg_phylogeny_nohup.sh \
   44_annotate_mcrabg_reference_clades.py \
   45_package_phase5c_results.sh \
   46_run_phase5c_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/43_run_mcrabg_phylogeny_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/45_package_phase5c_results.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/46_run_phase5c_nohup.sh
```

## 后台运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/46_run_phase5c_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_ani \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  > 99_logs/46_run_phase5c_nohup.log 2>&1 &

echo $! > 99_logs/46_run_phase5c_nohup.pid
```

## 查看日志

```bash
tail -f 99_logs/46_run_phase5c_nohup.log
```

IQ-TREE开始后：

```bash
tail -f \
  06_mcrabg_phylogeny/02_tree/McrABG_locus_haplotypes.log
```

## 主要输出

```text
07_ani_dereplication/04_representative_centered_clusters/
├── representative_centered_ANI_QA_v01.tsv
├── star_ANI99_AF50_members_with_metadata_v01.tsv
├── star_ANI99_AF50_summary_v01.tsv
├── star_ANI99_AF50_provisional_representatives_v01.tsv
├── single_linkage_vs_star_cluster_comparison_v01.tsv
└── star_cluster_threshold_sensitivity_v01.tsv
```

```text
06_mcrabg_phylogeny/
├── 01_inputs/
│   ├── mcrABG_selected_loci_v01.tsv
│   ├── mcrABG_excluded_loci_v01.tsv
│   ├── mcrA_locus_haplotypes_v01.faa
│   ├── mcrB_locus_haplotypes_v01.faa
│   ├── mcrG_locus_haplotypes_v01.faa
│   └── mcrABG_haplotype_summary_v01.tsv
├── 02_tree/
│   ├── McrABG_locus_haplotypes.concat.faa
│   ├── McrABG_locus_haplotypes.partitions.nex
│   └── McrABG_locus_haplotypes.treefile
└── 03_reference_annotation/
    ├── McrABG_reference_clade_QA_v01.tsv
    ├── McrABG_locus_reference_annotation_v01.tsv
    └── McrA_tree_vs_McrABG_tree_comparison_v01.tsv
```

最终结果包：

```text
00_docs/Mb_MCR_phase5c_robust_derep_McrABG_<timestamp>.tar.gz
```
