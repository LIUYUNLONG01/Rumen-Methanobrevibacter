# Phase 10J：MCRII-linked氢/甲酸电子传递–HypA cassette起源

## Phase 10I的决定性结果

### 不支持完整MCRII–HypA位点作为单一祖先模块传播

在15个strict-complete MCRII簇中：

```text
species tree linked-trait exact P = 0.572
McrA tree exact P              = 0.910
McrB tree exact P              = 0.910
McrAB tree exact P             = 0.910
```

linked性状在MCR核心树上仍由8个单独positive islands组成。

### linked HypA与MCR核心存在进化一致性

```text
HypA vs McrB
normalized RF = 0.40
rho = 0.853
exact P = 0.0052

HypA vs McrAB
normalized RF = 0.40
rho = 0.844
exact P = 0.0060

HypA vs species
normalized RF = 0.80
rho = 0.721
exact P = 0.0264
```

### linked-specific区域不是HypA单基因

8/8 linked loci稳定具有：

```text
OG0000155  K14127  VhcD/FlpD-like Fe-S subunit
OG0000234  K00125  F420-dependent formate dehydrogenase beta
OG0001650  PF04879 molybdopterin oxidoreductase Fe4S4 domain
OG0002535  K04651  linked HypA paralog
```

转录方向标准化后：

```text
OG0000155 <- OG0000234 <- OG0001650 | OG0002535 -> mcrB -> mcrD/G -> mcrA
```

前三个基因构成紧密、反向转录的电子传递operon；HypA朝向MCRII核心。
它是一个bidirectional composite cassette，而不是单一operon。

## Phase 10J回答什么

### 1. 该cassette在全447基因组中的背景

扫描四个orthogroup的全部蛋白实例，识别：

```text
OG0001650 -> OG0000234 -> OG0000155
```

同链、紧密排列的electron-transfer triple，然后判断其是否：

- 与OG0002535相邻；
- 与MCRII位点相邻；
- 也出现在非MCRII背景。

### 2. linked copies是否形成特异分支

四个家族的全球ANI-cluster prevalence分别约为：

```text
OG0000155   117 clusters
OG0000234   115 clusters
OG0001650    40 clusters
OG0002535     8 clusters
```

前三个家族非常广泛。Phase 10J在每个family全树中检验8个linked copies是否：

```text
monophyletic
MRCA purity = 1
具有高SH-aLRT/UFBoot
```

若不形成单系群，说明这些背景基因可能在不同位点独立招募。

### 3. 四个linked基因是否作为完整cassette共同移动

构建8-tip：

```text
OG0000155 tree
OG0000234 tree
OG0001650 tree
OG0002535 tree
four-gene concatenated cassette tree
McrAB tree
species tree
```

对7棵树完成全部21组比较：

```text
normalized RF
patristic Spearman rho
8! = 40,320 exact label permutations
```

### 4. 是否存在移动元件线索

在8个linked位点±20 kb注释中检索：

```text
transposase
integrase
recombinase
insertion sequence
resolvase
excisionase
```

未发现并不能排除古老转移，但发现重复边界移动元件会加强cassette插入模型。

## 安装

```bash
unzip Mb_MCR_phase10j_linked_cassette_origin_v01.zip
cd Mb_MCR_phase10j_linked_cassette_origin_v01

cp 163_prepare_phase10j_linked_cassette_origin_v01.py \
   164_concatenate_linked_cassette_alignments_v01.py \
   165_run_phase10j_linked_cassette_origin_nohup_v01.sh \
   166_integrate_phase10j_linked_cassette_origin_v01.py \
   167_package_phase10j_linked_cassette_origin_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/163_prepare_phase10j_linked_cassette_origin_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/164_concatenate_linked_cassette_alignments_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/165_run_phase10j_linked_cassette_origin_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/166_integrate_phase10j_linked_cassette_origin_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/167_package_phase10j_linked_cassette_origin_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/165_run_phase10j_linked_cassette_origin_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  > 99_logs/165_run_phase10j_linked_cassette_origin_v01.log 2>&1 &

echo $! > \
  99_logs/165_run_phase10j_linked_cassette_origin_v01.pid
```

查看：

```bash
tail -f \
  99_logs/165_run_phase10j_linked_cassette_origin_v01.log
```

## 运行步骤

```text
STEP 1  全447基因组四家族坐标、序列及cassette context
STEP 2  全家族与8个linked copy的MAFFT比对
STEP 3  9棵family/cassette ML树
STEP 4  monophyly、RF、精确距离一致性和移动元件分析
STEP 5  QA
STEP 6  打包
```

## 核心输出

```text
20_rumen_pangenome/12_linked_cassette_origin/
├── 00_QA/
├── 01_inputs/
│   ├── linked_cassette_family_registry_v01.tsv
│   ├── four_family_cluster_representatives_v01.tsv
│   ├── linked_8_locus_cassette_spacing_v01.tsv
│   └── linked_8_locus_cassette_functional_annotations_v01.tsv
├── 02_global_context/
│   ├── four_family_all_protein_instances_v01.tsv.gz
│   ├── global_electron_transfer_triple_occurrences_v01.tsv
│   └── global_four_gene_cassette_occurrences_v01.tsv
├── 03_phylogeny/
│   ├── 四个family全树
│   ├── 四个8-tip linked-copy树
│   └── four-gene concatenated cassette tree
├── 04_tree_congruence/
│   ├── linked_copy_monophyly_by_family_v01.tsv
│   └── linked_cassette_tree_congruence_v01.tsv
└── 05_summary/
    ├── global_cassette_context_summary_v01.tsv
    ├── linked_cassette_position_conservation_v01.tsv
    ├── linked_neighborhood_mobility_marker_hits_v01.tsv
    ├── phase10j_key_findings_v01.tsv
    └── phase10j_interpretation_framework_v01.md
```

## 分叉标准

### 支持预组装cassette反复整合

```text
四个家族的linked copies均形成高支持单系群
四个8-tip树相互一致
concat cassette tree内部稳定
cassette tree不同于species和McrAB
electron-transfer triple也可在其他背景存在
```

### 支持不同位点局部拼装

```text
OG0000155/0234/1650的linked copies在全树中多系
四个linked-copy树不一致
只有OG0002535保持单系
前三个广泛背景基因在MCRII上游被反复独立招募
```

完成后再决定Phase 10K是优先做cassette转移边界，还是做双向启动子和HypA结构。
