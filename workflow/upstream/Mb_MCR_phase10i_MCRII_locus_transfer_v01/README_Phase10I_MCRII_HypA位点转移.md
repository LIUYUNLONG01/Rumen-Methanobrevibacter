# Phase 10I：MCRII–HypA位点共同转移与整合边界

## Phase 10H已经确认

### linked HypA不是垂直保留的单一祖先性状

```text
linked positive ANI clusters              8
species-tree Fitch minimum changes        8
positive islands                          8
positive-tip MRCA descendants            64
MRCA positive purity                   0.125
one-gain implied losses                   56
```

单一祖先获得后保留的模型需要假设56次丢失，因此不合理。

### linked HypA本身是独立旁系家族

```text
linked HypA haplotypes                     7
linked-haplotype clade support        100/100
within-linked median identity          75.7%
between-orthogroup median identity     45.7%
```

### HypA与MCRII-McrA具有小样本进化一致性

```text
raw exact 8! rho       0.550, P=0.0773
species-controlled rho 0.775, P=0.0120
```

这提示HypA可能随MCRII位点一起移动，但也可能是同一个旁系家族多次插入不同MCRII位点。

## Phase 10I的判别设计

### 1. 17个MCRII ANI簇各选一个位点

```text
8 linked-HypA MCRII loci
9 unlinked MCRII loci
```

linked簇固定使用Phase 10G已经审核的代表位点；unlinked簇按：

```text
MCR-context representative
HQ > MQ > below MQ
genome representative
completeness
contamination
```

选取。

### 2. 三套MCRII核心树

构建：

```text
McrA tree
McrB tree
McrB+McrA concatenated tree
```

McrAB避免了mcrDG融合对McrG长度和结构的影响，同时代表MCRII位点的两个稳定催化亚基。

### 3. linked HypA性状在四棵树上的聚集

分别在：

```text
species tree
McrA tree
McrB tree
McrAB tree
```

计算：

```text
Fitch changes
MRCA purity
positive islands
C(17,8)=24,310种固定病例数组合的精确聚集P值
```

### 4. 8-tip HypA树的拓扑比较

将HypA树分别与8-tip：

```text
species tree
McrA tree
McrB tree
McrAB tree
```

比较：

```text
normalized Robinson–Foulds distance
patristic-distance Spearman rho
全部8!=40,320种label permutation的精确P值
```

### 5. 物理转移边界

对17个位点的：

```text
±5 kb
±10 kb
±20 kb
```

家族组成进行8-vs-9 Fisher/BH比较，并构建mcrB方向标准化的gene-order signature。

这将检验：

- 只有HypA不同；
- 还是HypA与其他家族构成共同转移的多基因块；
- linked和unlinked位点是否共享相同MCRII核心结构。

## 结果解释

### 支持MCRII–HypA cotransfer

需要出现：

```text
linked性状在McrAB树上明显聚集
但在species tree上不聚集
HypA树更接近McrAB树而非species tree
linked位点存在多个共同富集的邻域家族
```

表述为：

```text
consistent with transfer of an MCRII-linked HypA paralog
```

不能直接写成已证实水平转移。

### 支持重复HypA插入

更符合：

```text
linked性状在McrA/McrB/McrAB树上仍然分散
HypA是唯一linked-specific邻域家族
linked与unlinked共享相同MCRII核心架构
不同linked位点的外围边界不一致
```

这时下一步应转向：

```text
HypA插入位点
1.0–1.47 kb intergenic region
archaeal promoter/BRE/TATA motifs
```

## 安装

```bash
unzip Mb_MCR_phase10i_MCRII_locus_transfer_v01.zip
cd Mb_MCR_phase10i_MCRII_locus_transfer_v01

cp 158_prepare_phase10i_MCRII_locus_transfer_v01.py \
   159_concatenate_McrAB_alignment_v01.py \
   160_run_phase10i_MCRII_locus_transfer_nohup_v01.sh \
   161_integrate_phase10i_MCRII_locus_transfer_v01.py \
   162_package_phase10i_MCRII_locus_transfer_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/158_prepare_phase10i_MCRII_locus_transfer_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/159_concatenate_McrAB_alignment_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/160_run_phase10i_MCRII_locus_transfer_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/161_integrate_phase10i_MCRII_locus_transfer_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/162_package_phase10i_MCRII_locus_transfer_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/160_run_phase10i_MCRII_locus_transfer_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  > 99_logs/160_run_phase10i_MCRII_locus_transfer_v01.log 2>&1 &

echo $! > \
  99_logs/160_run_phase10i_MCRII_locus_transfer_v01.pid
```

查看：

```bash
tail -f \
  99_logs/160_run_phase10i_MCRII_locus_transfer_v01.log
```

## 运行步骤

```text
STEP 1  选择17个MCRII代表位点
STEP 2  McrA/McrB/HypA比对及McrAB拼接
STEP 3  四棵ML树
STEP 4  精确聚集、RF、距离一致性和边界分析
STEP 5  输出检查
STEP 6  打包
```

## 输入QA

```text
strict MCRII loci                        25
MCRII ANI clusters                       17
linked clusters                           8
unlinked clusters                         9
selected representatives                 17
McrA sequences                           17
McrB sequences                           17
selected neighborhoods                   17
```

## 核心输出

```text
20_rumen_pangenome/11_MCRII_locus_transfer/
├── 00_QA/
├── 01_inputs/
│   └── MCRII_17_locus_representatives_v01.tsv
├── 02_neighborhoods/
│   ├── selected 17 locus neighborhoods
│   ├── 5/10/20-kb family presence
│   ├── normalized gene order
│   └── ordered signatures
├── 03_phylogeny/
│   ├── McrA tree
│   ├── McrB tree
│   ├── McrAB tree
│   └── linked HypA cluster tree
├── 04_tree_congruence/
│   ├── trait clustering across trees
│   ├── 17-tip RF and distance congruence
│   ├── 8-tip HypA comparisons
│   └── linked paralog monophyly
├── 05_locus_boundaries/
│   ├── linked-vs-unlinked family enrichment
│   ├── shared linked block
│   └── signature diversity
└── 06_summary/
    ├── phase10i_key_findings_v01.tsv
    └── phase10i_interpretation_framework_v01.md
```
