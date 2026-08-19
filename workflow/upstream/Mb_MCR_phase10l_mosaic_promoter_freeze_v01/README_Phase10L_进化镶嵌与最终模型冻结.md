# Phase 10L：进化镶嵌、motif校正与最终模型冻结

## Phase 10K已经明确

```text
triple–HypA interval tree
closest to HypA CDS
RF = 0.20
rho = 0.884
exact P = 0.0021

HypA–mcrB interval tree
identical topology to HypA CDS
RF = 0
rho = 0.885
exact P = 0.0031
```

与此同时：

```text
triple CDS vs McrAB RF = 0.20
mcrB CDS vs McrAB rho = 0.930
```

因此linked HypA并非仅有CDS本身被招募。其上游和下游非编码区也保留了HypA相关历史。

## 两项必须校正的问题

### 1. 旧k-mer对照不完全等长

30个nonlinked controls中：

```text
16条短于2,000 bp
9条位于contig edge
1条长度为0
```

Phase 10L只保留：

```text
非contig-edge
长度至少1,200 bp
```

的对照，并将linked和control统一裁剪为OG0001650边界起始的1,200 bp。

### 2. 旧direct-repeat不是插入边界检验

旧方法在HypA CDS两侧100 bp内搜索任意重复。

真正的外侧边界是：

```text
OG0001650 | triple–HypA interval
HypA–mcrB interval | mcrB
```

Phase 10L只比较两个真实边界的直接相邻序列。预审结果显示最长direct identity只有1–4 bp，不支持target-site duplication。

## Phase 10L分析

### 1. component-concatenated alignment

按已知顺序拼接：

```text
triple CDS
triple–HypA interval
HypA CDS
HypA–mcrB interval
mcrB CDS
```

保留精确partition坐标。

### 2. 滑动窗口进化镶嵌扫描

```text
window 300 bp
step 50 bp
```

每个窗口分别与：

```text
triple CDS
HypA CDS
mcrB CDS
McrAB protein
species tree
```

的距离矩阵比较，输出最佳history及其与第二名的rho差。

### 3. 16基因组精确haplotype一致性

计算五个component之间的：

```text
adjusted Rand index
normalized mutual information
```

用于判断两个非编码区是否与HypA作为一个扩展单元共同遗传。

### 4. motif分析拆分为两个层级

#### recipient-site motif

使用8个linked与长度匹配、非contig-edge controls进行Fisher/BH比较。

#### HypA近端motif

只在HypA上游300 bp内寻找：

```text
8/8 clusters均存在
相对HypA起点位置差≤5 bp
6–12 bp
```

的保守motif。

该结果只能称为position-conserved motif candidate，不能直接称为BRE或TATA promoter。

## 安装

```bash
unzip Mb_MCR_phase10l_mosaic_promoter_freeze_v01.zip
cd Mb_MCR_phase10l_mosaic_promoter_freeze_v01

cp 175_analyze_phase10l_mosaic_promoter_freeze_v01.py \
   176_run_phase10l_mosaic_promoter_freeze_nohup_v01.sh \
   177_package_phase10l_mosaic_promoter_freeze_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/175_analyze_phase10l_mosaic_promoter_freeze_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/176_run_phase10l_mosaic_promoter_freeze_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/177_package_phase10l_mosaic_promoter_freeze_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/176_run_phase10l_mosaic_promoter_freeze_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  > 99_logs/176_run_phase10l_mosaic_promoter_freeze_v01.log 2>&1 &

echo $! > \
  99_logs/176_run_phase10l_mosaic_promoter_freeze_v01.pid
```

查看：

```bash
tail -f \
  99_logs/176_run_phase10l_mosaic_promoter_freeze_v01.log
```

## 运行时间

不重新运行MAFFT或IQ-TREE，只处理已有alignment和FASTA。通常明显短于Phase 10K，但仍建议nohup。

## 核心输出

```text
20_rumen_pangenome/14_mosaic_promoter_freeze/
├── 00_QA/
├── 01_inputs/
│   ├── component partitions
│   └── concatenated alignment
├── 02_mosaic_scan/
│   ├── sliding-window ancestry affinity
│   ├── partition ancestry summary
│   ├── 16-genome exact haplotypes
│   └── haplotype concordance
├── 03_motif_and_boundary/
│   ├── control length audit
│   ├── corrected recipient-site k-mers
│   ├── HypA-proximal conserved motifs
│   └── true outer-boundary repeat audit
└── 04_summary/
    ├── final evolutionary model evidence matrix
    ├── phase10l key findings
    └── final interpretation
```

## 冻结后的论文表述

```text
A distinct HypA-like paralog, together with conserved flanking
non-coding sequence, was repeatedly recruited between a
lineage-native electron-transfer module and MCRII. The absence of
a shared four-gene ancestry or convincing target-site duplication
argues against simple transfer of a preassembled cassette.
```

Phase 10L完成后，不再继续扩展HGT细节，下一步转入：

```text
canonical vs linked HypA structure
metal-binding geometry
surface differences
experimental strain prioritization
```
