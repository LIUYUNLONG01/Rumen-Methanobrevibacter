# Phase 10H：HypA旁系家族起源、祖先整合与调控区架构

## Phase 10G已经明确的结论

### HypA总能力没有在MCRII中扩张

```text
K04651 total prevalence:
MCRII-positive  16/17 = 94.1%
MCRI-only       53/59 = 89.8%

Fisher BH q = 1.0
matched McNemar P = 0.625
```

### K04651存在两个orthogroup

```text
OG0000680 canonical HypA
382 proteins
377 genomes
118 ANI clusters

OG0002535 MCRII-linked HypA paralog
16 proteins
16 genomes
8 ANI clusters
```

最关键的是：

```text
16/16 OG0002535-positive genomes
同时含有OG0000680
```

所以OG0002535是额外旁系拷贝，而不是canonical HypA替代。

### 8个位点的核心结构

普通位点：

```text
HypA | mcrB | mcrD | mcrG | mcrA
```

融合位点：

```text
HypA | mcrB | mcrDG_fusion | mcrA
```

8/8 HypA与mcrB同链并位于其转录上游。

## Phase 10H解决四个问题

### 1. 一个祖先整合，还是多次独立招募

把OG0002535 presence映射到146-tip物种树，计算：

```text
Fitch minimum changes
positive-tip MRCA
MRCA clade purity
one-gain implied losses
maximal pure-positive islands
```

解释：

```text
MRCA仅含8个阳性簇
→ 单次祖先整合且无明显丢失最简约

MRCA含阳性与阴性簇
→ 单次整合+多次丢失，或多次获得

多个分离positive islands
→ 支持多次独立招募
```

不能在此结果出来前使用“8次独立整合”表述。

### 2. Canonical与linked HypA的序列分化

提取全部398条K04651蛋白，构建：

```text
exact haplotypes
combined MAFFT alignment
IQ-TREE ML tree
within- and between-orthogroup identity
Cys/His和短距离Cys-pair特征
```

这将决定后续结构预测是否需要同时建模：

```text
canonical OG0000680
linked OG0002535
```

### 3. HypA–McrA精确进化一致性

将Phase 10G的10,000次随机置换升级为全部：

```text
8! = 40,320
```

种cluster label排列，分别计算：

```text
raw HypA–McrA distance correlation
species-distance-controlled correlation
```

仍然只解释为小样本evolutionary concordance。

### 4. HypA–mcrB调控区架构

提取并按转录方向统一：

```text
8条完整HypA–mcrB intergenic sequence
8条HypA上游300 bp
8条mcrB上游300 bp
```

计算：

```text
MAFFT alignment
pairwise identity
fully conserved positions
interval length
```

约1.0–1.47 kb的间隔较长，不能仅凭同链假设HypA和mcrB属于同一operon。

## 同时开展的条件分析

在17个MCRII阳性ANI簇内部比较：

```text
8个OG0002535-linked
vs
9个OG0002535-unlinked
```

分析：

```text
Hmd/FeGP模块
hydrogenase maturation模块
hydrogenase catalytic模块
Hdr/Mvh模块
每个targeted KO
mcrDG fusion
C452A
```

这将判断Hmd/FeGP富集是与linked HypA共同出现，还是独立的MCRII谱系代谢背景。

## 安装

```bash
unzip Mb_MCR_phase10h_HypA_paralog_origin_v01.zip
cd Mb_MCR_phase10h_HypA_paralog_origin_v01

cp 153_prepare_phase10h_HypA_paralog_origin_v01.py \
   154_run_phase10h_HypA_paralog_origin_nohup_v01.sh \
   155_integrate_phase10h_HypA_paralog_origin_v01.py \
   156_package_phase10h_HypA_paralog_origin_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/153_prepare_phase10h_HypA_paralog_origin_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/154_run_phase10h_HypA_paralog_origin_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/155_integrate_phase10h_HypA_paralog_origin_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/156_package_phase10h_HypA_paralog_origin_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/154_run_phase10h_HypA_paralog_origin_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  300 \
  > 99_logs/154_run_phase10h_HypA_paralog_origin_v01.log 2>&1 &

echo $! > \
  99_logs/154_run_phase10h_HypA_paralog_origin_v01.pid
```

查看：

```bash
tail -f \
  99_logs/154_run_phase10h_HypA_paralog_origin_v01.log
```

参数：

```text
16  threads
300 upstream promoter window
```

## 运行阶段

```text
STEP 1  提取398条K04651蛋白、8条调控区和物种树traits
STEP 2  HypA与DNA序列MAFFT比对
STEP 3  全HypA旁系单倍型IQ-TREE
STEP 4  祖先起源、40,320次精确置换和条件模块分析
STEP 5  QA与打包
```

## 输入QA必须满足

```text
K04651 proteins                         398
K04651 families                           2
OG0000680 proteins                      382
OG0002535 proteins                       16
OG0002535 genomes                        16
OG0002535 ANI clusters                    8
linked genomes with canonical copy       16
regulatory intervals                      8
species-tree clusters                   146
```

## 核心输出

```text
20_rumen_pangenome/10_HypA_paralog_origin/
├── 00_QA/
├── 01_inputs/
│   ├── 398条蛋白的haplotype assignments
│   ├── genome/cluster copy architecture
│   └── species-tree trait matrix
├── 02_regulatory_sequences/
│   ├── oriented intergenic FASTA及alignment
│   ├── HypA/mcrB上游300-bp alignment
│   ├── conservation summary
│   └── corrected core synteny signatures
├── 03_HypA_paralog_phylogeny/
│   ├── all K04651 haplotypes
│   ├── combined ML tree
│   ├── pairwise identities
│   └── Cys/His feature summaries
├── 04_origin_and_conditional_modules/
│   ├── species-tree origin summary
│   ├── exact 8! concordance
│   ├── linked vs unlinked KO tests
│   └── linked vs unlinked module burdens
└── 05_summary/
    ├── phase10h_key_findings_v01.tsv
    └── phase10h_interpretation_framework_v01.md
```

## Phase 10I的分叉标准

### 单一高纯度祖先clade

重点转向：

```text
ancestral acquisition and vertical conservation
```

而不是“recurrent recruitment”。

### 多个分离positive islands

再开展：

```text
gene-tree reconciliation
locus transfer boundaries
independent integration mechanisms
```

### Linked HypA与canonical HypA高度分化

同时预测两个paralog的结构，比较：

```text
Cys-rich metal-binding region
surface charge
domain orientation
putative partner-binding interfaces
```

### 调控区高度保守

再建立MEME/STREME环境，进行：

```text
archaeal TATA/BRE motif discovery
HypA与mcrB独立启动子判断
conserved interval motif mapping
```
