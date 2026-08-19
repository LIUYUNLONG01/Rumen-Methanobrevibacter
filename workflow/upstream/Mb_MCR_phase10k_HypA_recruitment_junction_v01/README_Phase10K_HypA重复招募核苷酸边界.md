# Phase 10K：HypA重复招募的核苷酸边界与recipient context

## Phase 10J支持的模型

Phase 10J得到：

```text
electron-transfer triple occurrences   127
genomes                                 108
ANI clusters                             38
triple + linked HypA occurrences         16
linked ANI clusters                       8
non-MCRII quadruple occurrences           0
```

三个广泛家族的linked copies均不形成全家族单系群，只有`OG0002535` linked HypA保持特异单系。因此不支持一个预组装四基因cassette反复移动。优先模型是：

```text
谱系本地化electron-transfer triple
+ 重复获得的linked HypA paralog
+ 既有MCRII recipient locus
```

## Phase 10K分析内容

### 1. 重建127个triple的正常基因环境

对每个triple两侧各5个CDS建立orthogroup signature，并冻结：

```text
16个MCRII-linked occurrences
30个nonlinked ANI-cluster controls
```

### 2. 提取16个linked位点的核苷酸边界

使用5个独立CDS进行序列锚定，不依赖FASTA标题：

```text
OG0001650
OG0000234
OG0000155
OG0002535/HypA
mcrB
```

提取：

```text
triple coding concatenation
triple–HypA intergenic region
HypA CDS
HypA–mcrB intergenic region
mcrB CDS
full linked segment
```

### 3. 定位重组边界

构建8-tip核苷酸树：

```text
triple CDS
triple–HypA junction
HypA CDS
HypA–mcrB junction
mcrB CDS
```

与McrAB蛋白树和物种树完成21组RF、patristic rho和全部`8! = 40,320`种精确排列比较。

### 4. linked-enriched junction motifs

比较：

```text
8个linked triple–HypA intervals
30个nonlinked OG0001650 5' flanks
```

运行6–10 bp k-mer presence Fisher/BH分析。结果只能称为candidate junction motifs，不能直接称为BRE、TATA或转座靶位点。

### 5. direct-repeat candidates

在HypA两侧100 bp内搜索6–30 bp exact repeats。低于10 bp通常不足以排除随机出现。

## Phase 10J移动元件审计修正

完整的8个位点±20 kb、202个蛋白扫描发现：

```text
2个DDE-transposase-like proteins
位于1/8 linked loci
距MCRII约7.5–9.0 kb
四基因核心内为0
```

这不能证明cassette由转座酶介导。

## 安装

```bash
unzip Mb_MCR_phase10k_HypA_recruitment_junction_v01.zip
cd Mb_MCR_phase10k_HypA_recruitment_junction_v01

cp 171_prepare_phase10k_HypA_recruitment_junction_v01.py \
   172_run_phase10k_HypA_recruitment_junction_nohup_v01.sh \
   173_integrate_phase10k_HypA_recruitment_junction_v01.py \
   174_package_phase10k_HypA_recruitment_junction_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/171_prepare_phase10k_HypA_recruitment_junction_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/172_run_phase10k_HypA_recruitment_junction_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/173_integrate_phase10k_HypA_recruitment_junction_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/174_package_phase10k_HypA_recruitment_junction_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/172_run_phase10k_HypA_recruitment_junction_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  > 99_logs/172_run_phase10k_HypA_recruitment_junction_v01.log 2>&1 &

echo $! > 99_logs/172_run_phase10k_HypA_recruitment_junction_v01.pid
```

查看：

```bash
tail -f 99_logs/172_run_phase10k_HypA_recruitment_junction_v01.log
```

## 输入QA

```text
triple occurrences                         127
triple genomes                             108
triple ANI clusters                         38
linked occurrences                          16
linked ANI clusters                          8
nonlinked control clusters                  30
linked triple–HypA interval range   1270–1663 bp
linked contigs resolved                     16
control contigs resolved                    30
```

## 核心输出

```text
20_rumen_pangenome/13_HypA_recruitment_junction/
├── 00_QA/
├── 01_inputs/
├── 02_recipient_context/
├── 03_nucleotide_sequences/
├── 04_phylogeny/
├── 05_junction_analysis/
└── 06_summary/
```
