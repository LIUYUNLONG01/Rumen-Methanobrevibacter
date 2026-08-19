# Phase 10G：HypA–MCRII共进化、synteny和氢化酶模块

## Phase 10F之后必须解决的核心问题

OG0002535已被三路证据注释为：

```text
K04651
HypA/HybF
PF01155 HypA
reviewed Swiss-Prot HypA homolog
```

同时它在8个MCRII阳性ANI簇中均位于MCRII位点5 kb以内。

但当前仍不能直接得出：

```text
MCRII谱系缺少或增加了HypA
HypA负责向MCR供应Ni
HypA导致更高甲烷生成能力
```

原因是：

1. 其他序列差异较大的HypA可能属于其他orthogroups；
2. HypA是[NiFe]-hydrogenase成熟因子，物理邻近MCR不等于直接作用于MCR；
3. MCRII状态本身具有系统发育聚集；
4. 只有8个HypA-linked ANI簇。

## Phase 10G的四条证据链

### 1. 全447基因组targeted KOfam扫描

将447个目标基因组的701,799条蛋白合并后，只扫描：

- HypA–HypF及其他氢化酶成熟KO；
- [NiFe]氢化酶结构亚基；
- Mvh/Hdr电子传递相关KO；
- Hmd及FeGP辅因子生物合成KO；
- Mtr相关谱系对照；
- MCR亚基正对照。

这样能够识别：

```text
OG0002535-specific K04651
其他K04651/HypA families
完整Hyp maturation module
氢化酶结构模块
```

### 2. 8个代表MCRII-HypA位点精细synteny

每个ANI簇只选一个最佳位点，优先级为：

```text
MCR-context representative
HQ > MQ > below MQ
strict McrABG locus
genome representative
completeness
neighborhood completeness
```

对全部邻域蛋白重新运行：

```text
KOfam
Pfam
Reviewed Swiss-Prot
```

并把坐标统一标准化为：

```text
mcrB = 0
正值 = mcrB转录方向下游
负值 = mcrB转录方向上游
```

### 3. HypA和MCRII-McrA树

输出：

```text
16条HypA蛋白
HypA精确单倍型树
8个ANI簇代表HypA比对
同8个簇的MCRII-McrA比对和单倍型树
```

### 4. 进化距离一致性

比较：

```text
HypA distance vs McrA distance
HypA distance vs species-tree distance
McrA distance vs species-tree distance
HypA vs McrA，控制species distance
```

使用10,000次cluster-label permutation。

由于只有8个簇，该结果只能称为：

```text
evolutionary concordance
```

不能单独证明直接共进化、水平转移或功能互作。

## 安装

```bash
unzip Mb_MCR_phase10g_HypA_MCRII_module_v01.zip
cd Mb_MCR_phase10g_HypA_MCRII_module_v01

cp 149_prepare_phase10g_HypA_MCRII_module_v01.py \
   150_run_phase10g_HypA_MCRII_module_nohup_v01.sh \
   151_integrate_phase10g_HypA_MCRII_module_v01.py \
   152_package_phase10g_HypA_MCRII_module_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/149_prepare_phase10g_HypA_MCRII_module_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/150_run_phase10g_HypA_MCRII_module_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/151_integrate_phase10g_HypA_MCRII_module_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/152_package_phase10g_HypA_MCRII_module_v01.sh
```

## 环境检查

本阶段复用：

```text
<HOST_PATH_REDACTED>/mb_mcr_annotation
<HOST_PATH_REDACTED>/mb_mcr_phylo
```

检查：

```bash
ls -lh \
  <HOST_PATH_REDACTED>/hmmscan \
  <HOST_PATH_REDACTED>/exec_annotation \
  <HOST_PATH_REDACTED>/diamond \
  <HOST_PATH_REDACTED>/mafft

ls -lh \
  <HOST_PATH_REDACTED>/iqtree* \
  2>/dev/null
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/150_run_phase10g_HypA_MCRII_module_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  <HOST_PATH_REDACTED>/mb_mcr_annotation_v01 \
  16 \
  10000 \
  20260729 \
  > 99_logs/150_run_phase10g_HypA_MCRII_module_v01.log 2>&1 &

echo $! > \
  99_logs/150_run_phase10g_HypA_MCRII_module_v01.pid
```

查看：

```bash
tail -f \
  99_logs/150_run_phase10g_HypA_MCRII_module_v01.log
```

## 运行阶段

```text
STEP 1  输入冻结、8个代表位点和KOfam HMM准备
STEP 2  selected HMM database hmmpress
STEP 3  701,799条蛋白targeted hmmscan
STEP 4  8个代表邻域完整功能注释
STEP 5  HypA和MCRII-McrA比对及IQ-TREE
STEP 6  模块富集、synteny和进化距离整合
STEP 7  QA与打包
```

最耗时的是STEP 3，但只扫描选定的少量HMM，而不是对70万蛋白运行完整KOfam。

## 预期输入QA

必须满足：

```text
OG0002535 proteins                    16
OG0002535 ANI clusters                8
OG0002535 MCRII within 5 kb          16
selected locus representatives        8
R447 proteomes                       447
R447 combined proteins           701,799
K04651 profile available           TRUE
```

HypA精确单倍型数预计约7个，以服务器实际输出为准。

## 关键输出

```text
20_rumen_pangenome/09_HypA_MCRII_module/
├── 00_QA/
├── 01_inputs/
│   ├── MCRII_HypA_8_locus_representatives_v01.tsv
│   ├── HypA_McrA_cluster_pair_registry_v01.tsv
│   ├── OG0002535_haplotype_registry_v01.tsv
│   ├── MCRII_McrA_exact_haplotype_registry_v01.tsv
│   ├── HypA和McrA FASTA
│   ├── 8个代表邻域蛋白FASTA
│   └── selected_hydrogenase_methanogenesis_KOfam_profiles_v01.tsv
├── 02_targeted_hydrogenase_scan/
│   ├── targeted KOfam raw hits
│   └── 01_parsed/
│       ├── targeted_KOfam_threshold_protein_hits_v01.tsv.gz
│       ├── targeted_KOfam_family_assignments_v01.tsv
│       ├── targeted_KO_MCRII_vs_MCRI_associations_v01.tsv
│       ├── targeted_module_burden_associations_v01.tsv
│       └── K04651_HypA_family_diversity_v01.tsv
├── 03_neighborhood_annotation/
│   ├── 8个邻域的KOfam/Pfam/Swiss-Prot原始结果
│   └── 01_parsed/
│       ├── MCRII_HypA_8_neighborhood_integrated_annotations_v01.tsv
│       ├── MCRII_HypA_8_normalized_synteny_annotation_v01.tsv
│       └── MCRII_HypA_8_locus_synteny_summary_v01.tsv
├── 04_phylogeny/
│   ├── HypA和McrA比对与treefile
│   ├── 三套距离矩阵
│   └── HypA_McrA_species_distance_correlations_v01.tsv
└── 05_summary/
    ├── phase10g_key_findings_v01.tsv
    └── phase10g_interpretation_framework_v01.md
```

## 下一阶段的分叉标准

### 路线A：OG0002535是MCRII-linked HypA旁系家族

当检测到其他K04651 families也广泛存在于MCRI-only簇时，应表述为：

```text
a specific HypA-like paralog was repeatedly integrated upstream
of MCRII loci
```

不能说MCRI谱系缺少HypA。

### 路线B：K04651整体在MCRII中富集

需要同时满足：

```text
Fisher/BH支持
matched-pair方向一致
不仅由OG0002535单一家族驱动
```

才可提出MCRII谱系具有扩展的HypA/氢化酶成熟能力。

### 路线C：HypA和McrA在控制物种距离后仍一致

才值得在Phase 10H开展：

```text
HypA七个单倍型的结构预测
Cys金属结合位点比较
HypA-mcrB启动子与operon分析
gene-tree reconciliation
实验靶点选择
```
