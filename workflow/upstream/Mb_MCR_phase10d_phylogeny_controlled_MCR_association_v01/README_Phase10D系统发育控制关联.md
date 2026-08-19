# Phase 10D：系统发育控制的MCR状态—accessory family关联

## Phase 10C已确认

```text
17,673 complete families
7,782 assigned orthogroups
683 Tier-B persistent families
162 Tier-B stable single-copy families
Heaps gamma = 0.328
complete-family richness vs completeness rho = 0.923
```

泛基因组在排除short-dominated家族后仍然开放，但低完整度MAG会造成严重假缺失。

## 为什么不能直接做普通Fisher/Scoary式筛选

MCRII、MCRI-only和双拷贝状态并非随机分布在物种树上。一个家族即使在MCRII簇中100%出现，也可能只是该深层谱系的普通标志，而不是与MCR共同演化。

因此Phase 10D并行使用：

1. Fisher exact + BH；
2. 物种树patristic distance的PCoA协变量；
3. tree-PC null logistic score test；
4. 保持病例数的加权bootstrap；
5. 最近系统发育邻居一对一匹配；
6. McNemar配对检验；
7. MCR家族正对照；
8. presence-pattern模块折叠。

## 正式比较

### MCRII_PRESENT_vs_MCRI_ONLY

```text
cases = MCRII-only + MCRI/MCRII dual = 17
controls = MCRI-only = 59
```

这是主要比较。

### DUAL_vs_MCRI_ONLY

```text
cases = 9
controls = 59
```

寻找与双MCR拷贝和位点维持相关的模块。

### MCRII_ONLY_vs_MCRI_ONLY

```text
cases = 8
controls = 59
```

统计功效较低，属于正式但探索性较强的比较。

以下状态不进入正式对照：

```text
NO_MCR_SIGNAL
OTHER_MCR_SUBUNITS_ONLY
MCRA_FRAGMENTED_OR_UNRESOLVED
```

因为它们容易受到基因组完整度和装配断裂影响。

## 小样本探索比较

### C452A_vs_CANONICAL_MCRII

```text
3 vs 14 ANI clusters
```

### MCRDG_FUSION_vs_OTHER_MCRII

```text
2 vs 15 ANI clusters
```

两者只输出大效应候选和邻域线索，不进行顶刊式“全基因组显著关联”表述。

## 分析家族宇宙

正式测试使用：

```text
assigned orthogroups
AND not short-dominated >=80%
AND not Tier-B persistent
AND contrast minor count >=3
```

McrA、McrB、McrG和McrDG-fusion所在家族始终保留，作为流程正对照。最终机制候选必须将这些直接MCR家族与非MCR accessory家族分开。

## 候选等级

### Tier 1

同时满足：

```text
absolute prevalence difference >=0.30
Fisher BH q <=0.05
tree-PC weighted bootstrap BH q <=0.10
matched McNemar p <=0.20
case-only discordant pairs > control-only pairs
```

可作为优先共演化候选。

### Tier 2：nominal phylogeny-supported

同时满足Fisher/BH和tree-PC bootstrap名义`P <= 0.01`，但bootstrap结果未通过全家族FDR，或没有通过严格配对标准。

它们是后续功能注释与邻域检查的优先线索，不能在正文中直接称为统计稳健的共演化家族。

### Tier 3

未校正时强关联，但系统发育校正后不稳定。

只能称：

```text
lineage-associated accessory families
```

不能称为独立共演化模块。

## 安装

```bash
unzip Mb_MCR_phase10d_phylogeny_controlled_MCR_association_v01.zip
cd Mb_MCR_phase10d_phylogeny_controlled_MCR_association_v01

cp 137_analyze_phylogeny_controlled_MCR_family_associations_v01.py \
   138_run_phase10d_MCR_family_association_nohup_v01.sh \
   139_package_phase10d_MCR_family_associations_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/137_analyze_phylogeny_controlled_MCR_family_associations_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/138_run_phase10d_MCR_family_association_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/139_package_phase10d_MCR_family_associations_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/138_run_phase10d_MCR_family_association_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_pangenome \
  2000 \
  5000 \
  20260729 \
  > 99_logs/138_run_phase10d_MCR_family_association_v01.log 2>&1 &

echo $! > \
  99_logs/138_run_phase10d_MCR_family_association_v01.pid
```

查看：

```bash
tail -f \
  99_logs/138_run_phase10d_MCR_family_association_v01.log
```

参数分别为：

```text
tree-PC weighted bootstraps = 2,000
trait phylogenetic permutations = 5,000
seed = 20260729
```

## 输出

```text
20_rumen_pangenome/06_MCR_state_family_association/
├── 00_QA/
├── 01_design/
│   ├── contrast_registry_v01.tsv
│   ├── cluster_trait_phylogenetic_covariates_v01.tsv
│   ├── species_tree_PCoA_eigenvalues_v01.tsv
│   ├── curated_MCR_family_map_v01.tsv
│   └── phylogenetic_matched_pairs_all_contrasts_v01.tsv
├── 02_associations/
│   └── 每个contrast的完整家族关联结果
├── 03_candidates/
│   ├── MCR_state_candidate_families_v01.tsv
│   ├── MCR_state_candidate_presence_pattern_modules_v01.tsv
│   └── candidate_tier_counts_by_contrast_v01.tsv
└── 04_summary/
    ├── contrast_phylogenetic_diagnostics_v01.tsv
    ├── phase10d_key_findings_v01.tsv
    └── phase10d_interpretation_framework_v01.md
```

## 结果解释重点

最关键的不一定是发现大量Tier-1家族。若大量未校正家族在系统发育控制后降为Tier 3，这说明：

> MCRII与许多accessory families共享深层谱系背景，但缺少足够独立的演化重复，不能证明这些家族与MCRII直接共演化。

这本身是可靠而重要的结论。真正进入Phase 10E功能注释和邻域分析的优先对象为：

1. Tier 1非MCR家族；
2. Tier 2非MCR家族；
3. 与MCR基因具有完全相同presence pattern的模块；
4. C452A和融合探索比较中的大效应邻域候选；
5. Tier 3中物理上紧邻MCR位点的家族。

## 下一阶段

Phase 10E将对这些候选进行：

```text
representative protein selection
KOfam / eggNOG / InterPro annotation
MCR locus ±20 kb synteny
family physical-distance analysis
co-occurrence modules
energy-metabolism pathway reconstruction
lineage marker versus locus-linked module distinction
```
