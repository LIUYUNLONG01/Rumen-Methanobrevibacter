# Phase 10E：候选家族的MCR邻域、物理连锁和序列提取

## Phase 10D正式结果

### MCRII present versus MCRI-only

```text
17 cases versus 59 controls
12 Tier-1 non-MCR families
3 Tier-2 nominal families
```

MCRII状态在物种树上具有显著聚集：

```text
observed Fitch changes = 13
phylogenetic clustering P = 0.0396
null tree-PC model AUC = 0.757
```

因此Tier-1也不能直接解释为MCR功能模块。必须检查它们是否在多个独立ANI簇中反复位于MCRII位点附近。

### Dual versus MCRI-only

```text
9 versus 59
4 Tier-1 families
```

### MCRII-only versus MCRI-only

```text
8 versus 59
6 Tier-2 nominal families
```

### Exploratory comparisons

```text
C452A patterns       34 non-MCR families
mcrDG-fusion patterns 330 non-MCR families
```

融合比较的两个阳性簇系统发育距离极近，330个家族主要是共享谱系块的候选，必须依靠物理邻域大幅缩减。

## Phase 10E做什么

1. 将全部388个唯一候选family映射回蛋白实例；
2. 从447个现有Prodigal GFF中恢复精确坐标；
3. 回收全部候选蛋白序列；
4. 整合222个严格McrABG位点和额外McrA-only位点；
5. 计算候选蛋白与MCRI/MCRII位点的最小物理距离；
6. 构建每个ANI簇的family–MCR linkage表；
7. 提取每个MCR位点上下游20 kb全部CDS；
8. 生成MCR位点synteny signature；
9. 为每个候选family选择一个高质量代表蛋白；
10. 输出正式候选和探索候选的注释FASTA。

## 物理连锁分类

### REPEATED_MCRII_NEIGHBORHOOD_LINKED

正式Tier-1/Tier-2家族，同时满足：

```text
至少3个MCRII-positive ANI簇位于MCRII位点20 kb内
这些簇占该family阳性MCRII簇的至少50%
至少跨2个GTDB species
```

这是最值得进入功能注释和基因树分析的非MCR候选。

### POSSIBLE_MCRII_NEIGHBORHOOD_LINKED

至少2个MCRII簇位于20 kb内，或连锁比例较高，但独立重复不足。

### DISTAL_OR_LINEAGE_ASSOCIATED

统计关联存在，但缺乏与MCR位点的反复物理连锁。优先解释为谱系相关基因，而不是MCR共演化模块。

### C452A_NEIGHBORHOOD_PATTERN

在至少2个C452A簇中位于MCRII位点20 kb内。仅作为候选特异邻域组成，不进行独立共演化表述。

### FUSION_NEIGHBORHOOD_PATTERN

在两个融合簇中均靠近MCRII位点。由于两个簇近缘，仍然只是局部synteny线索。

## 安装

```bash
unzip Mb_MCR_phase10e_candidate_neighborhood_linkage_v01.zip
cd Mb_MCR_phase10e_candidate_neighborhood_linkage_v01

cp 140_map_candidate_families_to_MCR_neighborhoods_v01.py \
   141_run_phase10e_candidate_neighborhoods_nohup_v01.sh \
   142_package_phase10e_candidate_neighborhoods_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/140_map_candidate_families_to_MCR_neighborhoods_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/141_run_phase10e_candidate_neighborhoods_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/142_package_phase10e_candidate_neighborhoods_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/141_run_phase10e_candidate_neighborhoods_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_pangenome \
  20000 \
  > 99_logs/141_run_phase10e_candidate_neighborhoods_v01.log 2>&1 &

echo $! > \
  99_logs/141_run_phase10e_candidate_neighborhoods_v01.pid
```

查看：

```bash
tail -f \
  99_logs/141_run_phase10e_candidate_neighborhoods_v01.log
```

## 预期冻结检查

```text
candidate_rows: 404
candidate_unique_families: 388
formal_nonMCR_unique_families: 21
Tier1_unique_families: 12
Tier2_unique_families: 9
C452A_exploratory_nonMCR_families: 34
fusion_exploratory_nonMCR_families: 330
curated_MCR_families: 3
strict_McrABG_loci: 222
MCRI_strict_loci: 197
MCRII_strict_loci: 25
```

所有候选蛋白必须：

```text
coordinate mapped = 100%
sequence recovered = 100%
```

## 输出

```text
20_rumen_pangenome/07_MCR_candidate_neighborhoods/
├── 00_QA/
├── 01_family_instances/
│   ├── candidate_protein_MCR_linkage_instances_v01.tsv.gz
│   └── candidate_family_cluster_linkage_v01.tsv
├── 02_MCR_neighborhoods/
│   ├── MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz
│   ├── target_MCR_locus_registry_v01.tsv
│   └── MCR_locus_synteny_signatures_v01.tsv
├── 03_candidate_prioritization/
│   ├── candidate_family_registry_v01.tsv
│   ├── candidate_family_physical_linkage_summary_v01.tsv
│   └── linkage_class_counts_v01.tsv
├── 04_sequences/
│   ├── candidate_family_all_proteins_v01.faa.gz
│   ├── candidate_family_representatives_v01.faa
│   └── formal_candidate_family_representatives_v01.faa
└── 05_annotation_manifest/
    ├── candidate_family_annotation_manifest_v01.tsv
    └── functional_annotation_plan_v01.md
```

## 后续

Phase 10E结果将决定下一步注释规模：

- 首先注释3个MCR controls + 12个Tier-1 + 9个Tier-2的正式代表；
- 再注释被证实位于MCR邻域的C452A和融合候选；
- 不对330个融合谱系家族全部做昂贵注释；
- Phase 10F将进行完整KOfam/Pfam/Swiss-Prot功能注释和候选基因树。
