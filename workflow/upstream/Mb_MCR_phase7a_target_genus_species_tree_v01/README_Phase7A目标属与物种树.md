# Phase 7A：目标属重构与基因组物种树

## Phase 6B权威结果

权威GTDB-Tk结果整合已完整通过：

```text
authoritative chunks                         15
authoritative GTDB representatives         2927
resolved input FASTAs                      2927
small-paper direct content mappings        1119
classification conflicts                      0
final ANI representatives mapped            398
supplemental GTDB runs required                0
```

## 数据集边界修正

GTDB R232显示，1119个候选基因组包括12个属：

```text
Methanobrevibacter      447 genomes / 146 ANI99 clusters
Methanocatella          375 genomes / 123 clusters
Methanarmilla            77 genomes / 11 clusters
Methanoprimaticola       67 genomes / 45 clusters
Methanocorpusculum       46 genomes / 16 clusters
Methanomethylophilus     41 genomes / 22 clusters
Methanosphaera           35 genomes / 13 clusters
Methanarcanum            10 genomes / 8 clusters
SIG5                     10 genomes / 8 clusters
Methanomicrobium          7 genomes / 4 clusters
Methanofrustulum          3 genomes / 1 cluster
CADBMS01                  1 genome  / 1 cluster
```

因此论文的目标属数据必须改为：

```text
447 GTDB-confirmed Methanobrevibacter genomes
146 ANI99/AF50 strain-level clusters
```

其余672个基因组保留为系统发育背景或外群，但不能进入目标属样本量、宿主分布、MCR频率和位点结构统计。

## 目标属MCR概况

447个目标属基因组中：

```text
FULL_BDCGA                  206
CORE_ABG                     17
MCRA_PRESENT_FRAGMENTED      13
OTHER_MCR_SUBUNITS_ONLY      45
NO_MCR_HIT                  166
```

146个目标ANI簇中：

```text
至少有任意McrA                  82
至少有严格McrA                  79
至少有严格McrABG                72
簇内全部NO_MCR_HIT              50
MCR状态簇内异质性               35
```

质量代表并不总是MCR代表：

```text
18个目标簇的基因组代表漏掉簇内严格McrA
19个目标簇的基因组代表漏掉簇内严格McrABG
```

因此继续保留双代表体系。

## Phase 7A内容

1. 构建447个目标属基因组主表；
2. 构建146个ANI99/AF50最终代表主表；
3. 构建HQ/MQ核心代表集；
4. 重新选择146个目标簇的MCR-context representative；
5. 验证ANI簇在GTDB属和种标签上完全一致；
6. 从15个权威GTDB-Tk chunk提取ar53 user MSA；
7. 构建三个物种树：
   - 398个全部最终代表；
   - Methanobacteriaceae科背景树；
   - 146个Methanobrevibacter目标树。

GTDB-Tk ar53 user MSA已经完成marker识别、拼接和GTDB掩膜，不再重复运行MAFFT或ClipKIT。

## 安装

```bash
unzip Mb_MCR_phase7a_target_genus_species_tree_v01.zip
cd Mb_MCR_phase7a_target_genus_species_tree_v01

cp 61_curate_target_Methanobrevibacter_v01.py \
   62_extract_authoritative_ar53_MSA_v01.py \
   63_run_phase7a_species_trees_nohup_v01.sh \
   64_run_phase7a_target_species_tree_nohup_v01.sh \
   64_package_phase7a_results_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/61_curate_target_Methanobrevibacter_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/62_extract_authoritative_ar53_MSA_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/63_run_phase7a_species_trees_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/64_run_phase7a_target_species_tree_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/64_package_phase7a_results_v01.sh
```

## 后台运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/64_run_phase7a_target_species_tree_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  ~/liuyunlong/archaea/Methanobrevibacter_pangenome \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  > 99_logs/64_run_phase7a_target_species_tree_nohup_v01.log 2>&1 &

echo $! > 99_logs/64_run_phase7a_target_species_tree_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/64_run_phase7a_target_species_tree_nohup_v01.log
```

## 主要输出

```text
09_target_genus/
├── 01_curated_tables/
│   ├── Methanobrevibacter_all447_genomes_v01.tsv
│   ├── Methanobrevibacter_ANI99_AF50_146_representatives_v01.tsv
│   ├── Methanobrevibacter_ANI99_AF50_HQMQ_representatives_v01.tsv
│   ├── Methanobrevibacter_146_cluster_MCR_summary_v01.tsv
│   ├── Methanobrevibacter_146_MCR_context_representatives_v01.tsv
│   ├── Methanobrevibacter_GTDB_species_summary_v01.tsv
│   ├── Methanobrevibacter_source_summary_v01.tsv
│   ├── all1119_GTDB_genus_composition_v01.tsv
│   └── target_genus_QA_summary_v01.tsv
├── 02_genome_sets/
│   ├── Methanobrevibacter_all447/
│   ├── Methanobrevibacter_ANI99_reps146/
│   ├── Methanobrevibacter_ANI99_HQMQ_reps/
│   └── Methanobrevibacter_MCR_context_reps/
└── 03_species_tree/
    ├── 01_inputs/
    │   ├── all398_ar53_user_msa_v01.faa
    │   ├── Methanobacteriaceae_ar53_user_msa_v01.faa
    │   ├── Methanobrevibacter146_ar53_user_msa_v01.faa
    │   └── species_tree_tip_metadata_v01.tsv
    └── 02_iqtree/
        ├── all398_ar53/
        ├── Methanobacteriaceae_ar53/
        └── Methanobrevibacter146_ar53/
```

最终结果包：

```text
00_docs/Mb_MCR_phase7a_target_genus_species_tree_<timestamp>.tar.gz
```

## Phase 7B方向

Phase 7A完成后，将在146个目标ANI簇范围内重新统计：

- 目标属特异McrA和McrABG单倍型；
- MCRI/MCRII谱系在物种树上的分布；
- McrD–McrG融合事件；
- MCR位点结构与物种树不一致；
- 基因树—物种树距离及潜在水平转移信号。
