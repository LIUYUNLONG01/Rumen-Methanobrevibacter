# Phase 8B：C452A密码子验证、结构映射和实验分级

## Phase 8A正式结论

69个Methanobrevibacter McrA单倍型中：

- MHS257、AGM271、MGN400、GL3 445和DYA450母体残基完全保守；
- SMC452母体Cys在66/69个单倍型中保守；
- 三个MCRII/MrtA样单倍型为Cys→Ala：
  - MCRA_HAP0021
  - MCRA_HAP0025
  - MCRA_HAP0054
- MCRI与MCRII之间有67个完全固定差异；
- 其中5个位于PTM位点±5个比对列，11个位于±10个比对列。

## 重要解释修正

三个C452A单倍型在McrA树中形成恰好包含三者的分支：

```text
SH-aLRT 83.1
UFBoot 92
```

因此最简洁解释是一次祖先C452A替换后在三个ANI簇中保留，而不是三个独立突变。

## 证据等级

### A级

```text
MCRA_HAP0021
STAR_ANI99_AF50_CL0139
Methanobrevibacter sp905235495
```

- MQ基因组；
- 完整全长McrA；
- 完整MCRII样BDGA位点；
- 当前最可靠C452A候选。

### B级

```text
MCRA_HAP0025
STAR_ANI99_AF50_CL0164
Methanobrevibacter sp900314635
```

- 完整MCRII样BDGA位点；
- 但基因组低于MQ，需要原始reads或独立组装复核。

### C级

```text
MCRA_HAP0054
STAR_ANI99_AF50_CL0024
Methanobrevibacter sp900314635
```

- McrA本身全长；
- 但位点中仅检出mcrA；
- 基因组完整度约50.5%；
- 只能作为探索性支持，不能作为核心证据。

## 本阶段输出

1. 从Prodigal CDS中恢复三种变异和两个培养株对照；
2. 直接验证第452位密码子及翻译结果；
3. 检查密码子是否含N或其他模糊碱基；
4. 计算三个变异CDS之间的一致性；
5. 验证三变异单倍型是否形成精确无根分支；
6. 将67个固定差异映射到1MRO授权残基编号；
7. 标注PTM邻域的化学类别改变与BLOSUM62分值；
8. 输出ChimeraX结构着色脚本；
9. 输出实验验证优先面板；
10. 使用纯SVG生成变异景观图，不再依赖matplotlib。

## 安装

```bash
unzip Mb_MCR_phase8b_C452A_validation_structure_v01.zip
cd Mb_MCR_phase8b_C452A_validation_structure_v01

cp 1MRO_McrA_reference_v01.fasta \
   McrA_reference_PTM_sites_v01.tsv \
   76_validate_C452A_and_structure_map_v01.py \
   77_run_phase8b_C452A_validation_nohup_v01.sh \
   78_package_phase8b_C452A_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/76_validate_C452A_and_structure_map_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/77_run_phase8b_C452A_validation_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/78_package_phase8b_C452A_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/77_run_phase8b_C452A_validation_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  > 99_logs/77_run_phase8b_C452A_validation_nohup_v01.log 2>&1 &

echo $! > 99_logs/77_run_phase8b_C452A_validation_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/77_run_phase8b_C452A_validation_nohup_v01.log
```

## 主要输出

```text
12_C452A_validation_structure/
├── 01_tables/
│   ├── C452A_variant_clade_summary_v01.tsv
│   ├── C452A_variant_codon_validation_v01.tsv
│   ├── C452A_variant_pairwise_CDS_identity_v01.tsv
│   ├── McrA_fixed_differences_1MRO_structure_map_v01.tsv
│   ├── McrA_fixed_differences_near_PTM_1MRO_v01.tsv
│   ├── McrA69_PTM_variant_matrix_v02.tsv
│   ├── C452A_experimental_validation_panel_v01.tsv
│   └── phase8b_C452A_validation_QA_summary_v01.tsv
├── 02_sequences/
│   ├── C452A_variants_and_controls_McrA_v01.faa
│   └── C452A_variants_and_controls_McrA_CDS_v01.fna
├── 03_structure/
│   └── 1MRO_McrA_PTM_and_lineage_sites_v01.cxc
└── 04_figures/
    └── McrA_variation_landscape_v02.svg
```
