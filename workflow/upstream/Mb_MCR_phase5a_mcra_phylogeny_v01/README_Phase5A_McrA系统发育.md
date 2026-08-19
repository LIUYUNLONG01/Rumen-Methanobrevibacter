# Phase 5A：MCR位点校正与McrA单倍型系统发育

## 校正结果确认

Phase 4唯一ID校正已通过：

- 1,846,976条蛋白；
- 1,846,976个唯一protein ID；
- 重复protein ID为0；
- HMMER target length与提取序列长度完全一致；
- 5个KOfam模型全部完成。

## 当前可靠结果

- McrA：545条，504个基因组；
- McrB：692条，623个基因组；
- McrC：559条，553个基因组；
- McrD：660条，594个基因组；
- McrG：605条，552个基因组。

McrA中：

- 18条为部分基因；
- 527条通过严格全长标准，来自491个基因组；
- 41个基因组具有两个McrA拷贝；
- 527条严格全长序列预计约形成152个完全一致的氨基酸单倍型。

另有两个453 aa蛋白同时包含非重叠的McrD和McrG结构域，本流程将其标记为`mcrDG_fusion`，而不是强制只分配为McrD。

## 本阶段完成

1. 融合蛋白感知的MCR位点重构；
2. 区分：
   - `MCRI_LIKE_BDCGA`
   - `MCRII_LIKE_BDGA`
   - `MCRII_LIKE_BDGA_DG_FUSION`
   - 其他不完整位点；
3. 筛选严格全长McrA；
4. 按氨基酸序列完全一致性建立McrA单倍型；
5. 对单倍型进行MAFFT、ClipKIT与IQ-TREE分析；
6. 生成iTOL注释。

## 安装脚本

```bash
unzip Mb_MCR_phase5a_mcra_phylogeny_v01.zip
cd Mb_MCR_phase5a_mcra_phylogeny_v01

cp environment_mcr_phylo.yml \
   27_create_mcr_phylo_environment.sh \
   28_curate_mcr_loci_and_mcra.py \
   29_make_mcra_itol_annotations.py \
   30_run_mcra_phylogeny_nohup.sh \
   31_package_phase5a_results.sh \
   32_run_phase5a_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/27_create_mcr_phylo_environment.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/30_run_mcra_phylogeny_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/31_package_phase5a_results.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/32_run_phase5a_nohup.sh
```

## 创建独立系统发育环境

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01

nohup bash 90_scripts/27_create_mcr_phylo_environment.sh \
  <HOST_PATH_REDACTED>/conda \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  > 99_logs/27_create_mcr_phylo_environment.log 2>&1 &

echo $! > 99_logs/27_create_mcr_phylo_environment.pid
```

查看：

```bash
tail -f 99_logs/27_create_mcr_phylo_environment.log
```

## 一次性后台运行Phase 5A

环境创建完成后：

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01

nohup bash 90_scripts/32_run_phase5a_nohup.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  16 \
  25000 \
  > 99_logs/32_run_phase5a_nohup.log 2>&1 &

echo $! > 99_logs/32_run_phase5a_nohup.pid
```

## 查看日志

```bash
tail -f 99_logs/32_run_phase5a_nohup.log
```

IQ-TREE进度：

```bash
tail -f \
  06_mcra_phylogeny/02_tree/mcrA_exact_haplotypes.log
```

## 主要输出

```text
06_mcra_phylogeny/
├── 01_curated_inputs/
│   ├── mcrDG_fusion_candidates_v01.tsv
│   ├── fusion_aware_mcr_loci_v01.tsv
│   ├── mcrA_strict_full_length_v01.tsv
│   ├── mcrA_strict_full_length_all_v01.faa
│   ├── mcrA_exact_haplotypes_v01.faa
│   ├── mcrA_haplotype_member_map_v01.tsv
│   ├── mcrA_haplotype_summary_v01.tsv
│   └── phase5a_curation_summary_v01.tsv
├── 02_tree/
│   ├── mcrA_exact_haplotypes.mafft.faa
│   ├── mcrA_exact_haplotypes.mafft.clipkit.faa
│   └── mcrA_exact_haplotypes.treefile
└── 03_itol/
```

最终压缩包：

```text
00_docs/Mb_MCR_phase5a_mcra_phylogeny_<timestamp>.tar.gz
```

上传后进入Phase 5B：统一质量/分类整合、skani ANI去冗余以及McrA/MrtA类群标注。
