# Phase 10M：paired canonical-linked HypA结构比较

## 设计优势

16个linked阳性基因组均为：

```text
1 × OG0000680 canonical HypA
1 × OG0002535 linked HypA
```

因此优先进行同一基因组内的成对旁系比较。

结构预测去重后包括：

```text
8 canonical exact haplotypes
7 linked exact haplotypes
15 monomer queries
```

不预测HypA–McrB复合物，因为当前没有直接互作证据。

## ColabFold版本

运行包按ColabFold 1.6.2准备。小批量FASTA直接传给
`colabfold_batch`时，将使用公共MSA server生成MSA。

## 1. 安装ColabFold环境

CUDA 12：

```bash
nohup bash 180_setup_phase10m_colabfold_v01.sh \
  <HOST_PATH_REDACTED>/anaconda3 \
  <HOST_PATH_REDACTED>/mb_mcr_structure \
  cuda12 \
  > setup_phase10m_colabfold.log 2>&1 &
```

CUDA 13：

```bash
nohup bash 180_setup_phase10m_colabfold_v01.sh \
  <HOST_PATH_REDACTED>/anaconda3 \
  <HOST_PATH_REDACTED>/mb_mcr_structure \
  cuda13 \
  > setup_phase10m_colabfold.log 2>&1 &
```

CPU模式可以安装，但15个结构预测会明显更慢：

```bash
bash 180_setup_phase10m_colabfold_v01.sh \
  <HOST_PATH_REDACTED>/anaconda3 \
  <HOST_PATH_REDACTED>/mb_mcr_structure \
  cpu
```

## 2. 安装项目脚本

```bash
unzip Mb_MCR_phase10m_paired_HypA_structure_v01.zip
cd Mb_MCR_phase10m_paired_HypA_structure_v01

cp 180_setup_phase10m_colabfold_v01.sh \
   181_prepare_phase10m_paired_HypA_structure_v01.py \
   182_run_phase10m_paired_HypA_structure_nohup_v01.sh \
   183_analyze_phase10m_paired_HypA_structures_v01.py \
   184_package_phase10m_paired_HypA_structure_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/180_setup_phase10m_colabfold_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/181_prepare_phase10m_paired_HypA_structure_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/182_run_phase10m_paired_HypA_structure_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/183_analyze_phase10m_paired_HypA_structures_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/184_package_phase10m_paired_HypA_structure_v01.sh
```

## 3. GPU检查

```bash
nvidia-smi
<HOST_PATH_REDACTED>/colabfold_batch --help \
  >/dev/null
```

## 4. nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/182_run_phase10m_paired_HypA_structure_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  <HOST_PATH_REDACTED>/mb_mcr_structure \
  16 \
  > 99_logs/182_run_phase10m_paired_HypA_structure_v01.log 2>&1 &

echo $! > \
  99_logs/182_run_phase10m_paired_HypA_structure_v01.pid
```

Ampere或更新GPU可选：

```bash
USE_PALLAS=1 nohup bash \
  90_scripts/182_run_phase10m_paired_HypA_structure_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_annotation \
  <HOST_PATH_REDACTED>/mb_mcr_phylo \
  <HOST_PATH_REDACTED>/mb_mcr_structure \
  16 \
  > 99_logs/182_run_phase10m_paired_HypA_structure_v01.log 2>&1 &
```

查看：

```bash
tail -f \
  99_logs/182_run_phase10m_paired_HypA_structure_v01.log
```

## 运行步骤

```text
STEP 1  16个same-genome paralog pairs和15个结构query
STEP 2  unique haplotype与paired sequence MAFFT
STEP 3  公共MSA server
STEP 4  15个ColabFold monomer models
STEP 5  pLDDT、SASA、Cys/His geometry、RMSD和固定残基
STEP 6  打包
```

## 结构解释边界

ColabFold预测的是apo构象。以下结果只能称为putative：

```text
Cys quartet geometry
Cys-His distance
metal-binding pocket
surface exposure differences
```

不能据此认定Ni或Zn占据，也不能证明HypA直接作用于MCR。

## 核心输出

```text
20_rumen_pangenome/15_paired_HypA_structure/
├── 00_QA/
├── 01_inputs/
│   ├── paired 16-genome registry
│   ├── 15 structure queries
│   ├── linked experimental candidates
│   └── unlinked MCRII controls
├── 02_sequence_analysis/
│   ├── 15-haplotype alignment
│   └── 32 same-genome sequence alignment
├── 04_structure_analysis/
│   ├── 15 rank-1 PDBs
│   ├── model confidence and metal geometry
│   ├── structure RMSD
│   ├── same-genome pair comparisons
│   ├── fixed amino-acid shifts
│   └── PyMOL rendering script
└── 05_summary/
    ├── key findings
    └── interpretation framework
```
