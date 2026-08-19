# Phase 8D：候选contig边界修正与原始reads清单

## Phase 8C正式结果

全部27条MCRII/MrtA样McrA完成密码子审计：

```text
canonical Cys  24 proteins / 11 haplotypes / 14 ANI簇
               TGT:24

C452A           3 proteins / 3 haplotypes / 3 ANI簇
               GCT:3
```

三个C452A候选：

- 位于3个不同ANI99/AF50簇；
- 来自2个独立数据目录；
- 全CDS无模糊碱基；
- CDS翻译与McrA蛋白完全一致；
- Phase 8B与8C结果完全一致；
- 在McrA树中形成精确无根分支；
- 支持率为SH-aLRT 83.1、UFBoot 92。

HAP0025与HAP0054：

```text
whole-genome ANI 99.21%
AF 41.56%
McrA CDS identity 98.61%
```

两者属于高度近缘但由于基因组覆盖不足未达到AF50的不同簇，不能视为完全独立的两个远缘事件。

HAP0021与另外两者的skani矩阵为0/0，含义是没有可报告的可靠全基因组比较结果，不应解释为真实ANI为0%。

## 当前技术限制

Phase 8C使用的Prodigal GFF没有`##sequence-region`，因此：

- 所有contig总长度为空；
- 右端距离无法计算；
- 当前“minimum distance”实际上只是左端距离。

HAP0054距左端73 bp，仍为高风险边界候选。HAP0021和HAP0025也需要恢复完整contig后才能排除右端边界。

## Phase 8D内容

1. 在唯一ID输入FASTA中按contig ID直接恢复完整contig；
2. 找不到时，按`ctg000060`等编号回溯源FASTA中的第60条contig；
3. 验证完整contig提取的CDS与Prodigal CDS完全一致；
4. 重新计算左右两端距离；
5. 从原始contig直接验证GCT焦点密码子；
6. 提取：
   - 三条完整候选contig；
   - McrA基因上下游各10 kb邻域；
   - 以焦点密码子为中心的183 nt窗口；
7. 搜索项目metadata、manifest和GTDB exact-dedup清单；
8. 自动提取ERR/SRR/DRR/CRR等运行号；
9. 生成原始reads验证manifest模板。

## 安装

```bash
unzip Mb_MCR_phase8d_candidate_locus_read_manifest_v01.zip
cd Mb_MCR_phase8d_candidate_locus_read_manifest_v01

cp 82_resolve_C452A_candidate_contigs_v01.py \
   83_discover_C452A_read_accessions_v01.py \
   84_run_phase8d_candidate_validation_nohup_v01.sh \
   85_package_phase8d_candidate_validation_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/82_resolve_C452A_candidate_contigs_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/83_discover_C452A_read_accessions_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/84_run_phase8d_candidate_validation_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/85_package_phase8d_candidate_validation_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/84_run_phase8d_candidate_validation_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  ~/liuyunlong/archaea/Methanobrevibacter_pangenome \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  10000 \
  > 99_logs/84_run_phase8d_candidate_validation_nohup_v01.log 2>&1 &

echo $! > 99_logs/84_run_phase8d_candidate_validation_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/84_run_phase8d_candidate_validation_nohup_v01.log
```

## 完成标准

```text
candidate_loci: 3
full_contigs_resolved: 3
full_contig_CDS_matches: 3
focal_codons_match_phase8c: 3
```

reads清单可能出现：

```text
READY_SINGLE_RUN
AMBIGUOUS_MULTIPLE_RUNS
NO_RUN_ACCESSION_FOUND
```

后两类需要根据metadata命中行人工确认，不能自动选择运行号。

## 输出

```text
14_C452A_candidate_locus_validation/
├── 01_tables/
│   ├── C452A_candidate_contig_boundary_corrected_v01.tsv
│   └── phase8d_candidate_contig_QA_summary_v01.tsv
├── 02_sequences/
│   ├── C452A_candidate_full_contigs_v01.fna
│   ├── C452A_candidate_McrA_10kb_neighborhoods_v01.fna
│   └── C452A_candidate_183nt_allele_windows_v01.fna
└── 03_read_manifest/
    ├── C452A_candidate_metadata_hits_v01.tsv
    ├── C452A_raw_read_validation_manifest_template_v01.tsv
    ├── C452A_metadata_search_roots_v01.tsv
    └── phase8d_read_manifest_QA_summary_v01.tsv
```
