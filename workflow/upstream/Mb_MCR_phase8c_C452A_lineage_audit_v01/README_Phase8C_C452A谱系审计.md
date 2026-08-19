# Phase 8C：C452A谱系独立性与全部MCRII密码子审计

## Phase 8B结论

三个变异蛋白已经通过真实Prodigal CDS验证：

```text
MCRA_HAP0021  GCT → Ala
MCRA_HAP0025  GCT → Ala
MCRA_HAP0054  GCT → Ala
```

三者均满足：

- CDS翻译与全长McrA蛋白完全一致；
- 焦点密码子无N或其他模糊碱基；
- 位于三个不同ANI99/AF50簇；
- McrA树中形成精确无根分支。

分支支持为：

```text
SH-aLRT 83.1
UFBoot  92
```

该支持属于中等强度，因为未同时达到80/95阈值。

## 需要进一步确认的问题

1. 其余24条MCRII/MrtA样蛋白使用哪些Cys密码子？
2. GCT是否只出现在三个C452A蛋白中？
3. 三个候选是否来自独立基因组目录和不同ANI簇？
4. 三个候选的McrA基因是否位于contig边缘？
5. 两个同属`sp900314635`候选是否只是近重复MAG？
6. 现有全基因组skani矩阵是否支持其独立性？

## Phase 8C内容

- 恢复全部27条MCRII/MrtA样McrA CDS；
- 统一审计14个氨基酸单倍型的同源密码子；
- 验证完整CDS无模糊碱基且翻译正确；
- 从Prodigal GFF恢复contig长度；
- 计算McrA基因距contig两端的距离；
- 复用skani矩阵提取三个候选两两ANI/AF；
- 输出183 nt等位基因验证窗口；
- 对Phase 8B与8C结果进行独立一致性核对；
- 输出论文解释边界。

## 安装

```bash
unzip Mb_MCR_phase8c_C452A_lineage_audit_v01.zip
cd Mb_MCR_phase8c_C452A_lineage_audit_v01

cp 79_audit_MCRII_C452_codon_lineage_v01.py \
   80_run_phase8c_C452A_lineage_nohup_v01.sh \
   81_package_phase8c_C452A_lineage_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/79_audit_MCRII_C452_codon_lineage_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/80_run_phase8c_C452A_lineage_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/81_package_phase8c_C452A_lineage_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/80_run_phase8c_C452A_lineage_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  > 99_logs/80_run_phase8c_C452A_lineage_nohup_v01.log 2>&1 &

echo $! > 99_logs/80_run_phase8c_C452A_lineage_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/80_run_phase8c_C452A_lineage_nohup_v01.log
```

## 预期基础指标

```text
MCRII_McrA_proteins: 27
MCRII_McrA_amino_acid_haplotypes: 14
C452A_proteins: 3
C452A_amino_acid_haplotypes: 3
C452A_ANI99_clusters: 3
C452A_data_sources: 2
C452A_all_use_GCT: True
C452A_all_full_CDS_unambiguous: True
C452A_all_CDS_translation_validated: True
C452A_exact_unrooted_split: True
C452A_clade_SH_aLRT: 83.1
C452A_clade_UFBoot: 92
phase8b_phase8c_variant_concordance: True
```

## 关键解释

当前可使用：

> a lineage-restricted Cys-to-Ala substitution at the
> 1MRO-equivalent S-methyl-Cys parent-residue position

当前不能使用：

- experimentally confirmed loss of S-methylcysteine；
- increased or decreased MCR activity；
- three independent C452A mutations；
- proven horizontal transfer。

最终证明仍需要：

1. 原始reads回贴与等位基因计数；
2. 靶向LC-MS/MS验证肽段及PTM；
3. 分离株、富集物或生化体系中的MCR活性验证。
