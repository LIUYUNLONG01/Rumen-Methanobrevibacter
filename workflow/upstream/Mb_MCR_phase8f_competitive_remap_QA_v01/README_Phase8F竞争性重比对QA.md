# Phase 8F：A级候选竞争性重比对与序列可区分性QA

## 已确认的Phase 8E证据

ERR3525315对A级候选contig的结果：

```text
filtered primary high-identity alignments  3064
proper-pair alignments                     2298
focal spanning templates                     31
AGC variant templates                        31
ACA canonical-Cys templates                   0
variant fraction                            1.0
whole-contig breadth ≥1×                    100%
whole-contig mean depth                    43.7×
raw call                   PASS_STRONG_WHOLE_CONTIG
```

## 为什么还需要竞争性重比对

候选McrA属于MCRII/MrtA样谱系。McrA同源蛋白较保守，仅比对到单个候选contig时，高同源位点的reads可能被强制分配给候选。

Phase 8F将现有候选命中reads同时比对到：

```text
全部242条Methanobrevibacter McrA所在源contig
```

并在template层面比较：

```text
候选contig总alignment score
最佳替代contig总alignment score
候选与替代的score margin
```

无需重新下载28.4 GiB原始FASTQ，直接复用服务器现有过滤BAM。

## 核心输出

### 竞争性分类

```text
CANDIDATE_ONLY
  仅候选contig有合格比对。

CANDIDATE_UNIQUE_BEST
  候选比分数最高的替代contig至少高10分。

CANDIDATE_WEAK_BEST
  候选更优，但score margin小于10。

TIED_BEST
  候选与至少一个替代contig同分。

COMPETITOR_BEST
  某个替代contig的总alignment score更高。
```

### 最关键判据

31个焦点AGC template中：

```text
候选唯一最优比例
候选弱最优比例
并列最优比例
替代contig最优比例
```

若绝大多数或全部焦点template为`CANDIDATE_UNIQUE_BEST`，则可排除McrA同源区域交叉比对造成的假阳性。

## k-mer可区分性

同时计算候选contig相对于全部竞争contig的：

```text
31-mer唯一性
51-mer唯一性
```

范围包括：

- 整条7,917-bp contig；
- McrA编码区；
- 焦点密码子±100 bp；
- 所有跨越焦点密码子的31/51-mers；
- contig左右各500 bp。

## 安装

```bash
unzip Mb_MCR_phase8f_competitive_remap_QA_v01.zip
cd Mb_MCR_phase8f_competitive_remap_QA_v01

cp 111_prepare_McrA_contig_competition_panel_v01.py \
   112_extract_and_competitively_remap_v01.sh \
   113_parse_competitive_McrA_remap_v01.py \
   114_compute_candidate_kmer_mappability_v01.py \
   115_run_phase8f_competitive_QA_nohup_v01.sh \
   116_package_phase8f_competitive_QA_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/111_prepare_McrA_contig_competition_panel_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/112_extract_and_competitively_remap_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/113_parse_competitive_McrA_remap_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/114_compute_candidate_kmer_mappability_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/115_run_phase8f_competitive_QA_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/116_package_phase8f_competitive_QA_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/115_run_phase8f_competitive_QA_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  <HOST_PATH_REDACTED>/mb_mcr_reads \
  16 \
  10 \
  0.90 \
  20 \
  > 99_logs/115_run_phase8f_competitive_QA_nohup_v01.log 2>&1 &

echo $! > \
  99_logs/115_run_phase8f_competitive_QA_nohup_v01.pid
```

参数依次为：

```text
项目目录
core环境
reads环境
线程
唯一最优score margin
竞争比对最低identity
焦点碱基最低质量
```

查看：

```bash
tail -f \
  99_logs/115_run_phase8f_competitive_QA_nohup_v01.log
```

## 预期检查点

第一步：

```text
target_McrA_proteins: 242
source_contigs_resolved: 242
competition_panel_references: <242
C452A_candidate_references: 3
```

第二步应从现有BAM提取约1,500个template，不再访问ENA。

第三步重点查看：

```text
focal_codon_templates
focal_variant_AGC_templates
focal_canonical_ACA_templates
focal_candidate_unique_best_margin_ge_10
focal_tied_best
focal_competitor_best
focal_variant_unique_best_fraction
```

## 推荐判定

### 最强结果

```text
focal_variant_AGC_templates = 31
focal_candidate_unique_best_margin_ge_10 = 31
focal_tied_best = 0
focal_competitor_best = 0
```

可以写为：

> All 31 AGC-supporting read templates remained uniquely assigned to the candidate contig in competitive remapping against every Methanobrevibacter McrA-containing contig.

### 可接受结果

少量template并列，但：

```text
候选唯一最优比例 ≥0.90
competitor_best = 0
```

仍支持候选等位基因，但正文应说明少量reads位于高度保守区域。

### 需要降级

若多个焦点template为：

```text
COMPETITOR_BEST
```

则需要检查具体竞争contig，不能继续把31/31全部视为候选特异支持。

## 最终结果包

```text
00_docs/Mb_MCR_phase8f_competitive_remap_QA_<timestamp>.tar.gz
```

该阶段结束后，序列层面的核心证据链即完成。下一阶段转入论文主图、补充图和结果段落整合。
