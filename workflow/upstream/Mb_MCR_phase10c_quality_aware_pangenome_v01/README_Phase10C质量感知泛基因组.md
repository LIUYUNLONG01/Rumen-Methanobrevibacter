# Phase 10C：质量感知的瘤胃Methanobrevibacter泛基因组

## Phase 10B已经确认

```text
447 genomes
701,799 proteins
7,782 assigned orthogroups
9,891 unassigned singleton families
17,673 complete family universe
98.59% proteins assigned to orthogroups
0 duplicate family assignments
```

描述性结果已经显示明显的完整度偏倚：

```text
R447 raw genome soft core >=95%       30
R263 HQ/MQ genome soft core >=95%    315
R85 HQ/MQ cluster soft core >=95%    393
```

因此不能直接把全447基因组中的30个家族解释为生物学核心基因组。

## Phase 10C分析内容

### 1. 多队列prevalence strata

每个队列分别统计：

```text
strict core                 100%
persistent                  95–100%
near core                   90–95%
shell                       15–90%
cloud                       2–15%
rare non-singleton          <2%
singleton                   1个分析单元
```

并同时报告三个家族宇宙：

```text
complete family universe
assigned orthogroups
assigned non-short-dominated orthogroups
```

### 2. 完整度校正

以146个ANI99/AF50簇为单位，估计每个簇对真正核心家族的检测概率：

```text
q_c = 1 - product_g(1 - completeness_g)
```

并拟合潜在cluster prevalence。

该模型只作为敏感性分析，不能单独定义最终核心基因组。

### 3. 三层persistent family体系

```text
Tier A
R85 HQ/MQ cluster prevalence >=95%
且R263 HQ/MQ genome prevalence >=95%

Tier B
完整度调整prevalence >=95%
且R85与R263观察prevalence均>=90%

Tier C
仅完整度调整prevalence >=95%
```

Tier A最保守，Tier B作为后续机制分析的推荐persistent背景，Tier C仅作模型敏感性候选。

### 4. 开放泛基因组

对以下两个cluster-balanced矩阵各进行500次随机排列：

```text
R146 all-member cluster collapsed
R85 HQ/MQ cluster collapsed
```

每次同时计算：

- 累积家族数；
- 新增家族数；
- strict-core衰减；
- Heaps gamma；
- new-family alpha。

主开放性结果使用：

```text
R146 ANI clusters
+
assigned non-short-dominated orthogroups
```

完整家族宇宙只作上界敏感性分析。

### 5. 稳定单拷贝persistent家族

计算R263 HQ/MQ基因组和R78 HQ/MQ代表中：

- 出现单元数；
- 单拷贝单元数；
- 多拷贝单元数；
- 在已出现单元中的单拷贝比例。

筛选Tier B中两个队列单拷贝比例均>=95%的家族，为后续功能注释、共演化和结构分析提供稳定背景。

## 安装

```bash
unzip Mb_MCR_phase10c_quality_aware_pangenome_v01.zip
cd Mb_MCR_phase10c_quality_aware_pangenome_v01

cp 134_analyze_quality_aware_pangenome_v01.py \
   135_run_phase10c_quality_aware_pangenome_nohup_v01.sh \
   136_package_phase10c_quality_aware_pangenome_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/134_analyze_quality_aware_pangenome_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/135_run_phase10c_quality_aware_pangenome_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/136_package_phase10c_quality_aware_pangenome_v01.sh
```

## nohup运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/135_run_phase10c_quality_aware_pangenome_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_pangenome \
  500 \
  20260729 \
  > 99_logs/135_run_phase10c_quality_aware_pangenome_v01.log 2>&1 &

echo $! > \
  99_logs/135_run_phase10c_quality_aware_pangenome_v01.pid
```

查看：

```bash
tail -f \
  99_logs/135_run_phase10c_quality_aware_pangenome_v01.log
```

该阶段不再运行DIAMOND或OrthoFinder，主要是矩阵计算，通常较快。

## 预期关键结果

基于当前冻结数据的回归测试，预期大致为：

```text
Tier A persistent families                 248
Tier B persistent families                 683
Tier C adjusted candidates                1,147
Tier B stable single-copy families         162

families with any <50-aa protein          6,316
short-only families                       3,788
short-dominated >=80% families            3,863
```

开放性主分析预计显示：

```text
R146 cluster-balanced
assigned non-short-dominated universe
Heaps gamma median approximately 0.33
95% permutation interval approximately 0.24–0.42
```

这表示即使排除unassigned singleton和短蛋白主导家族，瘤胃Methanobrevibacter泛基因组仍保持明显开放。

这些数字必须以服务器实际输出为准。

## 输出

```text
20_rumen_pangenome/05_quality_aware_pangenome/
├── 00_QA/
├── 01_prevalence/
├── 02_completeness_adjusted/
├── 03_openness/
├── 04_single_copy/
└── 05_summary/
```

最终结果包：

```text
00_docs/Mb_MCR_phase10c_quality_aware_pangenome_<timestamp>.tar.gz
```

## 下一阶段

Phase 10C通过后进入：

```text
Phase 10D
系统发育控制的MCR状态—accessory family关联

主比较：
MCRI-only
MCRII-only
MCRI + MCRII dual

机制比较：
canonical MCRII-Cys
MCRII-C452A
mcrDG fusion
```

只有完成系统发育控制，才能区分真正与MCR状态共演化的模块和单纯的物种谱系标志。
