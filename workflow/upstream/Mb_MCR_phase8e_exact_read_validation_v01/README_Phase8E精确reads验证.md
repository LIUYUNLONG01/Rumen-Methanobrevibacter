# Phase 8E：精确reads链路解析与密码子回贴

## Phase 8D正式结论

三个候选完整contig均成功恢复，完整contig提取的CDS与Prodigal CDS完全一致，焦点密码子也再次得到验证。

```text
HAP0021  contig 7,917 bp
         McrA距两端 2,644 / 3,617 bp
         非边缘候选

HAP0025  contig 11,025 bp
         McrA距两端 1,882 / 7,487 bp
         非边缘候选

HAP0054  contig 2,604 bp
         McrA距两端 73 / 875 bp
         仍为明显边界风险
```

因此：

- A级HAP0021的完整位点证据进一步增强；
- B级HAP0025不再受contig边界影响；
- C级HAP0054必须继续降级解释。

## 为什么废弃Phase 8D的宽泛metadata命中

旧检索把GTDB species、data source和source group作为关键词，导致：

```text
metadata hits 1,262,846
命中文件约477 MB
B/C候选各得到366个项目级run
```

这些并不是候选装配体的366个原始reads运行，不能用于自动选择。

## Phase 8E的新规则

1. 从权威global_v13 GTDB batchfile反查准确装配体：
   - HAP0021 → GCA_905235495.1
   - HAP0025 → GCA_964299535.1
   - HAP0054 → GCA_964297705.1
2. 本地检索只使用analysis ID和完整assembly accession；
3. 通过ENA Assembly XML解析正式Sample/Project关联；
4. 通过ENA filereport获取read-run和FASTQ文件；
5. 只有唯一的装配体或样本级run进入回贴；
6. 项目级数百个run永不自动选择。

A级候选已在本地精确元数据中对应：

```text
GCA_905235495.1
ERR3525315
PRJEB34458
SAMEA8030350
```

B/C候选是否存在一对一原始run，以ENA正式关联结果为准。

## 安装

```bash
unzip Mb_MCR_phase8e_exact_read_validation_v01.zip
cd Mb_MCR_phase8e_exact_read_validation_v01

cp 86_resolve_exact_C452A_read_links_v01.py \
   87_prepare_C452A_read_mapping_inputs_v01.py \
   88_parse_C452A_sam_codon_support_v01.py \
   89_run_phase8e_resolve_reads_nohup_v01.sh \
   90_run_phase8e_map_exact_reads_nohup_v01.sh \
   91_package_phase8e_exact_read_validation_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/86_resolve_exact_C452A_read_links_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/87_prepare_C452A_read_mapping_inputs_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/88_parse_C452A_sam_codon_support_v01.py \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/89_run_phase8e_resolve_reads_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/90_run_phase8e_map_exact_reads_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/91_package_phase8e_exact_read_validation_v01.sh
```

## 第一步：精确解析read链接

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/89_run_phase8e_resolve_reads_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  ~/liuyunlong/archaea/Methanobrevibacter_pangenome \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  45 \
  > 99_logs/89_run_phase8e_resolve_reads_nohup_v01.log 2>&1 &

echo $! > 99_logs/89_run_phase8e_resolve_reads_nohup_v01.pid
```

查看：

```bash
tail -f 99_logs/89_run_phase8e_resolve_reads_nohup_v01.log
```

状态解释：

```text
READY_EXACT_SINGLE_RUN
  可直接进入回贴

AMBIGUOUS_MULTIPLE_EXACT_RUNS
  同一样本对应多个run，需要人工判断

PROJECT_LEVEL_ONLY_NOT_SELECTABLE
  只有项目级run列表，禁止自动选择

NO_EXACT_RAW_READ_LINK
  装配体没有可追溯的一对一原始run

NETWORK_OR_CACHE_INCOMPLETE
  ENA连接失败，可稍后续跑；已下载响应会复用
```

## 第二步：准备或检测mapping环境

需要：

```text
minimap2
samtools
curl
```

脚本支持`AUTO`自动寻找现有环境。若服务器没有，可创建：

```bash
<HOST_PATH_REDACTED>/conda env create \
  -p <HOST_PATH_REDACTED>/mb_mcr_reads \
  -f environment_mb_mcr_reads_v01.yml
```

## 第三步：只回贴唯一精确run

```bash
nohup bash 90_scripts/90_run_phase8e_map_exact_reads_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  AUTO \
  16 \
  20 \
  20 \
  > 99_logs/90_run_phase8e_map_exact_reads_nohup_v01.log 2>&1 &

echo $! > 99_logs/90_run_phase8e_map_exact_reads_nohup_v01.pid
```

参数依次为：

```text
项目目录
mapping环境或AUTO
线程
最低MAPQ
最低碱基质量
```

## 回贴统计

脚本对覆盖完整三联密码子的read/template进行统计：

```text
variant_codon_templates
canonical_codon_templates
other_codon_templates
variant_template_fraction
```

为避免双端reads重复计数，以read name为单位合并；同一template产生冲突密码子时排除。

负链候选在基因组参考方向上：

```text
C452A variant: AGC
canonical Cys: ACA
```

正链候选：

```text
C452A variant: GCT
canonical Cys: TGT
```

## 解释标准

高可信支持建议同时满足：

```text
覆盖完整密码子的高质量templates ≥10
variant fraction ≥0.95
canonical-Cys templates = 0
无明显strand bias
```

read回贴只能证明装配序列的等位基因真实性，不能证明S-methyl-Cys翻译后修饰实际存在或缺失。

## 输出

```text
15_C452A_raw_read_validation/
├── 00_ena_cache/
├── 01_manifest/
│   ├── C452A_authoritative_assembly_crosswalk_v01.tsv
│   ├── C452A_exact_local_metadata_hits_v01.tsv
│   ├── C452A_exact_read_link_resolution_v01.tsv
│   ├── C452A_exact_run_file_manifest_v01.tsv
│   └── phase8e_read_link_resolution_QA_v01.tsv
├── 02_mapping_inputs/
│   ├── C452A_exact_read_mapping_manifest_v01.tsv
│   └── phase8e_mapping_input_QA_v01.tsv
└── 03_mapping_results/
```
