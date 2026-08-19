# Phase 4校正：唯一contig/protein ID版

## 为什么必须校正

现有结果的主体计算均成功，但QA发现：

- 3059个已分配MCR蛋白中，275个的提取序列长度与HMMER读取长度不一致；
- 其中涉及52个McrA；
- 受影响记录集中在58个CRMC基因组和5个RMAG1200基因组；
- 原因是部分输入FASTA的contig首字段不唯一，Prodigal产生了重复protein ID；
- 因此当前MCR数量和操纵子分类只能作为初步结果，不能直接用于论文。

新流程为每个基因组强制生成：

```text
analysis_id|ctg000001
analysis_id|ctg000002
...
```

并在合并蛋白后强制验证全局protein ID零重复。

## 安装

```bash
unzip Mb_MCR_phase4_unique_id_correction_v01.zip
cd Mb_MCR_phase4_unique_id_correction_v01

cp 19_audit_existing_protein_ids.py \
   20_normalize_fasta_unique_contigs.py \
   20_prodigal_unique_worker_nohup_v01.sh \
   20_run_prodigal_unique_nohup_v01.sh \
   20_monitor_prodigal_unique_nohup_v01.sh \
   21_collect_unique_proteins_v01.sh \
   22_kofam_unique_worker_nohup_v01.sh \
   22_run_kofam_unique_nohup_v01.sh \
   22_monitor_kofam_unique_nohup_v01.sh \
   23_parse_kofam_unique_v03.py \
   23_run_parse_operon_unique_v03.sh \
   24_summarize_mcr_operons_unique_v03.py \
   25_package_corrected_phase4_results.sh \
   26_run_corrected_phase4_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/*unique*sh
chmod +x ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/25_package_corrected_phase4_results.sh
chmod +x ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/26_run_corrected_phase4_nohup_v01.sh
```

## 一次性后台运行

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/26_run_corrected_phase4_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  kofam_download_20260715 \
  16 \
  5 \
  6 \
  25000 \
  > 99_logs/26_run_corrected_phase4_nohup_v01.log 2>&1 &

echo $! > 99_logs/26_run_corrected_phase4_nohup_v01.pid
```

## 查看进度

Prodigal：

```bash
bash 90_scripts/20_monitor_prodigal_unique_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
```

KOfam：

```bash
bash 90_scripts/22_monitor_kofam_unique_nohup_v01.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
```

总日志：

```bash
tail -f 99_logs/26_run_corrected_phase4_nohup_v01.log
```

## 输出隔离

旧结果不会删除或覆盖。校正结果全部写入：

```text
05_mcr_extraction_v2_unique_ids/
```

最终结果包：

```text
00_docs/Mb_MCR_phase4_corrected_unique_ids_<timestamp>.tar.gz
```
