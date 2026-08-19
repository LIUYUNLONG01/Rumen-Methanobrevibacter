# Prodigal：nohup后台并行版

本服务器不使用Slurm。Prodigal统一通过：

```text
nohup + GNU parallel
```

运行。

## 文件

- `12_prodigal_worker_nohup_v03.sh`：单个基因组工作脚本
- `12_run_prodigal_nohup_v03.sh`：1119个基因组并行驱动脚本
- `12_monitor_prodigal_nohup_v03.sh`：进度检查
- `13_collect_prodigal_outputs_v03.sh`：完整性检查及蛋白合并

## 安装

```bash
unzip Mb_MCR_phase4_prodigal_nohup_v03.zip
cd Mb_MCR_phase4_prodigal_nohup_v03

cp 12_prodigal_worker_nohup_v03.sh \
   12_run_prodigal_nohup_v03.sh \
   12_monitor_prodigal_nohup_v03.sh \
   13_collect_prodigal_outputs_v03.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/

chmod +x ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/*nohup_v03.sh
chmod +x ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/13_collect_prodigal_outputs_v03.sh
```

## 后台运行

默认建议16个并发任务：

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
mkdir -p 99_logs

nohup bash 90_scripts/12_run_prodigal_nohup_v03.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  16 \
  > 99_logs/12_run_prodigal_nohup_v03.log 2>&1 &

echo $! > 99_logs/12_run_prodigal_nohup_v03.pid
```

并发建议：

- 服务器内存不足32 GB：`8`
- 32–64 GB内存：`12`或`16`
- 64 GB以上且CPU充足：`24`

不要一开始设置80个并发。

## 查看总日志

```bash
tail -f 99_logs/12_run_prodigal_nohup_v03.log
```

## 查看进度

```bash
bash 90_scripts/12_monitor_prodigal_nohup_v03.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
```

连续监控：

```bash
watch -n 30 \
  "bash 90_scripts/12_monitor_prodigal_nohup_v03.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01"
```

## 检查后台进程

```bash
PID=$(cat 99_logs/12_run_prodigal_nohup_v03.pid)
ps -fp "${PID}"
```

## 断点续跑

任务中断后直接重新运行同一条nohup命令。已经完成的基因组会显示：

```text
SKIPPED_COMPLETE
```

不会重新计算。

## 合并蛋白

完成1119个基因组后：

```bash
bash 90_scripts/13_collect_prodigal_outputs_v03.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
```
