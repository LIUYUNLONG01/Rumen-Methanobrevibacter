# Phase 4：绝对环境路径版

这组脚本不再调用：

```bash
conda run -n mb_mcr_core
```

而是直接使用：

```text
<HOST_PATH_REDACTED>/python
<HOST_PATH_REDACTED>/prodigal
```

从而避免Slurm计算节点或不同Conda根目录解析到错误环境。

## 安装

```bash
unzip Mb_MCR_phase4_absolute_env_v02.zip
cd Mb_MCR_phase4_absolute_env_v02

cp 11_run_build_mcr_input_manifest_v02.sh \
   12_prodigal_array_v02.sbatch \
   12_submit_prodigal_array_v02.sh \
   13_collect_prodigal_outputs_v02.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01/90_scripts/
```

## 构建manifest

```bash
cd ~/liuyunlong/projects/Mb_MCR_smallpaper_v01

bash 90_scripts/11_run_build_mcr_input_manifest_v02.sh \
  ~/liuyunlong/projects/Methanobrevibacter_rumen_source_v10 \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core
```

预期：

```text
input_rows                 1119
resolved_rows              1119
error_rows                 0
unique_analysis_ids        1119
unique_source_paths        1119
```

## 提交Prodigal数组任务

```bash
bash 90_scripts/12_submit_prodigal_array_v02.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01 \
  <HOST_PATH_REDACTED>/mb_mcr_core \
  80
```

查看：

```bash
squeue -u "$USER" | grep mb_mcr_prodigal
```

完成后：

```bash
bash 90_scripts/13_collect_prodigal_outputs_v02.sh \
  ~/liuyunlong/projects/Mb_MCR_smallpaper_v01
```
