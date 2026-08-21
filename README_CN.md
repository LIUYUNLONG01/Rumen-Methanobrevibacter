# Methanobrevibacter MCR 分析复现包

仓库地址：<https://github.com/LIUYUNLONG01/Rumen-Methanobrevibacter>

本目录整理了 *Methanobrevibacter* MCR 群体基因组学、结构分析、3-NOP
局部容纳分析及 Pitta 体内验证所需的代码、作图源数据、质量控制记录和发布元数据。

## 当前状态

- Figure 1-9 已冻结，可由仓库内源表重绘。
- Figure 8 使用校正后的 36 x 200 ns 正式分子动力学结果；其结论限定为初始化姿势动力学，不给出平衡亲和力排序，因为 0/12 个单元通过全部登记收敛门控。
- 旧 100 ns Figure 8 仅保留在内部项目溯源中，不进入公开仓库，也不用于投稿。
- GitHub 包不含密码、私钥、原始测序 reads、GTDB 数据库或正式 MD 轨迹。

## 快速复现

```bash
conda env create -f envs/figures.yml
conda activate mb-mcr-figures
python scripts/reproduce_figures.py --figures all
python scripts/reproduce_supplementary.py
python scripts/audit_release.py
```

只查看将要执行的命令：

```bash
python scripts/reproduce_figures.py --figures all --dry-run
python scripts/reproduce_supplementary.py --dry-run
```

GitHub 用于代码、派生表格、图件和可移植 MD 工作流；Figshare 用于 447 个目标基因组、其中 146 个
ANI99/AF50 代表基因组、脱敏元数据和校验值。正式上传序列前，必须完成
`figshare_genomes/SOURCE_RIGHTS_AUDIT_TEMPLATE.tsv` 中逐来源的再分发权利审计。

复现层级、外部数据、上传步骤和待补字段分别见 `docs/`、`data/external/` 和
`provenance/`。代码采用 MIT License；派生数据与第三方基因组的许可边界见
`LICENSE_DATA.md`。

原始 reads、基因组 FASTA、MD 轨迹和 checkpoint 不进入 Git；仓库提供其登记信息、
校验值和确定性分析接口。可移植 MD 入口见 `workflow/md/portable/README.md`。
