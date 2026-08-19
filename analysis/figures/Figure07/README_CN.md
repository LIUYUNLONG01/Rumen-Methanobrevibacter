# Figure 7: 3-NOP static accommodation, refined v02

本目录是 Figure 7 的完整复现包。主图比较同一种抑制剂 3-NOP 在六种 MCR 受体状态中的静态通道可达性、局部姿势保留和同源口袋侧链差异。

## 正式结论边界

- 严格保留数按 REP01 至 REP06 依次为 `0/8, 2/8, 1/8, 5/8, 2/8, 4/8`。
- REP01 在测试探针半径下未检出连通路径，按 `<0.40 A` 左删失展示，并仅作为诊断性构象。
- 六张结构图使用相同源图尺寸、相机、比例和像素裁切框 `[283, 173, 1865, 1511]`。
- 这些结果描述预定位构象的静态局部容纳，不代表结合自由能、进入动力学、Ni 配位化学、分子动力学结果或生物学重复。

## 文件结构

- `source_data/`: 冻结的正式源数据及每个面板的派生数据表。
- `structure_panels/`: 六张 2200 x 1700 px 的同视角结构源图。
- `scripts/assemble_figure7_refined_v02.py`: 主图和单面板绘图脚本。
- `scripts/validate_figure7_refined_v02.py`: 数据、尺寸、格式及导出完整性 QA。
- `outputs/`: PDF、SVG、600 dpi PNG、LZW TIFF 以及 a-e 单图。
- `docs/`: 中英文图注。
- `QA/`: 数据核验、视觉核验、构建元数据和 SHA256。

## 复现

```bash
conda env create -f environment.yml
conda activate figure7-static-accommodation-v02
mkdir -p .mplconfig
MPLCONFIGDIR=.mplconfig python scripts/assemble_figure7_refined_v02.py
python scripts/validate_figure7_refined_v02.py
```

主图文件名为 `outputs/Figure7_3NOP_structure_dependent_accommodation_v02`，提供 PDF、SVG、PNG 和 TIFF 四种格式。
