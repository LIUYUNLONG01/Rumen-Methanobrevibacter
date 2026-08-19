# Figure 9: Pitta 体内验证发布包

本目录将 PRJNA666417 的 Pitta 奶牛试验整理为文章主图 Figure 9，以及两张配套 Extended Data Figure。所有统计输入均来自服务器冻结结果 `Pitta_effect_results_v01.tar.gz`，未重新调整阈值或选择样本。

## 核心定位

- Figure 9 支持的是 3-NOP 与广义 MCRI/MCRII 转录状态变化之间的体内关联。
- metaT 和 RNA/DNA 双比值的全样本敏感性分析均得到精确动物标签置换 `P = 0.0286`；metaG 的对应证据较弱，`P = 0.1714`。
- 严格主终点仅剩 5 个 animal-week、3 头牛，按冻结规则不可估计。
- Pitta 短读长数据不能可靠区分 C452A、paired/only context 或六个受体对应的精细状态，因此不能把 Figure 9 写成六种 MCR 的直接体内验证。

## 主要文件

- `outputs/Figure9_3NOP_broad_MCR_state_response_in_vivo_v01.*`：主 Figure 9，含 PDF、SVG、600 dpi PNG 和 300 dpi TIFF。
- `outputs/ExtendedData11_Pitta_recruitment_estimability_and_model_QA_v01.*`：marker、样本深度、模型和精确置换 QA。
- `outputs/ExtendedData12_Pitta_fine_MCR_state_identifiability_v01.*`：精细状态 reference generalization 与样本可识别性审计。
- `outputs/panels/`：Figure 9 的 a-f 单图，PDF、SVG 和 PNG。
- `outputs/extended_panels/`：两张 Extended Data 的单图。
- `source_data/`：每个图对应的 TSV 数据和 SHA256 索引。
- `docs/`：中英文图注、方法、结果和结论边界。
- `QA/Figure9_Pitta_publication_package_QA_v01.tsv`：自动数值与文件 QA。

## 一键复现

```bash
bash scripts/run_all.sh
```

也可指定 Python：

```bash
PYTHON=/path/to/python bash scripts/run_all.sh
```

依赖见 `requirements.txt`。脚本使用固定随机种子生成仅用于防重叠的点位抖动，不改变任何数据或统计量。
