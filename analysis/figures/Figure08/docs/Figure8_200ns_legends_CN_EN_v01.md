# Figure 8 and Extended Data 8 legends, corrected 200-ns release

## Figure 8 | English

**Receptor- and pose-dependent 3-NOP dynamics across six MCR structures.**
Thirty-six independent simulations crossed six representative MCR structures,
two registered 3-NOP starting orientations and three seed sets, with all
trajectories extended uniformly to 200 ns. **a-d,** Time-resolved ligand
heavy-atom RMSD after local alignment on site-1 F430 (**a,b**) and the distance
between the registered target oxygen and site-1 Ni (**c,d**) for
hydroxyl-toward-Ni (**a,c**) and nitrate-toward-Ni (**b,d**) starts. Lines are
means of three independent 1-ns trajectory medians and ribbons span their
minimum and maximum. Nitrate panels use a symlog axis that is linear from 0 to
10 A. Dashed and dotted lines mark 20 ns and the 100-ns extension boundary.
**e,f,** Independent-trajectory medians over 20-200 ns for ligand RMSD (**e**)
and registered O-Ni distance (**f**); diamonds and bars denote mean +/- SD.
Displayed P values are receptor-associated Freedman-Lane permutation tests
controlling starting orientation, and q values are BH-adjusted within the four
registered endpoint families (99,999 permutations). **g,h,** Mean
initialized-pose occupancy, defined by ligand RMSD <=4 A and target O-Ni <=5 A
(**g**), and classical pre-reactive O-Ni occupancy at <=4 A (**h**).
**i,** Descriptive initialized-pose survival, where loss is the first continuous
interval of at least 1 ns outside the primary pose definition. The trajectory,
not the frame, was the computational replicate; inference is conditional on one
representative structure per receptor state. All 36 trajectories passed dual
F430 integrity, 26/36 passed the within-trajectory gate, and 0/12
receptor-orientation cells passed all registered convergence gates. These
results describe initialized-pose accommodation and survival, not affinity or
physical dissociation rates.

## Figure 8 | 中文

**六种 MCR 结构中 3-NOP 动力学同时依赖受体背景和初始化姿势。**
正式设计包括六种代表性 MCR 结构、两种登记的 3-NOP 起始方向和每个单元三套独立随机种子，共 36 条轨迹，并按统一规则全部延长至 200 ns。
**a-d，** hydroxyl-toward-Ni（**a,c**）和 nitrate-toward-Ni（**b,d**）起始条件下，site-1 F430 局部对齐后的配体重原子 RMSD（**a,b**）及登记靶氧与 site-1 Ni 的距离（**c,d**）。曲线为三条独立轨迹 1-ns 中位数的均值，阴影覆盖其最小值至最大值；nitrate panel 使用 0-10 A 为线性区的 symlog 轴。虚线和点线分别标记 20 ns 与 100 ns 延长边界。
**e,f，** 20-200 ns 配体 RMSD（**e**）和登记 O-Ni 距离（**f**）的独立轨迹中位数；菱形及误差线为均值 +/- SD。P 值来自控制起始方向的受体相关 Freedman-Lane 置换检验，q 值为四个登记终点内的 BH 校正结果，共 99,999 次置换。
**g,h，** 初始化姿势占有率（配体 RMSD <=4 A 且靶 O-Ni <=5 A；**g**）和经典预反应 O-Ni 几何占有率（O-Ni <=4 A；**h**）。
**i，** 描述性初始化姿势生存曲线；连续至少 1 ns 不满足主姿势定义记为首次姿势丢失。计算重复单位为独立轨迹而非帧，推断条件限定于每种状态的一件代表结构。36/36 轨迹通过双 F430 完整性门控，26/36 通过轨迹内门控，但 0/12 个“受体-方向”单元通过全部登记收敛门控。因此结果用于描述初始化姿势的动态容纳与生存，不代表亲和力或物理解离速率。

## Extended Data Figure 8 | English

**Window stability, homologous contacts and convergence quality control.**
**a-c,** Cell means from the original 20-100 ns checkpoint versus the
100-200 ns extension-validation window for ligand RMSD (**a**), registered
O-Ni distance (**b**) and initialized-pose occupancy (**c**). Circles denote
hydroxyl starts, squares nitrate starts, and colours identify receptors. The
identity line, Spearman coefficient and median absolute rank shift quantify
window stability without defining an affinity rank. **d,** Number of three
trajectories passing the registered 160-180 versus 180-200 ns
within-trajectory gate; an asterisk marks a cell passing the final-half
between-replicate gate. **e,** Final-half replicate ranges normalized to the
registered RMSD, O-Ni and occupancy thresholds; values to the right of one fail
the corresponding gate. **f,g,** Mean 20-200 ns occupancies of 4-A contacts
between 3-NOP and eight homologous pocket positions for hydroxyl (**f**) and
nitrate (**g**) starts, using corrected REP04 homolog numbering. **h,** Median
and global range of all eight Ni-N distances across both F430 cofactors and all
144,000 frames; red lines show the 1.75-2.35 A integrity interval. All
production and aligned-DCD audits passed. The unlettered box states the frozen
interpretation boundary.

## Extended Data Figure 8 | 中文

**窗口稳定性、同源口袋接触及收敛质量控制。**
**a-c，** 原始 20-100 ns 检查点与 100-200 ns 延长验证窗口的单元均值比较，依次为配体 RMSD（**a**）、登记 O-Ni 距离（**b**）和初始化姿势占有率（**c**）。圆形和方形分别代表 hydroxyl 与 nitrate 起始姿势，颜色代表受体；一致线、Spearman 系数和绝对秩变化中位数仅用于描述窗口稳定性，不定义亲和力排序。
**d，** 每个单元三条轨迹中通过 160-180 与 180-200 ns 轨迹内门控的数量；星号表示同时通过 final-half 重复间门控。
**e，** final-half 重复间 range 除以登记 RMSD、O-Ni 和占有率阈值；大于 1 即未通过相应门控。
**f,g，** hydroxyl（**f**）和 nitrate（**g**）起始条件下，3-NOP 与八个同源口袋位点在 20-200 ns 的 4-A 接触占有率，采用校正后 REP04 同源编号。
**h，** 两枚 F430 共八条 Ni-N 距离在全部 144,000 帧中的中位数及全局范围；红线为 1.75-2.35 A 完整性区间。所有生产和 aligned-DCD 审计均通过；无 panel 字母的文本框给出冻结的解释边界。
