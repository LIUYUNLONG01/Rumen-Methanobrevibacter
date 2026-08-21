# Methods 中文整理版

本文件不是英文正文的机械直译，而是按论文逻辑整理的中文写作底稿。所有阈值以英文 Methods 和参数注册表为准。

## 1. 研究设计与证据层级

本研究以“群体基因组状态是否编码 MCR 结构背景差异，以及这些差异是否影响同一 3-NOP 初始姿势的动态容纳”为主线，依次整合候选基因组质量控制、GTDB 分类、ANI 去冗余、MCR 系统发育、泛基因组、linked HypA、HypA 与 McrA 结构分析、六种 MCR 受体的静态口袋/通道、匹配局部精修、重复 MD，以及公开 3-NOP 奶牛试验的体内投射。

基因组比较的主要独立单位为 ANI99/AF50 cluster；MD 的独立重复是 trajectory，而不是 frame；Pitta 试验的生物学重复是 animal，而不是 animal-week 或 read。各层证据严格分开：基因存在不等于表达，邻近不等于共转录，预测 apo 结构不等于金属占据，静态连通不等于进入动力学，局部精修不等于全局对接或亲和力，MD 中起始姿势生存也不等于真实 off-rate、自由能或体内抑制效率。

## 2. 1,119 个候选基因组的收集与统一

冻结候选集包含 10 类瘤胃或反刍动物前胃资源，共 1,119 个基因组：ruminant gut archaeome 693 个，RGMC、RUG2、CRMC 各 126 个，RMAG2809 16 个，Buffalo DT 12 个，RMAG5514 9 个，RMAG1200 5 个，Hungate1000 4 个，Japanese Black cattle 2 个。该集合是富集后的公共目录，不用于估计自然群落中的相对丰度或流行率。

统一 manifest 保存 analysis ID、原始 genome ID、资源、source group、FASTA 路径、可用 accession、宿主和生境字段。生境审计将候选定义为 host-associated ruminant foregut；这只说明材料来源，不能把 1,119 直接写成 1,119 个经 GTDB 确认的 *Methanobrevibacter*。

## 3. 基因组质量、GTDB 分类与 ANI 去冗余

所有候选使用 CheckM2 v1.1.0 评估。项目内部分析层级为：HQ，完整度 >=90%、污染 <=5%；MQ，完整度 >=70%、污染 <=10% 且不属于 HQ；其余为 below MQ。源候选中 HQ 215 个、MQ 524 个、below MQ 380 个。这些层级用于代表选择和敏感性分析，不替代完整 MIMAG 判定。

使用 GTDB-Tk v2.7.2 和 GTDB R232，通过多种 ID 别名统一分类，保留 447 个 *Methanobrevibacter sensu lato* target genomes。GTDB ar53 marker alignment 用于 398 个全候选代表、294 个 Methanobacteriaceae 代表和 146 个目标代表的物种树分析；IQ-TREE 采用 ModelFinder、1,000 次 UFBoot 和 1,000 次 SH-aLRT。

skani v0.3.2 计算 ANI 和 AF。1,119 个候选按质量感知、代表中心的 ANI >=99%、AF >=50% 规则形成 398 个 cluster，56 个初始代表经质量复核后更换。447 个目标基因组独立形成 146 个 target clusters。每个目标 cluster 同时冻结 conventional representative 和 MCR-context representative，使位点分析优先使用簇内质量较好且 MCR 阳性的成员。

## 4. 基因预测、MCR 检测与状态定义

Prodigal v2.6.3 使用 metagenomic mode 和 translation table 11 预测蛋白。HMMER v3.4 搜索 2026-07-15 下载的官方 KOfam profiles：K00399/McrA、K00401/McrB、K00402/McrG、K03421/McrC 和 K03422/McrD，并使用 profile 自带 full/domain threshold。辅助蛋白注释流程使用 KofamScan v1.3.0。

同一 contig 上、总跨度不超过 25 kb 的亚基被归为候选 MCR locus。位点分为 complete BDCGA、core ABG、fragmented McrA、只有其它亚基和未检出 signal。最后一类必须写成“在本流程下未检出”，不能写成生物学缺失。簇级状态综合所有成员与 MCR-context representative，形成 MCRI-only、dual MCRI/MCRII、MCRII-only、fragmented/unresolved McrA、other subunits 或 no detected signal。

## 5. McrA 和 McrABG 系统发育

严格全长 McrA 先按完全一致氨基酸序列折叠为 haplotype，使用 MAFFT `--localpair --maxiterate 1000` 比对、ClipKIT smart-gap 修剪，再用 IQ-TREE 2 的 ModelFinder、1,000 次 UFBoot、1,000 次 SH-aLRT 和 BNNI 建树。主 McrA 修剪比对为 569 aa，模型为 LG+I+G4。Figure 5 使用 69 个目标 McrA haplotypes。

严格 McrABG 分析中，McrA、McrB、McrG 分别比对和修剪后按 partition 拼接，使用 `MFP+MERGE`、1,000 UFBoot、1,000 SH-aLRT 和 BNNI。冻结 reference 含 464 个方向校正的严格位点、170 个 exact locus haplotypes 和 1,302 aa 拼接比对。MCRI、MCRII/MrtA-like 与 unresolved 的判定来自登记的 McrA/McrABG 树，而不是只依据基因名。

## 6. 泛基因组和质量感知 persistent family

OrthoFinder v2.5.5 在全部 447 个目标基因组上一次性定义 family universe。聚类前不删除短蛋白；小于 50 aa 的蛋白单独记录，短蛋白主导 family 从主要开放度和关联 universe 中排除，但保留在敏感性分析。完整 universe 为 17,673 个 family，主要频率分析使用 6,777 个 assigned、non-short-dominated families。

family presence 按 146 个 ANI cluster 折叠。含至少一个 HQ/MQ genome 的 85 个 cluster 和 263 个 HQ/MQ genomes 用于质量敏感性分析。泛基因组积累使用 500 个随机 cluster 顺序，计算累计 family 均值、2.5%-97.5% 区间和每次排列的 Heaps exponent。另在 90%、95%、99%、100% prevalence 和不同 family universe 下检查 strict-core erosion。

family richness 与 CheckM2 completeness 使用 Spearman 相关。completeness-adjusted 模型令 cluster 的检出概率为 `q_c = 1 - product_g(1 - completeness_g)`。Tier A 要求在 85-cluster 和 263-genome 两个 HQ/MQ cohort 中 observed prevalence 均 >=95%；首选 Tier B 要求 adjusted prevalence >=95%，且两个 HQ/MQ cohort observed prevalence 均 >=90%；Tier C 仅要求 adjusted cluster prevalence >=95%，作为模型依赖的敏感性集合。Tier B family 若在两个 HQ/MQ cohort 中的阳性单位里均有 >=95% 为单拷贝，则定义为 stable single-copy。

## 7. MCRII-associated family 与 linked HypA

正式比较为 17 个 resolved MCRII-positive clusters 对 59 个 MCRI-only clusters，排除 fragmented/unresolved 状态。每个 accessory family 同时评估 Fisher exact test + BH、species-tree PC weighted bootstrap 和 phylogenetic nearest-neighbour matching。Tier 1 需要三类证据一致且 phylogenetic-bootstrap q<0.10；Tier 2 是用于背景展示的 nominal candidates。比例差给出 Newcombe 95% CI。

OG0002535/HypA-like family 在 MCRII-positive 中为 8/17，在 MCRI-only 中为 0/59，并且 8 个阳性 cluster 中都位于 MCRII 20 kb 内，因此进入重点分析。该证据只说明保守邻域关联，不证明共转录、金属递送、直接相互作用或因果关系。

## 8. linked HypA 位点构型与镶嵌历史

17 个 MCRII-positive clusters 中，15 个 complete loci 进入构型比较。所有位点按 *mcrB* 方向统一，以 *mcrB* midpoint 为位置基准，记录基因顺序、方向、间隔和 HypA 状态。8 个 linked loci 的 HypA 都位于上游且同向，中位间隔约 1.26 kb。

canonical 和 linked HypA 折叠为 haplotypes 后建最大似然树。linked HypA 的 7 个 haplotypes 形成受限 clade。146-cluster species tree 上的分布用 Fitch parsimony 计算，最少需要 8 次状态变化；one-gain 模型会要求大量丢失。因此正文可写 repeated recruitment 与 patchy inheritance，不应写已证实某一 HGT 机制。

镶嵌分析按固定顺序拼接 electron-transfer triple CDS、triple-HypA intergenic、HypA CDS、HypA-*mcrB* intergenic 和 *mcrB* CDS，形成 8,142 bp alignment。300 bp window、50 bp step 共得到 157 个窗口；窗口距离矩阵和树分别与 triple、HypA、*mcrB*、McrAB 和 species-tree reference 比较，指标为 Spearman rho 和 normalized RF distance。另检查 exact-haplotype ARI/NMI、HypA 上游 300 bp motif、长度匹配的 non-edge controls 和 1,200 bp recipient-site crop。真实外边界 repeat audit 不支持 target-site duplication，所以不能写成完整 cassette 或 transposase-mediated insertion 已被证明。

## 9. HypA 结构比较

16 个 linked-positive genomes 各含一份 canonical OG0000680 和一份 linked OG0002535。完全一致序列折叠后得到 8 个 canonical 和 7 个 linked haplotypes。ColabFold v1.6.2 使用公共 MSA server，每个 query 5 个 model、3 次 recycle；分析 rank-1 apo monomer，不构建 HypA-McrB complex。

残基对应来自 pair-specific sequence alignment。结构以迭代 Kabsch 的 robust common core 对齐，残差 cutoff 4.0 A，最少 20 对 C-alpha。汇总 within canonical、within linked、between paralogs 的 core RMSD；因为 pairwise distance 共用同一模型，不是独立重复，相关 P 值仅作描述性探索。四 Cys scaffold 用 Cys 两两距离和最大 quartet distance 表示。SASA 使用 Shrake-Rupley、1.4 A probe、100 sphere points。8 个同基因组配对的 linked-minus-canonical Cys SASA 用 exact paired Wilcoxon 检验，并明确标为 exploratory。预测结构不赋予金属身份或占据率。

## 10. McrA PTM parent site 与 C452A 原始读段验证

从 PDB 1MRO chain A 映射 6 个已实验定义的 parent sites：H257、R271、Q400、G445、D450 和 C452。对 69 个 McrA haplotypes 记录 parent residue、+/-10 alignment columns 和 fixed MCRI-MCRII differences。C452A 表示 reference-equivalent site 上的基因组氨基酸替换，不代表成熟 PTM 已被测量，也不能直接推断催化效应。

三个 C452A haplotypes 定位于 McrA tree。HAP0021 的 ERR3525315 paired reads 使用 minimap2 v2.28 `-ax sr` 比对到完整 7,917 bp candidate contig；SAMtools v1.21 处理时排除 flags 3844，要求 MAPQ>=20、自定义 identity>=0.95、focal base quality>=20。统计全 contig/McrA breadth、depth、跨 codon template 和正反链平衡。

候选模板再与 205 个 unique McrA-containing contigs 竞争比对；该 panel 来自 242 个 study source contigs。minimap2 参数为 `-ax sr -N 100 -p 0.20 --secondary=yes`，分别记录 candidate-only、unique-best 和 tied/competitor。焦点位点重叠的 31-mer 和 51-mer 对同一 panel 检查唯一性。结论仅限于 genomic AGC codon 和 contig assignment，不延伸到 PTM、酶活或 3-NOP 反应。

## 11. 六种 MCR 受体的选择、建模与 REP04 校正

正式六种背景为：REP01 paired MCRI、REP02 paired MCRII、REP03 C452A MCRII、REP04 HAP0127 dual-background MCRII、REP05 MCRI-only、REP06 MCRII-only。选择考虑 genome quality、locus completeness、haplotype 可追溯性、对照逻辑和必要的 raw-read support。

McrA:McrB:McrG trimer 使用 AlphaFold2-multimer v3/ColabFold，paired+unpaired MSA、5 models、6 recycles、multimer rank、no relax。工作性 QA 为 pTM>=0.70、ipTM>=0.65、mean pLDDT>=75、mean inter-chain PAE<=15 A。每个 rank-1 trimer 通过 BLOSUM62 sequence alignment 与 1MRO 的两个 A:B:G half 分别拟合，拼成 A2B2G2，并保留 1MRO 的两枚 F430。每个 half 要求 fit RMSD<=5 A、aligned C-alpha>=700；整体要求 6 条蛋白链、2 枚 F430 且无 <2.5 A inter-chain C-alpha clash。native hexamer 只作可行性试验，不作为最终受体来源。

REP04 的旧 code-4 composite ORF 被发现给两条 McrG 链各增加了错误 residues 1-187。table-11 校正把 *mcrD* 与 *mcrG* 分开，得到 265-aa McrG C/F chains。正式身份因此改为 HAP0127 dual-background MCRII，受体重新构建、静态指标重算、六条轨迹按同一登记 seed policy 重跑。旧 composite-chain receptor 和轨迹只能留作 provenance，不能进入受体比较。

## 12. 静态口袋与 connected-probe 通道

跨受体映射 F430-proximal shell、extended pocket、gate 和 channel-axis homologues。蛋白与 F430 重原子按 element-specific van der Waals radii 作为障碍，不使用氢。40 A 立方 grid 分别采用 0.50 与 0.25 A spacing；probe radius 从 0.40 到 1.60 A，每次增加 0.05 A。target 定义为从 1MRO 转移的 F430 S2 或 distal-group centroid，target sphere radius 为 1.0 A。使用 26-neighbour connectivity 判断 target-accessible voxels 是否连到 box boundary，并统计 Ni 12 A 内 local connected volume。

两种 spacing x 两种 target 形成 4 个技术条件，最大连通 probe radius 的中位数为 consensus bottleneck，同时保留 min、max 和特定半径下的 connected condition 数。vdW radii 另做 +/-0.10 A 敏感性。`<0.40 A` 表示最小测试半径也无路径，是 left-censored。该指标是静态坐标几何，不是动态 opening probability 或 ligand transport kinetics。

## 13. 匹配 3-NOP 局部精修

建立 hydroxyl-toward-Ni 与 nitrate-toward-Ni 两类共享 orientation，每类 4 个 conformers，在所有受体中保持相同 F430-relative placement。Meeko v0.7.1 准备 ligand，使用 Gasteiger charges。Vina Python API v1.2.7 同时采用 Vina 和 Vinardo，grid 为 18 x 18 x 18 A、spacing 0.375 A、中心 common Ni coordinate `(34.400, 36.399, -58.175)`；BFGS 最多 200 步、1 CPU、seed 83101，不进行 global search。

每个 pose 分别在 protein-only 和 F430-explicit steric context 中优化。后者保留 61 个非 Ni F430 重原子的 zero-charge steric/shape terms，Ni 不进入 empirical score，只作为几何参考。总设计为 6 receptors x 2 contexts x 2 scores x 2 orientations x 4 conformers = 192 runs。

strict consensus 要求两种 score 均 <=0、无 ligand-F430 non-Ni <1.8 A、intended O-Ni 在 1.8-4.0 A、orientation 保留、input-output ligand RMSD<=2 A、Vina/Vinardo pose disagreement<=2 A。F430 penalty 采用 one-sided paired Wilcoxon，并在受体内 Holm 校正。结果只能称 local accommodation，不称 global docking、binding affinity 或 metal coordination energy。

## 14. 3-NOP 力场与正式 MD

蛋白和 F430 使用 OpenMM July-2024 CHARMM36m 实现，水和离子使用匹配 CHARMM TIP3P。3-NOP 使用 GAFF 2.2.20、AmberTools 24.8 AM1-BCC charges，并对 C1-C4-O5-N6 torsion 做 molecule-specific relaxed-QM correction。12 个 30-degree scan points 采用 B3LYP-D3(BJ)/def2-SVP constrained optimization 和 B3LYP-D3(BJ)/def2-TZVP single point。校正 profile 的 RMSE、max absolute error 和 leave-one-out RMSE 分别为 0.394、0.669 和 0.579 kcal/mol。GAFF2-CHARMM bridge 恢复 63 个 ligand intramolecular Coulomb exceptions。本研究未使用收费 CGenFF 参数，不能写成 CGenFF 与 GAFF 比较。

设计为 6 receptors x 2 registered starting orientations x 3 independent seed sets = 36 trajectories。两枚 F430 均保留，site 1 放一分子 3-NOP，site 2 作为空置 F430 integrity control。体系 pH 7.4 加氢，矩形周期盒每侧至少 1.0 nm padding，0.15 M ions 并中和；PME cutoff 1.0 nm，Ewald tolerance 5e-4，bonds-to-H constrained，water rigid。

OpenMM v8.4.0.dev-4768436 使用 Langevin-middle integrator，310 K、collision rate 1 ps^-1；Monte Carlo barostat 为 1 atm、每 25 steps 尝试一次。minimization 最多 5,000 iterations，tolerance 50 kJ/mol/nm。初始 backbone/F430 core/ligand restraints 为 1,000 kJ/mol/nm2；在 1 fs 下依次 50、100、150、200、250、310 K，每段 10 ps NVT。随后 4 x 25 ps NPT，把 restraints 依次降到 250、100、25、0。production 使用 2 fs、CUDA mixed precision 和 1 ns restartable chunks，先运行至登记的 100-ns decision point；因任一单元未通过完整收敛门控，按预注册规则将全部 36 条轨迹统一延长至 200 ns。10 ps metrics、50 ps solute DCD、1 ns full-system coordinates、100 ps checkpoint。最终总采样为 7.20 microseconds。

`REP02_NITRATE_PROD_R1` 的 CUDA minimization NaN 经实现审计发现与 addHydrogens 前未登记 Python random seed 有关。修复在 addHydrogens 前设置登记 seed、addSolvent 前重设同一 seed，并在 single-thread CPU 完成确定性严格 minimization，再回到原 CUDA equilibration/production；velocity 和 barostat seeds 不变，其他 35 条不修改。

## 15. whole/unwrapped/aligned 轨迹处理与收敛门控

每条轨迹 200 个 solute DCD chunks 逐个核验 run ID、序号、累计时间、byte size 和 SHA-256。按 topology bond graph make whole，再相对相邻帧用 nearest lattice translation 连续 unwrap；按 protein backbone N/CA/C/O 全局 Kabsch 对齐到 equilibrated time-zero structure。ligand RMSD 另在 site-1 F430 heavy atoms 上局部对齐。全部 7,200 个 chunks 和 144,000 frames 独立重哈希或回读，首末帧指标在 0.01 A 内复现。

最终主窗口为 20-200 ns；100-200 ns 用作 extension-validation window，20-100 ns 保留为原始 decision-point 比较窗口。hydroxyl start 的 target 为 O3，nitrate start 为 O7/O8 中较近者。主 pose retained 定义为 ligand RMSD<=4 A 且 target O-Ni<=5 A；3/5、4/6、5/8 A 为阈值敏感性。O-Ni<=4 A 只标记 classical pre-reactive geometry。连续至少 1 ns 不满足主状态定义为 initialized-pose loss，不等同真实解离。residue contact cutoff 为 4 A，5 A 为敏感性；同源位点使用校正后 48-row map，REP04 McrG wall/gate 为 F120/F123。

每帧检查两枚 F430 的 Ni-N1/N2/N3/N6，共 8 条距离；joint 1.75-2.35 A occupancy>=0.99 才通过。100-ns decision point 的 within-trajectory convergence 比较 60-80 和 80-100 ns；最终 200-ns release 比较 160-180 和 180-200 ns，均要求 RMSD 与 O-Ni median difference<=0.75 A、pose occupancy difference<=0.20。between-replicate gate 使用最终 100-200 ns summaries：三个重复 RMSD/O-Ni range<=2 A，occupancy range<=0.35。任何 receptor-pose cell 未通过完整非完整性门控，就必须统一延长全部 36 条到 200 ns，禁止选择性延长。最终 release 中 36/36 通过 F430 QA，26/36 通过轨迹内门控；只有 REP05 hydroxyl 单元通过重复间门控，但该单元并非三条轨迹均通过轨迹内门控，因此仍为 0/12 cells 通过全部收敛标准。冻结判定为 `200NS_CONVERGENCE_NOT_ESTABLISHED`。

统计以 trajectory-level 20-200 ns summary 为单位，并将每种受体状态的一件代表结构作为条件限定。`endpoint ~ receptor * pose` 的 receptor effect 使用 Freedman-Lane residual permutation 控制 pose，pose effect 控制 receptor，interaction 从 additive model 残差置换。每个正式检验 99,999 次 deterministic permutations，并在预定义 endpoint family 内 BH。20-100 与 100-200 ns cell means 的 Spearman 系数和描述性 rank shift 用于窗口稳定性审计，不定义亲和力排序。代表结构不凭视觉挑选：先按 4 项 cell endpoint 的 range-scaled distance 选 central trajectory，再选最接近该 trajectory RMSD/O-Ni median 且与多数 pose state 一致的 20-200 ns frame。

## 16. Pitta PRJNA666417 体内验证

公开试验包括 8 头奶牛，对照和 3-NOP 组各 4 头，3-NOP 剂量 60 mg/kg dry matter；week 4、8、12 形成 24 个 matched metaG/metaT animal-week pairs。该部分是公共数据二次分析，不新增动物实验。样本 metadata、reference、threshold 和 estimability rule 均在 treatment modelling 前冻结。

广义 nucleotide reference 由 464 个方向校正的 McrABG loci 构成，并连接到 146-cluster registry。23-mers 只有在 MCRI 或 MCRII 中存在、并在 opposite class 与 unresolved homologues 中缺失时才保留。参数在 treatment labels 解盲前用 cluster-held-out synthetic fragments 和 phylogenetically matched no-MCR decoys 选择。paired reads 联合扫描，marker base Phred>=20；leading class 至少 1 个 distinct marker hit，且比另一类多至少 1 hit 才分配。counts 归一化为每百万 observed read pairs。

严格定量要求每类 assigned pairs>=20，且最佳 compatible locus marker breadth>=0.50。主 endpoint `log2(MCRII:MCRI)` 要求两类都通过。RNA/DNA 双比值为 `log2[(metaT MCRII/metaT MCRI)/(metaG MCRII/metaG MCRI)]`，使用登记的 0.5-pair pseudocount。少于 16 个 animal-week cells 或少于 6 头动物时，endpoint 定义为 NOT_ESTIMABLE，即不可估计。保留 below-gate ratios 的模型只能称 prespecified all-sample sensitivity，不可替代严格主终点。

模型含 treatment、categorical week 和 interaction。random-intercept fit 出现 singular covariance，因此按登记 fallback 使用 animal-cluster-robust OLS；animal 仍是 biological replicate。8 头动物中任选 4 头处理共有 70 种分配，全部穷举以获得 exact overall 和 interaction P values。

fine genomic context、representative haplotype、六 receptor-linked states 和 C452A 必须依次通过 leave-one-cluster-out generalization、precision、recall、decoy specificity、marker depth 与 biological replication gates 才能进入 treatment model。没有任何六受体或 C452A reference 通过完整门控，因此不拟合精细状态 treatment effect。该阴性结果表示 public short reads 的分辨率不足，不表示六种结构反应相同。

## 17. 软件、复现与投稿前补充

Figure 7 冻结环境包括 NumPy 1.26.4、pandas 2.3.3、SciPy 1.17.1、RDKit 2025.09.5、Matplotlib 3.10.9、PyMOL 3.1.0。Figure 9 发布包使用 NumPy 1.26.4、pandas 2.3.3、Matplotlib 3.10.9 和 Pillow 12.3.0。每张图均保留 source tables、render scripts、QA 和 checksums。

投稿前仍需补充最终 repository URL/DOI、完整 accession table 和个别运行环境的精确 patch version。校正 REP04 后的 200-ns MD 主图、Extended Data 8、源数据和复算脚本已经冻结。大体积 MD 轨迹应公开存档；至少要公开 topology、restart、representative coordinates、trajectory-level source data 和可复算全部 endpoint 的脚本。
