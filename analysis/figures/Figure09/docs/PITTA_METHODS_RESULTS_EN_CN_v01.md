# Pitta in vivo validation module

## Methods (English)

The PRJNA666417 cohort comprised eight dairy cows assigned at animal level to control or 3-NOP treatment (60 mg kg-1 dry matter), sampled at weeks 4, 8 and 12. Twenty-four metagenomes and their 24 matched metatranscriptomes formed 24 animal-week DNA/RNA pairs. Sample metadata and analysis thresholds were frozen before effect modelling.

The broad nucleotide reference contained 464 strand-corrected McrABG loci linked to the 146-cluster population registry. Class-specific 23-mers were retained only when they occurred in MCRI or MCRII and not in the opposite class or unresolved homologues. Parameters were selected using cluster-held-out synthetic fragments and phylogenetically matched no-MCR genomes before biological treatment labels were tested. Paired reads were scanned jointly, and marker-contributing bases required Phred >=20. A pair was assigned when the leading class had at least one distinct marker hit and exceeded the other class by at least one hit. Counts were normalized per million observed read pairs.

A class was strictly quantifiable when it had at least 20 assigned pairs and the best compatible locus had marker breadth >=0.50. The primary log2(MCRII:MCRI) endpoint required both classes to pass. The paired RNA/DNA endpoint was log2[(metaT MCRII/metaT MCRI)/(metaG MCRII/metaG MCRI)], with the registered 0.5-pair pseudocount. Endpoints with fewer than 16 animal-week cells or fewer than six animals were declared not estimable. All-sample models retaining below-gate ratios were prespecified sensitivity analyses.

Models included treatment, categorical week and their interaction. Random-intercept fits produced singular random-effect covariance; therefore, the registered fallback of ordinary least squares with animal-cluster-robust covariance was used. The animal remained the biological replicate. Treatment labels were exhaustively permuted among the eight animals, giving all 70 allocations of four treated animals, to obtain exact overall and interaction P values.

Fine genomic-context, representative-haplotype and C452A references were evaluated separately. A fine state could enter treatment modelling only after passing independent LOCO generalization, precision, recall, decoy specificity, marker depth and biological replication gates. Failure at any stage forced aggregation to broad MCRI/MCRII or descriptive detectability reporting.

## Results (English)

All 24 metagenome-metatranscriptome pairs passed file and aggregation QA. The broad marker reference achieved MCRI precision 0.988 and cluster recall 0.916, MCRII precision 0.975 and recall 0.827, with specificity 1.000 against 5,000 non-MCR decoys.

The strict RNA/DNA double-ratio gate retained only five animal-week cells from three animals; the strict metaG and metaT ratios retained 10 cells from five animals and nine cells from four animals, respectively. Consequently, the frozen primary and strict secondary models were not estimable.

In the all-sample sensitivity set, 3-NOP was associated with lower metaT log2(MCRII:MCRI) at weeks 4, 8 and 12: -1.641 (95% CI, -2.461 to -0.820), -0.922 (-1.759 to -0.085) and -0.920 (-1.787 to -0.054), respectively. The exact overall animal-label P value was 0.0286, whereas the treatment-by-week interaction was not supported (P = 0.400).

The RNA/DNA double log2-ratio contrasts were -1.378 (95% CI, -2.252 to -0.505), -0.794 (-1.539 to -0.050) and -0.431 (-1.220 to 0.357) at weeks 4, 8 and 12. The exact overall P value was 0.0286 and the interaction P value was 0.314. By contrast, the metaG log2(MCRII:MCRI) contrasts were smaller and lacked exact overall evidence (P = 0.171). Thus, within this sensitivity analysis, the relative MCRII-versus-MCRI shift was stronger at the transcriptional layer than at the DNA representation layer. This does not rescue the non-estimable strict primary endpoint.

Fine-state recruitment did not support a six-receptor treatment comparison. None of the six receptor-linked states passed the complete inferential reference gate, and paired depth was absent for several MCRII-linked haplotypes and C452A. No fine genomic-context, exact-representative or allele treatment model was fitted. This negative result defines the resolution of the public short-read cohort and is not evidence that the six MCR structures respond equivalently.

## 方法与结果要点（中文）

Pitta PRJNA666417 队列包含 8 头奶牛，对照组和 3-NOP 组各 4 头，3-NOP 剂量为 60 mg kg-1 干物质；第 4、8、12 周共形成 24 个 metaG/metaT 配对 animal-week。使用 146 个 population cluster 中 464 个校正方向的 McrABG 位点构建广义 MCRI/MCRII 23-mer reference。严格定量要求每一类至少 20 对分配读段，并且最佳兼容位点 marker breadth >=0.50。严格双比值还要求 metaG 和 metaT 中两类 MCR 均通过门槛。

严格 RNA/DNA 主终点仅剩 5 个 animal-week、3 头牛，因此按冻结规则不可估计。全样本敏感性分析保留 24 个配对单元，并使用动物聚类稳健 OLS；8 头牛中 4 头作为处理组共有 70 种可能分配，全部用于精确标签置换。

3-NOP 组的 metaT log2(MCRII:MCRI) 在第 4、8、12 周相对对照分别降低 1.641、0.922 和 0.920，整体精确 P = 0.0286。RNA/DNA 双 log2 比值对应降低 1.378、0.794 和 0.431，整体精确 P = 0.0286。metaG 的整体精确 P = 0.171，表明这组敏感性结果主要表现为转录层面的相对状态变化，而不是同等强度的 DNA 层面组成变化。交互检验不支持时间依赖效应，因此不能写成效应随时间显著变化。

精细 marker 审计未支持六个结构状态的体内处理效应模型。六个受体关联状态均未同时通过 reference generalization 与样本配对深度门槛；C452A 和多个 MCRII 精细单倍型尤其缺乏深度。因此 Figure 9 的结论应限定为广义 MCRI/MCRII 转录状态关联，不能声称已经在 Pitta 数据中验证六种 MCR 的受体特异响应。

## Claim boundary

**Supported:** 3-NOP is associated with a lower broad MCRII:MCRI transcriptional state relative to control in the preregistered all-sample sensitivity analysis, with a corresponding RNA/DNA shift and weaker metaG evidence.

**Not supported:** absolute MCR abundance change, direct inhibition or binding, causal mediation by MCR structure, treatment-by-week heterogeneity, C452A-specific response, paired/only-context response, or six-receptor-specific in vivo effects.
