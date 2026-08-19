# Source-data correction boundary

Active Supplementary Figures S3-S8 use the corrected REP04 identity,
`HAP0127 dual-background MCRII`. Numerical static-channel and local-refinement
values were retained after geometry revalidation; only the invalid fusion label
and the corresponding categorical state name were changed.

Several S1/S2 upstream audit tables retain columns or rows named
`has_mcrDG_fusion`, `MCRDG_FUSION_vs_OTHER_MCRII` or
`MCRII_LIKE_BDGA_DG_FUSION`. These fields document the superseded code-4
annotation branch. They are not used as active biological contrasts in the v05
supplementary figures. The active formal contrasts are MCRII-positive,
dual-MCRI/MCRII and MCRII-only, as shown in Supplementary Figure S2.

Do not interpret a retained legacy field as evidence for a biological mcrD-mcrG
fusion. The correction audit is visualized in Supplementary Figure S8 and
described in `docs/RELEASE_STATUS.md` at the repository root.
