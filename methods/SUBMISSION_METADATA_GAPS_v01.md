# Submission metadata gaps

The analytical logic and thresholds are frozen. The following bibliographic or archival fields should still be confirmed before submission; none should be guessed.

1. Exact patch versions from the archived runtime logs for MAFFT, ClipKIT, IQ-TREE, HMMER, and the MCR ColabFold environment. The methods currently report major/minor versions or the exact command where the patch version was not present in the frozen local record.
2. Final accession table and citation for each of the ten source genome resources, including direct ENA/WGS records within the ruminant gut archaeome group.
3. Final repository URL and archival DOI for scripts, source data, environment files, and figure panels.
4. Public archive identifier for the 36 MD trajectories or a documented reduced-data deposit if complete DCD files cannot be hosted with the article repository.
5. Final corrected REP04 MD figure release. Local ED8-ED10 files predate the REP04 table-11 correction and must not be submitted as corrected evidence.
6. Final decision on the 200-ns extension. At the frozen 100-ns checkpoint, the registered decision was `EXTEND_ALL_36_TRAJECTORIES_TO_200_NS`; final receptor ranking must remain withheld until that rule is satisfied or the article explicitly frames the simulations as a 100-ns checkpoint study.
7. Ethics wording for secondary use of PRJNA666417 should follow the journal's exact form. The present study generated no new animal samples, but the original Pitta study's ethical approval should be cited from that publication.
8. Verify the public study metadata wording and units for 3-NOP dose (`60 mg kg-1 dry matter`) against the original sample sheet and paper at final reference insertion.
9. Insert definitive citations for CheckM2, GTDB-Tk/GTDB R232, skani, Prodigal, KOfam/KofamScan, HMMER, OrthoFinder, MAFFT, ClipKIT, IQ-TREE, ColabFold/AlphaFold2, Shrake-Rupley/Bio.PDB, minimap2, SAMtools, Meeko, AutoDock Vina/Vinardo, CHARMM36m, OpenMM, GAFF/AmberTools, and the F430 parameter source.

## Claim checks before submission

- Do not use `mcrDG-fusion MCRII` for REP04. Use `HAP0127 dual-background MCRII`.
- Do not write that BWA was used for HAP0021. The frozen runner used minimap2 `-ax sr`.
- Do not call six receptors experimental structures; they are genome-derived predicted/assembled receptors anchored to 1MRO.
- Do not call the local refinement global docking or report its score as binding energy.
- Do not report initialized-pose loss as a physical off-rate or residence time.
- Do not call the Pitta strict primary endpoint significant; it was not estimable.
- Do not infer six-state in vivo treatment effects; no fine-state reference passed the complete inferential gate.
- Do not include the excluded within-genome paired MCRI/MCRII exploratory branch or create an ED13 from it.
