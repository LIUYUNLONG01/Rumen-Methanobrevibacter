# Analysis workflow provenance

`upstream/` contains the staged scripts used for candidate-genome processing,
quality-aware population genomics, MCR extraction and phylogeny, pangenomics,
HypA analysis and C452A validation. The directory preserves execution history;
some scripts retain cluster-specific scheduler settings and should be adapted
through `config/config.example.yml` before rerunning.

`md/` contains the 3-NOP parameter route, production/analysis scripts and the
corrected 200-ns extension records. It does not contain raw trajectories or
checkpoints. See `docs/REPRODUCIBILITY_LEVELS.md` and the complete Methods for
the distinction between figure redraw and full analysis recomputation.
