# Supplementary figure release

This directory contains the source tables, portable assembly code, frozen
render inputs and legends for Supplementary Figures S1-S10. The frozen inputs
are retained where an exact composite depends on PyMOL views or a preceding
published-stage layout. Analytical values remain available in
`04_source_data/`; frozen images are not independent observations.

Rebuild and validate the ten composites from the repository root:

```bash
python scripts/reproduce_supplementary.py
```

To regenerate the corrected REP04 PyMOL views, first change into this directory
and run the `.pml` files in `05_code/`. The included frozen views make PyMOL
optional for ordinary figure reproduction.
