# Server-built Figshare candidate v01

The metadata in this directory was generated from the canonical analysis tree
on 18 August 2026 and verified locally against `MANIFEST_v01.tsv`.

The two sequence archives are intentionally not copied into the GitHub package.
They remain on the analysis server at:

`Mb_MCR_smallpaper_v01/release/figshare_genomes_v01/archives_REVIEW_RIGHTS_BEFORE_PUBLICATION/`

| Archive | Bytes | SHA256 | Status |
| --- | ---: | --- | --- |
| `Methanobrevibacter_all447_v01.tar.gz` | 205882108 | `6da82b4663f16ade2e16f5e06cac19f1d257513d82ab30e37784420fad66ccc4` | HOLD_FOR_RIGHTS_REVIEW |
| `Methanobrevibacter_ANI99_reps146_v01.tar.gz` | 64678246 | `669f704010fd05e3355d8cab493abd8d1af97519b5c725dfdad18da99c466f99` | HOLD_FOR_RIGHTS_REVIEW |

The release audit passed with 447 genomes, 146 nested representatives, zero
missing files, zero broken links and zero host-path hits in public tables.
Run `python scripts/verify_figshare_release.py figshare_genomes/server_release_v01`
from the repository root to verify all locally present artifacts.
