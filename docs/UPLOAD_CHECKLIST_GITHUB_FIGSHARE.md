# GitHub and Figshare release checklist

## Scientific freeze

- [ ] Confirm Figures 1-7 and 9 against the manuscript legends.
- [x] Complete corrected 200-ns MD analysis and replace the Figure 8 placeholder.
- [ ] Confirm REP04 is labelled HAP0127 dual-background MCRII everywhere active.
- [ ] Run `python scripts/reproduce_figures.py --figures all` in a clean environment.
- [ ] Run `python scripts/audit_release.py`; require overall `PASS`.

## Authorship and identifiers

- [ ] Add all author names, ORCIDs and affiliations.
- [ ] Add corresponding-author and maintainer email addresses.
- [ ] Add article title, journal citation and DOI when assigned.
- [ ] Create the GitHub repository and fill `CITATION.cff` from the template.
- [ ] Reserve the Figshare DOI and insert it in all metadata files.

## Rights and privacy

- [ ] Complete every row of `SOURCE_RIGHTS_AUDIT_TEMPLATE.tsv`.
- [ ] Exclude non-redistributable assemblies; retain accession/checksum metadata.
- [ ] Select the licence for author-generated data and figures.
- [ ] Confirm no credentials, private keys, host paths or controlled data remain.

## Integrity and upload

- [ ] Rebuild Figshare archives on the server with the supplied builder.
- [ ] Verify SHA256 and MD5 values after download/upload.
- [ ] Keep individual GitHub files below 95 MiB.
- [ ] Upload archives, public metadata, README, rights table and manifest to Figshare.
- [ ] Test the public links and DOI before publishing the manuscript.
