# eLife 36557 supporting-file audit

Audit date: 2026-11-19. The files below were downloaded from the public eLife
figure/additional-files page and inspected as DOCX packages. This audit checks
whether the published benchmark labels are actually deposited; it does not
digitize plotted curves or substitute model predictions for measurements.

| Public file | Declared contents / inspection result | SHA-256 |
|---|---|---|
| `elife-36557-supp1-v2.docx` | Dinucleotide parameters for the physical model; no measured density table | `dad71aa4723c1eb2d78dd69628a1900b155db694f6fc6e06ede9e7606022b8c3` |
| `elife-36557-supp2-v2.docx` | DNA insert sequences; no measured density table | `d2b177a650269f41a8a59b504c06b835fc85ba453912946908696104ee540fab` |
| `elife-36557-supp3-v2.docx` | Materials for template 1; no measured density table | `df4ee7cb5e2f72e6c9173377b8855e9a4749bd78ef35b0a01354b331d1118b82` |
| `elife-36557-supp4-v2.docx` | Materials for template 2; no measured density table | `b151c3c5d63596a1be198a6af020fd3844fec684cc1dc96f2692472e87dade8f` |
| `elife-36557-transrepform-v2.docx` | Transparent-reporting form explicitly says no source data were deposited; reports molecule/frame counts only | `65029150936d4db6de3e8f2c223a04e835ee537a112c307c0c02a0eb44b29c96` |

The public figures page lists five additional files (the four supplements plus
the transparent-reporting form). The first four contain parameters, sequences,
or construction materials; the transparent-reporting form explicitly says
there is no deposited source data and that MATLAB analysis code is available
upon request. Therefore the published 250-bp density labels and per-molecule
measurements cannot be ingested from the public files without author-supplied
data. The benchmark remains `blocked_raw_labels_unavailable`; no figure
digitization is used.

## Direct version-1 archive recheck

The public figures page exposes the direct archive
`https://cdn.elifesciences.org/articles/36557/elife-36557-supp-v1.zip`.
It was fetched on 2026-11-19 and SHA-256 hashed as
`df1160e7f752f6b5efec4ee656b3cbbbd636ef2957eb9597e9dd48f0796c6115`
(10,596,136 bytes).  `unzip -l` shows 11 members: four figure-supplement
PDFs, one video, four DOCX supplementary files, and one transparent-reporting
DOCX.  `pdftotext` finds plotted axis labels and captions only; it finds no
machine-readable density table, per-molecule trace, or C4′ coordinate file.
The PDF text contains the words “Plectoneme density” but no numeric row data,
so this archive does not close the raw-label gate and was not digitized.

Source page: <https://elifesciences.org/articles/36557/figures>

The complete public repository trees were rechecked separately:
`kahutia/Plectoneme_analysis` contains no machine-readable density-data file;
`kahutia/Plectoneme_prediction` exposes `DinucleotideParameters.csv` only.
This repository-tree check is recorded as `github_tree_recheck` in
`results/external-plectoneme-source-audit.csv`.

The version-of-record PDF was rechecked separately. Its data-availability
paragraph points to the manuscript and supporting files, and its acknowledgements
state that the reported data are available from the corresponding authors upon
request. This is consistent with the transparent-reporting form and does not
provide a machine-readable density table. The PDF check is recorded as
`version_record_data_statement` in
`results/external-plectoneme-source-audit.csv`.
