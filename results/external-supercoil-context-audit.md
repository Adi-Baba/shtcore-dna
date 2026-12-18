# External supercoil-context audit

Audit date: 2026-11-19. This is an out-of-scope context dataset, not a
plectoneme-label import.

## GEO GSE153372

NCBI GEO describes a public *C. elegans* series using psoralen-based
sequencing to map genome-wide negative-supercoiling signal. The series has
wild-type and perturbation samples plus processed/RAW track downloads. It is
useful for a future sequence-versus-supercoiling context analysis.

It cannot close the current SHT benchmark because it has no:

- single-molecule plectoneme-density observations in the paper's 250-bp-bin
  definition;
- matched 3D DNA coordinates or C4′ atom records;
- contour-resolved apex/component/lineage measurements;
- matched straight-DNA geometry controls in the SHT coordinate convention.

The GEO signal therefore remains an independent biological context track. It
must not be converted into plectoneme density, used as an SHT score, or treated
as a structural trajectory. The source is listed in
`external-plectoneme-source-audit.csv` as `geo_gse153372`.

Source: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153372>

## COMBI-Tweez Nature Communications source data

The 2024 COMBI-Tweez article (Shepherd et al., DOI
`10.1038/s41467-024-47126-6`) deposits a 282,414,026-byte source-data ZIP
(`41467_2024_47126_MOESM21_ESM.zip`, SHA-256
`6f9d94fdf8da087b4125c2d512a21c848a40994b999efef1043247dc480b34de`).
The archive was inspected directly. It contains figure/source tables and
microscopy/tweezers assets, but no `.pdb`, `.cif`, `.nc`, `.prmtop`, or `.dcd`
coordinate files and no 250-bp measured sequence-density table. It therefore
does not close either the C4′ trajectory gate or the plectoneme-label gate.

## COMBI-Tweez Zenodo archive

Zenodo record `7786636` ("Data supporting COMBI-Tweez...") exposes a
23,454,392,880-byte `collated data.zip`. A ZIP64 central-directory read found
374 entries: 84 `.lvm` single-molecule traces plus microscopy and analysis
assets. It contains no `.pdb`, `.cif`, `.nc`, `.prmtop`, or `.dcd`
coordinates and no 250-bp plectoneme-density table. The archive is retained as
experimental context only and is not routed into SHT.

Sources:

- <https://doi.org/10.1038/s41467-024-47126-6>
- <https://zenodo.org/records/7786636>
