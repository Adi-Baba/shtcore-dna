# eLife figure/source-data audit

Checked 2026-11-18 against the version-of-record figures page:
<https://elifesciences.org/articles/36557/figures>.

The page advertises five figures, one video, and five additional files. The
figure entries describe measured plectoneme-density curves and list DOI/image
links for the rendered figures. The additional files are explicitly:

1. dinucleotide model parameters (DOCX);
2. insert DNA sequences (DOCX);
3. template-one materials (DOCX);
4. template-two materials (DOCX);
5. transparent-reporting form (DOCX).

No figure entry exposes a CSV/TSV/JSON/XLSX source-data attachment, and the
downloadable figure/document assets contain rendered plots or prose rather
than machine-readable per-bin density rows. The repository therefore keeps
the raw-label status as `blocked_raw_labels_unavailable`; digitizing pixels
would violate the declared benchmark contract.

A subsequent public search for `e36557` CSV/source-data/density attachments
again resolved only to the article, rendered figures/PDF, and the public
model/analysis repositories. That recheck is recorded as
`public_search_recheck` in `results/external-plectoneme-source-audit.csv`.

Targeted archive searches for DOI `10.7554/eLife.36557` on Dryad, Zenodo, and
public data-index pages also returned no dataset record. The paper's own data
availability statement therefore remains the actionable path: request the raw
table from the corresponding authors, rather than digitizing rendered plots.
