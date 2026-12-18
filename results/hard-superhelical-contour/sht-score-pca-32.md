# Contour-score adapter smoke run

`sht-score-pca-32.csv` is a structural pipeline check for 8SZW, 8T02, 8T00,
and 1ZYF. `contour_score.py` consumed every contour interval from the
32-slice PCA exports and preserved repeated intervals before averaging
`max(K-2, 0)` within a bin.

The mapping was generated from the residue-assignment audit by
`build_contour_mapping.py`. It uses deposited residue indices as local
positions, so all short structures fall in one 250-bp bin. This is **not** a
comparison to the published fluorescence-density benchmark and must not be
interpreted as sequence evidence. A validated construct sequence/base-position
map and experimental labels are still required for that comparison.
