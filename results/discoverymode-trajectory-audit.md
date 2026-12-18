# DiscoveryMode trajectory candidate audit

`../DiscoveryMode/trajectory_points.csv` was
checked as a possible local trajectory input. It has only four columns:
`walker`, `point_index`, `PC1`, and `PC2`, with 20 points each for “Ideal
B-DNA” and “Crystal (1BNA)”. These are reduced-state/PCA coordinates, not
three-dimensional C4′ coordinates.

The file has no residue keys, base identity, chain ordering, sequence hash,
linking number/superhelical density, force, or mmCIF model records. It is
therefore rejected by design and cannot be used for the fixed-condition SHT
trajectory gate. The rejection is recorded in
`results/external-trajectory-source-audit.csv` as `discoverymode_points`.
