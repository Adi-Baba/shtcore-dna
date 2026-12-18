# Helical handedness validation: twist sign recovers chirality

Question: does the SHT centroid-twist estimator recover helix
handedness on real structures — negative for left-handed Z-DNA,
positive for right-handed A/B-DNA? Pure geometry, zero
flexibility interpretation. Protocol frozen in
`docs/helical-handedness.md` (label rule, hand-audit, pilot /
confirmatory split).

## Pilot (seen while scoping, excluded from the tests)

Z: 131D, 1D39, 1D41 — all negative. B: 102D, 111D, 1BNA,
7BNA, 9BNA — all positive. 133D/1D24/242D matched only
full-text grep, no label class — stay out of all sets.

## Confirmatory (frozen twist values, final binary)

| Set | n | Positive | Negative | One-sided sign p | Verdict |
|---|---|---|---|---|---|
| Z (expect neg) | 12 | 0 | 12 | 0.00024 | PASS |
| B (expect pos) | 28 | 28 | 0 | 3.7e-09 | PASS |
| A (expect pos, secondary) | 46 | 44 | 2 | 1.5e-11 | PASS |

Exclusions, all upstream of analysis (legacy cohort rule,
documented in port-status): Z set 7 (1XAM, 210D, 279D, 391D,
392D, 4XQZ, 8OE7), B set 6, A set 32 — every one EXCLUDED
("automatic chain selection requires exactly two canonical
DNA chains"), zero analysis failures among labeled structures.
Three analyzed-cohort skips from the earlier parity work do not
overlap these sets. 210D specifically fails auto-selection
(single DNA chain) and stays out per the prespecified rule.

Against-prediction cases (named, not hidden): 1A8W
(twist −0.835) and 1D24 (twist −0.349) are A/B-labeled duplexes
with negative twist — both carry lesions/modifications (check
titles), i.e. plausibly distorted handedness, but they count
against the majority as recorded.

## Verdict: POSITIVE RESULT

All three prespecified sign tests pass, two with zero
counter-examples out of 12 and 28. The SHT twist estimator
recovers helix handedness on real crystal structures,
including 12/12 left-handed duplexes. This validates the
helical math core — the part of the theory that was never in
doubt mathematically, now confirmed empirically on real data.

Scope honesty: this says nothing about flexibility, Lp, or
nucleosomes (A/B/C falsified those). It says the twist
estimator measures what it claims to measure: signed helical
turns. That is the foundation any future SHT application must
stand on, and it stands.

Reproduce: `cargo run --bin batch -- --manifest
../sht-dna-rust/results/cohort-v1/structure_manifest.csv
--all-included --out /tmp/v1_twist_final.csv` (frozen twist
values), then the sign counts above from the frozen label rule
+ hand-audit in `docs/helical-handedness.md`.
