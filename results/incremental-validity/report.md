# Incremental validity of C4′ primitives over curvature

> Pre-registered study. Protocol: `docs/incremental-validity-study.md`.
> This is an association test on a confounded structural label, not a
> kink, contact, flexibility, or causal claim.

## Verdict

**PASS**

- Validation: 781 complexed / 203 free.
- Discovery: 954 structures.
- Window: 10–25 paired residues.

## Primary endpoint (validation)

| baseline AUC | candidate AUC | ΔAUC | 95% CI | permutation p |
|---:|---:|---:|---:|---:|
| 0.7903 | 0.8422 | 0.0519 | [0.0321, 0.0719] | 0.0110 |

PASS requires CI lower > 0, ΔAUC >= 0.03, and permutation p <= 0.05.

## Secondary (descriptive)

| metric | value |
|---|---:|
| ΔBrier (candidate − baseline) | -0.0132 |
| Δlog-loss (candidate − baseline) | -0.0252 |
| length-only AUC | 0.7840 |
| curvature-only AUC | 0.5046 |

Length-stratified ΔAUC:

| window | n | complexed | free | ΔAUC |
|---|---:|---:|---:|---:|
| 10-15 | 626 | 432 | 194 | 0.1024 |
| 16-25 | 358 | 349 | 9 | -0.1063 |

## Feature weights (candidate model, standardized)

| feature | weight |
|---|---:|
| intercept | 2.1716 |
| mean_curvature | 0.2695 |
| log_length | 1.0585 |
| log_length_sq | 1.1711 |
| log1p_prominence | -0.7079 |
| curvature_sd | 0.0628 |
| torsion_abs_mean | 0.2177 |
| bend_direction_coherence | 0.1908 |

## Interpretation

The frozen primitives add association signal beyond mean curvature and length on this label. The baseline is length-dominated: length-only AUC is 0.7840, while curvature-only AUC is 0.5046. The gain is therefore mostly over length, not over curvature. This does not validate kink detection, protein contact, flexibility, or causality.

## Scope honesty

- The label is polypeptide presence, not protein–DNA contact.
- Length is controlled, not eliminated; packing and resolution are not
  controlled.
- The 16–25 stratum has only 9 free structures, so its negative ΔAUC
  is unstable and does not confirm or contradict the primary result.
- A positive result is an association on a confounded label; it does not
  establish that the primitives measure a physical kink.
