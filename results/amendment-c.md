# Amendment C result: within-ensemble coupling (new core)

Frozen protocol: sibling `docs/cohort-v3.md` Amendment C (prespecified
2026-11-16, before outcomes). Per-nucleotide SHT roughness (nearest
slice to the nucleotide's own C4' height, ties → lower index) vs
per-nucleotide C4' ensemble RMSD, Spearman rho per structure,
one-sided exact sign test over structure directions plus the median
rho with a 5,000 group-resample… (structures-resample) bootstrap CI
(seed 20261116).

## Headline (new core, final binary)

- Structures with a computable rho: **92**, groups: **73**
- Positive directions: **16 of 92**; sign test p (one-sided) = **1.0000**
- Median rho = **-0.2039**, 95% CI **[-0.2663, -0.1371]**
- Skip log: 51 insufficient_models (<5; 42 are single-model
  minimized averages), 2480 ineligible manifest rows, zero
  unreadable / analysis-failed / missing-B.

## Verdict: FALSIFIED (third, independent falsification)

Prespecified direction was positive (higher local roughness →
more fluctuation). Only 16 of 92 structures point positive —
decisively no positive majority (sign p = 1.0).

On the letter of the frozen rule ("sign p ≥ 0.05 AND median CI
covering 0"): the first clause is met; the second is not, because
the median CI lies ENTIRELY BELOW zero. This is not a loophole —
it is stronger evidence against the prespecified positive
direction than the anticipated null-like outcome. A positive local
coupling is incompatible with these data either way.

## Post-hoc observation (NOT a discovery, NOT prespecified)

The tendency is negative, not null: high-omega loci fluctuate
LESS. Spot check (1ZYF, rho = -0.74): duplex termini show low
omega + high RMSD (terminal fraying), while interior kink-like
omega spikes (~70–85 at symmetric loci) show mid-range RMSD.
Plausible reading: omega tracks static geometric distortion
(a frozen kink is highly skewed yet rigid), while RMSD tracks
terminal mobility — two different things, neither tracking a
shared "flexibility". This reading is hypothesis-generating
only; it was not prespecified and must not be quoted as a
finding.

## What this closes

A, B, and C together falsify the flexibility-proxy program at
three independent levels: refined B-factors (A), ensemble spread
across constructs (B), and local coupling within ensembles (C).
The SHT geometric machinery (injectivity, twist estimators,
parity vs legacy) is untouched by these verdicts — what died is
the mechanical interpretation of `omega_roughness` as a
flexibility measure.

Reproduce: `cargo run --bin batch -- --manifest
../sht-dna-rust/results/cohort-v2/structure_manifest.csv
--method nmr --coupling --out /tmp/v3_coupling.csv`
Per-structure rows: `entry,group,rho,n_nt,mean_omega,mean_rmsd`.
