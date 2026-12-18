# Linker-containing closure audit: 7XX6

Command: `cargo run --release --bin linker-closure`.

7XX6 is a linker-histone assembly with matched 169-mer DNA chains `I` and
`S`. It is intentionally not pooled with the frozen ten-core-nucleosome panel:
its extra flanking DNA changes the open-curve endpoint estimand.

| quantity | value |
|---|---:|
| matched residues | 169 |
| fine mean `K` | 3.80 |
| fine multipass fraction | 0.75 |
| open strand `ΔWr` | −6.945848 |
| open centreline `ΔWr` | +8.643886 |
| signed centreline pitch | −0.00109584 turns/Å |
| strand tangent closure 1×/2×/4× | −9.467914 / −9.592831 / −9.684379 |
| centreline tangent closure 1×/2×/4× | +6.396046 / +6.206391 / +7.418027 |
| direct closed strand `ΔWr` | −7.849339 |

The negative strand closure and positive centreline closure disagree by many
turns. This is evidence that the linker endpoints are a different geometric
regime, not evidence for a sign flip or a validated physical closure. The
result is retained as a separate control/closure dataset; no production
default or ten-structure confidence interval changes.

## Core-window sensitivity

The 169-mer has approximately 11 bp of deposited DNA on each side of a
147-bp core.  `results/linker-core-window-audit.csv` repeats the open and
tail-scaled tangent estimates after trimming 8–14 residues from each end.
The open strand differential stays negative (`−5.91…−5.01` turns) across all
seven windows, which is a genuine orientation discovery rather than a single
11-bp cut.  Its magnitude is far outside the expected nucleosome-scale
`~−1.5` turns, and reconstructed-centreline values range from `−19.3` to
`+35.3` turns; the tail-scaled tangent diagnostic also changes sign.  We
therefore record this as a robust deposited-strand sign anomaly with unresolved
estimand/closure contamination, not as biological writhe support.

The same windows provide independent orientation controls: the partner strand
has the same negative sign (`−5.88…−5.03`), exact x-mirroring reverses the sign
(`+5.91…+5.01`), and reversing both matched chains preserves the negative
value.  This rules out a simple chain-order or global-coordinate mirror bug as
the source of the 7XX6 anomaly; it does not solve the open-curve magnitude or
closure problem.

The control-phase audit changes the interpretation.  With the frozen nominal
10.5-bp straight control, the core differential is negative (`−5.91…−5.01`),
but replacing that control with the observed projected phase makes every window
positive (`+4.79…+5.18`); the nominal control itself contributes about
`9.86–11.10` turns, while the observed-phase control is near zero.  Therefore
the negative 7XX6 result is not a convention-independent writhe discovery: it
is a control-estimand sensitivity that must remain sign-gated.

`results/linker-core-phase-sweep.csv` makes the transition continuous. Across
all seven trim windows, interpolating the control slope from nominal to
observed gives negative deltas at fraction `0.25`, values near zero at `0.50`,
and positive deltas at `0.75`/`1.00`. The zero crossing is a smooth control-model
transition near the midpoint, not a numerical branch jump.
Bootstrapping the seven trim-window crossing fractions gives mean `0.4883`
with a deterministic 95% CI `[0.4801,0.4947]` (range `0.4679–0.4978`) in
`results/linker-core-phase-uncertainty.csv`.  The transition is therefore
stable to the chosen core window, while still not selecting a physical control
phase.
