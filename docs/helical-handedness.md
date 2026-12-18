# Helical handedness validation (frozen protocol + audit trail)

Question: does the SHT twist estimator recover helix handedness on
real structures — negative for left-handed Z-DNA, positive for
right-handed A/B-DNA? This tests the helical math where it is
valid (pure geometry), with zero flexibility interpretation.

## Label rule (deterministic, frozen 2026-11-16)

Depositor text = `_struct_keywords.text` + `_struct.title`,
uppercased, hyphens/underscores → spaces. Class Z iff it matches
`Z DNA` or `LEFT HAND(ED)` as standalone terms; A iff `A DNA` /
`A FORM`; B iff `B DNA` / `B FORM` / `B DODECAMER`. Entries
matching more than one class are excluded (282D, 6JCE, 7THB).

## Hand audit of the Z set (frozen decisions)

Kept (22) — structure itself asserted Z-DNA / left-handed helix:
131D, 1D39, 1D41, 1DJ6, 1DN4, 1OMK, 1VTT, 1VTW, 1XA2, 1XAM,
210D, 279D, 292D, 2ELG, 312D, 391D, 392D, 4XQZ, 7ATG,
8OE7, 8OE9, 8QDU.

Excluded with reasons (title contradicts Z-DNA reading):
1R4E (left-handed ligand, bulged DNA); 3IRQ, 3IRR, 3F23
(protein Z-domain complexes — duplex form asserted only via
binding domain); 3N6S, 3N7Q ("left-handed" = protein repeat);
4HIV (kinked complex, "left-handed twist" not Z-DNA); 8SJM,
8SJO, 8SL5, 9NK5, 9NKA, 9NLL (tensegrity triangles —
triangle chirality, not duplex handedness); 8A71 (title says
"right-handed Z-DNA" — self-contradictory); 9BNA (B-dodecamer,
compares against a Z-hexamer → belongs to B).

## Pilot vs confirmatory (disclosed peeking)

Pilot (twist signs already seen while scoping): 131D, 1D39,
1D41 (Z, all negative), 102D, 111D, 1BNA, 7BNA, 9BNA (B, all
positive), plus 133D/1D24/242D (unlabeled by the frozen rule —
stay out of all sets).
Confirmatory: all other labeled structures. Twist values come
from a fresh full-cohort run (final binary); per-entry signs in
confirmatory sets are examined only in the test below.

Primary (both must pass, one-sided sign tests, α = 0.05):
- Z-confirmatory: negative majority expected.
- B-confirmatory: positive majority expected.
Secondary: A-confirmatory positive majority.
Falsified if any primary fails. Skipped structures (analysis
failures) are counted, never silently dropped. A/B/C verdicts
are untouched by this test either way.
