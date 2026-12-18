# Protein-induced bending detection (frozen protocol)

Question: does SHT centerline curvature detect protein-induced
DNA bending — is per-structure mean curvature higher in
protein-complexed duplexes than in DNA-only duplexes? Pure
geometry (static bend), zero flexibility interpretation.

## Label rule (deterministic, frozen 2026-11-16)

A structure is **protein-complexed** iff any `_entity_poly.type`
value in its mmCIF file contains "polypeptide"
(case-insensitive); else **DNA-only**. Unreadable files are
excluded with a counted reason. No hand curation: the rule runs
as code (`protein_complexed` scan), identical for every entry.
Known noise (proteins not contacting the duplex, e.g. crystal
packing) dilutes the effect — conservative, prespecified.

Census on 3,519 INCLUDED v1 structures: 2,880 complexed,
639 DNA-only, 0 unreadable.

## Length confounder (checked before freezing)

Median combined length: complexed 39 nt vs free 21 nt, with a
long tail of large assemblies in the complexed set. Max-curvature
grows with slice count, so it is BIASED by length. Therefore:

- **Primary:** per-structure MEAN centerline curvature
  (average over valid slices — stable in slice count), group
  medians compared.
- **Secondary:** per-structure MAX curvature restricted to the
  combined-length window 20–50 (pre-existing v3 window; both
  groups have support there).

## Statistics (prespecified)

Bootstrap 95% CI (5,000 resamples, seed 20261116) for
(median complexed − median free). Supports the claim iff the CI
lies entirely above zero. Falsification: CI covering or below
zero. No p-hacking surface: one primary comparison, one
secondary, both prespecified with directions.

## Scope note

This tests whether SHT curvature detects bending — the
geometric descriptor doing its documented job. It says nothing
about flexibility, Lp, or nucleosome energetics (A/B/C stand).
