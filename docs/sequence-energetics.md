# Sequence/base-pair-step energetics foundation

`sht::sequence` is the first layer of the biology-expansion track. It is
deliberately independent of SHT geometry: C4' coordinates do not contain base
identity, so sequence thermodynamics must be supplied separately.

## Features

`SequenceFeatures::from_sequence` validates an ordered A/C/G/T strand and
returns base counts, all 16 ordered dinucleotide counts, length, GC fraction,
and a self-complementarity flag. Whitespace and case are normalized; unknown
or ambiguous bases fail closed. Reverse-complement utilities are tested for
involution.

## Nearest-neighbour free energy

For temperature `T` in kelvin and sodium concentration `[Na+]` in molar, the
default DNA/DNA model evaluates

`ΔG = ΔH_init + Σ_i ΔH_i − T/1000 · (ΔS_init + Σ_i ΔS_i + 0.368 (N−1) ln[Na+])`

in kcal/mol. A self-complementary sequence receives the explicit model
symmetry entropy correction when enabled. The default table is a
SantaLucia-style ten-class DNA/DNA nearest-neighbour parameterization expanded
to all ordered dinucleotides; callers can replace every term and the
initiation/salt parameters.

Parameter uncertainty is propagated as independent enthalpy/entropy variance:

`σ²_G = σ²_H + (T σ_S / 1000)²`

for initiation and every step. The estimate returns `ΔG`, `σ_G`, and a
`ΔG ± z σ_G` interval. This is parameter uncertainty, not calibration error
and not a prediction of nucleosome binding energy.

`step_estimates` exposes each salt-corrected dinucleotide contribution. The
`axial_energy_profile` method accepts one monotone height per residue, converts
each step to `ΔG/|Δh|`, and keeps initiation/symmetry energy as explicit
endpoint terms. Its integrated density reproduces the sequence-level energy
for unequal or reversed axial spacing, which is the invariant needed before
joining sequence features to SHT slice heights.

## Keyed sequence-to-SHT height join

The geometry side must provide residue heights separately. A C4' trace can
identify a residue position, but it cannot supply that residue's base identity.
The join therefore uses an explicit `ResidueKey`:

`(chain_id, residue_id, insertion_code)`

`SequenceResidue` carries the base (or `None` for unknown/ambiguous input),
while `GeometryResidue` carries the same key and an optional height. The
`align_residues` audit is a deterministic union of both key sets. Duplicate
keys are `Ambiguous`; absent keys, unknown bases, and missing heights remain
separate statuses. No row is imputed from neighboring geometry.

`GeometryResidue::with_sht_source` can additionally carry
`ShtComponentRef { slice_index, component_index, lineage_node_id }`. This is
provenance only: the caller supplies the mapping from a residue key to an
already-computed `HelicalProfile` slice or component. The join copies that
provenance into alignment rows and step rows; it never derives a base or a
component identity from C4' coordinates.

`HelicalProfile::geometry_residues_from_assignments` is the concrete adapter:
it checks slice/component bounds and lineage consistency, then emits these
keyed geometry rows. It intentionally accepts assignments as input; there is
no generally valid automatic residue-to-section correspondence.

`NearestNeighborModel::join_sequence_to_geometry` computes one ordered step
only when both keyed residues are unique, canonical (`A/C/G/T`), and have
finite heights. It reports `Increasing`, `Decreasing`, `Mixed`, or
`Insufficient` height orientation in sequence order. Complete joins retain the
initiation/symmetry endpoint term and satisfy the conservation check

`endpoint_energy + Σ mapped_step_energy = estimate(sequence)`.

Incomplete joins omit the endpoint term and expose unmapped steps instead of
silently bridging them. This makes a missing residue or an ambiguous chain
mapping visible to downstream SHT analysis.

`interpolate_joined_energy` maps valid step densities to requested SHT slice
heights. It performs linear interpolation only between adjacent sequence
steps, never across a missing/ambiguous step or outside the observed range.
For fraction `t` between endpoint densities `d₀,d₁`, with endpoint standard
deviations `σ₀,σ₁` and height uncertainty `σ_h`, the reported uncertainty is

`σ² = (1−t)²σ₀² + t²σ₁² + ((d₁−d₀)/(h₁−h₀) · σ_h)²`.

This is interpolation and measurement/parameter propagation only; it is not a
claim that sequence energy causes component birth, multipass topology, or any
biological function.

## Scope boundary

The module does not infer sequence energy from SHT coordinates, protein
binding, accessibility, or biological function. The next layer must attach
these keyed rows to concrete `HelicalProfile` slice/component provenance, then
calibrate energetics against sequence-matched experimental or simulation data
with held-out uncertainty.
