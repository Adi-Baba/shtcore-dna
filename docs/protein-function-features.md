# Protein-interface and function-prediction contract

The protein track is now an explicit feature layer, not a binding or function
claim.

`io::protein::read_protein_atoms` requires selected label-chain IDs or entity
IDs. It reads the first model only, excludes DNA components, and resolves
alternate locations deterministically (blank, then highest occupancy, then
lexicographic altloc). This prevents a proximity heuristic from silently
choosing a protein partner.

`sht::protein::dna_protein_features` emits one row per selected DNA C4' residue:

- nearest protein-atom distance and contact count at an explicit Å cutoff;
- selected-protein interface occupancy;
- directional probe accessibility and local-neighbour surface proxies;
- a distance-weighted element-charge proxy (not a force-field electrostatic
  energy);
- `protein_atoms_missing` and `electrostatic_proxy_missing` flags.

The directional accessibility is a reproducible surface proxy, not solvent
accessible surface area from a validated radii/solvent model. The charge proxy
uses fixed element weights and must not be interpreted as binding affinity.

`sht::function` provides label-gated infrastructure. `TargetKind` separates
nucleosome positioning, protein binding, accessibility, and custom targets;
`freeze_group_split` assigns sorted groups to deterministic 8/1/1
train/validation/test partitions; `evaluate_binary` reports Brier score,
accuracy, calibration bins, ECE, and interval coverage for externally supplied
predictions. `validate_group_disjoint` can be run once with a protein-group key
and once with a sequence-group key. `CalibratedLinearModel` makes a combined
SHT/sequence/interface model explicit without fitting coefficients internally.
No training model is included, and an unlabeled structure cannot produce a
function prediction through this API.

## Labeled ablation report

`results/external-nucleosome-function-cohort.csv` is a small, auditable
fixture built by `scripts/build_function_cohort.py` from two public sources:

- Sahrhage et al. (Life Science Alliance 2024) supplementary SAM-like rows,
  which contain experimentally mapped 147-bp nucleosomal and linker sequences
  from the Guo2014/CD4+ training set;
- the Nucleosome Explorer S. cerevisiae chromosome-II map plus the public
  sacCer3 reference sequence, used as an independent positive/linker cohort.

`function-report` fits deterministic sequence-only logistic baselines using
GC fraction and the nearest-neighbour DNA/DNA estimate, evaluates a frozen
group holdout and the independent yeast cohort, and writes bootstrap intervals
to `results/function-nucleosome-ablation.csv`. These are label-gated
ablations, not evidence that SHT geometry causes nucleosome positioning.

The report emits `sht_geometry` and `protein_interface` rows as
`not_evaluable` because this sequence cohort has no C4' coordinates or protein
interface labels. A structure-linked model therefore remains an explicit
future experiment, not an inferred function.
