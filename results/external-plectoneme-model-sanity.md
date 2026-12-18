# Sequence-baseline sanity result

The regenerated published-model profiles preserve the intended qualitative
design check without using experimental labels:

| construct | score range across 250-bp bins |
|---|---:|
| `curved250` | 0.0672356 |
| `AT-0.5 kb` | 0.0124073 |
| `SeqA` | 0.0246757 |
| `SeqB` | 0.0058584 |

`curved250` therefore has a larger model-only propensity contrast than these
control/sequence rows. This is consistent with the paper's design logic, but
it is not an SHT result, a measured-density comparison, or evidence that the
sequence model is causally complete. The raw density table and matched C4′
trajectories remain required for the predeclared benchmark verdict.
