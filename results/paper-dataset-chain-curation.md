# Curated chain exclusions

Author-chain alias collision fix resolves 103 of the original 106
rejections. Three records remain intentionally excluded from this
DNA-only pipeline:

| entry | requested author chains | observed reason |
|---|---|---|
| 8PVV | R,S | R is polyribonucleotide; S is polydeoxyribonucleotide |
| 7XLT | A,B | A/B select a DNA/RNA mixed pair, not two DNA chains |
| 8U9X | R,T | R is polyribonucleotide; T is polydeoxyribonucleotide |

Forcing these through would violate the paper/DNA input contract. Keep
them as explicit skips until a separate nucleic-acid hybrid model exists.
