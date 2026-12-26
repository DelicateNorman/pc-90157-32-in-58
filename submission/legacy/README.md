# Archived checks for 32 fermions in 58 orbitals

This folder replays the 17 terminal records relevant to 58 orbitals in [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) and its follow-ups. It documents the connection with the original computations. The main submission has a separate proof.

Run from this directory with Python 3.10 or later, assertions enabled and the standard library only.

```sh
python3 -I -S -B verify.py
```

The [output](check_output.txt) records agreement of two computations on 13,439 multipliers, 6,200 positive pivots and 1,846 zero coordinates. We also check the prefix prices, sector tree, spectral comparisons and phase inequalities. Changing the last multiplier is rejected for each of the 17 terminal records. Reversing the square-trace adjustment is also rejected. The arithmetic replay uses the written proofs for the validity of the inequalities and the classification of equality.

## Coverage

At cut $2r$ the three half-degrees are $(r,16-r,13)$. Transposition covers $r>8$. When $r=1,2$, permutation gives a short sum $13+r\le15$, so the [through-30 result](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/complete30.md) applies. At $r=3$ the triple is $(3,13,13)$ and at $r=4$ it is $(4,12,13)$. These are the only sorted triples of total 29 with minimum at most four and largest entry below 14. Their two records therefore suffice for the corresponding comparisons using the through-30 result. The bounds for larger cuts use only the indicated move sets, including omission of the one-pair move from $(7,9,13)$ to $(8,8,13)$.

All record indices are one-based after decompression.

| $r$ | Earlier proof | Data selections |
| --- | --- | --- |
| 3 | [Six-particle bound](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/spectrum.md) and [equality via finite exclusions](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/ridge.md) | `spectrum.jsonl.gz` 3 |
| 4 | [Unequal eight-particle comparison](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/band8.md) | `band8.jsonl.gz` 13 |
| 5, 6 | [Unequal cuts](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431#issuecomment-7860588290) | `unequal32.jsonl.gz` 3, 4, 11, 12 |
| 7 | [14/18 split](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431#issuecomment-7861708439) | `sharp14.jsonl.gz` 10–16 and arrays 23–40 of `shortprices.json` and 23–44 of `shortnest.json` |
| 8 | [Middle split](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431#issuecomment-7868069450) | `full32.jsonl.gz` 13–16 and `sectorsfull32.jsonl.gz` 4 |

The second middle-split record uses the [corrected lower square-trace row](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431#issuecomment-7867792797). For $p=60/203$, $D=R_2(Z)$, the stored expression $\operatorname{Tr}D^2-496p$ exceeds $\operatorname{Tr}(D-pI)^2$ by $3120/1421$. The lower cutoff at 116 is therefore valid, including equality. The constant-one price must increase by the lower-row price times this slack if one uses the centered row.

## Provenance

All eight data subsets and 41 Python modules are from [revision 659c35ad](https://github.com/DelicateNorman/pc-90157/tree/659c35ad4a4a9db07cd50f33000ee422a99f3e1d). The only changes to the modules narrow the outer dimension loops of `sinefull32.py` and `replaysinefull32.py` to $m=29$. Use the supplied driver since the archived multi-dimension entry points expect additional data. We compared the unequal-cut and 14/18 inputs to the earlier pinned revisions in the linked comments.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.
