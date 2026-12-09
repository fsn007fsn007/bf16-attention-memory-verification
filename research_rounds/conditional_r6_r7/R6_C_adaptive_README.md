# R6-C Adaptive: exact BF16 alphabet enumeration

Conditional on the universal local perturbation-isolation theorem and the mean-degree independent-set bound. This is a computational refinement, not an independent proof of those two theorems.

## Reproduction

Requires Python 3 and NumPy. Keep `R6_C_refined.py` next to `R6_C_adaptive.py` (the former supplies the rational logarithm certificate).

```
python R6_C_adaptive.py --steps 64 --tight --out reproduced.json
```

The completed tight run uses S=80896, margin=256, and L=3. It counts the BF16 alphabet exactly using integer multiples of delta=2^-133. For a normal positive code with exponent e and mantissa m, the magnitude in delta units is (128+m)*2^(e-1); for subnormal codes it is m. The hot values are integral in u=2^112 units. For each sorted hot triple a>=b>=z, require a+b+z>=S, c=S-256-a-b>=1, and all remaining magnitudes strictly below z. The exact mass per triple is its sign/permutation multiplicity times sum_{l=0}^3 binom(125,l) W^l C^(125-l), where C counts signed cold values <=c and W counts signed warm values in (c,z). Strict warm < z ensures unique hot support.

The score-grid calculation rounds competing warm magnitudes and selected hot sums upward. It uses the exact target minimum score b=(a+b+z)-a/256 (here the largest hot magnitude is a), rather than the universal subtraction of 255. The threshold for possible conflicts is conservative because the unscaled margin 8200/u is smaller than 1/256; the upper competing score is an integer grid multiple and the target minimum lies on the 1/256 grid. Integer CDF ceilings and rational logarithm intervals yield the conditional certificate. The fixed-grid choice only affects the conflict upper bound, not the exact number of keys.

## Completed results

| T | Lower bound (bits) |
|---:|---:|
| 131072 | 534063204 |
| 524288 | 2135107059 |
| 1048576 | 4268833257 |

The 32u tight run timed out before producing a result; no value from that run is claimed. Threshold and warm budget were held at the previous values. No claim of global optimality or novelty is made.
