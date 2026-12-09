# R6-D: Paired perturbation geometry and adaptive warm budgets

## Status
Conditional integer-count certificate, not an independently verified theorem or global optimum. It relies on the universal local perturbation-isolation theorem and the average-degree independent-set bound from Round 6. The provided proof excerpt was incomplete; no unconditional claim about R2(1) is made here.

## Conflict envelope
Use units u=2^112 and eta=8200/u. For a target positive signed hot triple x and a competitor y on those same three signed coordinates, all positive if they can conflict across distinct addresses, write a=max(x), c=min(y), s_x=sum(x), s_y=sum(y). The minimum gap over the base query and all three single inward perturbations is

    g = s_x-s_y-max(0,max_i(x_i-y_i))/256.

If a>=c, then g >= (s_x-a/256)-(s_y-c/256). If a<c, then s_y-s_x >= 3(c-a), and the latter expression is already nonpositive. Thus g<eta implies b_x < s_y-c/256+eta, where b_x=s_x-a/256. In the certificate, the competitor envelope is rounded upward to an integer multiple of the score step, while b_x is a multiple of 1/256. Since eta<1/256, a conflict must have b_x <= the rounded upper envelope. For a subset using one warm coordinate, the warm coordinate is exactly its minimum, so its attenuated magnitude 255w/256 is rounded upward. For two or three warm coordinates the minimum is at least the cold cap, allowing a conservative subtraction. This is a tighter envelope, NOT an exact enumeration of all conflicting pairs.

## Key family
At S=79360 and m=256 let B=S-m. A sorted hot triple a>=b>=z is admitted if cap=B-a-b>=1, z>m, and its minimum perturbed score a+b+z-a/256 >= B+1. All 125 other magnitudes are strictly smaller than z. At most L(z,a+b) can exceed cap. This maintains a unique hot support, signed permutation symmetry, and cross-address immunity for queries that miss the matching signed active support. The budget is chosen independently of coordinate positions and signs. For each geometry the exact cold mass is sum_{l=0}^L binom(125,l) W^l C^(125-l).

The floating-point budget optimizer selects a map with L in 0..10. The map is then frozen; the independent verifier re-enumerates all admitted keys and conservatively bounds conflict probabilities and logarithms using integers and rational arithmetic. The optimization itself is heuristic and does not certify optimality.

## Reproduce
Python 3 + NumPy. Extract all files in one directory and run:

    python R6_D_verify_budget.py

The exact map is supplied; optimization is unnecessary for verification. For a fixed warm budget:

    python R6_D_geometry.py --threshold 79360 --warm 4 --adaptive --out reproduced_fixed.json

The exploratory screening script uses 600,000 random keys and is NOT a certificate. All results JSON files contain exact cardinalities and conflict numerator. The adaptive verifier uses the same rational logarithm routine as R6-C. The budget optimizer exceeded the command time limit during its final count, but the frozen map was successfully re-enumerated in a separate completed run.

## Results
Adaptive budget: 4268862786 bits at T=1048576; 534064043 at 131072; 2135113952 at 524288. Fixed L=5 at S=80896 is better for the two smaller contexts (534068452, 2135121940). These are separate families optimized for different lengths. No novelty search or independent manuscript audit was performed in this turn.
