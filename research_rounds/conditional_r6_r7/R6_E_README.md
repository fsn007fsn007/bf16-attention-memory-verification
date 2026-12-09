# R6-E — Final mixed-support experiment

Status: exact finite-alphabet cardinality and a within-stratum conflict upper bound for a conservative 4-hot subfamily, combined with an EMPIRICAL cross-stratum conflict estimate. This is not a new certified R2(1) bit lower bound. All R2(1) claims remain conditional on the local perturbation-isolation theorem and the mean-degree independent-set inequality used in R6-D.

## Construction

Let B3=79104, S4=83456, B4=S4-256, with all magnitudes measured in u=2^112. Retain the frozen R6-D 3-hot family. For 4-hot, put positive hot magnitudes in upper bins of width 64u and let z be the smallest hot bin, s the sum of the three largest hot bins. Require s*64 < B3, cap=B4-s*64 >= 1, and (s+z)*64-4*loss[z] >= S4, where loss[z] is the largest upward discrepancy of any bin >= z. All 124 cold magnitudes must be strictly below the smallest actual magnitude in bin z; at most four exceed cap. This gives a unique hot support, and the family is invariant under signed permutations. The 3-hot and 4-hot families are disjoint.

A 3-hot query, even with one inward perturbation, scores a 4-hot competitor at most its top-three magnitude sum, which is strictly below B3. Each R6-D target scores >=B3+1. This proves zero 3-to-4 conflicts. A 4-hot query can conflict with a 3-hot competitor, so the reverse probability must be accounted for.

For the 4-hot family, exact counts use integer convolution and arbitrary-size integer payload masses. Let F_i=N_i/65279^128. Let a_i be T times an upper bound on the undirected conflict probability within stratum i, including the conservative same-address clique contribution. Let p43 be the probability of a 4-hot target conflicting with a 3-hot competitor. Then for q=F3/(F3+F4), a_mix <= q^2*a3+(1-q)^2*a4+2*q*(1-q)*T*p43 (up to the negligible self-exclusion convention of R6-D). The one-way term has no extra factor of two. The mean-degree counting loss is -log2(F3+F4)+[1+(1-a_mix)*ln(1-a_mix)/a_mix]/ln(2) when a_mix<1.

## Results at T=2^20

* R6-D existing conditional certificate: 4,268,862,786 bits; loss 4.8867066 bits/token relative to the R1 count.
* 400,000-key exploratory screen: 1040 parameter combinations, 942 finite estimates. Best 3+4 configuration loss 4.79620284 bits/token. 3+5 best loss 4.82781631.
* Independent 1,000,000-key validation, original family: 3+4 loss 4.80143030; 3+5 loss 4.82921681.
* Conservative gridded family, exact counted mass: F4=0.005747599757520988 and a4<=0.02676753772169027. R6-D F3 approximately 0.0489439615. Cross target CDF is built from the exact counted histogram; competitor score CDF is an empirical conservative upper-score envelope from 48,840 sampled R6-D keys in the independent 1M-key run. Estimated p43=8.824864795642917e-7. This is not an exact finite-alphabet probability bound.
* Break-even p43 estimate: 1.1864505630761973e-6. Conditional on a rigorous p43 upper bound no greater than the empirical estimate, the projected loss is 4.802485216 bits/token, projected improvement ~88,313 bits, projected total 4,268,951,099 bits (99.3942632% raw). This projection uses the R6-D integer certificate as a baseline; it is not a directed-interval certificate for the mixed family.

## Reproduction

Python 3 with NumPy and SciPy. Run in the extracted directory:

    python R6_E_mixed_screen.py
    python R6_E_validation.py
    python R6_E_exact_mass.py
    python R6_E_grid_validation.py

The mass script writes to its own directory. The baseline frozen R6-D budget map, baseline result, and dependency modules are included. The validation and screen use explicit seeds and independently sampled uniform BF16 keys. The screen does not enumerate all possible mixed-support families. The exact mass calculation uses conservative grids; the unresolved step is exact or rigorously bounded cross-stratum conflict counting. No novelty check was performed.
