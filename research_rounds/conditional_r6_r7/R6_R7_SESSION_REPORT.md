# BF16 Attention Memory — Rounds 6–7
## Consolidated session report and manuscript handoff
**Date:** 2026-12-09  
**Scope:** Round 5 audit excerpts; Joule proposal; R6-A through R6-E; R7 midpoint cancellation.  
**Contract:** exact-real softmax attention followed by one BF16 round-to-nearest-even; one appended row (R2(1)); signed zeros identified; finite alphabet size f = 65,279; d_k = d_v = 128; common scale alpha in [1/16, 1]; T = 2^17, 2^19, 2^20.

## 1. Executive decision

- **Best conditional integer-count certificate at 1M:** R6-D Adaptive, **4,268,862,786 bits**, +591,179 over Round 5; 99.3922070134% of raw memory, 99.8801099733% of the stated R1 optimum. Remaining gap: 5,124,084 bits = 4.8867073059 bits/token.
- **Best projected result:** R6-E mixed 3-Hot/4-Hot, **4,268,951,099 bits**, +679,492 over Round 5, +88,313 over R6-D. This is an empirical projection, **not** a certified lower bound. Remaining projected gap: 5,035,771 bits = 4.8024854660 bits/token.
- **Best structural insight:** R7 demonstrates exact midpoint cancellation and identification of a non-exposed key in a constructed history. No improved million-token lower bound follows from that example.
- **Stop incremental Hot/Warm optimization.** The original 5,715,263-bit gap is reduced by 10.34% conditionally with R6-D, or 11.89% in the R6-E projection. Do not claim exact R1–R2(1) equality, a global optimum, or worldwide novelty.

### Status vocabulary

**Algebraic:** an identity or counting inequality with a direct mathematical argument. **Conditional certificate:** exact integer enumeration, conservative conflict envelope and rational logarithm calculation, contingent on the underlying local-exposure theorem and all counting hypotheses. **Empirical:** simulation/estimated cross-conflict probability; cannot be promoted to a theorem. **Rejected/open:** proof failure or a mechanism without a certified gain.

## 2. Numerical ledger

Baseline numbers supplied in the session: R1 optimum at T=2^20 = 4,273,986,870 bits; Round 5 = 4,268,271,607 bits; raw = 4,294,967,296 bits. Round 5 is 99.3784425547% of raw and 99.8662779467% of R1. The original Round 5 manuscript and theorem-extension files were not present in the packaging directory, so these baseline values and its audit are carried forward from the provided handoff, not independently reverified here.

| Construction | 128K | 512K | 1M | Gain at 1M vs Round 5 | Status |
|---|---:|---:|---:|---:|---|
| Round 5 | 533,964,665 | 2,134,750,805 | 4,268,271,607 | 0 | Reported baseline |
| R6-C256 original | 534,045,492 | 2,135,028,783 | 4,268,642,274 | 370,667 | Conditional |
| C256 refined | 534,050,833 | 2,135,054,009 | 4,268,710,878 | 439,271 | Conditional |
| C128 | 534,057,529 | 2,135,082,275 | 4,268,774,228 | 502,621 | Conditional |
| C64 | 534,060,797 | 2,135,096,104 | 4,268,805,335 | 533,728 | Conditional |
| C32 | 534,062,420 | 2,135,102,979 | 4,268,820,826 | 549,219 | Conditional |
| C Adaptive, 128u conflict grid | 534,063,165 | 2,135,106,313 | 4,268,829,104 | 557,497 | Conditional |
| C Adaptive, 64u grid | 534,063,182 | 2,135,106,628 | 4,268,830,859 | 559,252 | Conditional |
| C Adaptive-Tight | 534,063,204 | 2,135,107,059 | 4,268,833,257 | 561,650 | Conditional |
| D paired geometry | 534,063,209 | 2,135,107,157 | 4,268,833,803 | 562,196 | Conditional |
| D fixed L=4, S=80896 | 534,067,228 | 2,135,119,025 | 4,268,838,291 | 566,684 | Conditional |
| D fixed L=5, S=80896 | **534,068,452** | **2,135,121,940** | 4,268,834,827 | 563,220 | Conditional |
| D fixed L=4, S=79360 | 534,067,461 | 2,135,119,738 | 4,268,838,687 | 567,080 | Conditional |
| D adaptive budget | 534,064,043 | 2,135,113,952 | **4,268,862,786** | **591,179** | Conditional |
| E mixed-support | — | — | 4,268,951,099 | 679,492 | Projection only |
| R7 | — | — | — | No certified improvement | Mechanism/example |

Best conditional certificates by context need not come from a single family: use fixed L=5 at 128K/512K and adaptive D at 1M. All bit values above refer to the relevant counting contract, not measured KV-cache compression or runtime savings.

## 3. Round 5 audit and R6-A: mathematical foundation

Round 5 uses signed three-coordinate addresses, A = 8*binom(128,3) = 2,731,008. Put u = 2^112, delta = 2^-133, M = 255*2^120 = 65280u. With sorted hot magnitudes x>=y>=z, the target sum is at least S=80384, and cold cap c=S-m-x-y. If an opposing signed address misses even one active coordinate, the opposing score is bounded by (S-m)u. The supplied audit correctly explains why the lower-scoring target need not be isolated when the appended higher-scoring target dominates both backgrounds. The suggested m=157 sharpening remains an audit observation, not a new independently counted Round 5 bound.

Gap decomposition supplied in the handoff: approximately 336,948 bits from address saturation (0.321339 bits/token); approximately 5,378,315 bits from key-family restriction (5.129161 bits/token). The latter dominates. The split between hot-triple restriction and cold cap is approximate. The value restriction excluding all-extreme vectors has negligible loss at this scale; it is not literally zero.

### Local perturbation isolation — central conditional theorem

The handoff proposes that any history whose distinct keys can each be exposed by a legal BF16 query and all required one-coordinate inward perturbations, with unscaled score gaps at least 8200, is R2(1)-distinguishable from every other history in the family. The proposed proof uses:

1. Empty and one-append outputs to bound the competing partition function relative to the target exponential. The claimed amplitude window is (31/33, 33/31).
2. Dyadic scaling q -> 2q to force one dominant competing key; further amplification by 1024 suppresses the background.
3. Adjacent-value midpoint witnesses to distinguish unequal scores exactly.
4. Perturbing each coordinate to recover the key, including originally zero query coordinates via a delta-sized perturbation.

The submitted proof excerpt was discontinuous. These steps are a reconstruction of the intended argument, **not** a substitute for a complete independent proof. Audit the amplitude window, tie elimination, BF16 query legality, exact score separation, rounding endpoints, uniform error margins and the zero-coordinate case before using the numerical certificates as unconditional manuscript theorems. In particular, amplification does not by itself prove key equality.

### R6-A: mean-degree independent-set count

For an N-vertex conflict graph G with mean degree Dbar and (T-1)(1+Dbar)<N,

```
I_T(G) >= product_{j=0}^{T-1} (N-j*(1+Dbar)) / T!.
```

Proof: in the complement graph let c_s count s-cliques, and let d(C) count common neighbors. For every s-clique C, s>=2,

```
sum_{v in C} d(C\{v}) <= (s-1)d(C)+N.
```

Summing over C gives `sum_{|B|=s-1} d(B)^2 <= (s-1)(s+1)c_{s+1}+N*c_s`. By Cauchy–Schwarz, the left side is at least `(s*c_s)^2/c_{s-1}`. For `r_s=(s+1)c_{s+1}/c_s` this gives `r_s >= (s*r_{s-1}-N)/(s-1)`. Since `r_1=N-1-Dbar`, induction yields `r_s>=N-s*(1+Dbar)`. Multiply the ratios to obtain the count. This does not require deleting half the universe. The earlier Markov pruning argument incorrectly charged deletion of half the keys as one bit total; the potential loss is one bit per token. This inequality's novelty was not investigated.

If `a=T*(1+Dbar)/N < 1`, the deletion loss per token is upper bounded by

```
D(a) = [1+(1-a)*ln(1-a)/a]/ln(2).
```

This follows from the integral bound on the decreasing function log(1-a*x). The implementation uses conservative rational bounds and a Stirling upper bound on log(T!), rather than using the displayed floating-point loss as a certificate. The unrestricted reference count for keys and values is bounded via f^(256T)/T!. Values are restricted to f^128-2^128; the scripts account conservatively for the excluded extreme vectors.

## 4. Joule radial packing audit — rejected as a complete construction

A common high-energy key in both histories still dominates the low-energy key in each history. Matching the high shell across histories does not cancel its partition-function contribution. Thus radial separation under the same query does not establish independent low-shell observability. The proposed +789,505-bit gain is also impossible under the fixed-payload premise.

The correct equal-mass r-shell ideal gain is `G_r=log2(binomial(r*A,T))-T*log2(r)-log2(binomial(A,T))`. Its limit is `T*log2(A)-log2(T!)-log2(binomial(A,T))`.

| T | r=2 | r=16 | r=infinity |
|---|---:|---:|---:|
| 131072 | 2325 | 4328 | 4612 |
| 524288 | 40232 | 73199 | 77755 |
| 1048576 | 181438 | 318650 | 336948 |

These numbers were recomputed by summing log1p terms during packaging. They are ideal gains rounded to nearest bit, not achievable certified memory gains. Real shell mass imbalance and excluded gaps may reduce them further. Generating functions are valid counting identities, not proofs of distinguishability.

**Angular rescue (mechanism only):** take x=(32768,28672,19968)u and y=(28672,32768,19968)u, with q_x=(1,254/256,1) and q_y=(254/256,1,1). Each wins under its own query by 32u. Under each single inward perturbation of a nonzero coordinate, its advantage stays at least 16u. Both are BF16-representable. A cross-address margin is still required. For mutually compatible pairs counted by P and per-address singleton count K, the count is `V^T [t^T](1+Kt+Pt^2)^A`. No P enumeration was completed. Overlapping address/payload geometry remains open.

## 5. R6-B and R6-C: Warm-Leak, tighter grids, exact alphabet counts

For h hot coordinates, allow up to L other coordinates to exceed an adaptive cold cap c, but require their magnitudes strictly below the smallest hot coordinate z in the implemented families. With C the number of signed BF16 magnitudes at or below c and W the number above c but below z, the payload factor is

```
P_n(C,W,L) = sum_{l=0}^L binom(n,l)*W^l*C^(n-l), n=128-h.
```

A conflict across distinct signed addresses requires matching all h selected coordinates in the competitor's hot-or-warm signed support. The coarse bound is binom(h+L,h)/(2^h binom(128,h)). The tighter R6-B envelope weights each candidate support by the target score CDF rather than counting every support as a conflict. The early 1.2M-key screen reported a 4.91448 bits/token loss for h=3, L=3, S=81000; its original screen artifact is not present in the final directory, so retain this as a historical, nonreproducible-from-this-bundle estimate only.

R6-C implements exact finite-alphabet cardinalities for conservative magnitude-bin families, exact integer convolution of warm-coordinate score counts, upward CDF rounding, and rational logarithm intervals. The signed alphabet is generated as exact integer multiples of delta=2^-133. For normal positive exponent code e and mantissa m, the integer magnitude is `(128+m)*2^(e-1)`; subnormal magnitude is m. Include zero exactly once.

- Original 256u construction: conservative F>=0.04454, a<=0.636.
- Refined uniform grids: 256, 128, 64 and 32u. Margin in grid units `2+256/w`, giving margins 768, 512, 384, 320u respectively. Counts and actual timings are in `R6_C_refined_results.json`.
- Adaptive alphabet: enumerate actual representable hot magnitudes and exact C/W counts, not magnitude bins for the key count. Grid rounding remains only in the conservative conflict envelope. Tight target score is `b=x+y+z-x/256` for sorted magnitudes.
- Adaptive-Tight uses S=80896, m=256, L=3, 67,058 groups and conflict grid 64u. The 32u tight run did not finish; no bound is attributed to it.

At 1M, refinement from C256 original to C32 recovered 178,552 bits; adaptive-tight added 12,431 bits beyond C32. Diminishing returns justify ending grid refinement.

## 6. R6-D: paired perturbation geometry and adaptive budgets

Write x_i, y_i in the signed query coordinates, in u units. For the base query and its one-coordinate inward neighbors, the exact minimum score difference is

```
g_min = sum_i(x_i-y_i) - max(0,max_i(x_i-y_i))/256.
```

The implemented envelope for positive matched active coordinates bounds the competitor score by its sum minus its smallest selected magnitude divided by 256. If a=max(x)>=c=min(y), the envelope follows from `max_i(x_i-y_i)<=a-c`. If a<c, the proposed target-minus-competitor envelope is already negative. Include the strict margin eta=8200/u when deciding potential conflicts; do not interpret the simpler zero-margin inequality as a complete necessary-and-sufficient test. For one warm coordinate the smallest selected magnitude is that warm magnitude; for two or three warm coordinates use the cold cap as a conservative lower bound. The code rounds scores upward and counts with integer convolutions. It is a rigorous intended envelope, not literal enumeration of every conflicting pair.

The frozen adaptive family uses S=79360, m=256, B=S-m=79104, exact sorted hot magnitudes a>=b>=z, c=B-a-b>=1, z>256 and `a+b+z-a/256>=B+1`. All remaining 125 magnitudes are strictly below z. The warm budget L(z,a+b) ranges from 0 to 10. A floating-point optimizer selected the budget map; the map was frozen and re-enumerated using integer arithmetic. The 68,083 geometric groups are invariant under signs and coordinate permutations. At 1M the exact conservative summaries are F>=0.0489439615 and a<=0.5780289309. The fixed-map verifier is supplied, so rerunning the heuristic optimizer is unnecessary.

Additional fixed-budget/threshold arms are retained in the archive, including failures. Tightening the warm range by 2048, 4096, 8192 or 12288u hurt the lower bound. At 1M the respective L=4,6,8,12 trimmed arms gave 4,268,708,383; 4,268,597,913; 4,268,441,788; 4,268,350,224 bits. Threshold tests at 81920, 82944 and 83968 also lost to S=79360 for fixed L=4. The 600,000-key exploratory screen is not a certificate. The frozen-map run produced the strongest completed 1M certificate.

## 7. R6-E: variable and mixed support

The theoretical variable-support construction classifies a key by the first index h at which its ordered magnitude partial sums cross S with a margin. With shared threshold and lower-support query, the larger-support key has a top-h sum below the cross ceiling. Hence there is a useful **one-way immunity**, not symmetric independence. A reverse direction may capture multiple warm/cold coordinates and must be bounded separately. The original handoff's coarse reverse-conflict combinatorial probability is not a complete general theorem.

The implemented mixed family preserves the frozen 3-hot family (B3=79104) and introduces a disjoint 4-hot stratum with S4=83456, B4=S4-256, L4=4 and 64u upper bins. The sum of its largest three actual magnitudes is strictly less than B3; its full hot score stays above its own threshold after perturbation. Thus 3-to-4 conflicts are impossible. Exact integer convolution counts the 4-hot stratum and a conservative within-stratum degree envelope.

Let q=N3/(N3+N4), a_i=T times the within-stratum conflict probability bound and p43 the reverse directed conflict probability. The mix has the bound structure

```
a_mix <= q^2*a3+(1-q)^2*a4+2*q*(1-q)*T*p43
```

with the self-exclusion convention handled separately. The cross probability cannot be doubled again as if both directions were possible. The unresolved step is a certified p43 upper bound, not more Monte Carlo samples alone.

| Check | Result |
|---|---:|
| Initial sample / parameter combinations | 400,000 / 1,040 |
| Finite estimates | 942 |
| Best initial 3+4 loss | 4.79620284 bits/token |
| Independent sample | 1,000,000 |
| Independent 3+4 loss | 4.80143030 bits/token |
| Independent 3+5 loss | 4.82921681 bits/token |
| Exact gridded 4-hot groups | 24,182 |
| Exact counted F4 (display approximation) | 0.00574759975752 |
| Within-stratum a4 upper (display approximation) | 0.02676753772169 |
| Empirical p43 envelope | 8.82486479564e-7 |
| Estimated break-even p43 | 1.18645056308e-6 |
| Projected mixed loss | 4.802485216 bits/token |

No rigorous cross-probability certificate was finished. The projected bit figure uses the prior R6-D certificate as its baseline and rounded estimated improvements; the displayed loss from subtracting the projected integer bit figure from the R1 optimum differs slightly from the model loss. The result cannot be cited as a proven lower bound.

## 8. R7: beyond individual geometric exposure

### Midpoint cancellation identity (exact algebra)

Let b=(v+w)/2 be a true midpoint between adjacent BF16 values. Appending a duplicate of the leading key x with value w gives

```
O-b = sum_{i != x} exp(s_i)*(v_i-b) / (2*exp(s_x)+sum_{i != x} exp(s_i)).
```

This holds in one value coordinate under exact-real softmax. The sign of the numerator relative to the midpoint is observable in the rounded output (with the exact tie assigned by round-to-nearest-even). A group of equal-score rows whose centered values sum to zero cancels identically regardless of its score. For example b=1+2^-8, v1=1, v2=1+2^-7. Multiple such balanced score groups cancel simultaneously. This is not a claim about finite-precision intermediate softmax implementations.

### Constructed witness: an interior key is identifiable

The supplied Python script constructs a 13-row history in three key dimensions, padded with zeros to the 128-dimensional setting if needed. Leading keys at (8,0,z), z=-1,0,1, all carry value 1; the single appended key (8,0,0) carries 1+2/128. Several other score groups balance around b. A hidden key (a,0,0) carries 1+1/128, and a threshold comparator at (4,1,0) carries 1. For q=(256,256*(t-4),0), the centered numerator reduces exactly to

```
(1/256)*(exp(alpha*256*a)-exp(alpha*256*t)).
```

All nonzero remaining terms have scores at most 1536 before scaling, while the leading group has score 2048. The hidden key lies strictly inside the convex hull of fixed surrounding keys for a in the tested range [2,6]. Neither it nor the comparator needs to dominate the softmax. The 193 BF16 candidate thresholds are checked for query/key/value legality, and the exact polynomial identity is checked for all 193^2=37,249 pairs. Since its sign equals sign(a-t) for every alpha>0, binary search needs at most eight probes. The script checks the symbolic identity and the induced binary search, not a floating-point softmax kernel. This is a small constructive observability witness, not a T=1M recoverability theorem.

### Geometric obstruction and entropy cost

The earlier thick-shell idea proposed Euclidean norm filtering and a matched query with empirical conflict rates ~1.22e-5, or ~4.25e-6 after a third-coordinate constraint. No archived raw experiment for this handoff-only result was available. It is not a certified lower bound. R7 supplies a more explicit conservative geometric obstruction using anchor boxes: for every signed axis, a key with corresponding coordinate >=M/2 and all other coordinates <=M/(4*127) has probability about 2.0686767105e-5 under uniform independent BF16 coordinates. With high probability there are at least two anchors per signed direction in a history of size 2^20, so keys with L1 norm < M/4 cannot be uniquely exposed. The rational union-failure upper bound is 5.3011498572e-6. A separate exact conditional-mass/Markov calculation lower-bounds the L1-small region's probability by 0.1370895911; a 1M-key sample gives 254,472 such keys (25.4472%). Distinguish this radius-based estimate from a measurement of all interior points. The stronger original handoff's M-radius cross-polytope barrier is not established by this script.

For the fixed midpoint b=1+2^-8, exact BF16 enumeration finds 512 ordered pairs (v,w) satisfying v+w=2b out of f^2 possible pairs. A predetermined balanced pair therefore loses log2(f^2/512) bits, or 11.4943313366 bits per paired row. This cost exceeds the remaining ~4.89 bits/token gap if applied widely. It is a cost for this fixed pairing constraint, **not** a lower bound for every possible cancellation scheme. Adaptive pairing or a low-overhead family might be possible, but no positive net entropy construction was shown. Strict observational coarsening alone also does not exclude equality of rounded integer bit widths; proving equality would need actual cardinality bounds.

## 9. Publication handoff and unresolved obligations

1. Independently prove the complete local-exposure theorem under exactly the BF16 query, key, value and single-append contract. The source handoff is incomplete. Do not call any R6-C/D numerical result unconditional until this is done.
2. Audit enumeration and conservative score envelopes, sign/multiplicity accounting, integer convolution overflow bounds, graph mean-degree estimate, self-exclusion and rational-log/Stirling direction. The rational certificate replay in this archive confirms arithmetic consistency from stored counts, not every geometric hypothesis or an independent recount.
3. If using R6-E, prove the cross-stratum conflict probability bound by deterministic finite-alphabet counting or another rigorous method. Otherwise report it only as an experiment.
4. R7 is an exact constructed example and a research direction, not an improved lower bound. A general entropy-efficient cancellation family is open.
5. Reject radial-shell isolation as originally stated and its inflated numeric gains. Keep the angular-packing idea as a conditional mechanism only.
6. No full-text prior-art comparison or worldwide novelty verification was conducted during this consolidation. Avoid novelty claims without independent literature review.

## 10. Reproduction and archive structure

`research_files/` preserves all available original scripts, JSON counts, frozen maps, logs and per-arm READMEs in a single directory for imports. `original_packages/` preserves the three previously delivered ZIPs unchanged. `SHA256SUMS.txt` records hashes of the report and archived original artifacts. The original Round 5 PDF/MD, original initial R6-B sample run, and a completed adaptive 32u conflict run were not available as files; their reported context or limitation is recorded here. No new experimental results are claimed during packaging.

Use Python 3 with NumPy and, for the mixed-support screens, SciPy. From `research_files/`:

```bash
python R6_C_integer_certificate.py
python R6_C_refined.py --steps 256 128 64 32 --out replay_refined.json
python R6_C_adaptive.py --steps 64 --tight --out replay_adaptive.json
python R6_D_verify_budget.py
python R6_E_mixed_screen.py
python R6_E_validation.py
python R6_E_exact_mass.py
python R6_E_grid_validation.py
python R7_midpoint_experiment.py
```

Some original scripts write results into their own directory or a hard-coded `/mnt/data` path; use a disposable extraction directory, and adapt the output path for R7 if `/mnt/data` is unavailable. Full enumeration and sampling can be computationally costly. The packaging pass replayed the rational certificate calculation from stored exact N, K, conflict numerator and scale for C32, Adaptive-Tight C, D adaptive and fixed L=5. All four matched their stored 128K/512K/1M bit numbers. This was a replay of stored sufficient statistics, not a full rerun of every search or enumeration.

**Final recommended position:** publish the strongest independently verified result, preserve the conditional D certificate and E projection separately, and report the R7 witness as a separate structural observation if useful. Close the incremental research loop unless a genuinely entropy-efficient non-exposure method emerges.
