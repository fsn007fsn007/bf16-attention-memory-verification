# B3.3 — Round 2: stronger theorem candidates and reproducibility

9 December 2026 · Research handoff in English

This report extends `B3_3_56_Arms_Grouped_Research_Report.md`. The current manuscript `Alasmari_2026_BF16_Attention_Memory_V0.1.4.pdf` was recovered from the library; Definition 6.1 (p.12), Theorems 5.2, 5.5, 6.2 and relevant limitations were inspected. The arithmetic below is compatible with that specified R3-ref, not a claim about production GPU kernels. These are internally derived proof candidates, not independently reviewed theorems or established global priority. The previous report's 230-band construction is a prerequisite for Section 2. No end-to-end trained-model experiment was performed; numerical ceilings are interval-certified unless stated otherwise.

## 1. Arms 01, 07, 10, 12: stronger R2(1) address/payload lower bound

### 1.1 The three-coordinate address construction (supersedes the four-coordinate interim result)

Let F be the numerical finite BF16 alphabet with zeros identified, |F|=65,279, δ=2^-133 and M=255·2^120. For an integer band p and mantissa index f=0,...,127, put

- a(p,f)=(128+f)·2^(p-7),
- s(p,f)=−(255−f)·2^(c−p).

For unscaled exact attention choose c=17, p=−103,...,127 (E=231). For exact attention scaled by α=1/√128 choose c=21, p=−99,...,127 (E=227). Every a and s is legal BF16. Integrate the decreasing magnitude −s as in the previous report, writing the potential in units 2^(c−9). Up to an additive constant, its discrete values are

`U(p,f)=97,793·(p−p_min)+2 f(510−f)`.

This follows by summing the in-band increments 2(509−2f) and the boundary increment 511. The potential is increasing; the oriented tangent gap between adjacent levels is at least 2^(c−9), and every nonadjacent gap is at least as large. All addresses with the same sum of U have their own slope query, and because the sum is fixed any two distinct addresses differ in at least two coordinates. Thus the **unscaled** self-vs-cross gap is at least 2^(c−8): 512 (c=17) or 8192 (c=21). With standard scale the latter is 8192/√128>724.

There are 24 sorted triples of *distinct* mantissas with `sum 2f(510−f)=164,348`; the following list is explicit and all 144 permutations qualify:

```
(0,79,125) (1,96,103) (6,83,109) (8,89,99)
(9,83,104) (11,69,118) (14,63,121) (16,87,89)
(17,79,96) (19,72,101) (21,67,104) (21,83,86)
(23,49,126) (24,61,107) (25,54,115) (27,56,109)
(29,59,102) (31,46,117) (31,64,93) (32,49,111)
(35,70,81) (39,41,112) (43,54,89) (51,56,77)
```

Independently choose each ordered triple of band indices i_j=p_j−p_min∈[0,E−1] with sum 3(E−1)/2. Inclusion-exclusion gives `binom(S+2,2)−3 binom(S−E+2,2)` for S=3(E−1)/2 (the higher terms vanish), equal to 40,021 and 38,647 for E=231 and 227 respectively. This yields **5,763,024** (unscaled) and **5,565,168** (scaled) three-dimensional addresses. Their potential sums are identical. The code is explicit, has no sphere search, and is larger than 2^20 in either case. The 24 triples can be verified by just direct substitution; completeness of the list is not needed for the lower bound. The script enumerates all sorted mantissa triples as a cross-check.

### 1.2 One-append payload witness without either reserved coordinate

For each of T distinct addresses choose an arbitrary payload x∈F^125, and a value v∈(F\{−M,+M})×F^127. Only the first value coordinate is restricted, by two symbols, so it always has both a finite predecessor and successor. Store addresses in canonical order. The dictionary must include the slope-address queries and their extensions by δ times any payload coordinate unit vector. This construction works for every T from 1 through 2^20, with the scale chosen above. Set μ=δ. Since `2Mδ < 1/16`, adding the payload query μe_j can reduce an address gap by at most 1/16 before scaling. Denote the scaled address gap by G; G≥512 for both regimes. Every nonselected row has relative weight at most exp(−G+1/16), even after the target score changes. Their perturbation of an isolated one- or two-row weighted mean is at most `E_bg=2MT exp(−G+1/16)`, which is <2^-588 (using T≤2^20, M<2^128). In particular this is far below δ/2 and the midpoint displacement below.

1. If address sets differ, query a differing address and append that address, zero payload and an opposite-sign marker ±1 in the first value coordinate. In the absent history the appended marker is recovered up to E_bg; in the present history the target ties it and the mean differs from the marker by at least 1/2 before E_bg. The R2 observations differ.
2. If address sets agree but a value differs, query that address with zero payload query and no append. Every target value is recovered because E_bg<δ/2.
3. Otherwise both address sets and values agree, but at some address a payload coordinate differs. Label the two histories High and Low by x_j^H>x_j^L. Query the address with added μe_j. Append the same address, with payload coordinate j exactly x_j^H (all others zero). The appended score ties the historical target in High and exceeds it in Low by `d=α μ(x_j^H−x_j^L)`, where α=1 or 1/√128. Thus `αδ²≤d<1/16`.

For T≥2, let B_H be the weighted mean of the *other* historical first-coordinate values in High at this query. Let v denote the common target first-coordinate value. Choose the appended first-coordinate value w to be the finite predecessor of v if B_H≥v, otherwise its finite successor. (Other appended value coordinates can be zero.) At the isolated tie the mean is `b=(v+w)/2`. In High the background moves the true answer strictly toward v from b, since `B_H−b` has the sign of `v−w`; its perturbation is smaller than δ/2. Consequently High rounds to v: it lies strictly on the v side of this midpoint, and cannot reach the next midpoint beyond v.

In Low the isolated mean lies toward w from b by `|v−w| tanh(d/2)/2 ≥ αδ³/8 > 2^-406`, using tanh z≥z/2 for 0≤z≤1 and α≥1/√128. Since E_bg<2^-588, Low stays strictly on the w side, and cannot pass the next rounding midpoint beyond w. It rounds to w. No sign or magnitude restriction is needed on the two original payloads or the other values. The witness may depend on the compared histories, as is permitted for a deterministic pairwise separation proof. It is not automatically a per-query randomized lower bound.

For T=1 the same construction works if v is the even endpoint of a selected adjacent pair, since there is no background. If v is odd, append the *Low* target payload instead so Low ties and rounds to w while High moves strictly toward v. Alternatively use the preceding report's general T=1 proof.

### 1.3 Counting and numerical results

With C the explicit address count, all histories in the constructed family are pairwise R2(1)-inequivalent. The lower bound is

`B_R2(1) >= ceil(log2 binom(C,T) + T(252 log2 65279 + log2 65277))`.

The 252 unrestricted coordinates are 125 payload and 127 value coordinates. The following integer ceilings use 80-decimal interval arithmetic with Robbins bounds on the factorials (see `B3_3_round2_3D_and_probes.py`).

| T | Unscaled bits | Unscaled % raw | Standard scaled bits | Standard scaled % raw |
|---:|---:|---:|---:|---:|
| 131072 | 531,293,834 | 98.9611883 | 531,287,150 | 98.9599433 |
| 524288 | 2,124,099,954 | 98.9111119 | 2,124,072,225 | 98.9098207 |
| 1048576 | 4,247,075,517 | 98.8849326 | 4,247,017,073 | 98.8835719 |

The published-in-file V0.1.4 lower bound is 4,216,680,341 bits (98.1772%), and its R1 optimum is 4,273,986,870 bits. At 2^20 the improved unscaled construction gains 30,395,176 bits and leaves 26,911,353 bits, closing about 53.04% of the prior gap of 57,306,529 bits. The three-dimensional result supersedes the interim four-dimensional bound (4,241,481,376 bits, 98.7546839% unscaled; 4,241,402,096 bits, 98.7528380% scaled). The latter can be obtained by using a largest potential shell with four address dimensions, at least ceil((128E)^4/(4E·97,793+1)) keys, and 124 unrestricted payload coordinates; its ceiling certificates are included too.

**Verification.** The code enumerates the 24 mantissa triples and computes the exponent count and all bit ceilings. A 500-digit numerical check tests 150 combinations of extreme and small background values, subnormal payload separation, binade boundary and near-maximum target values, in both scales; the analytic bounds cover arbitrary backgrounds. The first 250-digit test was insufficient to resolve the exponentially tiny high-side perturbation, and was rerun at 500 digits. The remaining 26.9-million-bit gap is not solved. The new witness relies on exact real arithmetic before final BF16 rounding; do not transfer it to R3-ref.

## 2. Arm 08: 233-band R3-ref lower bound

Modify the previous 230-band proof by taking `c=15` in the slope definition and p=−105,...,127. All 29,824 levels and slopes are finite legal BF16. The potential values now use units 64, with the same integer increments and count bound `128·233·97,793+1`. The self-score magnitude S is at most `128·36,672·256=1,201,668,096`, and every self-score partial sum is exactly representable (multiples of 256, with integer coefficients below 2^24). In the cross-score proof write C for the exact cross magnitude.

- If exponent offsets all have magnitude ≤1 and C<2^31, every product is a multiple of 128 and all partial sums below 2^31 are exactly representable. The cross score differs from the self score by a positive multiple of 128, so the computed gap is at least 128. Positivity follows from strict concavity of the potential; at least two differing coordinates are also forced by the shell.
- If some exponent offset has magnitude ≥2, the oriented tangent gap across a full intermediate band is at least `127²·128=2,064,512` in either orientation. The other coordinate gaps are nonnegative. If C≥2^31, the gap from S is even larger. For either case, use the same-sign FP32 error bound from the previous report, `C_hat≥(1−γ_128)C−η`, where `γ_128=128·2^-24/(1−128·2^-24)` and `η<2^-142` covers underflow. If a term or partial sum overflows, all terms are nonpositive and the cross score is −∞. Otherwise substituting the maximum S shows a computed gap much larger than 128. There is no NaN or positive infinity on these probes.
- Subtract the exact finite self-score winner. By monotone rounding the loser exponent is ≤−128 or −∞. As e^-128<2^-150, the correctly rounded FP32 exp is exactly zero under Definition 6.1. The one/two-winner readout and marker proof from the previous report apply unchanged. Signed zeros are identified. Numerator sums with one winner or two opposite-sign marker winners are finite.

Thus C0=`ceil(29824^128/(128·233·97793+1))` is an explicit lower bound on the largest shell size and `ceil(log2 binom(C0,T)+128T log2 65279)` is a valid lower bound, with the following interval-certified ceilings:

| T | Bits | % raw |
|---:|---:|---:|
| 131072 | 511,559,760 | 95.2854306 |
| 524288 | 2,045,190,489 | 95.2366036 |
| 1048576 | 4,089,332,412 | 95.2121898 |

V0.1.4 Theorem 6.2 has 3,889,078,066 bits (90.5497%) and explicitly lists ≥95% as an open problem. This improves that manuscript bound by 200,254,346 bits (4.6625 percentage points) at T=2^20 and the round-1 230-band result by 2,489,743 bits. The result is conditional on the paper's exact Definition 6.1 and the dictionary containing the slope queries. It does not cover scaled FP32, approximate exponentials, online softmax or FTZ.

## 3. Arms 11/55: recover labeled summation trees through attention

Partition T positions into g=floor(T/100) public blocks of 100 rows (pad the remaining positions with a distinct public block address). Use a group address from the 64-bit overflow scheme of arm 09, restricted to 14 address bits (28 coordinates); use the other 100 key coordinates for local one-hot keys A e_i with A=2^80. At all three benchmark lengths 2^14 addresses suffice for all blocks including padding. A query selects one group with the overflow scheme and any nonempty local subset by putting zero at selected local coordinates and −A at unselected coordinates. Each selected score is finite and equal (group score only), all others −∞; no positive overflow is possible. In particular any specified triple of records in a group can be isolated. Its 3 weights are exactly one, all others zero.

Assign each local record a 128-coordinate vector with entries chosen from {1,L,−L}, L=2^30. Require that for every triple of distinct records, at least two of its three choices of designated small record have a coordinate where that record has value 1 and the other two have values +L and −L. Existence is elementary: independent uniform symbols have probability 2/27 of realizing a specified designated small record in a coordinate. The union bound for any triple missing at least two designated options is `3·binom(100,3)·(23/27)^128<1`. The shipped deterministic 100×128 matrix (symbols 0,1,2 map to 1,L,−L) satisfies this condition: **161,673 triples have all three options and 27 have exactly two; none fail**. All 161,700 triples were checked. The script also tests 200 sampled triples under all three induced binary summation trees, for both numerator conventions (the manuscript uses numerator then divide).

Permute the 100 whole KV records independently within each block. Their exact multisets are identical, so every resulting history belongs to a single R1 class for any query dictionary and horizon. For a fixed numerator binary reduction tree at length T, isolate any triple with an attention query. Ignoring zero leaves leaves a rooted binary tree on three labels. In a coordinate with exactly (1,L,−L), the result after normalization is 1/3 if the 1-leaf is isolated at the root, and zero otherwise, because fl(±L+1)=±L. BF16 rounding preserves that distinction. Two designated options suffice to determine the isolated label, hence the rooted triple of the three labels.

The set of all rooted triples determines the labeled rooted full binary tree after suppressing unary vertices. A short proof: on a set of at least three leaves join i,j if there is some k with rooted triple ij|k. The resulting connected components are the two root-child leaf sets, since pairs in the same root child can choose k in the other child and cross-child pairs cannot; recurse, with one and two leaves trivial. This tree reconstruction fact is classical (Aho, Sagiv, Szymanski and Ullman 1981). The new candidate is the realization as an FP32 attention observation channel.

For each group, the induced unlabeled binary shape is fixed by the positions and the reference reduction tree; assigning labels yields `100!/|Aut(shape)|` distinct labeled trees. The automorphism group is a power of two (recursively at most a swap at each node) and injects into S_100, so its size divides 100!, and is at most `2^v2(100!)=2^(100−popcount(100))=2^97`. The groups' permutations can be chosen independently and probed independently. Hence within a *single* R1 class there are at least `(100!/2^97)^g` R3-ref observational classes, requiring at least the ceiling of its base-2 logarithm in bits. (All required queries have a finite winner; H=0 suffices.)

| T | Groups | Lower-bound order bits |
|---:|---:|---:|
| 131072 | 1310 | 560,373 |
| 524288 | 5242 | 2,242,345 |
| 1048576 | 10485 | 4,485,116 |

At one million tokens this is 4.277 bits/token and >8× the previous triple-only lower bound. This is an order-information lower bound *within one exact class*, not a correction that can be added to the R3 full-memory bound without a joint construction. It assumes fixed deterministic plain FP32 summation and the needed subset queries. No assertion is made about actual GPU tree reconstruction, bounded-energy attention, or an exact maximum order-entropy over all histories.

## 4. Arm 23: exact second distance and a nonzero width plateau after first collision

Use the public cube of arm 22 with r≥1, scalar Boolean values ±1, public keys ax, x∈{±1}^r, legal query ball ||q||_2≤b√r, and α=1/√128. All internal/output arithmetic in this section is exact real, with a real-valued approximate decoder and uniform error. Let χ(x)=product x_i, and put `ρ_i=tanh(α a u_i)` for legal magnitudes u_i≥0 satisfying sum u_i²≤b²r. On all sign queries with these magnitudes the normalized weight matrix is W=⊗K_{ρ_i}.

For two different Boolean tables let f=(v−v')/2∈{−1,0,1}^(2^r). The minimum norm of Wf on the full ball is `ρ^r` for f=±χ, where ρ=tanh(αab), as in arm 22. Here we determine the smallest possible norm among **all other nonzero differences**. The exact answer is

`D2 = max_{u legal, sum u²≤b²r} [(1+tanh(αa u_1))/2 · product_{j=2}^r tanh(αa u_j)]`.

Proof for all magnitudes strictly positive. Let J multiply a table by χ, P=∏ρ_i. From the two-by-two inverses, `W^-1=P^-1 J W J`. Put g=Jf and h=J Wf. Then `g=P^-1 W h`. Because f is not zero or ±χ, g is not constant. Change global sign if necessary; along an edge of the cube there are neighboring vertices x,y differing in coordinate i with g(x)=1, g(y)≤0. Take `λ=(1−ρ_i)/(1+ρ_i)`. The vector `W_x−λ W_y` is entrywise nonnegative and sums to 1−λ. Therefore

`1 ≤ g(x)−λg(y) ≤ (1−λ)||Wf||∞/P`,

so `||Wf||∞≥(1+ρ_i)/2 ·∏_{j≠i}ρ_j`. By symmetry of the legal ball we can assign the special magnitude to i and optimize the others, yielding D2. If only the special magnitude is zero, marginalizing over the i-th coordinate yields a nonzero table entry of magnitude at least 1/2 (since f(x)+f(y)=χ(x)(g(x)−g(y))); the remaining inverse norm gives the same bound. If another magnitude is zero the proposed bound is zero and automatic. Thus no passage from illegal real magnitudes is needed.

For attainment, choose `f(x)=χ(x)(1+x_i)/2`. It is the normalized difference of two legal Boolean tables (agree on one half of the cube). The full-query output difference divided by two is `[(1+tanh(αa q_i))/2] · product_{j≠i} tanh(αa q_j)` because x_i(1+x_i)/2=(1+x_i)/2. Maximizing the absolute value over signs and legal magnitudes yields exactly D2. (Use the equivalent half-cube form χ(x)·1[x_i=+1], whose average has the factor `(1+tanh(αa q_i))/2`.) Common suffixes can only contract differences because the historical denominators match, so the horizon supremum is unchanged for any H.

**Important consequence.** The first possible collision is at ε1=ρ^r; the next possible edge type is at ε2=D2>ε1, since at equal magnitudes D2≥ρ^(r−1)(1+ρ)/2>ρ^r. For every `ε1≤ε<ε2`, the exact state count stays `(2^T−1)^d_v`, T=2^r, as in the first-threshold proof. For vector values use the scalar distance componentwise: each feasible state can cover only the same two parity tables per coordinate (or singletons), and the independent product construction is tight. Thus the integer bit width remains exactly T d_v throughout this nonzero interval at the target sizes. This proves a further point of the rate-distortion law, not the entire curve. The result is for a real approximate decoder, not the R2 rounded-output contract.

For a=1,b=16,d_k=128, explicit feasible BF16 magnitudes give the following *numerical lower estimates* for ε2. The upper column is a numerical continuous optimization, not an interval-certified upper bound. For each fixed special magnitude the continuous optimizer equalizes the other r−1 magnitudes by concavity of log tanh and Cauchy–Schwarz.

| r | ε1 | Feasible ε2 lower estimate | Continuous optimum (numerical) |
|---:|---:|---:|---:|
| 17 | .1337289261 | .1446216390 | .1446504612 |
| 19 | .1055427341 | .1141525976 | .1141771536 |
| 20 | .0937626411 | .1014173033 | .1014389397 |

The exact finite maximization formula, rather than these numerical estimates, is the theorem. The scripts also enumerate every ternary difference for r=1,2,3 on anisotropic sign grids; results match the corresponding sharp minimum over edge directions.

## 5. Arms 43/44/45/49: nonlinear advice and adaptive probes, scaled to 1M tokens

Use the subset-isolation keys of Section 3, now with one independent Boolean payload bit per token. A nonempty selected subset of size k≤100 has exact FP32 numerator equal to its integer count and denominator k. Its BF16 rounded answer uniquely determines the count (neighboring counts differ by ≥1/100 while total FP32/BF16 rounding error is much smaller). The empty-subset parity is known. Thus all local subset parities in every block can be obtained via legal R3-ref probes, even with horizon zero. This is an unbounded-energy construction.

Consider **systematic** storage: the T original bits remain at their public positions, plus r arbitrary data-dependent advice bits. Assume an exact deterministic query algorithm with free access to advice and at most t adaptive raw-bit reads per legal block-subset query. Let G=ceil(T/100) be the number of blocks. Fix any advice string a, and let A be the set of inputs that produce it. Every query on A is represented by a binary decision tree of depth ≤t (arbitrary behavior outside A can be assigned to complete the tree). For any global Walsh character (the parity of an arbitrary subset of all T bits), evaluate its corresponding local parity in each block, and multiply their signs. This composite algorithm has depth ≤Gt. Any depth-D Boolean decision tree is represented on the binary cube by a real multilinear polynomial of degree ≤D, by expanding the indicator products along root-to-leaf paths. All 2^T Walsh characters span the entire function space on the cube; their restrictions span all real functions on A (extend any function by zero outside A). Consequently `|A|≤sum_{i=0}^{min(T,Gt)} binom(T,i)`. As there are ≤2^r advice strings covering the cube,

`r ≥ T − log2 sum_{i=0}^{min(T,Gt)} binom(T,i)`.

This is valid for arbitrary nonlinear advice and adaptive reads; the previous report proved only a linear-advice/nonadaptive version at 128 raw bits. For Gt≤T/2, `r≥T(1−h2(Gt/T))` by the standard binomial entropy bound. At T=2^20, G=10,486, this yields the following illustrative ceilings (numerically evaluated):

| t raw-bit reads per block query | Redundancy bits at least |
|---:|---:|
| 1 | 963,857 |
| 4 | 794,510 |
| 8 | 626,854 |
| 16 | 383,446 |
| 32 | 100,255 |

If the archived representation stores one Boolean symbol per BF16 word, reading such a word reveals one independent payload bit. If a cell instead packs w independent bits, replace t by wt for this bound. Arbitrary encoded/non-systematic storage, approximate/randomized algorithms, and unrestricted archive metadata are NOT covered. One may apply the same polynomial argument to all 128 Boolean value coordinates if individual raw-bit reads are charged and all column parities are available: compose up to G·128 queries and replace T by 128T, G by 128G. This does not establish the same bound for a read that returns all 128 coordinates at once. The decision-tree degree method and systematic lower bounds are established mathematics; the explicit million-token attention embedding and the precise inequality under this contract are the candidate contribution.

## 6. Publication priorities, remaining limitations and related work

Main-text candidates: (1) replace V0.1.4 Theorem 5.5 deterministic bound with or add the three-address midpoint construction (keep its old randomized theorem unless separately strengthened); (2) replace/extend Theorem 6.2 with 233 bands and a one-sided-overflow analysis; (3) add the exact second-distance law and plateau in a separate bounded-query approximate-output section; (4) add the order-information result and systematic probe bound as explicitly separate model results. Carry forward round-1 results (e.g. exact two-sum count and T=1 R2 injectivity) after review. The full 56 original targets are not solved: in particular the full-domain least horizon, exact R2(1) optimal width, general n-fold BF16 sumset count, and unrestricted dynamic probe bounds remain open. The round-2 focus is chosen for improvements to the paper's numerical and mathematical claims, not a new test of every arm. None of these arguments establishes actual compression or runtime performance on trained model activations.

Related work to cite and compare, in addition to V0.1.4 references: Haris–Onak, *Compression Barriers in Autoregressive Transformers*, COLT 2025 (https://proceedings.mlr.press/v291/haris25a.html); He–Yu, *Append-Observational Geometry and Nonlinear Widths of Softmax Attention* (https://arxiv.org/abs/2611.38381v2) and *Finite-Horizon Observability and Streaming Complexity of Softmax Attention* (https://arxiv.org/abs/2612.10650); O'Donnell, *Analysis of Boolean Functions* (https://arxiv.org/abs/2105.10386); Aho et al., *Inferring a tree from lowest common ancestors with an application to the optimization of relational expressions*, SIAM J. Comput. 1981 (classical rooted-triple reconstruction); Gál–Miltersen, *The Cell Probe Complexity of Succinct Data Structures* (https://doi.org/10.4230/DagSemProc.06111.17); *Systematic Data Structure Lower Bounds via the Query-With-Sketch Model*, CCC 2026 (https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.41/LIPIcs.CCC.2026.41.html). No priority claim is made from this limited second-round literature check; full matching-result searches and independent proof review are needed before asserting novelty. The existing manuscript has been read only in the sections relevant to the upgrades; no edits to its TeX or PDF were made.

## 7. Reproduction

Run from the directory containing the package; the scripts write their results to their own directory. Dependencies: Python 3.10+, NumPy, mpmath, SciPy. `B3_3_round2_checks.py` generates the order code, checks all triples and sampled FP32 sums. `B3_3_round2_additional.py` certifies the 233-band and interim 4D ceilings, verifies small anisotropic sign-grid distance laws, and estimates the continuous and discrete second thresholds. `B3_3_round2_3D_and_probes.py` verifies the explicit mantissa code, certifies the 3D ceilings and checks midpoint witnesses. JSON files preserve the results; the NPY file contains the full order code. The proof does not depend on a numerical search for any pair of histories in the full domain. Reproduce interval endpoints before integrating the results in the manuscript.
