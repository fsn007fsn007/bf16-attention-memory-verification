# B3.3 — Grouped investigation of all 56 research arms

**Research handoff • 9 December 2026**

Source: `B3_3_Attention_Memory_Research_Arms.md` (all 56 arms). The complete current manuscript and its implementation were not available in this turn. R1, R2 and R3-ref mean the contracts in that source, not every actual GPU softmax kernel. Results are mathematical derivations and small CPU verification runs; no model weights, GPU kernels or large-context end-to-end runs were used. No global priority or independent peer review is claimed. **P** = proof supplied for the stated theorem; **R** = restricted theorem or partial mathematical result; **E** = experiment on a restricted family; **O** = original target open; **N** = obstruction or negative result for the indicated route. A P on a restricted statement is not a proof of the original broader target.

## Executive results

1. **08:** independent full 230-band shell; rigorous score separation under arbitrary fixed binary FP32 score trees, round-to-nearest-even, gradual underflow, and correctly rounded exp. At T=2^20: lower bound 4,086,842,669 bits = 487.189611 MiB = 95.1542209% of raw KV. Conditional on the specified R3 arithmetic, not on empirical kernel behavior. One common append suffices for the witness. This is a lower bound, not an optimum.
2. **22/24:** exact minimum distance and exact state count at the first collision for a public cube, real-valued approximation contract, equal spacing, full bounded query ball, any horizon.
3. **50:** exact real two-term BF16 sumset cardinality, |2F| = 1,991,054,079, requiring 31 bits to represent an arbitrary such sum. This does not solve general n.
4. **09/11/55:** exact negative-infinity address construction; an extensive order-information lower bound for fixed FP32 reduction trees with public addresses and identical exact multisets.
5. **04:** exact R2 single-append injectivity at T=1, including arbitrary tiny key differences, via an adjacent BF16 marker and a rounding tie.
6. **52:** a single BF16 query determines the exact numerator/denominator over public Boolean-cube support; two alternative marker probes recover both. This is exact-real observability, not a robust or rounded decoder.
7. **37/41:** public/private randomization separation for a restricted legal attention probe family, not all legal queries.

## I. Full 230-band proof (08)

Assumptions: finite BF16 inputs, unscaled products rounded individually to FP32 RN-even with gradual underflow, arbitrary fixed binary addition tree for 128 products, ordinary stable softmax with max subtraction, correctly rounded FP32 exponential, deterministic FP32 sums and final BF16 RN-even. No NaN/positive-infinity terms occur on required probes. If the manuscript has different operations (e.g. scaling before reduction, clipping, FTZ, FMA, different exp), re-establish the relevant steps. The proof is independent of the manuscript's exact shell definition.

Define `a(p,f)=(128+f)2^(p-7)`, `t(p,f)=(255-f)2^(18-p)`, p=-102,...,127, f=0,...,127. Both a and -t are legal finite normal BF16. There are 29,440 levels. The positive t strictly decreases with a. Interpolate t piecewise linearly and define the increasing concave potential P(a)=integral of t from the smallest level to a. At discrete levels P/512 is integer. For adjacent f within a band its increment is `2(509-2f)`; for the last f to the next band's first f it is 511. A full band increment is 97,793. Thus the sum of P/512 over 128 coordinates ranges over at most 2,879,025,921 integer values (conservative bound).

Choose a largest level set S of that potential sum. |S| >= N = ceil(29440^128 / 2879025921). For x,y in S define the query q(x)=-t(x) coordinatewise. Concavity gives the nonnegative oriented gaps

`g_i=t(x_i)(y_i-x_i) - (P(y_i)-P(x_i)) >= 0`,

and `C-Self = sum_i g_i`, where `C=sum_i t(x_i)y_i`, `Self=sum_i t(x_i)x_i`. If x != y, at least one gap is >=512: adjacent steps have triangular area >=512 and further steps only add nonnegative area. The self score is an exact multiple of 2048, at most 128*36672*2048=9,613,344,768 < 2^34; every partial self sum is exact in FP32. (The notation S for the family and Self for the scalar is distinct.)

**Case 1: all exponent differences at most one and C < 2^34.** All products are integer multiples of 1024. Every partial sum is a nonnegative multiple of 1024 below 2^34, so all operations are exact in any binary tree. Since the positive gap is a multiple of 1024, C-Self >=1024.

**Case 2: a coordinate has an exponent difference of at least two.** The interval between the two levels contains the first through last points of an intermediate complete band. In either orientation the tangent-gap integral over this band alone is at least `(127^2)*1024=16,516,096`: t declines linearly by 127 steps of size 2^(18-p), over length 127*2^(p-7). The triangle has that area. All other gaps are nonnegative. This avoids requiring an FP32 relative-error estimate to resolve the 512 boundary gap.

**Case 3: C >= 2^34.** Self <= 9,613,344,768, leaving a large margin. Cases 2 and 3 use the same rounding argument. If a cross product or sum overflows, all terms are same-sign, so the score becomes -infinity and remains so. Otherwise the computed nonnegative magnitude C_hat satisfies `C_hat >= (1-gamma_128) C - eta`, `gamma_128=128*2^-24/(1-128*2^-24)`, `eta < 2^-142`. A product underflows by at most 2^-150 absolute; at most 128 such terms, amplified by at most (1+2^-24)^127. Subnormal addition of nonnegative FP32 multiples of the minimum subnormal is exact if the result remains subnormal; normal operations have ordinary relative errors. The conservative absolute budget is enough. The maximum path length is one product and 127 adds. Thus in case 2 even at C=Self+16,516,096, C_hat-Self > 16 million; in case 3 C_hat-Self is billions. Monotonicity of the lower bound handles larger C. The rounded score subtraction in every case yields a loser exponent below -104 (indeed far below), or -infinity, so correctly rounded FP32 exp is exactly zero. A finite self winner contributes exp(0)=1.

**Decoding and presence.** Choose histories of T distinct keys from S, ordered canonically, with each value coordinate independently one of 65,279 finite BF16 numerical values (signed zeros identified). If two histories have the same support and a different value at x, query q(x) with no suffix: exactly the selected value survives. If supports differ at x, append the same key x with marker value m. In the absent history the answer is m; in the present history there are two finite equal winners and a denominator of 2. For one coordinate choose marker +1 if the stored coordinate is <=0 and -1 otherwise, other coordinates zero. The rounded average differs from the marker by at least about 1/2, even if tiny values round away. The opposite-sign addition avoids overflow; multiplication by zero for all losing finite values is well-defined. This works for numerator-then-divide and normalized-weight accumulation at these one/two-winner probes. Therefore pairwise separation holds at horizon one (and any larger horizon).

**Counting.** The number of histories is binom(N,T)*65279^(128T). Use `binom(N,T) >= (N-T+1)^T / T!` and the upper Stirling bound for log(T!). Interval evaluation with 60 decimal digits gave the following strict lower bounds on log2 of the family size (displayed rounded downward):

| T | lower bound on log2 count | integer bits at least | % raw KV |
|---:|---:|---:|---:|
| 131072 | 511248541.1615695 | 511248542 | 95.2274615 |
| 524288 | 2043945617.1235257 | 2043945618 | 95.1786347 |
| 1048576 | 4086842668.5727998 | 4086842669 | 95.1542209 |

Raw KV denominator is 4096T bits. This matches the target percentage to four decimal places by an independently defined shell. It does not imply that every arbitrary FP32 implementation has this bound. The script checks scalar gaps at exponent differences -5,...,+5; the proof covers all bands without enumerating full vectors. The source's 95.1542% claim can now be upgraded under the stated arithmetic after checking manuscript compatibility and priority.

## II. Overflow addresses and order information (09, 11, 55)

For A=2^80 and b=2^-64 encode a bit by (A,b) or (b,A); query with the negative reversed pair. Matching contributes -2^17 per bit, mismatching contributes -infinity in FP32. In 128 dimensions all 64 bits fit, the matching score is exactly -2^23, and every other address has score -infinity. 128 randomly generated distinct addresses were tested: all diagonal scores finite and exact, all off-diagonals negative infinity. Analytic proof covers 2^64 addresses and any fixed score tree. Append a finite matching marker when the address may be absent. The construction alone gives a lower bound `ceil(log2 binom(2^64,T) + 128T log2 65279)` for distinct-address histories at horizon one. Extreme scores are permitted; no bounded-energy conclusion follows.

**Order entropy for a fixed tree.** Let L=2^30, and at each distinct public group address store three values (first three coordinates; others zero):

`v0=(1,L,L)`, `v1=(L,1,-L)`, `v2=(-L,-L,1)`.

Every group has the identical multiset in all histories. A query selects exactly the three matching rows, others get weight zero. For any fixed binary numerator reduction tree, the induced tree on three nonzero leaves combines two before the third. The coordinate whose small term 1 lies on the isolated leaf yields 1/3 after normalization; the other two coordinates yield zero, because `fl(L+1)=L` and `fl(-L+1)=-L`. Permuting the three vectors gives each of the three distinct outputs. This remains true if the three normalized weights are computed identically as FP32 1/3, since the small normalized term is far below an ulp at L/3, and the opposite large terms cancel exactly. All six permutations and all three choices of first pair were tested. Final BF16 preserves zero vs 1/3. Each group can select its isolated row independently, because the global tree is fixed and the selected group is independent of other zero contributions. For g=floor(T/3) groups and up to two padding rows at another public address, this yields `3^g` distinguishable R3 histories with the same exact key/value multiset and hence identical R1 outputs under all continuations. At T=2^20 the lower bound within a single R1 class is **553,985 bits**. This is not an additive correction to arm 08 without a joint construction.

## III. Public cube: exact thresholds and exact covering counts (21, 22, 24, 25, 51)

Let T=2^r, public keys a*x for x in {±1}^r, r<=128; queries with norm <=b sqrt(r), score scaled by sqrt(128), and real output. Let beta=ab/sqrt(128)>0, rho=tanh(beta), and K=[[1+rho,1-rho],[1-rho,1+rho]]/2. On sign queries, W=K^tensor r, inverse has absolute row sum rho^-r and every entry is nonzero. Thus for value levels spaced Delta, any two distinct scalar tables differ by at least Delta in some entry and their output distance >=Delta rho^r. Opposite alternating parity tables with adjacent levels have difference Delta chi(x), attaining the lower bound. At arbitrary allowed q, output difference is `Delta * product_i tanh(a q_i/sqrt(128))`. Concavity of log tanh and Cauchy–Schwarz show that its absolute maximum is Delta rho^r, attained by equal-magnitude sign queries. Common suffixes attenuate the difference by D/(D+Z), so the supremum is unchanged for every horizon (including unbounded); the empty suffix attains it. Vector values use coordinatewise sup distance.

**Exact first collision:** epsilon*=Delta rho^r/2. Below it every table needs its own state, so integer width is ceil(T d_v log2 L) for L legal equally spaced levels. At epsilon*, the equality condition in a row of W^-1 forces all entries of the output difference to have maximal magnitude and the signs of that row, which are a global sign times parity. Consequently the only possible scalar table differences at distance Delta rho^r are ±Delta chi. This is necessary and sufficient. Reflect the levels on parity-negative positions, mapping the grid to {0,...,L-1}^T. Threshold edges connect points differing by the all-ones vector. Each diagonal line is a path with l points, and each feasible decoder cell covers at most two consecutive vertices (its diameter cannot exceed 2epsilon*). Pair consecutive vertices, leave at most one singleton per line. A midpoint of the corresponding true output functions is a valid real decoder, for all queries and suffixes. The same construction works in each value coordinate independently. A lower bound comes from choosing alternating vertices on each path; the product of these sets across coordinates has pairwise distance >2epsilon*.

For l=1,...,L-1 the number of paths of length l is `(L-l+1)^T - 2(L-l)^T + (L-l-1)^T`; there is one path of length L. Normalize a path representative to minimum coordinate zero, with maximum L-l, and apply inclusion–exclusion. Thus the exact scalar number of states is

`C_L = ceil(L/2) + sum_{l=1}^{L-1} ceil(l/2)*[(L-l+1)^T-2(L-l)^T+(L-l-1)^T]`.

The vector state count is `C_L^d_v`; integer width is `ceil(d_v log2 C_L)`. In the Boolean case L=2 this simplifies to `(2^T-1)^d_v` states. With d_v=128 and T>=2^17 the integer width at the threshold is still T d_v. Hence a genuine first collision need not save even one worst-case bit. For a=1,b=16,r=17,19,20, the values rho^r are 0.1337289261, 0.1055427341, 0.0937626411 respectively; for Boolean values ±1 (Delta=2) error 1/16 is below all three. Exact widths are 2,8,16 MiB. This is a real-valued decoder theorem with public keys, not R2/BF16 output rounding or unknown-key memory.

**Checks:** exhaustive sign-query distances for r=2,L=2 (16 tables), r=3,L=2 (256 tables), r=2,L=3 (81 tables) agree with theory. For r=2,L=3 exactly 16 threshold pairs occur, as predicted by path edges. At the threshold, C_3=81-16+1=66 states (the length-3 path contributes one pair rather than two overlapping pairs). Off-sign and continuation claims are analytic.

**Anisotropic energy (21).** For independent coordinate amplitudes a_i,b_i and separate squared norm budgets A^2,B^2, sum a_i b_i<=AB. The maximum of product tanh(alpha a_i b_i) is bounded by `[tanh(alpha AB/r)]^r`, with equality for equal magnitudes in the continuous domain. Whenever those magnitudes are legal BF16 this is the exact discrete optimum too; otherwise the discrete allocation problem remains open. This is a parity-channel law, not a universal attention geometry optimum.

**Finite group extension (51).** For a nonsingular convolution kernel W on a finite group, a real character chi:G->±1 with W chi=lambda chi yields a candidate upper distance Delta |lambda|. The inverse sup-norm lower bound is Delta/||W^-1||inf. Equality is guaranteed if `||W^-1||inf=1/|lambda|`, e.g. the inverse convolution coefficients have sign pattern ±chi and constant absolute row sums. A smallest absolute eigenvalue alone is insufficient. Classifying all kernels satisfying this criterion is open.

## IV. Exact two-term BF16 sumset (50)

In units 2^-133, the finite BF16 numerical alphabet (zeros identified) is `F={0} union { ±o*2^e : o odd, 1<=o<=255, e>=0, bit_length(o)+e<=261 }`. More generally use p significand bits and cap B on integer bit length, B>=p. We count positive values in F+F by unique odd part w and admissible shift e, then double and add zero. For one nonzero operand, all odd parts o<2^p have shifts 0,...,B-bit_length(o). For two operands with equal valuation, odd part of |a±b| is <2^p, and any new shifts extend the already contiguous set. Update its maximum by `B-max(bit_length(a),bit_length(b))+v2(|a±b|)` for nonzero sums. For unequal valuation gap d>=1, odd part is `w=|a ± b*2^d|` with both a,b odd; allowed shifts are 0,...,`B-max(bit_length(a),bit_length(b)+d)` if nonnegative. Update maxima in a dictionary for d<=2p.

For d>=p+1, uniqueness follows from residue modulo 2^(p+1): the low term is +a or -a in disjoint residue ranges, and subtracting that term determines d as the valuation and b as the remaining odd part. For d>=2p+1, w exceeds every w from d<=p, and cannot coincide with d>=p+1 by uniqueness. The tail can therefore be counted without storing it. For each d>=2p+1 and odd b with bit_length(b)+d<=B, there are 2*(2^(p-1)) choices of signed low term, each with `B-bit_length(b)-d+1` shifts. Sum these contributions. The algorithm is exact; no path multiplicity or floating-point approximations.

For p=8,B=261: head dictionary has 262,272 odd parts; tail contributes 931,924,480 positive distinct values; total **1,991,054,079** signed distinct sums including zero. Width ceil(log2 |2F|)=31. For comparison, the raw pair has 32 bits, or ceil(log2(65279^2))=32 bits even after identifying zeros. The sum needs only 31 bits, but preserving the sum does not preserve the original pair. Exhaustive reduced-format comparisons for p=1,...,5 and B=p,...,min(2p+4,11) all pass. General n remains open; do not claim a general carry automaton was built. The derivation is independently reproducible in `B3_3_sumset_and_order.py`.

## V. Per-arm results, including unresolved arms

### Group 1 — R2 single-append (01–07)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 01 | E/O | Restricted scalar classes at T=1,2,3: 9/9,42/45,95/165 (classes/histories). No extrapolation to the full 4,273,986,870-bit equality. |
| 02 | E/O | Restricted distinct-key histories had 9/9,27/27,27/27 distinct classes. No distinct-key collision found in this family; not a global injectivity claim. |
| 03 | E/O | Exact tie detection via transcendence of exp(1), plus 90-digit evaluation of non-ties, yields restricted collision certificates only. No full BF16 query/suffix witness. |
| 04 | P/R | T=1 is fully injective under exact R2(1), proof below. Toy T=2 collision does not establish full-domain collision. |
| 05 | P/E | Number classes = n E[1/m]; second moment gives classes>=1/P(collision). Toy T=2 reciprocal mean 42/45, collision probability 51/2025. Not a usable full-scale probability estimate. |
| 06 | R/N | An arbitrary-background substitution robust to every finite legal continuation cannot merge two exact R1 classes if the manuscript's finite-horizon recovery theorem applies. Thus this route cannot use isolated short-horizon collisions without controlling backgrounds. Full finite-background upper bound open. |
| 07 | E/O | Single-binade positive values and distinct keys were tested in the toy family, all distinct; high-order cancellation at larger T remains uncontrolled. |

**T=1 proof (04).** Empty-suffix queries reveal the single value exactly. If two keys differ but values agree, choose a coordinate with differing keys, and a finite BF16 marker adjacent to one coordinate of the common value. Append the first key and that marker. For the first history the selected output coordinate is exactly the midpoint of two adjacent BF16 numbers; its R2 output is the even endpoint. For the other history take q to be + or - the coordinate unit vector so its historical score differs from the marker score in the direction that moves the output strictly to the other side of that midpoint. This is always possible, even for a min-subnormal key difference, because R2 has exact real internal arithmetic and rounds only once. The result is a strict convex combination, hence rounds to the opposite endpoint. Legal for either scaled or unscaled exact scores, provided the scale is positive. This establishes no collision at T=1, not the first collision at T>=2.

### Group 2 — FP32 (08–14)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 08 | P | 230-band proof and strict bit bounds in Section I. Check full manuscript arithmetic before submission. |
| 09 | P/E | 2^64 exact overflow addresses, Section II. |
| 10 | R/O | Coordinate-unit probes produce exact single-coordinate scores independent of tree; cannot infer complete payload from an observable rounded output without a separate decoding proof. |
| 11 | P/E | Extensive fixed-tree order channel, Section II. |
| 12 | R/O | Sterbenz exactness applies to nearby finite rounded scores satisfying the factor-two criterion; not a recovery theorem for information discarded during scoring. No new lower bound. |
| 13 | N/O | Arbitrary independent signs invalidate same-sign proof. A global public sign flip per dimension is not independent history entropy. No orthant extension counted. |
| 14 | P/N | Distinct numerical keys cannot have identical FP32 score vectors for ALL legal queries: unit coordinate queries produce k_i exactly. This rules out score-vector equality route; observable softmax equivalence remains open. |

### Group 3 — Energy and information (15–21)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 15 | P/R | For common value v and marker m, mass separation factor is z|D1-D2|/((D1+z)(D2+z)); maximized at sqrt(D1 D2). For a finite legal mass set choose the z closest to midpoint of log D1 and log D2 in log-distance (symmetry and monotonicity). Classical/He–Yu overlap; counting profiles open. |
| 16 | P/R/E | Two distinct marker values at same mass z recover D=z(m1-m0)/(y1-y0)-z and N=(D+z)y0-z m0. For an invertible public score matrix, recover population and value-sum vectors jointly. Error amplification depends on y1-y0; no joint robust bit bound proved. |
| 17 | R/O | Cube gives an explicit sharp achievable separation; no proof that it is extremal among all address geometries. |
| 18 | P/R/E | For normalized public score matrix K and positive populations n, W=diag(Kn)^-1 K diag(n), W^-1=diag(n)^-1 K^-1 diag(Kn). Boolean minimum separation >=2/||W^-1||inf; unequal population example verified inverse to 3.4e-16. Equality and population optimization open. |
| 19 | P/R | Taylor degree m: eta=e^E E^(m+1)/(m+1)!, absolute quotient error <=2V eta/(e^-E-eta) when eta<e^-E. Retain exact dyadic moments; with unit delta=2^-133, |k|<=K0, |v|<=V, a degree j numerator moment fits a signed integer with magnitude <=T(K0/delta)^j(V/delta), denominator analog without V. This gives finite bit accounting but polynomial approach is known. |
| 20 | P/R | Same maximum energy need not fix instance-specific width: two public identical keys vs two antipodal public keys of equal norm. At zero error with scalar Boolean values, identical keys produce three possible means and antipodal keys four distinct answer functions. For d_v=1 both integer widths are 2, but for d_v>=3 the first width ceil(d_v log2 3) is strictly smaller than 2d_v. This is not a worst-case norm-ball separation. |
| 21 | P/R | Sharp continuous parity energy allocation and discrete equality condition, Section III. |

### Group 4 — Approximation (22–28)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 22 | P/E | Exact threshold and full-ball/horizon proof, Section III; exact width at threshold, public keys, real decoder. |
| 23 | R/O | Pairing at the first threshold gives the first exact covering point. No full rate–distortion curve beyond it. |
| 24 | P/E | Exact L-level threshold and covering count, Section III. |
| 25 | P/R | For finite real-output table families, minimal decoder-state count is chromatic number of graph connecting histories with sup-distance >2epsilon, since in sup norm all coordinate intervals of a color class intersect and a midpoint decoder works. Exact for real decoder, not necessarily BF16 decoder. Cube threshold solved; generic graph unsolved. |
| 26 | P/R | Values c±a with c>a>0 yield output range [c-a,c+a] without suffix, pair distance 2a rho^r. Relative error delta < a rho^r/(c+a) is sufficient for all 2^(T d_v) tables to require distinct states. Legal BF16 levels needed; mixed error alpha+delta|y| works if alpha+delta(c+a)<a rho^r. |
| 27 | P/R | On uniform sign queries, squared L2 distance for scalar difference f equals sum_S rho^(2|S|) fhat(S)^2 under normalized Walsh transform. Parity minimizes the ratio, but complete metric entropy for Boolean tables remains open. |
| 28 | P/R | If each key perturbs by norm <=h, query norm <=Q, every logit changes by <=alpha Qh=u. The normalized weight ratios lie in [e^-2u,e^2u], so output changes <=V min(2,e^2u-1). Packing distance loses at most twice that bound. No key-information count, and statement concerns fixed-length queries without altered suffix. |

### Group 5 — Continuation length (29–35)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 29 | E/R | At fixed q=0 and suffix value alphabet {256,258,260,262,264}/256, T=8 gives 27 pairs of distinct historical sums first separated by two appends. This is not the full contract. |
| 30 | O | No valid sensitive-direction fractional cover established. No claim H_min>2 at million-token full domain. |
| 31 | R | Group identical scores and represent suffix choice by nonnegative integer multiplicities per allowed score/marker pair. Exact minimal mirror problem is an integer feasibility problem; no generic compressed mirror guarantee. |
| 32 | E/R | Three T=8 pairs of sums first separated at H=3 in the same restricted toy contract. Explicit witnesses below; full-domain hierarchy unproved. |
| 33 | R | For two residual choices a,b and fixed H, feasible suffix sums are H b + n(a-b), 0<=n<=H. Exact interval membership via floor/ceil with tie endpoints. No lower bound against the full dictionary. |
| 34 | R/O | 09 gives an address system using 2 ceil(log2 T) coordinates, H<=1 for its histories; not a lower law for arbitrary histories or norm caps. |
| 35 | P/R | For a BF16 midpoint m and history (N,D), the comparison sign after suffix is sign[N-mD + sum z_i(v_i-m)]. For two histories, separating across that midpoint reduces to a nonnegative integer representation in the interval between the two negated residuals, with RN-even endpoint rules. Exact fixed-query formulation; no general shortest representation bound. |

**Restricted horizon witnesses (exact rational arithmetic).** Units 1/256; all eight keys zero; fixed q=0; all suffix values from {256,258,260,262,264}. H=2 pair: histories (256,256,256,256,256,256,258,264) and (256,256,256,256,256,256,260,264); suffix (256,256) yields outputs 256 and 258. H=3 pair: histories (256,256,256,256,262,264,264,264) and (256,256,256,256,264,264,264,264); suffix (256,256,258) yields 258 and 260. Exhaustive enumeration of shorter allowed suffixes verifies equality. These pairs **must not** be described as full BF16 horizon separation. At T=8, 430 pairs separate at H=0, 68 at H=1, 27 at H=2, 3 at H=3; these are pairs of sums, not pairs of all histories.

### Group 6 — Randomized guarantees (36–42)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 36 | P/R | 09 with public distinct addresses and independent Boolean payloads gives direct random-access decoding with no side information. For per-address error delta<1/2, Fano and entropy subadditivity give B>=m(1-h2(delta)) (also with public randomness independent of inputs). **Do not** condition on all other bits and sum conditional entropies: a single parity bit is a counterexample to that inference. |
| 37 | P/R/E | Restricted equality probe family below; public per-query state b bits vs simultaneous state about m bits. Hash collision test 54/4096 for b=6 (expected 1/64). No separation for all legal attention queries. |
| 38 | P/R | If seed is hidden from an adaptive querier and decoder error is <=delta for each fixed query, compare to transcript of correct answers; probability of any error in k adaptive queries <=k delta. Does not hold automatically for adversary seeing public seed. Tight adaptive separation open. |
| 39 | P/R | If with probability p query is a uniform independent address, otherwise fixed uninformative, global failure <=delta implies average address error <=delta/p. B>=m(1-h2(delta/p)) for delta/p<1/2; zero state can guess address bits if delta>=p/2. Restricted distribution, not full optimal curve. |
| 40 | P/R | Direct-sum entropy applies to independent groups with genuinely local decoders, bound sum_i m_i(1-h2(delta_i)); expected-error allocation via Jensen. Side-information-only decoding cannot justify direct sum. |
| 41 | P/R | Restricted equality family separates public O(log(1/delta)) from private Theta(log m) bits at fixed delta; details below. No full-contract result. |
| 42 | P/R | For a fixed codebook of M deterministic response tables, maximize per-history guaranteed success using encoder mixture p_h(s), constraints sum_s p_h(s) 1[table_s(q) correct for h,q]>=1-delta for all q. Dual is min over query distributions of max_s expected correctness; outer codebook choice remains discrete. Encoder mixture is independent of q. |

**Restricted equality realization (37,41).** Store one token whose key is an m-bit address (m<=64 under 128 dims) and value 1. Probe address y using 09's query and append the y key with value zero. Output is 1/2 if x=y, zero otherwise; finite winner guaranteed. Uniform simultaneous exact correctness needs at least m bits because answer tables are distinct. For public-coin per-query error delta, store b=ceil(log2 1/delta) bits of a public universal hash of x; test equality with hash(y); no false negatives. If simultaneous randomized success >=1-delta for every x, each fixed seed can be correct on at most 2^B histories, so 2^B>=(1-delta)2^m. For private coins, choose random evaluation point in field of size >=m/delta and store it plus polynomial fingerprint of x, requiring O(log(m/delta)) bits. At constant delta<1/2, distinct private message distributions have total variation >=1-2delta, since the equality query for one must accept it and reject the other. A constant-separation packing of the probability simplex on M=2^B messages has size exp(O_delta(M)) (round to a grid with O_delta(M) denominator and count integer compositions). Thus 2^m<=exp(O_delta(2^B)), yielding B>=log2 m-O_delta(1). To state asymptotics let d_k grow with m; fixed 128 caps m. These are standard fingerprinting mechanisms applied to explicit legal FP32 probes, not a novelty guarantee. Other legal probes can leak key coordinates and defeat the separation, so restrict query/continuation family explicitly.

### Group 7 — Storage, probes and computation (43–49)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 43 | P/R | For n<=128, one-hot keys A e_i, q_i=0 for chosen subset and -A otherwise, append zero key/value. FP32 gives exactly uniform weights on subset plus marker, zero elsewhere. With Boolean payload, BF16 output determines subset count: count spacing >=1/(n+1), greater than rounding uncertainty on [0,1]. A legal subset-counting embedding, but no asymptotic bounded-norm range-counting transfer. |
| 44 | P/R | In systematic storage of n raw bits with r **linear** advice bits, nonadaptive t raw-bit reads, exact all-subset parity requires 2^r sum_{i<=t} binom(n,i)>=2^n. Every parity vector must lie in span of advice rows plus t coordinate vectors. 43 realizes these parities from subset counts at n<=128. Arbitrary nonlinear advice/adaptive lower bound open. |
| 45 | P/R | For a fixed query, at most 2^(B+tw) transcripts from B resident bits and t adaptive w-bit archive reads; addresses are determined by earlier observations. A 09 public row retrieval query yields B+tw>=d_v log2 65279. No general archive frontier for all queries. |
| 46 | P/R | For public cube, multiply exact attention output by public denominator and divide by common query factor: numerator equals multiaffine polynomial in z_i=exp(2 alpha a q_i) with coefficients values. Valid embedding; no circuit lower bound with finite constants transferred. |
| 47 | O | No nontrivial dynamic update-query tradeoff proved. Need independent epochs, legal decoders and accounting of all state/outputs. |
| 48 | P/E | Tensor-product transform evaluates all sign-query outputs in O(r T d_v) arithmetic via r butterfly stages. Dense agreement at r=8: max floating difference 8.9e-16. No matching bounded-coefficient forward lower bound. This is a restricted batch upper bound, not single-query latency. |
| 49 | R | Cell-probe simulation: t adaptive reads of S cells of w bits yield communication at most t(ceil(log2 S)+w) plus public preprocessing/initial-message costs as appropriate. No new probe frontier without suitable communication lower bound. |

At n=128, the restricted linear-advice bound for t=1,4,8,16,32,64 reads gives r>=121,105,88,62,28,1 bits respectively. Model is deliberately restricted. No actual GPU/CPU speedup is inferred.

### Group 8 — Algebraic invariants (50–56)

| Arm | Outcome | Result / limitation |
|---|---|---|
| 50 | P/E | Exact two-term sumset, Section IV. General n open. |
| 51 | P/R | Sufficient and exact inverse-norm equality criterion for a real character; Section III. Full classification open. |
| 52 | P/E/R | Binary-cube projection with q_i=2^i gives distinct integer dyadic dot products for r<=128. At r=16 all 65,536 projections distinct in exact integer test. With exact real arithmetic and legal public support, Lindemann–Weierstrass gives injective mass and numerator encoding as sums of exp(distinct algebraic scores) with algebraic coefficients. Two alternative single-appended markers recover (D,N); no robust finite precision claim. |
| 53 | P/R | For any positive kernel, two markers of distinct values at identical positive suffix mass recover numerator and denominator (16). Thus exact continuation equivalence is equality of functions (D,N) when such probes exist at all q. For rational kernels, collisions are linear relations on the rational kernel evaluation matrix for masses and value sums. No full arithmetic classification. |
| 54 | R/O | A fixed-score sequential FP32 accumulator induces a finite map per suffix and composition of such maps gives a finite transformation monoid. When max changes, old-max-only summary not sufficient in general; no small quotient for full stable softmax. |
| 55 | P/E | Three distinguishable order states per triple, extensive entropy in a single R1 class, Section II. |
| 56 | P/R | For positive additive N,D and shared historical denominator at each q, common suffix scales output difference by D/(D+Z), so horizon-sup distance equals empty-suffix distance. Pointwise converse for different denominators with arbitrary constant historical values: equal initial outputs v and a marker m!=v give unequal outputs if D differs. This characterizes pointwise contraction in this additive representation, not all possible kernels or representation uniqueness. |

**52 proof details:** take support in {±a}^r for a legal nonzero BF16 a and q_i=2^i for i=0,...,r-1. Signed powers of two give distinct integer sums (difference divided by two is a sum of distinct binary digits with coefficients -1,0,1; highest power dominates lower ones). q_i legal through i=127. Scores remain distinct algebraic numbers under either unscaled or sqrt(128)-scaled exact arithmetic. For rational/dyadic population and value sums, equality of denominators or numerators is a linear relation among exponentials of distinct algebraic numbers; Lindemann–Weierstrass forces each coefficient zero. Use two distinct marker values at the same legal key to recover D,N exactly. No numerical stability is promised; decoding could be extremely ill-conditioned. This does not prove one fixed legal direction for arbitrary BF16 support.

## VI. Verification and limitations

- `B3_3_group_tests.py` and JSON: CPU smoke tests, scalar BF16 toy classes (initial float32-based toy rounding), analytic gap samples, count, overflow, cube enumeration, rational horizon, hash collisions, linear advice, tensor batch, reduced sumsets and projections.
- `B3_3_exact_toy.py` and JSON: independent 90-digit restricted R2 toy check with exact symbolic tie detection; exact rational horizon witnesses. Non-tie numerical evaluations are not formal interval certificates. Results agree with the initial smoke tests.
- `B3_3_sumset_and_order.py` and JSON: exact two-sum algorithm and exhaustive reduced-format cross-checks; order witness tests for all three-leaf trees and permutations.
- No 128K/524K/1M end-to-end arrays tested: the 08 bounds are analytic and counts are evaluated at those lengths; cube widths follow exact formulas. No extrapolation of toy R2 collisions or horizons to full domain.
- No full current manuscript text or implementation reviewed in this turn. Compare Section I to exact R3 reference and check whether 04/50/52 or other results already appear in manuscript. Check all priority claims against full related work before publication. The earlier audit classified novelty as potential; these calculations do not independently establish priority.
- Suggested main-text theorem candidates after verification: **08, 22+24, 50 (n=2), 55 (with 09), 04 (T=1)**. Others are restricted propositions, related-work methods, or future-work problems, rather than established full-domain breakthroughs.
