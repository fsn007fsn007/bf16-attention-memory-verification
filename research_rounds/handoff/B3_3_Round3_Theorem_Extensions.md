# B3.3 — Round 3: finite-alphabet sumsets, shorter mirror suffixes, and stronger FP32 lower bounds

9 December 2026 · English research handoff

This report extends the original 56-arm handoff, Round 1, Round 2, and manuscript V0.1.4. All results below use the manuscript's finite numerical BF16 alphabet with signed zeros identified. The results are internally derived mathematical/computer-assisted proof candidates, not independently peer reviewed. This round is focused on arms 08, 29–35, 50, and certification of the previous arm-01 address shell. It does not claim to solve all 56 targets, to reach 99% for R2(1), or to combine order entropy with the full R3-ref bound.

## 1. Arm 50: exact cardinalities of ALL n-fold BF16 sumsets

### 1.1 Statement

Let δ=2^-133. In integer units δ, put

- A = F/δ, where F is the finite numerical BF16 alphabet;
- p=8, B=261;
- M=255·2^253, the largest member of A;
- nA = {a_1+...+a_n : a_i ∈ A}, with repetitions allowed.

The set A consists of 0 and the integers ±m·2^t with t≥0, m positive odd, m<2^p, and m·2^t<2^B. This description is unique after factoring out powers of two. Multiplication by δ is a bijection, hence |nF|=|nA|.

The exact answer for every positive integer n is the following finite table plus a linear formula:

- 1≤n≤28: use the exact integer counts in `B3_3_sumset_interval_results.json` (also included in the appendix below).
- n≥29:

```
|nF| = 2nM + 1 − 2h,
M = 255·2^253,
h = 94337018207344070773941251871651506233767859892719384102282950928143758375876225.
```

Equivalently, the slope and intercept in decimal integer units are

```
slope     = 7381745688878907458252650294303854125645961522434585957515420980504462014545920
intercept = −188674036414688141547882503743303012467535719785438768204565901856287516751752449
```

The onset n=29 is minimal for this eventual linear formula, since the count at n=28 is not equal to it. The optimal fixed-length representation width of an arbitrary exact sum is `( |nF| − 1 ).bit_length()` bits. This is the width of the sum, not of the original summands; it does not retain the original n values. For n=2^17,2^19,2^20, the exact widths are 279,281,282 bits respectively. The formula is valid for arbitrary n, not only powers of two.

### 1.2 Exact carry-set automaton and finite certificates

The following algorithm generalizes to any p,B with 1≤p≤B and any n≥1. It counts distinct integers, not representations. For each binary output prefix of length t (least significant bits first), store a vector of sets `(C_0,...,C_n)`. Here C_k contains precisely the integer carries c realizable using at most k nonzero signed mantissas that begin below position t and whose partial sum equals `prefix + 2^t c`. Initially C_k={0} for all k.

At position t, the permitted positive odd mantissas are at most `D_t=2^min(p,max(0,B−t))−1`. For t≥B, D_t=0 and no new mantissa can begin. When D_t>0, m new signed odd mantissas have a possible combined mantissa s in the exact arithmetic progression `−mD_t,−mD_t+2,...,mD_t` (m=0 means s=0). Given the next output bit b∈{0,1}, update every budget:

```
C'_k = union over 0≤m≤k { (c+s−b)/2 : c∈C_{k−m}, s∈[-mD_t,mD_t] step 2, c+s≡b mod 2 }.
```

If D_t=0, only m=0 is allowed. For a source carry interval [l,u], restrict l,u to the parity b−m, then the image is the exact integer interval `[(l−mD_t−b)/2,(u+mD_t−b)/2]`. The sum of two integer intervals is an interval, so merging overlapping/adjacent intervals loses no information. The optimized transition uses an equivalent recurrence: the m=0 and m=1 terms, together with dilation by the integer interval [−D_t,D_t] of C'_{k−2} when k≥2 and D_t>0. Indeed, removing two odd signed mantissas from the m≥2 case leaves m−2 such mantissas and contributes any even integer in [−2D_t,2D_t], i.e. an additive carry in [−D_t,D_t]. This is a linear-in-n transition in the number of carry intervals; no general polynomial complexity claim is made about the number of distinct determinized states.

Set `L=B+ceil(log2 n)`. Every nonnegative element of nA is less than 2^L. Iterate t=0,...,L−1, grouping equal state vectors and accumulating their numbers of distinct prefixes. Both b=0 and b=1 branches are counted even if their state vectors coincide. After L bits, a prefix is accepted iff 0∈C_n: the exact sum equals that nonnegative integer with at most n terms. Zero can pad to exactly n. The symmetric alphabet implies |nA|=2·(# accepted prefixes)−1. Induction on t proves completeness and soundness. Determinization and prefix multiplicities ensure that different representations of one integer never create duplicate counts.

The main script checks 60 small-format (p,B,n) cases against brute force and an independently written carry-to-minimum-cost automaton. The direct interval transition (summing over all m) separately agrees with the optimized recurrence for full BF16 at n=28,29,32. Earlier n=1,2,3,4 outputs also agree with the original minimum-cost carry implementation. All arithmetic used to compute cardinalities is integer arithmetic. The included JSON contains all n=1,...,32 and further checks at 40,48,56,65. The n=65 calculation had at most 13,869 distinct states in a layer. A single interval per budget was observed in these runs; the algorithm does not rely on that empirical property.

### 1.3 Proof of the exact eventual law and its starting point

Define the nonnegative deficit set D=M−A. It contains 0. Let g=2^253, so M=255g. The small members of D are exactly 0,g,2g,...,127g; every other member is greater than 127g. This follows from the largest positive BF16 binade. We first prove a finite fringe stabilization bound and then certify its earlier onset by exact computation.

**Central interval.** Every integer r in [0,M) is a sum of at most 33 legal nonnegative members of A: partition its at most 261 binary digits into blocks of at most 8 bits, and interpret each block shifted to its original position as a floating-alphabet member. Each nonzero block has at most 8 significant bits and magnitude ≤r<M. Thus for n≥33, any integer x∈[0,(n−32)M) can be written `x=qM+r` with q≤n−33, and represented with at most q+33≤n terms. The endpoint (n−32)M is also representable. At n=32 the degenerate central interval {0} is automatic. By symmetry, nA contains every integer in [−(n−32)M,(n−32)M] for n≥32.

**Finite fringe.** For positive x∈[1,nM], its deficit d=nM−x lies in [0,nM). The identity x∈nA iff d∈nD follows by replacing each summand a by M−a. For n≥32, all holes on the positive half therefore lie at fixed deficits d∈[0,32M). Consider any d in this range representable by an arbitrary finite sum of members of D. Remove zero terms. Suppose there are q large deficits, each >127g, and the sum of the remaining small deficits is s. Because s is a nonnegative multiple of g, the small deficits can be replaced by at most ceil(s/(127g)) members of D. The total number of terms after replacement is at most `ceil(d/(127g))≤65`, since `32·255/127<65`. Therefore every representable deficit in the fixed fringe already belongs to 65D. Conversely 65D consists only of representable deficits. Padding with zeros proves the fringe is constant for all n≥65.

**Exact earlier onset.** The exact automaton computations at n=32 and n=65 give the identical number h of missing positive integers, using `h_n=(2nM+1−|nA|)/2`. For n≥32, these missing integers correspond exactly to missing deficits in the fixed finite range [0,32M), and nD is nested as n increases because 0∈D. Consequently the hole count is nonincreasing on n≥32. Equality at 32 and 65 proves equality throughout [32,65], and the finite-fringe argument extends equality to all n≥65. Separately the exact computed counts at n=29,30,31 satisfy the same linear formula, whereas n=28 does not. This proves the stated onset and completes the all-n cardinality theorem (computer-assisted).

**Priority and relevance.** Eventual polynomial growth / stable fringes of iterated integer sumsets are established in additive number theory. Do NOT claim those general facts as new. The prospective contribution is the exact count for this specific floating-point alphabet at every n, the small exact stabilization threshold 29, the explicit constant, and the carry-set counting algorithm used to obtain and certify them. Initial related-work searches found classical results, not an exact match for this BF16 table/threshold; exhaustive priority verification is unfinished. Relevant sources: Nathanson's higher-sumset structure theorem; Granville & Walker, *A tight structure theorem for sumsets* (arXiv:2006.01041); Granville, Shakan & Walker, *Effective results on the size and structure of sumsets* (arXiv:2105.09181); Granville, Smith & Walker, *Improved stability for the size and structure of sumsets* (arXiv:2406.03275); *Analysis of carries in signed digit expansions* (https://pmc.ncbi.nlm.nih.gov/articles/PMC7175708/). Their general machinery is prior work; the BF16 computation and specialized bound require their own comparison.

This directly addresses the manuscript's explicit |nF| open question. It also permits evaluating the per-key exact signature alphabet sizes for repeated keys, e.g. in the existing R1 counting generating function. It is not a claim of new general compression for production KV caches, nor does it change the previously certified R1 integer optimum at T=2^20 by itself.

## 2. Arms 29–35: improved full-recovery mirror horizon

### Theorem candidate

For the exact-arithmetic-before-rounding R2 contract, full continuation equivalence coincides with R1 for every integer horizon

`H ≥ 3T − ceil(T/20)`.

This strictly improves the previous sufficient horizon H≥3T. It does not establish a necessary horizon or prove the 2T or T targets. The proof works for arbitrary finite nonempty dictionaries shared by the contracts, arbitrary positive score scale, arbitrary repeated or distinct keys, any value dimension ≥1, and finite BF16 inputs.

### Proof

If the exact numerator and denominator signatures agree on all dictionary queries, they remain equal under every common suffix. Conversely assume at some query q and coordinate j that at least one of the numerator P=P_j or denominator D differs between histories A and B. Write their difference in residuals at midpoint z as `Δ(z)=(P_B−P_A)−z(D_B−D_A)`. It is a nonzero affine function. We will choose a midpoint z and a common legal suffix so history A lands exactly on z, and history B is strictly on the opposite side from the endpoint selected by BF16 ties-to-even.

Partition the scalar BF16 alphabet into the following 20 buckets (use exponent e=floor(log2 |v|) for nonzero values; zero is in the first bucket):

- First bucket: all signs, all e≤−119, and zero. Its reference exponent p=−125.
- Seventeen middle buckets: p=−111,−97,...,113, covering all signs with p−7≤e≤p+6.
- Two final buckets: e=120,...,127, one for each sign, with reference p=121.

At each bucket take four consecutive midpoints between normal BF16 numbers of magnitude `(128+f)·2^(p−7)` and `(129+f)·2^(p−7)`, for f=0,1,2,3. The first 18 buckets use positive midpoints; the two last use their respective signs. Call the endpoints a,b and midpoint z=(a+b)/2. Both doubled endpoints 2a,2b are finite BF16. For EVERY v in the bucket and EVERY one of these four midpoints, `3z−v` is a sum of at most two finite BF16 numbers, w_1+w_2.

This last assertion is a finite, exact-integer certificate: `B3_3_round3_verify.py` enumerates all 65,279 numerical BF16 values and their four bucket-specific midpoints, in integer units δ. The partition check covers each value exactly once. For x=3z−v in these units, set s=sign(x), u=|x|, shift=max(0,bit_length(u)−8), a'=floor(u/2^shift)·2^shift, b'=u−a'. The script verifies for each of 261,116 cases that both signed components are legal members of A (magnitude ≤M and at most 8 significant bits after removing trailing zero bits), their sum is x, and that the midpoint/doubled endpoints are legal as needed. There is no floating-point approximation or random sampling. For an analytic explanation, in the interior buckets |3z−v|≤M and its bit span relative to the smaller input quantum is at most 16, so two 8-bit blocks suffice. The finite checks also cover subnormal, near-top, and negative cases.

Among history A's T coordinate-j values some bucket contains at least ceil(T/20). At its four consecutive midpoints the sign of Δ(z) changes at most once, with at most one zero. Hence at least two adjacent midpoints have the same nonzero sign of Δ(z). Their ties-to-even choices alternate lower/upper endpoints, so choose one of those two with tie resolution on the side opposite to the sign of Δ(z).

For each original pair (k,v) in history A, append records at the same key k:

- If its coordinate-j value belongs to the selected bucket, append two values with coordinate-j entries w_1,w_2 summing to 3z−v_j. After the append this original row and its two copies have coordinate-j mean z.
- Otherwise append three records with coordinate-j values −v_j,2a,2b. The original row plus its three copies again have coordinate-j mean z.

Other appended value coordinates may be zero. Per original row the score is common to all its copies, and the adjusted numerator contribution equals z times the adjusted denominator contribution. Summing gives history A's exact output z, independent of score scale and multiplicity. The common suffix adds the same amount to P−zD in both histories; the new residual of B is exactly Δ(z), which has the chosen nonzero sign. Rounding therefore produces different outputs. The suffix length is ≤3T−ceil(T/20), proving the result.

| T | Previous sufficient H | New sufficient H | Saved appends |
|---:|---:|---:|---:|
| 131072 | 393216 | 386662 | 6554 |
| 524288 | 1572864 | 1546649 | 26215 |
| 1048576 | 3145728 | 3093299 | 52429 |

The proof is a deterministic pairwise separation, not a per-query randomized decoding theorem. It relies on exact real internal arithmetic and exact placement on a midpoint; do not extend to FP32 R3-ref. General smaller horizons remain open.

## 3. Arm 08: 234-band R3-ref and concentration-enhanced cardinality

### 3.1 Alphabet and canonical restriction

For unscaled R3-ref with the manuscript's Definition 6.1, take c=14 and p=−106,...,127, f=0,...,127, yielding E=234 bands and L=128E=29,952 positive key levels. Use `a(p,f)=(128+f)2^(p−7)` and `s(p,f)=−(255−f)2^(14−p)`. Both are finite BF16. The concave potential with derivative −s has integer level coordinates in units 32 given by `U=97793(p+106)+2f(510−f)`, up to an additive constant. Use a constant-total-U shell of 128-dimensional keys. Self-minus-cross score equals the sum of nonnegative oriented tangent gaps, or equivalently the negative score magnitudes satisfy C−S equal to that sum.

At c=14 the oriented tangent gap across adjacent in-band levels is 64; across a binade boundary it is 32. Across two or more consecutive levels it is at least 128 (use the additive adjacent gaps plus positive cross terms; at a boundary/in-band pair the cross term is at least 64). This is cross-checked by the exact local divergence script. Distinct same-shell keys must differ in at least two coordinates. A total positive gap less than 104 could therefore only consist of:

- two boundary transitions (64), or
- one boundary and one in-band transition (96), or
- three boundary transitions (96).

The latter two are impossible: an in-band U increment is even, while a boundary increment is 511, odd, so the total signed U difference would be odd and could not vanish. The first case requires opposite boundary transitions because the signed increments must cancel.

Pair each `(p,127)` with `(p+1,0)` for p=−106,...,126. These P=233 disjoint boundary pairs have identical identifiers for their two endpoints. Classify a vector by its unpaired entries and the boundary pair identifier at each paired position. Given m paired positions, keep exactly one orientation pattern for each count k=0,...,m of upper endpoints: e.g. upper endpoints occupy the first k paired positions in coordinate order. Since the U increment across each pair is identical (511), all patterns with the same k have the same U. A forbidden opposite swap would keep the identifiers and k unchanged; canonical selection removes such collisions. Thus every two distinct canonical vectors of the same shell have exact gap ≥104. The exact number of canonical vectors across all shells is

```
N_can = sum_m binom(128,m) P^m (L−2P)^(128−m) (m+1)
      = (L−P)^128 + 128P(L−P)^127.
```

This retains about 73.7339% of the raw positive alphabet vectors, before selecting a shell. This is not a statement about real trained model activations.

### 3.2 FP32 robustness

All exact self-score products are negative integer multiples of 128; their total magnitude satisfies S≤600,834,048. Every self-score partial sum is exactly representable in FP32 because its coefficient in units 128 is below 2^24. For a cross-score of magnitude C, if all coordinate exponent offsets have magnitude ≤1 and C<2^30, every product and partial sum is an exactly representable multiple of 64. Hence the exact positive gap ≥104 is actually ≥128 in this branch. Under all allowed product/reduction orders, the computed cross score is separated by at least 128.

If any exponent offset has magnitude ≥2, the corresponding tangent gap contains the full intermediate band and is at least `127²·64=1,032,256` in either orientation. Otherwise the remaining branch C≥2^30 has a still larger gap. If any negative product or same-sign partial sum overflows, the result is −∞ and remains −∞. Otherwise the ordinary same-sign FP32 lower error estimate is `C_hat≥(1−γ_128)C−η`, `γ_128=128·2^-24/(1−128·2^-24)`, with absolute η<2^-142 covering subnormal product errors. Substitution of S≤600,834,048 and the above lower bounds shows `C_hat−S>128` in both branches. As in the Round 2 argument, monotone rounding of score differences and correctly rounded FP32 exp yield loser weights exactly zero (since exp(−128)<2^-150). There is no positive infinity or conflicting sign on these probes, and a finite self winner exists when needed by the appended marker witness.

Using the one-/two-winner readout of Round 2 (select a present key with q(k) to retrieve arbitrary BF16 values; append a finite copy with opposite-sign marker to distinguish key-set membership), histories of T distinct shell keys and arbitrary BF16 values are pairwise R3-ref(1)-inequivalent. All score statements apply to the exact unscaled reference procedure, not scaled kernels, FTZ, approximate exponentials, or implementation-specific real-world attention.

### 3.3 Concentration instead of full-range pigeonhole

The previous proof divided the number of vectors by the full range of U. Here regard the 128 raw coordinates as iid uniformly sampled over all L levels, and let X be the sum of their U values. Its exact mean and variance are

```
mean = 128[97793(E−1)/2 + mean_f 2f(510−f)]
var  = 128[97793²(E²−1)/12 + var_f 2f(510−f)].
```

For E=234, mean=1,465,198,016 and var=16,757,040,983,087,584/3. By Chebyshev, at most `L^128·var/r²` raw vectors lie outside the interval |X−mean|≤r (a possibly conservative bound on the outside count). Canonical vectors inside the interval are therefore at least `N_can−L^128·var/r²`. Pigeonhole over the integer levels in the interval gives a shell with at least

```
C0 = ceil((N_can − L^128·var/r²)/(floor(mean+r)−ceil(mean−r)+1)).
```

Use r=150,752,684, giving 301,505,369 candidate levels. The exact rational shell count and all logarithmic ceilings are in `B3_3_round3_results.json`. The same concentration argument with no canonical restriction also improves the earlier 233-band alphabet (c=15), obtaining 95.28336% at 1M. The 234-band result is slightly stronger.

`B_R3-ref(1) ≥ ceil(log2 binom(C0,T)+128T log2(65279))`.

| T | Bits | Percentage of raw 4096T bits |
|---:|---:|---:|
| 131072 | 511,958,260 | 95.35965696% |
| 524288 | 2,046,784,491 | 95.31083009% |
| 1048576 | 4,092,520,415 | 95.28641624% |

At 1M, this gains 3,188,003 bits over the Round 2 233-band full-range bound and 203,442,349 bits over the V0.1.4 theorem. The numerical ceilings use interval-certified logarithms, with Robbins' factorial bounds and exact integer shell lower bound. The concentration estimate is classical; the candidate extension is its use with the 234-band canonical pruning in this reference arithmetic. No global priority claim is made.

## 4. Arm 01: certify previous exact three-coordinate address maximum within its specific potential family

The complete integer convolution of the 128 mantissa potential values and the three band indices gives the following maxima, over every shell of the positive reciprocal-potential alphabet used in Round 2:

| Bands E | Maximum shell size |
|---:|---:|
| 231 (unscaled) | 5,763,024 |
| 227 (standard scale) | 5,565,168 |

This includes possible carries between mantissa and exponent potential sums, not only the particular explicit shell selected earlier. Thus the earlier explicit construction already maximizes the shell size within this fixed 3-coordinate alphabet and scalar potential. This is not a global optimum over all possible address constructions. The R2(1) bound stays 4,247,075,517 bits (98.88493%, unscaled) at 1M. The target >99% remains open; a different construction is needed. No new joint order-entropy plus full-memory bound was obtained this round. The previous randomized extension still requires its own proof review.

## 5. Integration and limitations

- Replace the open |nF| question with Section 1's all-n computer-assisted theorem and exact table. This is the strongest new mathematical result of this round. Make the computational part explicit; it is not a closed formula derived without finite computation for small n.
- Replace/extend the old sufficient mirror horizon 3T by 3T−ceil(T/20), with the finite alphabet certificate. Keep any necessary-horizon lower bounds unchanged.
- Replace the prior R3-ref lower-bound construction by Section 3, conditional on exactly the original specified arithmetic and required query dictionary.
- Preserve the stronger Round 2 R2(1) results, cube distance/width plateau, and separate order-entropy and systematic-read theorems. Do not add order bits to the full-memory lower bound without a joint construction.
- The overall task is mathematical; no GPU, trained-model activation, or runtime benchmarks were performed. No claim that lower bounds describe normal trained-model key/score ranges. All novelty claims require further matching-result literature review and independent proof review. The original manuscript has not been modified.

## 6. Reproduction

All scripts run on CPU. Python dependencies: `numpy`, `mpmath` for the R3/mirror certificate; the sumset automata use only the standard library. The numerical evidence comprises full-BF16 integer carry calculations, exact rational local gap tests, exact-integer bucket tests, and interval-certified logarithms. The script `B3_3_round3_verify.py` reproduces Sections 2–4. The interval automaton and independent implementations reproduce Section 1; `B3_3_sumset_stability_check.py` checks the supplied full table, the onset certificate, and optionally reruns the cardinalities. See README for commands. No files rely on access to the manuscript at runtime.

### Appendix: exact counts for n=1,...,32

| n | Cardinality (exact) | Bits |
|---:|---:|---:|
| 1 | 65279 | 16 |
| 2 | 1991054079 | 31 |
| 3 | 37698007274239 | 46 |
| 4 | 496515485393031935 | 59 |
| 5 | 4831525947874739557119 | 73 |
| 6 | 36010931639538166548206335 | 85 |
| 7 | 210340621796137964418616333055 | 98 |
| 8 | 977120475109707676735346213982975 | 110 |
| 9 | 3643207565970133682813381463265055487 | 122 |
| 10 | 10957199520660882834376142140955258327807 | 134 |
| 11 | 26626003687538777163510559874951890607608575 | 145 |
| 12 | 52208655867620555664506504505318600759162770175 | 156 |
| 13 | 82272630539537229055468643030584346045458507174655 | 166 |
| 14 | 103488762354946286926577246629998185355643025005810431 | 177 |
| 15 | 102903032136207943469061375501177073440508713285786604287 | 187 |
| 16 | 79836339400350442570370747392586509158514932583052533371647 | 196 |
| 17 | 47519649937618211042601374735391855438057382463142428136510207 | 205 |
| 18 | 21235871377390369573100488884193008145156197383311635254040924927 | 214 |
| 19 | 6932002839792779565075958648485401262924038704102999432457469891327 | 223 |
| 20 | 1595921504126359580450015436825055034775570407663221142728376214426367 | 230 |
| 21 | 247714649392963551829341274875248724772339083078288689567768224065721087 | 238 |
| 22 | 24448923144796193473861819339175673375982238359515462232407666625671926527 | 244 |
| 23 | 1421161353589283818611987563920769054320713974017333765176008007766244659967 | 250 |
| 24 | 44020207604340688299146937763261961267986340596834538281541203835861251461887 | 255 |
| 25 | 642056074268291236432599761738910734221338479135805140859448898479549308015359 | 259 |
| 26 | 3935595317524149204257524581888975673133577118420081470503142955336631349220095 | 262 |
| 27 | 10639203751703409984009829410136218574384655760794810250990446930153790334374655 | 263 |
| 28 | 18014842880769093736647967005050324882654189033833473289191191008037736658834175 | 264 |
| 29 | 25396588562800174741444354791508757176197164365164224563381306578341881670079231 | 264 |
| 30 | 32778334251679082199697005085812611301843125887598810520896727558846343684625151 | 265 |
| 31 | 40160079940557989657949655380116465427489087410033396478412148539350805699171071 | 265 |
| 32 | 47541825629436897116202305674420319553135048932467982435927569519855267713716991 | 265 |
