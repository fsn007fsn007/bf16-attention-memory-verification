# B3.3 — Round 5: adaptive payload ceilings and the last R2(1) gap

Research handoff for independent proof audit and possible incorporation into V0.1.4. Continues Round 4, Sections 1–2. The new deterministic lower bound is 4,268,271,607 bits (99.3784425547% of raw) at T=2^20, closing 31.0854% of the gap that remained after Round 4. It is a proved-construction candidate with exact finite counting and directed-interval ceilings, not an independently reviewed result or a claim of priority. This round does not establish the optimum or equality of R1 and R2(1).

## 1. Contract and notation

F is the finite numerical BF16 alphabet, with signed zero identified; f=|F|=65279, delta=2^-133, M=255*2^120. Let d_k=d_v=128, 2<=T<=2^20. R2(1) observes the exact real softmax mean rounded once to nearest-even BF16, with a common suffix of zero or one legal KV pair. Scores use common scale alpha in [1/16,1], including unscaled and alpha=1/sqrt(128). The query dictionary must contain all the explicit queries below. No FP32 kernel is claimed to realize this contract. Raw storage is 4096T bits.

Write u=2^112 and m_max=M/u=65280. Let P be the 1,152 positive BF16 magnitudes in the upper nine normal exponent bands, in units u:

    P = {(128+j)*2^(p-119): 119<=p<=127, 0<=j<=127}.

The address is a signed three-element support I subset {1,...,128}, with signs sigma_i. There are A=8*binom(128,3)=2,731,008 addresses. Use at most one row per address, with rows in canonical order. The three positive hot magnitudes, in units u, are an ordered assignment of a sorted triple x>=y>=z in P.

## 2. Adaptive cold cap: general construction

For integers S,m>0, admit the hot triple if

    x+y+z >= S,
    c = S-m-x-y >= 1.

Every cold coordinate independently belongs to F_c={v in F: |v|<=c*u}. The hot coordinates are sigma_i times the assigned hot magnitudes times u. Since z>=S-x-y=c+m>c, the signed support is uniquely determined by each key. The cold cap may vary from row to row, rather than being fixed for the whole family.

For the value vector use any member of F^128 except vectors all of whose coordinates are in {-M,+M}. Thus the number of values per key is

    V = f^128 - 2^128.

This guarantees that at least one value coordinate admits both finite neighbors. This is a tiny further improvement over the Round 4 restriction on the first coordinate; it is not the main source of the gain.

Queries:

- q0 for address I has entries sigma_i on I and zero elsewhere.
- qi for i in I replaces sigma_i by (255/256)*sigma_i.
- qj for j outside I is q0+delta*e_j.

Every coordinate of every query is finite BF16. The perturbed hot coefficient is the BF16 predecessor of 1, not the successor. There is no dependence of these dictionary entries on unknown hot magnitudes or on the history.

### 2.1 Cross-address bound

Take any key of an address other than the query address. At most two of the three queried signed positions match that key's own signed hot positions. Each matching contribution, under q0 or qi, is at most the corresponding positive hot magnitude times u. Each nonmatching contribution is at most c*u: a cold coordinate has that absolute bound, and an opposite-sign hot coordinate contributes a nonpositive quantity. Since all three hot magnitudes exceed c, the largest possible sum of these three upper bounds is (x+y+c)*u=(S-m)*u. This holds regardless of the competitor's own hot sum and own cap. For qj, the extra coordinate contributes at most M*delta. Every matching q0 score is at least S*u. The qj matching score is at least S*u-M*delta. Consequently q0 and qj isolate their selected address in every history containing it, by a gap much greater than 512 after scaling.

This is the essential reason the adaptive cap works: the bound is on the sum of the TWO largest magnitudes and the cold cap of the COMPETING row, not on a global maximum M substituted for each hot coordinate.

### 2.2 Refined margin for deterministic separation

Set S=80384, m=ceil(S/512)+1=158. Unlike the conservative margin below, this does NOT guarantee that every qi isolates every matching row. It only guarantees isolation of a suitable higher-scoring row when one is needed in the pairwise witness.

If two different hot assignments at the same address have unequal hot sums, q0 distinguishes their scores. If they have the same sum s>=S, they differ in at least two positions. At some differing position i, the smaller of the two magnitudes is <=s/2: otherwise even the sum of two differing coordinates in either assignment would exceed s. Under qi, the row with that smaller magnitude has the larger score; its unscaled score is at least

    (s - s/512)*u >= (S-S/512)*u.

Every row of any other address scores at most (S-m)*u, by Section 2.1. Hence the higher-scoring row beats every background row in BOTH histories by at least (m-S/512)*u>u. It is not necessary for the lower-scoring target row to beat its own background: appending the higher-scoring key to both histories isolates the two-winner calculation from the background even in the lower-scoring history.

For equal hot tuples and different cold coordinates, use qj; the score difference is nonzero. All unscaled score differences under the legal queries are integer multiples of delta^2. In every case where a score comparison is needed, the higher-scoring key beats all rows of other addresses in both histories by a scaled gap >=512. For q0/qj the margins are even larger. The proof does not claim qi uniform isolation for the refined family, and the randomized extension does not use this weakened condition.

### 2.3 Pairwise injectivity in R2(1)

Write E=2MT exp(-512). With T<=2^20, M<2^128, this is less than 2^-588, much smaller than delta/2. When an isolated set of one or two winners has at least one score at least 512 above every other historical score, the exact weighted mean of the full history differs coordinatewise from the isolated mean by <=E. This follows by grouping the background into a convex combination of values in [-M,M]. A score gap of 512 is only a sufficient bound; the actual address gaps here are enormous.

**Different address sets.** Take an address present in one history and absent in the other. Query q0 and append the exact key of the present row, with marker -1 in one coordinate if that row's value there is nonnegative, +1 otherwise. Other appended coordinates may be zero. In the absent history the appended row wins by the address gap and its marker is recovered exactly. In the present history the two matching keys tie, and the isolated first-coordinate mean is at distance at least 1/2 from the marker. Even after background perturbation and BF16 rounding it cannot return that marker (nearest neighbor spacing at +/-1 is at most 1/128). Thus these histories separate.

**Same address sets, different values at some address.** Query its q0 with no append. Each row wins against all other addresses. Its entire stored BF16 value is recovered by the bound E<delta/2. Thus these histories separate, even if their keys also differ.

**Same address sets and values, different keys.** Choose an address with unequal keys and select q0, qi, or qj according to Section 2.2. Denote the higher and lower scores by s_H,s_L and the common value vector by v. Let d=s_H-s_L>=alpha*delta^2>0. Append the actual higher-scoring key. Choose a coordinate of v other than +/-M; denote its value by v0. Since T>=2, the higher history contains at least one other row and every exact exponential weight is strictly positive. Let bkg be the weighted average of those other historical values in the chosen coordinate. Choose appended value w as the finite predecessor of v0 if bkg>=v0, and its finite successor otherwise. All other appended coordinates may be zero.

The isolated higher-history mean is b=(v0+w)/2. The actual background pushes this midpoint STRICTLY to the v0 side, because bkg>=v0>b for the predecessor choice, or bkg<v0<b for the successor choice. It stays within E<delta/2 of b, so it rounds to v0. The isolated lower-history mean is

    b + (w-v0)/2 * tanh(d/2).

It is on the w side, at distance from b at least alpha*delta^3/8 >= 2^-406: use monotonicity of tanh and tanh(t)>=t/2 for 0<=t<=1 at t=alpha*delta^2/2. It is between b and w, at least delta/2 from the next rounding midpoint beyond w (if such a finite neighbor exists; beyond a finite extreme no output in [-M,M] can overflow). Background perturbation E cannot cross either boundary, so the lower-history mean rounds to w. The two observations differ. This proof uses exact exponentials and the presence of an actual positive-weight background; it does not transfer to FP32 and makes no claim for T=1.

These cases exhaust the family. All separation witnesses use zero or one common legal append. Consequently, the number of pairwise inequivalent histories is at least

    binom(A,T) * (K*V)^T,

where the exact payload cardinality per address is

    K = sum over ordered admissible hot triples of |F_c|^125.

Therefore B_R2(1) >= ceil(log2 binom(A,T)+T*log2(K*V)).

## 3. Exact finite counting and certified bit bounds

For fixed sorted x>=y, let n be the number of z in P with S-x-y<=z<=y. Include the pair only when c>=1 and n>0. All feasible z satisfy z>=m+c>=159, so restricting hot magnitudes to P omits no hot magnitudes satisfying these conditions. There are 3n-2 ordered permutations if x=y and 6n-3 if x>y. This counts each ordered triple once: z=y has fewer permutations, and all smaller z have the stated constant multiplicity. The cap depends only on x,y. Group the resulting multiplicities into a histogram h_C indexed by the exact BF16 cold alphabet cardinality C. Then K=sum_C h_C*C^125. The verifier also enumerates each feasible sorted triple individually with its permutation count, and computes C by binary search in the complete positive BF16 alphabet represented exactly in units delta. The two histograms agree.

For S=80384, m=158:

- Ordered hot triples: 18,679,755.
- Distinct cold alphabet sizes occurring: 352.
- Minimum and maximum cold alphabet cardinality: 62,481 and 64,927.
- Complete K and V, as decimal integers, and h_C are in `B3_3_round5_refined_results.json`.
- The three binomial logarithm ceilings are enclosed independently with 80-decimal interval arithmetic and Robbins factorial bounds. The exact integer K is used, not a floating estimate of the payload entropy.

| T | lower bound bits | % of raw |
|---:|---:|---:|
| 131072 | 533964665 | 99.4586693123 |
| 524288 | 2134750805 | 99.4070807938 |
| 1048576 | 4268271607 | 99.3784425547 |

At T=2^20, the previous Round 4 deterministic bound was 4,265,693,616 bits; the R1 optimum reported in V0.1.4 is 4,273,986,870 bits under its complete dictionary hypothesis. The new bound gains 2,577,991 bits, leaving a gap of 5,715,263 bits (0.1330688363 percentage points of raw, 5.4504995 bits per token). It closes 31.0854% of the Round 4 remaining gap and 90.0269% of the gap between the original V0.1.4 R2 bound and the R1 optimum. The gap is a gap between a lower bound and an upper bound, not evidence that the actual R2 optimum differs by that amount.

## 4. Conservative-margin variant and per-probe randomized lower bound

Use S=80000, m=256, and c>=128 (a simpler subfamily). All qi now have uniform isolation because a matching hot coordinate decreases its score by at most (M/u)/256=255 units, while other-address scores are at most (S-m)u. All q0 and qj likewise isolate. The proof in Section 2.3 applies, with no need for the refined margin argument. The count is 18,317,727 ordered hot triples, 355 cold alphabet sizes, and deterministic bounds 533961586, 2134738489, 4268246974 bits at the three lengths. The last is 99.3778690230% of raw.

In the manuscript's randomized model, let epsilon be the per-probe error probability, with input-independent public coins and optional private encoder/decoder coins. Use Round 4's two-marker threshold decoder with the true address and stored value as conditioning side information. Choose a coordinate with a nonextreme value, and two alternative appended neighbor markers. Given an attainable threshold score s_* for the selected address, append a legal key at that score. Uniform isolation holds for every actual target and appended key. If the historical score is strictly below s_*, both outputs round to their respective markers. If strictly above, both round to the stored value. If equal, at least one rounds to the stored value, by the background-sign argument in Section 2.3. Thus the rule 'at least one equals the stored value' decodes whether the historical score is >=s_*, with error at most 2epsilon by a union bound over just two probes. The appended key and queries are chosen using the known prefix/side information only, not unknown rank bits or coins.

Membership: for each address use q0 and append any key at the minimum attainable q0 score, with markers +/-1. An absent address returns both markers; for a present address its score is >= the appended score and at least one of the two results differs from its marker. Thus the membership bit has error <=2epsilon. Value recovery given true addresses uses q0 with no append, yielding error <=epsilon per full value vector.

Payload recovery given true addresses and values: encode hot sum by rank, then two assigned hot magnitudes conditioned on the sum; the third is determined. Enumerated feasible sums=860, feasible hot magnitudes=960. A rank code uses <=10 bits for each of the three quantities. Use q0 for sum comparisons, qi for magnitude comparisons with the rank order reversed (qi decreases with that magnitude at fixed sum). At each binary split of feasible ranks given the true prefix, choose the upper score boundary and a legal hot assignment realizing it. Next, the cap is known from the recovered hot tuple (true tuple used as conditioning). Each cold coordinate has <=16 rank bits. Use qj, with an appended key of the same hot sum and the target cold coordinate set to the attainable threshold. Hence at most 2030 binary threshold decoders per row, each with error <=2epsilon. Empty branches have zero entropy and need no probe.

Let L(T)=log2[binom(A,T)*(K*V)^T] for THIS conservative subfamily. Chain rule, conditional Fano and entropy subadditivity give, for 0<=epsilon<=1/4,

    B >= ceil[L(T) - A*h2(2epsilon)
                    - T*(h2(epsilon)+epsilon*log2(V)+2030*h2(2epsilon))].

This is not an extrapolation from pairwise injectivity; the explicit bit decoders are necessary. At epsilon=0.001 the interval-certified values are:

| T | bits | % raw |
|---:|---:|---:|
| 131072 | 528096779 | 98.3656903729 |
| 524288 | 2111449791 | 98.3220427763 |
| 1048576 | 4221726421 | 98.2947279932 |

Do not apply this randomized proof unchanged to the refined margin m=158, which does not guarantee uniform qi isolation. This is a separate valid construction. The randomized bound improves Round 4's 4,219,238,538 bits by 2,487,883 bits at 1M.

## 5. Explored alternatives and remaining gap

Several exploratory searches were conducted at T=2^20 before selecting the refined three-hot construction. The following are heuristic construction comparisons; their floating-point search scores are not interval-certified theorem statements and do not establish optimality over those geometries:

- Euclidean top-three threshold: choose query proportional to the hot tuple; bound other supports by their restricted Euclidean norm. Lower exploratory capacity than adaptive L1.
- Four-hot adaptive ceiling: same cap principle with three largest hot values. More addresses but higher payload entropy cost. Lower than three-hot.
- Mixed three/four signed supports with distinct score thresholds and mutual cross-address constraints: no improvement in the tested parameter grid.
- Mixed support sizes using affine thresholds based on total excess over a common cold level: Monte Carlo search indicated lower capacity; not a proof of impossibility.
- Unequal hot query coefficients, allowing separate addresses for different weight assignments: tested one strong or one weak coefficient, with a runner-up score constraint. Lower capacity in the explored grid.
- Partition of coordinates into a one-hot anchor group and a two-hot group, with separate cold caps: lower capacity after accounting for fewer addresses.

The attached exploratory scripts are deliberately not proof dependencies. They use finite grids and floating arithmetic (one uses Monte Carlo); no global search optimum is asserted.

A potentially stronger conceptual direction is to count histories whose keys each admit a private exposing query, rather than impose global mutual separation among all potential rows. This might permit much larger families, but a proof would have to handle different histories whose maxima tie or whose maximizing faces contain multiple keys, under finite BF16 query precision and one rounded append. No such full witness or stronger certified bound was obtained here. Another direction is a packing of thick radial shells with different query directions at the same signed support, avoiding the entropy loss of a single row per address. Neither direction is claimed solved.

## 6. Reproduction and audit checklist

Python 3, mpmath. Run from the package directory:

    python B3_3_round5_verify.py
    python B3_3_round5_refined_verify.py
    python B3_3_round5_randomized.py

All three were executed successfully. They regenerate exact integer cardinalities, histograms and interval-certified bit ceilings. The proofs in Sections 2–4 cover the pairwise or randomized observations; the scripts do not simulate all possible histories, exponentials of astronomical scores, or an actual production attention kernel. A reviewer should independently check the cross-address sign cases, the equal-sum choice of a differing coordinate, the treatment of the lower row when its own score is not isolated, midpoint direction with positive background, the complete alphabet count, and the Fano conditioning. Compare against V0.1.4 and Round 4 before merging. No new full-text literature search was conducted in Round 5; novelty and priority of the adaptive ceiling and margin refinement require independent checking. No changes have been made to the original paper.
