# B3.3 — Round 4: beyond 99% in R2(1), randomized recovery, and joint content/order entropy

9 December 2026 · Research handoff for Fahad Alasmari

## Scope and status

This report continues Rounds 1–3 and the V0.1.4 manuscript. All bit widths refer to the finite numerical BF16 alphabet F (65,279 values, signed zeros identified), d_k=d_v=128, one head, raw width 4096T bits. Write δ=2^-133 and M=255·2^120. R2 means exact real arithmetic followed by one BF16 nearest-even rounding; R3-ref means the specified unscaled IEEE FP32 reference procedure in Definition 6.1. These are internally derived proof candidates, with exact finite enumeration and interval-certified numerical ceilings where stated. They are not independently peer reviewed or certified globally novel. No production attention kernel, trained-model activations, GPU, or latency is tested. The manuscript has not been modified.

## 1. Main result: variable-support signed address/payload separation

### 1.1 General construction

Choose h=3. An address is a three-element subset I of {1,...,128}, with an independent sign σ_i on each member. There are A=8 binom(128,3)=2,731,008 addresses. Use at most one row per address, and canonical order by address. Choose the signed magnitudes of a row's three hot coordinates from an allowed positive triple set K. Every other key coordinate is an arbitrary element of F of magnitude at most c, with c strictly smaller than every permitted hot magnitude. Thus the address is uniquely determined by the key, including its signs. The first value coordinate is in F excluding ±M; the remaining 127 coordinates are unrestricted.

The public dictionary includes q0, with entries σ_i on I and zero elsewhere, for every address. It also includes q_i for i∈I, obtained by changing σ_i to (129/128)σ_i, and q_j=q0+δe_j for j∉I. These are legal BF16 queries. The following proof applies to score scales α=1 and α=1/√128 (indeed α∈[1/16,1]). Assume every key of the selected address scores at least G higher than every key of any other address under all these queries, with scaled G≥512. This is verified below for both families. Note that the query depends only on the address and coordinate, not the stored magnitude.

### 1.2 Deterministic one-append injectivity

For either family, the relative weight of each background row compared with a selected-address winner is at most exp(-G). For T≤2^20, the perturbation in a coordinate of an isolated one- or two-winner mean caused by all background rows is at most E=2MT exp(-G)<2^-588. This follows by writing the total mean as a convex combination of the isolated mean and background mean, both in [-M,M]. The bound is much smaller than δ/2.

* Different address sets: choose an address present in one history and absent in the other, query q0, and append a legal key at that address with minimum q0 score over its permitted triple set. Its value has coordinate 1 equal to -1 if the present row's value is nonnegative, and +1 otherwise. In the absent history the appended marker is recovered. In the present history the original row has weight at least the appended weight; their isolated mean is at distance ≥1/2 from the marker, on the side toward the original value. The background cannot prevent distinction.
* Same addresses, differing values: q0 with no suffix recovers the row's entire BF16 value by isolation.
* Same addresses and values, differing keys: choose an address with different keys x,y. If q0·x≠q0·y use q0. Otherwise take a coordinate where x and y differ and use its q_i or q_j; the difference in scores is then nonzero, since the added query component is nonzero. Every unscaled difference is an integer multiple of δ². Relabel the histories High and Low by the scores, so d=α(q·x_H−q·x_L)≥αδ². Append the actual High key. Its first value w is chosen as follows. Let v be the common original value in that coordinate and B_H the weighted mean of the other historical rows in High. If B_H≥v take the finite predecessor of v; otherwise take the finite successor. Both exist. For T≥2 all background weights are strictly positive in exact real arithmetic. The isolated High mean is the midpoint b=(v+w)/2. The background moves it strictly to the v side, by less than δ/2, so High rounds to v. The isolated Low mean is on the w side by |v−w| tanh(d/2)/2 ≥ αδ³/8 (use monotonicity of tanh and tanh(z)≥z/2 for z≤1). This exceeds 2^-406. Background error E cannot move the mean across b or across the next midpoint beyond w: the isolated mean is between b and w and is at least δ/2 from that next midpoint. Hence Low rounds to w. This also covers arbitrarily large d, with no assumption of small score differences. If T=1 choose the tied history and adjacent marker so the tie chooses the required endpoint (the adjacent pair has exactly one even endpoint).

The witness can depend on the two histories. Consequently the family is pairwise R2(1)-inequivalent. For any permitted triple set of size K and cold alphabet size C,

B_R2(1) ≥ ceil[ log2 binom(A,T) + T(log2 K +125 log2 C + log2 65277 +127 log2 65279) ].

### 1.3 First explicit box (intermediate result)

In units u0=2^120, take hot magnitudes 191,...,255 (65 possibilities), cold magnitudes ≤60u0. The cold alphabet has 64,737 values; K=65^3. For a distinct address at least one of the three target coordinates is cold or has opposite hot sign. Thus the q0 cross score is ≤(2·255+60)u0, the self score ≥3·191u0. The +1/128 hot perturbation loses at most (255/128)u0 in the gap (the target perturbation is positive), leaving >u0. The cold perturbation loses at most 2Mδ<1/16. All scaled gaps are far above 512. The script checks all 832 endpoint/type/perturbation cases and 2,000 random exact integer key trials; interval arithmetic gives the following ceilings.

| T | Bits | % raw |
|---:|---:|---:|
| 131072 | 533321190 | 99.3388127536 |
| 524288 | 2132176904 | 99.2872241884 |
| 1048576 | 4263123804 | 99.2585859261 |

### 1.4 Stronger simplex (recommended theorem)

Use units u=2^112. Put m=M/u=65280, c/u=8256, and S=139259. Let the hot triple set consist of every ordered triple of positive BF16 magnitudes (in units u) with sum at least S, and each component at most m. Every component is >8256, since S>2m+8256. All permitted components are multiples of u. The cold alphabet contains exactly C=64,515 values. The permitted ordered hot triple count is K=2,306,624.

For q0, a selected-address key has score at least Su, whereas a different address has score ≤(2m+8256)u. For a hot-perturbed query q_i, the selected coordinate has magnitude at least (S−2m)u. The competitor's incremental score is at most mu/128. The gap is therefore at least

u[(S−2m−8256)+(S−3m)/128] = (123/128)u.

For q0 the gap is 443u; a cold perturbation decreases it by at most 2Mδ<1/16. All scaled gaps exceed 512. The general proof applies unchanged. A finite enumeration can use the positive BF16 magnitudes in upper nine normal bands, represented as integers in units u. Form the ordered pair-sum histogram; for each first magnitude x count pairs with sum≥S−x. An independent double loop over hot magnitudes with binary search for the third produces the same count. The verifier also enumerates the full BF16 alphabet to check the cold count. Selection of c,S was guided by a finite search within this particular sufficient gap construction; no global optimum over all geometries is claimed.

**Theorem candidate (deterministic):** for T≤2^20 and dictionary containing the above queries, in R2(1) at either scale,

B ≥ ceil(log2[ binom(2731008,T) (2306624·64515^125·65277·65279^127)^T ]).

| T | Bits | % raw |
|---:|---:|---:|
| 131072 | 533642416 | 99.3986457586 |
| 524288 | 2133461810 | 99.3470572866 |
| 1048576 | 4265693616 | 99.3184190243 |

The ceilings use 80-decimal interval arithmetic and Robbins bounds for all three factorials in the binomial coefficient. At 1M the gap to the R1 optimum 4,273,986,870 is 8,293,254 bits; the V0.1.4 lower bound was 4,216,680,341, so about 85.53% of that original gap is closed. This does not establish equality with R1 or the optimum of R2(1). The keys and exact real scores are extremely large; this theorem is not a bound for production FP32 scaled attention or typical model activations.

## 2. Randomized per-probe extension of the simplex

Use the same family and the manuscript's model: input-independent public randomness, history-dependent retained state of B bits, optional encoder and fresh decoder coins, and per-probe success ≥1−ε for every history and legal probe. Probes are allowed to depend on history or genuine side information in the information-theoretic proof, not on the coins. Assume 0≤ε≤1/4 and T≥2. Let L(T) be the unrounded log2 of the deterministic family cardinality.

A two-marker comparator: condition on the target address and true value v∈F\{±M}. For a query q selecting that address, choose an appended legal key at the same address whose score equals an attainable upper boundary s_* in a split of the possible target scores. Use two probes, with the same appended key and first-coordinate value respectively the predecessor and successor of v. If the target score is below s_* it differs by at least αδ², so both outputs round to their appended neighbor (by the midpoint and background bounds). If the target score is above s_* both round to v. At equality, at least one rounds to v: choose the predecessor if the historical background mean ≥v and the successor otherwise, as in Section 1.2. Therefore the rule 'at least one output equals v' decodes whether the target score is ≥s_* with error ≤2ε by a union bound over just these two calls. This requires neither knowledge of the other historical values nor a union bound over all bit probes.

* Address indicators: use q0, append a minimum-score key at the candidate address with markers +1 and −1 in separate probes. In absence both markers are returned; in presence at least one differs. This is a bit decoder of error ≤2ε. Subadditivity bounds address conditional entropy by A h2(2ε).
* Values given the true address set: a single q0 recovers each entire vector. Fano and subadditivity bound conditional entropy by T[h2(ε)+128ε log2 65279].
* Payload given true addresses and values: first encode the hot sum, then two ordered hot magnitudes given that sum; the third is determined. There are 376 feasible hot sums and no more than 382 choices per magnitude. Use a binary rank code (9+9+9 bits) with true preceding bits as side information, restricting each feasible list to the prefix interval. The q0 comparator reads a bit of the sum, and q_i comparators read each of the first two magnitudes once the sum is known, since the score is then αu(sum+m_i/128). At each threshold a legal hot triple with the required sum and upper boundary exists by definition of the feasible list; select one deterministically from this list, not from hidden suffix bits. Given the hot sum, each cold coordinate is compared using q_j=q0+δe_j, choosing an appended key with the same sum and cold coordinate at the upper rank boundary. The other cold coordinates can be zero. The score is α(u sum+δ x_j), strictly increasing. Each of the 125 cold rank codes uses at most 16 bits. Thus at most 2027 binary steps per row, each with error ≤2ε, suffice. Conditional entropy of payloads is ≤2027T h2(2ε) by the chain rule and binary Fano. A rank with only one feasible branch has zero entropy and needs no probe.

Consequently,

B ≥ ceil[L(T) − A h2(2ε) − T(h2(ε)+128ε log2 65279 +2027 h2(2ε))].

| T | Bits at ε=0.001 | % raw |
|---:|---:|---:|
| 131072 | 527785794 | 98.3077649027 |
| 524288 | 2110205849 | 98.2641172130 |
| 1048576 | 4219238538 | 98.2368024532 |

The exact feasible sum count was enumerated, and the ceilings are interval certified. This extends the deterministic construction rather than adding a random guarantee by mere pairwise distinguishability. The proof is a new application of standard Fano/random-access arguments, not a new information inequality. The two-marker use is a union bound for one bit only. It does not establish an optimal randomized memory rate.

## 3. Joint content/order entropy in R3-ref (separate result)

Assume Definition 6.1 of V0.1.4, and additionally a fixed binary numerator reduction tree common to the two marker value coordinates (sequential accumulation is a special case). The goal here is not to improve the 95.2864% general lower bound, but to exhibit one family in which both content and order contribute independently to observable states.

Partition T rows into g=floor(T/3) public triples of positions, with any residual positions fixed as padding at a different public group address. Every group has a distinct address encoded by four reciprocal exponent pairs (8 coordinates). Use p∈{-96,-88,...,96}, with key pair (2^p,2^-p), query pair (-2^(23-p),-2^(23+p)). All factors are legal BF16. There are 25^4=390,625 group addresses, enough for the benchmark lengths including padding. A matching group has score -4·2^24=-2^26. A nonmatching group has a nonpositive score and at least one product of magnitude ≥2^31. Local labels 0,1,2 are represented by one-hot keys 2^80 e_i in three more coordinates; the local query is zero on selected labels and -2^80 on excluded labels, giving -∞ for excluded rows. All other terms in the selected probes are nonpositive, so no opposing infinities occur. 

Use the remaining 117 key coordinates to choose an independent arbitrary key from the 233-band reciprocal constant-potential shell (Round 2, c=15). Its cardinality has the lower bound

N=ceil(29824^117 / (117·233·97793+1)).

For payload queries, the complete self magnitude S≤2^26+117·36672·256=1,165,508,608. Every self partial sum is exactly representable as a multiple of 256. With group/local match and close exponent offsets, cross partial sums below 2^31 are multiples of 128 and exact; shell distinctness implies a gap ≥128. With an exponent offset ≥2, the oriented gap is at least 127²·128, while the same-sign FP32 lower relative-error bound with γ_128=128/(2^24−128) (plus negligible absolute underflow error) leaves a gap >128. In the remaining case C≥2^31, or a wrong group, the same bound also leaves >128. Negative overflow only increases separation. Therefore loser weights are exactly zero after the specified exponential (or a score is -∞). The arithmetic follows the existing Round 2 shell proof, with the group constant included in S. The script checks all 625 reciprocal pair comparisons, score bounds as exact rationals, and the three marker tree signatures.

Values of each local row: reserve two coordinates, with marker pairs (1,L),(L,1),(-L,-L) for labels 0,1,2 respectively, L=2^30; the other 126 coordinates are arbitrary finite BF16 values. Permute all three KV records in each group independently.

Recover content: select a group and a local label, leaving payload query zero, to retrieve the row's value exactly. For different payload keys at that local label, select the slope query of one and append that exact key with an opposite-sign marker in any unrestricted value coordinate. In one history the historical key ties the append, whereas in the other history it gets weight zero; the marker distinguishes. The local label is present in both, but its payload differs. Other groups/labels are excluded. These probes have finite winners, use at most one append, and do not depend on row order. The two-winner sum cannot overflow in the distinguished marker coordinate because the marker is ±1 of opposite sign. Other coordinates need not be finite on this particular probe; R3-ref observes NaN/∞ as symbols, and the distinguished coordinate still separates.

Recover order: select the group and all its local labels, payload query zero. Exactly three weights are 1. Restrict the numerator tree to its three nonzero leaves. If the root-isolated leaf is label 0, the marker output pair is (BF16(1/3),0); if label 1, it is (0,BF16(1/3)); if label 2, (0,0). Indeed fl(±L+1)=±L, while fl(L−L)=0. Zero-weight leaves do not change the result. The denominator is exactly 3. Each possible isolated label is realizable by a permutation within the three fixed positions for any fixed binary tree shape. Distinct choices of order are independently recoverable for each group, with no append. This proves a factor of 3 for each group even when the content is held fixed. It is crucial that both marker coordinates share their induced tree.

The family consequently has at least (3 N^3 |F|^(3·126))^g pairwise R3-ref(1)-inequivalent members. This is a joint content/order lower bound, not the sum of separate bounds on unrelated families.

| T | Joint bits | % raw | log2 order factor |
|---:|---:|---:|---:|
| 131072 | 488053806 | 90.9071054310 | 69247.0117 |
| 524288 | 1952237565 | 90.9081457648 | 276991.2166 |
| 1048576 | 3904486300 | 90.9084058367 | 553984.0181 |

Do not add this order factor to the independent 95.2864% lower bound. The construction pays for group/local addresses and two value markers; the earlier order-only 100-record construction has more order entropy but cannot simply be combined with arbitrary content. This theorem does show explicitly that content and order can coexist and be charged without double counting. It does not establish a joint family exceeding the best R3-ref bound, or a theorem for different numerator trees per coordinate.

## 4. Related-work checks and remaining work

Primary baseline references: Haris–Onak, Compression Barriers in Autoregressive Transformers (COLT 2025), https://proceedings.mlr.press/v291/haris25a.html; He–Yu, Append-Observational Geometry and Nonlinear Widths of Softmax Attention States, https://arxiv.org/abs/2611.38381v2; He–Yu, Finite-Horizon Observability and Streaming Complexity of Softmax Attention, https://arxiv.org/abs/2612.10650. The variable-support signed address technique is a finite-alphabet packing and uses classical retrieval, combinatorial counting, and midpoint methods; the contribution candidate is the explicit 99.3184% bound and its exact-arithmetic witness. A targeted literature search also surfaced Attention under Bounded Key-Query Similarity: Space Complexity and Transformer Anisotropy (https://arxiv.org/abs/2610.35020) and Direct Access Attention (https://arxiv.org/abs/2611.38402). These are relevant to address retrieval and different score/geometry regimes, not proof of priority for this result. No comprehensive full-text comparison of all secondary sources was performed in this round.

Main remaining targets: close the last 8,293,254-bit R2 gap, exceed the 95.2864% R3 bound with a truly joint content/order construction, shorten the previous sufficient mirror horizon 3T−ceil(T/20), and independently audit the Round 3 all-n sumset certificate and all proof candidates. A brief interior-binade check of the previous greedy two-term mirror splitting did not extend its 14-binade coverage; no improved horizon is claimed. Round 3's results are not silently superseded.

## 5. Reproduction

Python 3, NumPy, mpmath. Run `python B3_3_round4_verify.py`, `python B3_3_round4_simplex_verify.py`, and `python B3_3_round4_joint_order.py`. Each writes its JSON result in the same directory. The first two independently check the finite alphabet and counting formulas; the simplex script computes hot triple counts in two ways and certifies the randomized expression. The joint-order script checks exact group/score inequalities and the FP32 marker signatures; its full-domain coverage depends on the analytical proof above, not an exhaustive simulation of all million-token histories. All three were executed successfully. The initial exploratory scripts are omitted from the package; the included verifiers contain the sufficient constructions. No runtime benchmark is claimed.
