# B3.3 — Round 6: exact third collision, second-threshold covering, and polynomial-selector order entropy

**Research handoff — 9 December 2026**

This round extends arms 22–24 and 11–55. Sources reopened: `B3_3_Attention_Memory_Research_Arms.md`, the grouped research report, and the Round 2 and Round 4 reports. All statements below are internally derived mathematical candidates for independent review. The bounded-query cube uses exact real attention and a real-valued approximate decoder, not the R2 BF16 output contract. The order constructions use the unscaled R3-ref contract of V0.1.4, not arbitrary production attention kernels. No trained model/GPU benchmark, or independent global-priority audit, was performed.

## 1. Cube setup and normalization

Public keys a*x, x in {−1,+1}^r, T=2^r. The score scale is 1/sqrt(128); legal BF16 queries satisfy ||q||_2 <= b sqrt(r), and zero suffix is allowed. Set rho=tanh(ab/sqrt(128)), P=rho^r, where b and a are legal and the equal-magnitude sign queries are available. For the benchmarks a=1, b=16. For nonnegative legal coordinate magnitudes u_i, put rho_i=tanh(a*u_i/sqrt(128)) and K_i=[[p_i,1−p_i],[1−p_i,p_i]], p_i=(1+rho_i)/2. W=Kronecker product K_i. Sign query outputs equal W times the historical value table. Multiplication by parity chi(x)=product x_i is denoted J. For scalar tables with spacing Delta>0, write f=(v−v')/Delta, g=Jf. The normalized distance is sup_q |Att_v(q)−Att_v'(q)|/Delta. The decoder tolerance corresponding to distance D is epsilon=Delta D/2. Thus all displayed threshold numbers are actual errors for Boolean values −1,+1 (Delta=2); scale accordingly for other alphabets. Common suffixes only contract differences since keys coincide, so all suprema are unchanged for any horizon H, including unbounded H.

Previous rounds proved D1=P and D2=max_{u legal, sum u_i^2<=b^2*r} [(1+rho_1)/2 * product_{i>1}rho_i]. Here we characterize all equality cases at D2, compute an exact covering number, and derive D3.

## 2. Exact equality classification at the second distance

Assume r>=2, rho>sqrt(e)−1, as in all benchmarks. For Boolean tables, g takes values −1,0,1. For multilevel tables, assume additionally rho>sqrt(e)/2 (also true in the benchmarks). The inverse row sum of the equal-magnitude W implies ||W f||_infty >= P ||g||_infty. Moreover D2/P <= sqrt(e)/rho <2 under the stronger condition: for the remaining r−1 coordinates apply concavity of log tanh and Cauchy–Schwarz, bound their product by tanh(ab sqrt(r/(r−1))/sqrt(128))^(r−1), and use tanh(cx)/tanh(x)<=c for c>=1. Consequently any integer difference at or below D2 has g in {−1,0,1}.

The maximizer defining D2 has all coordinates strictly positive. If a nonspecial magnitude were zero its expression would vanish. If the special magnitude were zero the expression would be at most (sqrt(e)/2) rho^(r−1), strictly less than the feasible equal-magnitude value (1+rho)rho^(r−1)/2 by hypothesis.

For a nonconstant nonzero g, choose an adjacent edge x,y differing in coordinate i, changing global sign if necessary so g(x)=1, g(y)<=0. Permute a maximizing magnitude tuple to make i special. Set P_u=product rho_i, h=J W f. The identity g=P_u^−1 W h follows from K_i J_i K_i J_i=rho_i I. With lambda=(1−rho_i)/(1+rho_i), the row difference W_x−lambda W_y is supported on the halfcube z_i=x_i, strictly positive there, and sums to 1−lambda. Thus

`1 <= g(x)−lambda*g(y) <= (1−lambda)||h||inf/P_u <= 1`

if the normalized distance is at most D2. Equality forces g(y)=0 and h=D2 throughout that halfcube. For every other pair x',y' along coordinate i in the same orientation, its row difference is supported on the same halfcube and has the same mass. Hence g(x')−lambda*g(y')=1. Because g is ternary and 0<lambda<1, the unique solution is (1,0). Therefore all differences at D2 are, up to global sign and coordinate reflection, f=chi*1[x_i=+1]. The D1 cases f=±chi are the only smaller nonzero differences. Conversely these halfcube differences attain D2 by the product formula. This strengthens the previous second-distance theorem by identifying **every** collision edge, not just the minimum distance.

## 3. Exact Boolean covering number at the second threshold

After reflecting levels on parity-negative positions, represent a Boolean table by a subset S of the T cube vertices. At tolerance D2 (Boolean ±1), two distinct tables may share a decoder state exactly when one is obtained from the other by toggling a wholly uniform halfcube, or they are the all-zero and all-one tables. A finite set of tables fits in a single state exactly when its diameter is at most 2epsilon in sup output metric: use the pointwise midpoint of the minimum and maximum of all outputs in the set, coordinatewise. Hence minimum state count is the clique-cover number of this graph.

For k>=1, define

`A_k = sum_{j=1}^r (-1)^(j+1) binom(r,j) 2^j binom(2^(r−j),k)`.

This counts nonempty k-subsets contained in at least one coordinate halfcube, by inclusion–exclusion (intersections of compatible literals only). Set M=sum_{k=1}^{T/4−1} A_k and Q=A_{T/4}. For r>=2 the exact scalar count is

`C2 = 2^T − (2 M + Q + 2)`.

Proof by components:

* Special component: the empty set, full set and 2r halfcubes. The halfcubes are independent; both endpoints can share one clique with a halfcube. Exactly 2r states, saving 2.
* Other edges join a small nonempty subset S (size <T/2) to a large set, whose complement C is small. Their union S disjoint-union C is a halfcube. A subset of size >T/4 lies in at most one halfcube. Thus for sizes unequal to T/4 on the two sides, components are stars (including single edges), with one center for every small subset of size <T/4 fitting a halfcube on either side of the bipartition. There are 2M such centers, saving one state per star.
* For sizes equal to T/4, any subset lying in two different halfcubes must be exactly their intersection (a quartercube). Non-quartercube vertices have degree one and form isolated edges. Quartercube vertices have degree two, and for a fixed pair of coordinate directions the graph is the bipartite double cover of a four-cycle (two disjoint four-cycles). All these components have perfect matchings. Their total saving is Q. All remaining vertices are isolated.

Every component has independence number equal to its minimum clique-cover number (stars, cycles, the special component and isolated vertices). This gives a matching lower packing bound. Thus for dv independent Boolean output coordinates the exact count is C2^dv: take products of the scalar covers for the upper bound and products of maximum independent sets for the lower. The integer bit width is ceil(dv log2 C2).

Exhaustive graph enumeration at T=4,8,16 (16,256,65536 vertices) gives exact scalar counts 10,214,64038, respectively. The implementation checks each component's structure as well as the count formula. This is a genuine additional point of the rate–distortion curve, not a universal result for arbitrary keys.

## 4. Exact third distance via ten two-dimensional patterns

Call a ternary array trivial if constant or equal to ± a coordinate halfcube indicator. If a global ternary g is nontrivial, at least one two-dimensional face has a nontrivial restriction. Proof: if every face is trivial and g is nonconstant, choose an edge with differing entries. The pair cannot be (1,−1) because it is in a face. Up to sign/orientation it is (1,0). Each face containing this edge must have the same pair on the parallel edge (the only permitted nonconstant face consistent with the differing pair). Propagate across all other coordinate directions, obtaining precisely a halfcube indicator, a contradiction. Exhaustive check over all 3^8 ternary arrays at r=3 confirms this characterization.

Let mathcal P be the 70 nontrivial ternary patterns on four corners (81 minus three constant and eight signed halfcube patterns). Axis flips, swap and global sign reduce these to exactly ten orbits. For each pattern p define

`F_r(p) = max_{u legal, sum u_i^2<=b^2*r} [ product_{i=3}^r rho_i * ||(K_1 tensor K_2) J_face p||inf ]`.

**The exact third distinct positive distance is D3 = min_{p in mathcal P} F_r(p)**, for Boolean tables. It also holds for any finite uniformly spaced multilevel alphabet under rho>sqrt(e)/2. There is no need to enumerate the 3^T global difference tables.

Proof of lower bound for arbitrary g: fix a nontrivial face and choose magnitudes with its two directions special. For h=J W J g, apply the stochastic matrix W_rest to the remaining coordinates of h. The identity W_rest J_rest W_rest J_rest=P_rest I gives, at the fixed face,

`(I_face tensor W_rest) h = P_rest (J_face W_face J_face tensor I_rest) g`.

The stochastic map cannot increase the sup norm, so ||h||inf >= P_rest ||W_face J_face p||inf. This identity is polynomial and remains valid with zero magnitudes. Maximize over all legal magnitudes and minimize over p to get the claimed lower bound. Conversely extend any pattern p constantly along the other r−2 coordinates in g, and use f=Jg. Its normalized attention distance is exactly F_r(p), by tensor factorization. It is the difference of two legal Boolean tables (use −1,+1 for opposite entries and equal entries for zero). For multilevel tables, the equal sign grid implies differences with ||g||inf>=2 have distance >=2P; the third candidate is below 2P by using g=x_1, whose distance is <=sqrt(e)rho^(r−1)<2P. Thus larger integer entries cannot introduce a closer third distance. Strict D3>D2 follows from the equality classification and finite set of patterns.

### Certified minimizing orbit at the three benchmark lengths

For a=1,b=16, alpha=1/sqrt(128), the minimizing orbit is **p=(1,1,1,0)**, up to sign and square symmetries, at r=17,19,20. This is not merely a numerical optimizer's choice. The attached interval certificate evaluates an explicit legal BF16 query tuple for each of the ten pattern orbits, giving directed lower bounds; it separately bounds the continuous maximum of the three-ones pattern from above using unit boxes in the two special magnitudes. Each component is bilinear in rho1,rho2, so its absolute maximum on a rectangle lies at a corner. The remaining r−2 coordinates are upper bounded by the continuous equal-magnitude allocation at the lower box corner's remaining energy. The certified upper bounds for the three-ones pattern are strictly below the certified lower bound for every other orbit.

| r | D3 certified lower | Three-ones certified continuous upper | Other-orbit certified lower | Continuous numerical estimate of D3 |
|---:|---:|---:|---:|---:|
|17|0.14553605|0.150686|0.154619|0.14558358|
|19|0.11489820|0.118970|0.122083|0.11491916|
|20|0.10207973|0.105708|0.108475|0.10210024|

The certified upper is deliberately coarse and covers the full continuum. The last column is a noncertified numerical optimization estimate, not an exact discrete optimum. The exact result is the finite optimization formula F_r(1,1,1,0) at these sizes. In explicit scalar terms its face factor is the maximum of absolute values of

`rho1*rho2−p1*p2`, `rho1*rho2+p1*(1−p2)`, `rho1*rho2+(1−p1)*p2`, `rho1*rho2−(1−p1)*(1−p2)`.

The exact scalar covering number remains C2 for all epsilon in [D2,D3) for Boolean ±1 (no new edges in this interval). At D3 new edges occur; the covering count at D3 and beyond remains open.

## 5. Multilevel width plateau through the second threshold

For L uniformly spaced BF16 levels, reflect indices on parity-negative positions. Below Delta*D3/2 the only possible nonzero table differences sharing a state are a unit shift on the full cube or on one coordinate halfcube, by Sections 2 and 4 (assume rho>sqrt(e)/2). An isolated vertex cannot share a state with any other table. A union bound shows that at least

`I_L = L^T − 2(L−1)^T − 4r [L(L−1)]^(T/2)`

scalar tables are isolated: full shifts require every entry to permit the appropriate unit shift; halfcube shifts require only the T/2 entries in the chosen halfcube to permit it. Hence the integer memory lies between ceil(dv log2 I_L) and ceil(dv T log2 L), whenever I_L>0. For all powers of two L from 2 through 256, T>=2^17 at the benchmark lengths and dv=128, both bounds equal **dv T log2 L**. Indeed the relative excluded fraction is <=2 exp(−T/L)+4r exp(−T/(2L)), which is far below 1/(2dv). Bernoulli's inequality gives (I_L/L^T)^dv>1/2, establishing the ceiling. Legal equally spaced alphabets exist, e.g. integers 0,...,L−1. For non-powers of two this is a near-full lower bound but not an automatic equality of the rounded-up bit count. This extends the full-bit plateau to multilevel values and strictly beyond the second threshold, under the stated public-key, real-decoder, bounded-query contract.

## 6. Polynomial selectors for order entropy (11–55)

We use a length-10 Reed–Solomon-style evaluation code over F_11: label each of 11^4=14641 records by a distinct degree-at-most-three polynomial; evaluate at 0,1,...,9. Use 110 key coordinates, one-hot per evaluation point, with hot value A=2^80 and zeros elsewhere. Two distinct polynomials agree at at most three points. For any target triple, the union of its symbols at each point selects exactly those three rows: any outsider agrees with the three polynomials in at most nine points in total and therefore has an excluded symbol. A query gives coefficient zero to every symbol in the target union, and −A to every other symbol. Any excluded row has a negative-overflow product −A^2, so its score is −infinity. There is no positive infinity. Seven group bits occupy 14 extra coordinates via the previous overflow scheme (key (A,2^−64) or reversed; query negative reversed). This supports 128 public blocks, more than needed for all three lengths. Total key dimension is 124, pad four zeros. Split T positions into groups of size 14641 plus the final residual group; all records have distinct local labels within groups. Queries to groups are independent, matching group score is −7*2^17.

### Weighted cancellation and binary labels

To make any designated member of the triple small without changing the other two, find an evaluation point where it differs from both (at least four such points). Set its one-hot symbol's query coefficient to −2^−75 instead of zero. Its score is reduced by exactly 32; other selected scores stay equal. Matching scores are exact integer sums, including the perturbation, for every score tree. BF16 inputs are legal. Weights of the other two are 1 and the small weight is exp32(−32) approximately 1.2664e−14. Let L=2^30. In a marker value coordinate where the two large rows have opposite signs, the three weighted terms are +L,−L,±s, with s=fl(L exp32(−32)) approximately 1.3598e−5. The denominator rounds to 2 under every binary tree, since the small weight is below half an FP32 ulp at 1. If the small leaf is root-isolated in the induced three-leaf numerator tree, cancellation occurs first and the output is ±s/2. Otherwise s is lost before cancellation and the output is zero. BF16 rounding preserves the distinction (visible positive residual 6.7949295e−6).

Use 14 marker value coordinates carrying the binary bits of the local label as ±L. Any pair of distinct labels differs in at least one sign. Thus for any triple every possible designated small leaf can be tested, choosing a coordinate where the remaining two have opposite signs. This reconstructs all rooted triples, hence the labeled induced tree in each block, assuming the same fixed binary numerator tree is used in the 14 marker coordinates. The rooted-triple reconstruction proof is as in Round 2: connect i,j if some k displays ij|k, obtaining the two root-child leaf sets, and recurse. Tree reconstruction from rooted triples is classical; the contribution here is the attention observation construction and quantitative order entropy.

For block size n, a fixed unlabeled tree shape has at most 2^(n−popcount(n)) automorphisms (a power of two dividing n!). Permute the n labeled records; the number of observable shapes is at least n!/2^(n−popcount(n)). All such histories have identical exact KV multiset, and therefore are R1-equivalent under every continuation. Multiply counts for independent blocks and take ceiling of log2.

### Single marker, no shared-tree assumption

In each group give floor(n/2) labels +L and ceil(n/2) labels −L in a single marker coordinate. Choose a fixed coloring of the positions in the induced numerator tree for that one coordinate: each cherry (a pair of sibling leaves) has one of each sign, then fill the remaining positions to achieve the required balanced counts. This is possible because cherries are disjoint. Every nontrivial subtree then contains both signs. Permute labels only among positions of their own color, keeping this condition.

Any mixed-sign triple has at least two choices of designated small leaf for which the other two have opposite signs. The two weighted-cancellation tests distinguish all three rooted triple outcomes. The mixed triples alone now reconstruct the whole labeled tree: at a given node, any nonsingleton child contains both signs, and opposite-sign pairs inside that child can be joined using a third leaf outside that child. The resulting graph is connected within that child via all opposite-sign pairs, and no edge crosses children. Recurse; one- and two-leaf subtrees are trivial. Thus a single coordinate suffices for the restricted permutations. The number is at least floor(n/2)! ceil(n/2)! / 2^(n−popcount(n)). No assumption about the trees of other value coordinates is needed; the tree of this one coordinate must be fixed across probes of the same length.

| T | Groups | 14-marker order bits | Single-marker order bits |
|---:|---:|---:|---:|
|131072|9|1,492,727|1,361,720|
|524288|36|5,971,216|5,447,189|
|1048576|72|11,943,385|10,895,330|

Compared with Round 2's 4,485,116-bit order-only bound, the first improves by 2.66x and the one-marker variant by 2.43x. All factorial ceilings use directed interval Robbins bounds. The script enumerates all 14641 codewords and all nonzero differences (linearity proves the pair agreement bound), checks 500 random target triples against all codewords and tests each of the three induced FP32 tree outcomes for either sign of the small term. These tests support, rather than replace, the algebraic proof. No claim is made that every permutation is distinguishable: tree symmetries are explicitly charged. The 14-marker and single-marker bounds are alternative constructions, not additive.

## 7. Improved joint content/order bound with one marker

This construction improves the Round 4 joint 90.9084% family to 93.4745%, though it remains below the independent 95.2864% general R3-ref lower bound from Round 3. It uses three group coordinates, two local-label coordinates, 123 independent key payload coordinates, 127 independent value coordinates and one marker. It does not require a common numerator tree across coordinates.

Use the 233-band reciprocal potential shell of Round 2, c=15, with 29824 scalar levels and integral potential values (in units 64) of range at most 233*97793. In dimension d choose a largest constant-potential shell; at least N_d=ceil(29824^d/(d*233*97793+1)) members exist. The 3D group shell has N_3>=388073, enough for all floor(T/3) groups and padding. Fix distinct public group addresses in this shell. Every row independently chooses a key payload from a largest 123D shell. The concatenated group and payload coordinates have constant potential, so all reciprocal score gaps are nonnegative and >=128 on distinct shell vectors (at least two scalar changes in a differing constant-potential shell). The score magnitudes and same-sign rounding bounds are those of Round 2 with 126 coordinates.

For each group use three local labels a=(0,4A), b=(A,A), c=(4A,0), with A=1024. Their content-isolating queries are respectively (−1,0),(−1,−1),(0,−1). Selected local score is highest by >=1024 and all terms nonpositive multiples of 1024. Combined self magnitude <=126*36672*256+2048<2^31; all self partial sums are exact multiples of 256. For a cross score with all reciprocal exponent offsets at most one and magnitude below 2^31, all partial sums are exact multiples of 128. Otherwise the Round 2 relative-error bound gamma_128 or the full intermediate-band gap 127^2*128 leaves a margin >128. A same-sign overflow is negative infinity and strengthens separation. Therefore exactly the selected key (or its appended equal copy) has weight one; all losing weights are zero. Use the group and local-label query with payload query zero to retrieve each value. Distinguish different payloads by adding the matching payload slope query and appending the exact target key with opposite-sign marker ±1 in a free value coordinate, as in Round 4. On the differing-payload history only the appended token survives; in the matching history the two winners tie. Other coordinates may overflow but the distinguishing free coordinate remains finite.

To recover order, use the group query, zero payload query, and local queries

* q_a=(−4/A,−12/A), local scores (−48,−16,−16);
* q_b=(16/A,16/A), local scores (64,32,64);
* q_c=(−12/A,−4/A), local scores (−16,−16,−48).

Every matching group score is exactly computed: group self terms are multiples of 256, local terms multiples of 4, absolute partial sums below 2^26. Nonmatching groups have group score gap >=128. If all exponent offsets <=1 and sum of absolute terms <2^26 the same exactness applies to the cross score. Otherwise a full intermediate band contributes gap >=127^2*128, or the cross magnitude is >=2^26−128; same-sign group products with local finite terms of total magnitude <=64 give absolute-error bound gamma_128(C+128)+eta with eta<2^−142. Since group self magnitude <=3*36672*256, the resulting gap still exceeds 128, measured against the largest matching score. No nonmatching local label can score above the largest local score in a matching group. Negative group overflow remains negative infinity (local terms finite). Thus exactly two large weights 1 and one small weight exp32(−32) remain in the selected group. Assign marker values +L,−L,+L to a,b,c. Test q_a and q_c; each yields a nonzero residual precisely when its designated leaf is root-isolated, recovering all three possible rooted triple outcomes in a single marker coordinate. The numerator tree on that coordinate is fixed and arbitrary, no cross-coordinate equality needed.

Fix a separate group address and content for padding. Put g=floor(T/3). Each group independently contains three arbitrary 123D payload shell keys, 127 arbitrary finite BF16 value coordinates per row, and one of three observable local orders. Content probes are independent of chosen order, and order probes independent of chosen content. Thus the joint family has at least `(3 N_123^3 65279^(381))^g` classes. This is a genuine simultaneous count, not addition of unrelated lower bounds.

| T | Joint bits | % raw |
|---:|---:|---:|
|131072|501,830,220|93.4731625|
|524288|2,007,343,850|93.4742321|
|1048576|4,014,699,185|93.4744995|

The ceilings are interval-certified. Relative to the Round 4 joint bound at 1M (3,904,486,300 bits) this gains 110,212,885 bits. The independent general R3-ref bound remains 95.2864%; do not replace it with the weaker joint family or sum the two. The construction establishes coexistence of content and order with reduced overhead, not optimality.

## 8. Remaining work and reproducibility

* Exact D3 finite numerical optimization is not fully evaluated: its minimizing orbit is proved at the benchmark parameters, but the legal-magnitude maximum has certified lower/upper bounds rather than an exact numeric value. Fourth distance, covering at D3, and arbitrary rate–distortion remain open. Extend the face-localization identity to higher-dimensional patterns if a useful finite forbidden-pattern characterization exists.
* Order entropy is a within-R1-class lower bound for the fixed reference arithmetic, not order reconstruction for all multisets or GPU kernels. The joint family is still below the best general FP32 bound. Eliminating its group/local address costs remains open.
* Novelty must be checked independently against noise-operator/metric-entropy results, classical rooted-tree reconstruction and coding theory. The selector is based on classical polynomial evaluation codes, not a claimed novel code. The new claims concern the specific attention observability reductions and exact finite covering/threshold results. No global priority is established.

Run in order: `python B3_3_round6_verify.py` (enumeration, numerical feasible queries, order count), `python B3_3_round6_cube_certificate.py` (directed interval certificates), `python B3_3_round6_joint_verify.py` (exact score bounds and joint count). Dependencies: Python 3, NumPy, SciPy, mpmath. Each writes its JSON in the same directory. All three ran successfully. At large T the counts are analytic; the tests do not simulate all full million-token histories. The original paper was not modified.
