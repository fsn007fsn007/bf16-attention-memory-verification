# B3.3 — Round 7 (final research round)
## Essential-face hierarchy, fourth collision, full-bit plateau, and data-bearing single-coordinate order witnesses

**9 December 2026 — English handoff for independent mathematical review**

Basis: the original arms file and the complete Round 6 theorem report were reopened. The public-key cube model below is the exact-real attention / real-valued approximate-decoder contract of arms 22–24, not the exact BF16-output R2 contract. The order construction uses the specified unscaled R3-ref arithmetic (fixed binary reduction tree, correctly rounded FP32 exp, gradual underflow, final BF16 RN-even), allowing one common appended pair. None of these results is a production-GPU or trained-model benchmark. Do not add the order bits to an unrelated general KV lower bound.

## 1. General essential-face theorem (22–24)

Let public keys be a*x, x in {-1,1}^r, T=2^r, with scalar values from a finite uniformly spaced alphabet of spacing Delta. Query magnitudes u_i are legal BF16, nonnegative, with sum u_i^2 <= b^2 r; both signs of each magnitude are available. Set alpha=1/sqrt(128), rho_i=tanh(alpha*a*u_i), rho=tanh(alpha*a*b), P=rho^r. Let W_u be the Kronecker product of the stochastic matrices K_i with diagonal (1+rho_i)/2 and off-diagonal (1-rho_i)/2. J is multiplication by the parity character. Write f=(v-v')/Delta and g=J f. The normalized distance is

    D_r(g) = max_{u legal, energy bound} ||W_u J g||_infinity.

Common appended tokens cannot enlarge this distance, since the histories have identical historical denominators; the empty continuation attains the supremum. Thus every theorem holds for any common-continuation horizon. Decoder tolerance is Delta D/2. In particular D is actual absolute error for Boolean values {-1,+1}.

A coordinate is essential for g if at least one edge in that direction changes g. A face is fully essential if every free coordinate is essential in its restriction. Let A be a finite integer difference alphabet (for Boolean values, {-1,0,1}). For a fully essential k-dimensional pattern p in A^(2^k), define

    F_{r,k}(p) = max_{u legal, energy bound} [product_{i=k+1}^r rho_i * ||W_{u,face} J_face p||_infinity].

**Theorem 7.1 (essential-face minimum hierarchy).** For every 1<=k<=r,

    E_k(r) := min_{g in A^(2^r), g has at least k essential coordinates} D_r(g)
             = min_{p in A^(2^k), p fully essential} F_{r,k}(p).

Assume A is a valid difference alphabet (each entry is realizable independently as a table difference after parity reflection). This identity includes the entire legal norm ball, not just equal-magnitude sign queries. E_k is nondecreasing in k. Consequently, below E_k every colliding difference table depends on at most k-1 coordinates; all candidate distances and collision edges in that band can be enumerated by extending patterns of dimension at most k-1. This is a general finite reduction for the successive collision-distance bands. It is not a closed-form solution for all thresholds or all covering numbers.

Proof. (1) Every g with at least k essential coordinates has a fully essential k-face. Induct on k, starting from a changing edge. Suppose a fully essential (k-1)-face exists and no fully essential k-face exists. Extending along any remaining direction must yield two identical parallel restrictions, since otherwise the new coordinate is essential and the old k-1 coordinates remain essential in the extension. Propagate this equality along the remaining-coordinate cube. The function then depends only on the original k-1 coordinates, contradiction.

(2) Fix such a face. With h=J W_u J g, the identity W_rest J_rest W_rest J_rest = P_rest I implies

    (I_face tensor W_rest) h
       = P_rest (J_face W_face J_face tensor I_rest) g.

The left operator is stochastic, so its sup norm cannot exceed ||h||_infinity. At the chosen face this gives ||h||_infinity >= P_rest ||W_face J_face p||_infinity. The identity is polynomial and remains valid with zero rho_i. Maximize over legal magnitudes (permuting directions), then minimize over patterns. Conversely extend p constantly along the other coordinates in g; tensor factorization gives exactly F_{r,k}(p). All entries of the corresponding f=Jg are realizable differences. This proves equality. QED.

Independent exhaustive verification: all 6,561 ternary functions on the 3-cube and all 65,536 Boolean functions on the 4-cube satisfy the essential-face lemma, for every k. The proof, not these small enumerations, establishes the general result.

## 2. Fourth distinct positive distance at r=17,19,20

Benchmark a=1,b=16, alpha=1/sqrt(128). The Round 6 first, second, and third distance results apply. Here the 2D third-distance minimizer is p2=(1,1,1,0), and the fourth-distance minimizer is the 3D pattern p3=1-1[{000,111}] (six ones, two opposite zero vertices), up to global sign and cube symmetries.

**Theorem 7.2.** The fourth distinct positive normalized distance is exactly

    D4 = F_{r,3}(p3), r in {17,19,20}.

It applies also to any finite uniformly spaced multilevel alphabet with at least two levels. The result specifies an exact finite optimization over legal BF16 magnitudes; it does not claim the exact numerical optimizer or decimal value of D4.

Proof and certificate. At equal magnitudes W=P J W^(-1) J, equivalently W J W J=P I, and so D_r(g)>=P||g||_infinity. The certified fourth-distance upper bound is below 2P; all integer differences with an entry of magnitude >=2 are excluded. Constant ternary nonzero g gives D1. A 1-essential ternary g is either a signed halfcube indicator (D2) or has opposite nonzero signs, with equal-grid lower bound P/rho > 1.1256 P. Every 2-essential ternary pattern other than p2's orbit has normalized distance >1.1402 P at these parameters. For all g with >=3 essential variables Theorem 7.1 gives E_3. Enumerate all 3^8 patterns, retain the 6,342 fully essential patterns, and certify that the eight p3 orbit patterns attain the smallest finite optimization; all other patterns have lower bounds greater than p3's continuous upper bound. A constant extension attains F_{r,3}(p3). The 66 fully essential 2D patterns similarly have eight p2 orbit members, and all others are above D4. The certificate also separates p2's upper bound from p3's lower bound. Together with Round 6's D1<D2<D3, this proves the fourth distance and rules out any unlisted intermediate distance. It does not classify all global equality cases at D4, which may include extensions not captured by the minimum statement.

### Certificate table (ratios D/P; rounded outwards)

| r | p2 lower | p2 upper | p3 lower | p3 upper | other fully essential 3D lower |
|---:|---:|---:|---:|---:|---:|
|17|1.0858088|1.0889581|1.0906130|1.0926797|1.0948717|
|19|1.0859326|1.0891457|1.0907374|1.0928680|1.0949966|
|20|1.0859946|1.0892396|1.0907996|1.0929621|1.0950590|

| T | certified D4 enclosure (absolute error for +/-1 values; rounded outwards) |
|---:|---:|
|131072|[0.1458465, 0.1461229]|
|524288|[0.1151194, 0.1153443]|
|1048576|[0.1022762, 0.1024791]|

### Reproducible continuous upper bound (not just a finite BF16 query sample)

Put t0=(16.1875)^2, ell(t)=log tanh(alpha sqrt(t)), lambda=ell'(t0)=alpha/(sqrt(t0)*sinh(2 alpha sqrt(t0))). ell is concave because its positive derivative decreases. The product of the remaining r-k rhos is at most

    exp((r-k)ell(t0)+lambda*(256r-(r-k)t0-sum_special u_i^2)).

Normalize by P and write C times exp(-lambda sum u_i^2) times the face row polynomial. Here C<3, lambda<0.001, alpha<0.089, certified by interval arithmetic. On the continuous box [0,72]^k (covers the norm ball for r<=20), the face row polynomial F has |F|<=1, |partial_i F|<=alpha, |partial_ii F|<=2 alpha^2. Indeed each row of K is a probability vector, and the absolute row-sum derivatives are at most |rho'| and |rho''| respectively. Consequently the second partial derivative of the complete normalized objective G is bounded by

    |partial_ii G| <= C*(2lambda+4lambda/e+4alpha sqrt(lambda/(2e))+2alpha^2) < 0.08.

For mesh h=1/8, iterated one-dimensional linear interpolation bounds the supremum of |G| by the grid maximum plus k*0.08*h^2/8. This holds separately for every signed face row, and hence for their maximum absolute value. The p2 and p3 face sup norms are symmetric in the special magnitudes, so it suffices to enumerate nondecreasing tuples. For p2 with x,y the two rhos, evaluate the four absolute values xy-(1+x)(1+y)/4, xy+(1+x)(1-y)/4, xy+(1-x)(1+y)/4, xy-(1-x)(1-y)/4. For p3 with x,y,z the three rhos, evaluate (3xyz-x-y-z)/4, (3xyz-x+y+z)/4, (3xyz+x-y+z)/4, (3xyz+x+y-z)/4. These formulas follow from the 2D single-hole expansion and the 3D even-parity two-hole Fourier expansion. The script evaluates all 577 grid magnitudes in 50-digit interval arithmetic, then uses a C++ binary64 grid scan with a conservative 1e-9 additive padding to the unnormalized grid maximum. Each input's enclosing interval (including conversion) has width <1e-11 and all factors have magnitude <=1; the small polynomial products and sums have fewer than 50 operations, magnitudes <=16. Standard binary64 absolute error propagation gives error well below 1e-9 (even taking 1e-11 per initial factor). The interpolation error is added afterwards. The feasible-query lower bounds use exact rational energy checking, interval tanh factors, and 1e-8 downward padding for the small binary64 matrix contractions. Unlike a local optimization, these certificates prove an inequality on the whole continuous norm ball. Independent auditing of the implementation and of the conservative float-error budgets is recommended before publication.

## 3. Exact full-bit plateau through the third collision, strictly below D4 (24)

Reflect level indices at parity-negative vertices. For L equally spaced levels, and tolerance epsilon < Delta*D4/2, the preceding classification shows that every possible nonzero compatible scalar table difference is one of: signed unit shift on the full cube; signed shift on a halfcube; signed shift on a three-quartercube (the complement of a coordinate quartercube). No difference involving magnitude >=2 is possible. Counting isolated tables by a union bound gives

    I_L >= L^T - 2(L-1)^T - 4r [L(L-1)]^(T/2)
          - 8 binom(r,2) L^(T/4) (L-1)^(3T/4).

Each isolated table must have a different state from every other table. Products of isolated scalar tables across dv coordinates give a packing. Thus ceil(dv log2 I_L) <= B <= ceil(dv T log2 L). For L a power of two from 2 to 256, T>=2^17 at the three benchmarks, and dv=128, the lower ceiling equals dv T log2 L. Indeed the relative excluded fraction is at most 2 exp(-T/L)+4r exp(-T/(2L))+8 binom(r,2) exp(-3T/(4L)), which is less than 1/(2dv). Bernoulli's inequality gives a retained fraction greater than 1/2 after taking dv products. Therefore the exact integer memory width stays full even beyond the third collision until just below the fourth. This is a finite theorem, not an asymptotic estimate. No assertion about the exact covering number at D3 or D4 is made.

## 4. General bounded-factor collision structure and asymptotic full-bit plateau (22–24)

**Theorem 7.3.** Fix 0<rho<1 and c>=1. If an integer-valued difference g has D_r(g)<=cP, then g depends on at most

    S=floor(4 c^2 rho^2/(1-rho^2)),
    J(c,rho)=S*2^(2S-2) if S>=1, else 0

coordinates. In particular every collision within any fixed multiple of the first threshold is a bounded-dimensional pattern, with a bound independent of r. This bound is loose and often vacuous at the practical r=17..20 benchmarks; the finite fourth-threshold result is much sharper there.

Proof. At the equal-magnitude grid let W=K_rho^tensor r, h=J W J g, u=h/P. Then g=W u, ||u||_infinity<=c, from W J W J=P I. For a fixed vertex x, view W_x as a product measure mu_x on noisy vertices Z. The likelihood ratio of mu_{x^i} relative to mu_x depends on Z_i only. Let L_i=1-dmu_{x^i}/dmu_x. The L_i are centered, mutually orthogonal under mu_x and E L_i^2=4rho^2/(1-rho^2). Since g(x)-g(x^i)=E[u(Z)L_i(Z)], Bessel's inequality gives sum_i (g(x)-g(x^i))^2 <= 4c^2rho^2/(1-rho^2). Integer differences imply pointwise sensitivity at most S.

For each essential direction i, take the nonempty subset of the (r-1)-cube indexing changing i-edges. From any changing edge, translating it in direction j can destroy its changing status only if at least one of its endpoints changes along j. At most 2(S-1) translations can do so. The induced minimum degree is at least (r-1)-2(S-1), hence the subset has size at least 2^((r-1)-2(S-1)) (the elementary cube minimum-degree bound, following by induction on dimension, splitting a nonempty subset into the two coordinate halves; if both halves are occupied their internal degree loses at most one). Each relevant i therefore has uniform edge-change probability >=2^(-2(S-1)); summing these probabilities gives the average sensitivity, at most S. The stated junta bound follows. If S=0 the function is constant. QED.

Corollary (fixed relative distortion). For fixed rho,c,L,dv, let r increase in a family with the same rho and legal equal-magnitude sign queries (e.g. arbitrary key dimensions with fixed score scale and fixed a,b; this is not an assertion of r>128 for the fixed d=128 manuscript). Let j=min(r,J). Every near difference has alphabet contained in [-floor(c),floor(c)] by the sup norm bound, and is a j-junta. There are at most

    M_r = sum_{i=0}^j binom(r,i) (2 floor(c)+1)^(2^i)

such patterns. Each nonzero one is supported at >=T/2^j vertices. For a uniformly random reflected L-level scalar table, the probability that any nonzero compatible difference exists is at most

    eta_r = M_r (1-1/L)^(T/2^j).

For fixed c,rho,L this tends to zero exponentially in T=2^r, since J is fixed and M_r is polynomial in r. Product packings across fixed dv coordinates imply full integer width dv*T*log2 L for power-of-two L, eventually for every fixed c, at epsilon=c*Delta*P/2. This is a structural rate-distortion plateau, at error proportional to the exponentially shrinking first threshold. It is not a claim of a full-bit lower bound at a fixed nonvanishing absolute error as r grows. It also does not determine the entire covering curve or its finite threshold indices.

## 5. Order witnesses using only positive, data-bearing values (11–55)

Round 6's group-local selector is retained: polynomials of degree <=3 over F_11, evaluations at 0..9, one-hot per symbol (110 key coordinates), hot A=2^80. Up to 14,641 distinct local labels per group. Every outsider to a selected triple agrees at <=9 positions in total, hence has an excluded symbol with query -A and product -infinity. Each selected polynomial has >=4 private evaluation symbols relative to the two others, allowing three independent BF16 chunks of its score. Group labels use 7 bits in 14 coordinates. Change the small coordinate of the previous overflow addresses to b0=2^-80: key pairs (A,b0) or (b0,A), query negative reversed. A matching bit contributes -2, hence the matching group base is -14, exactly; a nonmatch gives a negative-overflow product and no positive infinities. Pad the remaining four key coordinates with zeros. Groups are public and distinct; the 128 possible group labels suffice.

**Theorem 7.4 (positive midpoint triple witness).** Each historical record's one marker coordinate may be ANY of the 128 legal BF16 values m/128, m=128..255, independently. For every triple of records in one group, and every designated leaf, there is a legal query and a common single appended KV pair such that the final BF16 marker output distinguishes whether the designated leaf is the root-isolated leaf of the induced numerator reduction tree on those three records. The numerator reduction tree for that one coordinate must be fixed across length-(T+1) probes. No shared tree across different value coordinates is needed, and no negative values or reserved sign codes are needed.

Proof. The appended anchor has the matching group key, zero local key, zero marker value. Its score is -14 and its weight is 1. On the selected historical triple choose one score perturbation x for the designated record, and two y's for the other records. All perturbations are negative integer multiples of 2^-18, encoded as at most three BF16 byte chunks using private symbols. For example integer magnitude n<2^24 is split into bytes d0,d1,d2 and query coefficients -d_j*2^(8j-98), so multiplication by A gives the three score terms -d_j*2^(8j-18). All are legal BF16 (including zero), all products exact, and the matching total score magnitude <64. All partial sums of the nonpositive matching terms are exact multiples of 2^-18 with fewer than 24 significant bits (including the boundary 2^24), for any binary tree. Subtract the exact maximum -14, obtaining x,y1,y2 exactly. Outsiders have score -infinity from group or local exclusion. Appended anchor contributes zero to the numerator.

For every m, a finite certificate supplies x_m in [-24,-20], such that N=fl32(exp32(x_m)*m/128) is exactly a BF16 midpoint whose lower neighbor has even mantissa. For every m and every other marker mantissa m', it supplies y_(m,m') such that S=fl32(exp32(y)*m'/128) lies strictly between 0.30 and 0.45 FP32 ulps of N. The actual certified range is [0.3749992847,0.3750007153] ulp. The three historical weights sum to less than 2^-26, so every deterministic binary denominator sum with anchor weight one returns exactly one (bound any positive partial subtree by the sum times its FP32 error factor). Every binary numerator tree pruned to the three selected terms gives one of the three rooted triple outcomes. If the small terms add first, their sum is strictly between 0.6 and 0.9 ulp (FP32 rounding cannot cross either decisive half-ulp threshold), so the final FP32 numerator is N+1 ulp. If N adds to either small term first, that term is rounded away, and the second is also rounded away, giving N. Division by one is exact. BF16 RN-even rounds N down and N+1 ulp up. Thus the two outcomes differ. This holds for any positive marker values in the certified binade, including equal values. QED.

Explicit representative: all three markers equal 1, x=-6281438*2^-18=-23.96178436279296875, N FP32 raw bits 0x2e2c8000; y=-10795972*2^-18=-41.1833648681640625, small numerator 0x21c0000b. BF16 result 0x2e2d if small pair first, otherwise 0x2e2c. The table contains all 128 designated marker and 128 small marker choices. Correct exp32 is certified by directed exp intervals lying strictly inside each proposed FP32 rounding cell. Every product is checked by exact rational inequalities in its FP32 rounding cell. These are 16,512 product checks and 767 distinct exponential-cell checks. Independent vectorized testing covers all 2,097,152 ordered triples of marker mantissas and all three addition-tree outcomes, with zero failures. The score-selector property was additionally checked for 500 randomly selected triples against all 14,641 codewords. The algebraic polynomial root bound proves it for all triples.

### Exact restricted order class count; arbitrary marker payload

For each fixed public group of n labels occupying predetermined positions, the induced unordered rooted binary tree at length T+1 has unlabeled shape tau (prune the anchor and all other groups). The three possible witnesses recover every rooted triple of distinct labels. All labeled rooted binary trees are uniquely determined by their rooted triples: join pairs that occur together against some third label, obtain root children, and recurse. Two labelings give the same rooted tree iff they are related by an automorphism of tau. Hence, within this restricted blockwise-permutation family and on these marker triple observations, the **exact** number of order classes is

    product_groups n! / |Aut(tau)|.

The automorphism count can be computed recursively: multiply child automorphism counts, and multiply by two exactly when the two unlabeled child shapes are isomorphic. It is a power of two dividing n!, so |Aut(tau)|<=2^(n-popcount(n)). For n>=2, every binary tree has a cherry, so |Aut(tau)|>=2. These give the following universal bounds on the restricted order-projection width (not an upper bound on unrestricted R3-ref observations):

| T | groups | one-coordinate order lower bits | restricted order upper bits | marker content + order lower bits |
|---:|---:|---:|---:|---:|
|131072|9|1,492,727|1,623,726|2,410,231|
|524288|36|5,971,216|6,495,215|9,641,232|
|1048576|72|11,943,385|12,991,385|19,283,417|

The lower bound equals the previous Round 6 fourteen-marker construction, but now one coordinate suffices, without a shared-tree assumption and with no balancing/coloring restriction on label permutations. It improves the prior one-coordinate order-only bound at 1M from 10,895,330 to 11,943,385 bits. The same coordinate carries 7 independent marker bits per record: first retrieve each historical marker via a single-token selector query with no suffix (all other scores -infinity); then for fixed content use the triple probes to distinguish permutations. All other 127 value coordinates can also be freely chosen and retrieved by the same single-token selector. Thus content and order coexist in this family, with no double count. Fixing all contents gives a single R1 equivalence class containing at least the order-class count. The order count is certified via Robbins factorial bounds. The restricted order upper concerns a fixed multiset, fixed block positions, one coordinate and these triple observations only. It is not the full R3-ref optimum, nor does the construction recover all cross-block tree structure. The cost of the selector's key coordinates prevents this family from improving the general 95.2864% KV lower bound or the Round 6 joint 93.4745% bound. Those results are unchanged, and cannot be added to these order bits.

## 6. Reproducibility and publication decisions

Run `python cube_cert.py` (requires Python, NumPy, mpmath, g++), `python order_cert.py` (NumPy, mpmath), and `python independent_checks.py` (NumPy). All ran successfully in the CPU environment. The generated JSON files contain the full interval-derived numerical summaries, positive midpoint witnesses, and independent check counts. The earlier slow implementation of the factorial count was replaced by directed Robbins log bounds to avoid large integer product overhead. No full million-token end-to-end simulation was performed: the large counts follow from the proofs. The original manuscript was not modified.

Classical ingredients are not claimed as new: Boolean noise operators, tensor factorization, Bessel's inequality, cube minimum-degree bounds, polynomial evaluation codes, and reconstruction from rooted triples. An initial external check found related sparse-junta and tree-reconstruction literature (e.g. Filmus et al., Low degree almost Boolean functions are sparse juntas, https://eccc.weizmann.ac.il/report/2017/180/ ; the classical rooted-triple reconstruction algorithm is described in https://www.cs.utexas.edu/~tandy/394Ctextbook.pdf ). The potential new contributions are the exact attention essential-face reduction, fourth-distance certificate, full-width plateau and fixed-relative-distortion theorem, and positive data-bearing FP32/BF16 order observation. Global novelty and proof correctness require independent review. The earlier rounds have not been re-audited in full in this final round. Do not claim an exact rate-distortion curve beyond the proved plateaus, an optimal global order entropy, or a new general KV bound from this round.
