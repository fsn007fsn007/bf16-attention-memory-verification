# Attention memory after B3.3: 56 theoretical research arms

**Fahad Alasmari · Research handoff · 9 December 2026**

The earlier A, B and C are treated as prior results. Every numbered arm below is a proposed research direction. The first three sections develop the mathematical starting points for arms 08, 22 and 01. No experiments, implementations or numerical searches were performed. Priority has not been established for these proposals.

**Contracts.** R1 observes the exact weighted mean. R2 computes it exactly and rounds once to BF16, nearest-even. R3-ref is the manuscript's specified unscaled FP32 score tree, correctly rounded exponential, deterministic accumulation and final BF16 rounding. A horizon H permits zero through H common appended tokens. When a question uses real outputs with additive error, the norm is coordinatewise supremum over all permitted queries and suffixes. Unless a row says otherwise, historical data, queries and appended tokens use finite BF16. Public data and fixed length are free. The benchmark lengths are \(2^{17},2^{19},2^{20}\), with \(d_k=d_v=128\).

## Three places to start

### 08. Can a one-sided FP32 overflow recover the missing exponent bands?

B3.3's FP32 code restricts the key exponents to 94 bands and discards mantissas near band boundaries. Its exact-arithmetic code already has an unguarded 230-band shell whose information count at one million tokens is **95.1542%**. The proposed result is to transfer that *same family* to the original R3-ref contract. The decimal is the manuscript's existing shell count, conditional here on proving the transfer.

Use positive keys \(a(p,f)=(128+f)2^{p-7}\) and negative queries \(s(p,f)=-(255-f)2^{18-p}\), with \(-102\le p\le127,\ 0\le f\le127\). Each diagonal product is exact. Every cross product has the same sign. A loser that rounds to negative infinity remains negative infinity under addition of finite nonpositive values. Against a finite winner it receives exactly zero softmax weight. A nonempty witness must always supply a finite self-score winner, including when the probed key is absent from the original history.

Three proof obligations make this arm unusually concrete.

1. If every coordinate's exponent offset is at most one in magnitude, every product is a multiple of \(2^{10}\). When the cross-score magnitude is below \(2^{34}\), every partial sum fits in 24 significand bits in those units, for every binary tree. At or above the cutoff use a relative error bound against the smaller self score. Recheck the adjacent-binade gap using the **unguarded** potential.
2. An offset of at least two binades crosses a complete intermediate binade. Lower-bound the oriented Bregman divergence by the contribution from that binade alone, in **both** directions. Compare it with \(\gamma_{127}S\), where \(S=|q(k)\cdot k|\) and \(\gamma_{127}=127\,2^{-24}/(1-127\,2^{-24})\).
3. If one product magnitude exceeds \(2^{35}\), monotonicity of same-sign addition already separates the loser or sends it to negative infinity. On the remaining branch bound absolute errors of underflowed products and additions as well as normal relative errors. Finish at the actual subtraction, exponential, denominator and signed marker. A self-score exception, a positive infinity, a NaN on a required probe, or a surviving loser weight would invalidate that step.

This arm uses extremes permitted by the reference. A theorem for scaled FP32 would also have to specify where scaling and its rounding occur.

### 22. An exact energy–tolerance threshold for a public Boolean cube

Use \(T=2^r\) public keys \(a x\), \(x\in\{-1,1\}^r\), padded to 128 coordinates. Every key occurs once. Choose independent values from \(\{-1,+1\}^{d_v}\). Allow all BF16 queries of norm at most \(b\sqrt r\), including \(by\) at every sign vector. Both \(a,b>0\) are BF16. Write \(\beta=ab/\sqrt{128}\) and \(\rho=\tanh\beta\).

At the sign queries the softmax matrix is \(K_\rho^{\otimes r}\), where the two-by-two matrix \(K_\rho\) has diagonal \((1+\rho)/2\) and off-diagonal \((1-\rho)/2\). Its inverse has maximum absolute row sum \(1/\rho\). Thus two different Boolean value tables have output sup-distance at least \(2\rho^r\). Opposite parity tables attain the bound at sign queries. On the entire norm ball their output difference is \(2\prod_i|\tanh(aq_i/\sqrt{128})|\). Concavity of \(\log\tanh z\) on \(z>0\) and \(\sum|q_i|/r\le b\) put its maximum at the equal-magnitude sign queries. Zero coordinates follow by continuity. Common suffixes can only multiply a difference by \(D/(D+Z)\), since the historical denominators agree. The empty suffix attains the original distance.

This yields a concrete theorem target with a short proof route: **the minimum distance is exactly \(2\rho^r\)** for every horizon. Below error \(\rho^r\), disjoint decoding balls force exactly \(Td_v\) retained bits on this family; storing the Boolean table attains that width. At equality the opposite parity pair can share a real-valued decoder. The threshold identifies the first possible collision; the width can stay the same after one collision.

For \(a=1,b=16\), \(\beta=\sqrt2\), \(\tanh\sqrt2>7/8\), and \((7/8)^{20}>1/16\). Thus absolute error \(1/16\) is already sufficient to pose a sharp practical question, without any rounding tie. The candidate bound with public keys is **2, 8 and 16 MiB** at the three lengths. The corresponding energy budgets satisfy \(|q\cdot k|/\sqrt{128}\le r\sqrt2\). The two-point noise operator and its parity eigenfunctions are classical. The research target is the sharp finite attention contract, its equality case over the whole ball, and how much of this law survives when keys also carry information.

### 01. Could R2(1) still require exactly 4,273,986,870 bits?

The earlier counterexample merged exact classes. A separate question is whether enough classes merge to save **one whole worst-case bit**. Let \(S\) consist of histories with distinct keys, ordered canonically, and unrestricted values. Let \(n=|S|\), and let \(m(x)\) be the size of the R2(1) class of \(x\) **inside S**. Then the number of rounded classes represented in \(S\) equals \(n\,\mathbb E_{x\sim S}[1/m(x)]\). This identity counts each represented class exactly once.

Write \(b=4{,}273{,}986{,}870\). It suffices to prove \(\mathbb E[1/m(x)]>2^{b-1}/n\) at \(T=2^{20}\). The manuscript's fractional logarithm puts the right side near **0.567**. This target permits a large exceptional set. A possible witness uses a few extreme coordinates as an address chosen *individually for each stored row*, then uses common appended competitors to compare the remaining coordinates. The choice must work against other admissible canonical histories, or yield a pairwise separated subset of the required size. Correctly reading a historical value alone leaves the key unresolved.

## 56 arms and their mathematical stopping points

Each row gives a proposed result, an entry calculation and the obstruction that matters. A restricted family is identified explicitly wherever it changes the claim.

### Challenge 1 · Single-append distinguishability and optimal bits

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 01 | Prove equality of the full-domain **integer bit widths** using the reciprocal class-size threshold above. | A lower bound on class count falling just below the next power of two cannot decide this. |
| 02 | Separate R1 classes on histories whose keys are all distinct. Replace repeated-key cancellations by a signed trade across distinct grid points with matched low moments. | Giving the points unique extra coordinates can give the observer a query that isolates a single point. |
| 03 | Obtain a written witness consisting of two explicit BF16 histories, with a short certificate valid for every query. Seek dyadic amplitudes whose interval avoids all attainable threshold cuts by symbolic inequalities. | A search for the first repeated signature, or checking only scalar appended keys in a 128-dimensional problem, leaves the certificate missing. |
| 04 | Determine the first collision length in scalar BF16 and lift the result to vector keys only if the appended-logit set is preserved. Classify short exponential polynomials up to common key translations that preserve legality. | An extra unused key coordinate still supplies the suffix with new attainable logits. |
| 05 | Estimate class multiplicity via a second moment. For independent uniform canonical histories \(X,Y\), use \(1/\Pr[C(X)=C(Y)]\) as a lower bound on the number of rounded classes. | An exponentially rare class with enormous multiplicity can dominate this moment; truncating classes requires an explicit mass bound. |
| 06 | Encode the *upper* bound using interchangeable local history patterns. Seek disjoint exchanges whose invisibility is certified after adding an arbitrary allowed background. | A background can place an output exactly on a tie and expose a substitution that was invisible in isolation. |
| 07 | Determine whether restricting all historical values to one BF16 binade restores single-append injectivity on distinct-key supports. Lower-bound the separation induced by a legal adjacent marker. | Signed differences between histories can still have high-order cancellation even when every individual value is positive. |

### Challenge 2 · The specified FP32 implementation

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 08 | Transfer the full positive 230-band shell by the one-sided overflow argument above. Target the existing 95.1542% count under R3-ref. | Uniform score separation for an arbitrary fixed reduction tree and an appended finite winner. |
| 09 | Encode address mismatch by an FP32 product rounding to negative infinity, with an exactly finite matching score. Construct a family of BF16 factors whose product crosses the overflow boundary only on mismatches. | Every nonmatch needs a separating factor and no selected query may create an opposing positive infinity before summation. |
| 10 | Decode a scalar key coordinate by selecting its exponent with a power-of-two query and comparing it against one appended competitor. Charge one or two address coordinates for an offset that cancels the selected row's common score. | A different summation tree may absorb the payload before the offset cancels. State the tree dependence explicitly. |
| 11 | Exploit token order as an information source. Use equal-score triples with values \(L,-L,s\) and known sequential accumulation. Address a group so that its order changes the final visible residual. | The result must add information per token after accounting for group addresses; a commutative tree can erase the ordering witness. |
| 12 | Use exact subtraction of nearby FP32 scores to read a payload residual. Construct separately rounded score pairs in the range of Sterbenz's lemma with spacing above the final BF16 decision threshold. | Exact subtraction cannot recover information lost while forming either score. |
| 13 | Charge symmetry choices as additional key entropy in reciprocal codes. Seek independently selectable orthants with a sign query that leaves cross terms nonpositive or bounded. | A single positive overflow can defeat every same-sign error guarantee. Count independently selectable signs, not global relabellings. |
| 14 | Obtain an upper bound on R3-ref by finding distinct BF16 keys that induce identical computed score vectors on every legal query, or a nontrivial class of sequences with identical observable accumulations. | Coordinate queries can separate many scalar keys exactly; score equality is sufficient but may be unnecessarily strong. |

### Challenge 3 · Energy, keys and values

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 15 | Isolate the cost of keys with all values equal. For a query and a fixed marker value, maximize the separation of two historical denominators over *attainable* suffix masses near their geometric mean. Count the distinguishable mass profiles under norm bounds. | The optimum over arbitrary positive masses can fall in a gap between legal BF16 suffix masses. He–Yu already gives the physical-mass framework. |
| 16 | Encode one population bit and one value bit per public key. Use two marker values to estimate denominator and numerator separately, then bound the smallest singular value of this joint inverse map. | Conditioning can worsen as populations rise. A sum of two separate lower bounds does not prove joint entropy. |
| 17 | Find the extremal address family at fixed energy using the Gram matrix of attainable query and key directions. Maximize its worst-case separation over discrete value tables. | Positive definiteness gives injectivity but supplies no numerical lower bound at fixed nonzero tolerance. |
| 18 | Characterize how the sample multiplicity budget changes the energy threshold. On a public support of size \(m\), allocate integer populations with total \(T\) and analyze the resulting diagonal reweighting of the attention matrix. | One heavy key can suppress every light row while satisfying the same norm and energy limits. |
| 19 | Derive a constructive upper bound from a truncated exponential polynomial. Bound numerator and denominator by positive lower mass, then count the bits needed for each moment at a precision sufficient for the final quotient. | Feature count alone omits coefficient precision, signed cancellation and the cost of maintaining counts after appends. |
| 20 | Separate a cap on \(|q\cdot k|\) from separate norm caps. Seek two admissible geometries with the same maximum energy but provably different widths, for a proposed instance-specific energy law. | For a worst case taken over the entire norm ball, an easy subfamily says nothing about the width of the whole ball. |
| 21 | Optimize energy allocation across coordinate blocks. For an anisotropic cube the parity factor becomes \(\prod_i\tanh(\alpha a_i b_i)\); optimize under separate norm budgets and discrete BF16 choices. | Continuous equalization may require illegal BF16 magnitudes; handle nonzero dimensions and boundary coordinates. |

### Challenge 4 · Nonzero approximation error

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 22 | Establish the cube minimum-distance law above and its sharp first-collision threshold on the entire bounded query ball. | An extension to unknown keys must pay for both masses and values; a real decoder at the threshold may have no BF16 representation. |
| 23 | Obtain the entire rate–distortion curve past the first collision. Pack Boolean truth tables after noise smoothing, combining codes in low Fourier degrees with a high-degree tail upper bound. | Arbitrary choices of Fourier coefficients need not yield Boolean tables or uniformly bounded values. |
| 24 | Replace bits by \(L\) uniformly spaced legal BF16 levels. The inverse norm gives minimum distance at least \(\Delta\rho^r\) for spacing \(\Delta\); adjacent levels alternating by parity give a candidate equality case. | Across multiple binades the minimum spacing and the number of legal equally spaced symbols change. |
| 25 | Give an exact *maximum savings* law for arbitrary tables on a fixed key set by covering the image of a discrete cube under its attention matrix by sup-norm boxes. | Covering the continuous zonotope instead of its attainable discrete points can cost exponentially more boxes. |
| 26 | Prove high memory at a fixed relative or mixed error using strictly positive offset values. Choose an offset and contrast so the allowed relative tolerance never masks the coded gap. | Increasing the offset also increases the absolute error permitted by the guarantee. |
| 27 | Determine the gap between uniform query error and mean-squared error for the very same public keys. In the latter metric each Walsh degree acquires a known squared attenuation; compare their finite metric entropies. | A separation under a specially chosen query distribution does not imply a result for every distribution. |
| 28 | Quantify robust recovery under key perturbations using differences of normalized weights. Bound how much a whole packing can move while its separation remains above \(2\varepsilon\). | Stability only preserves the value bits. To count key bits one must distinguish different perturbations themselves. |

### Challenge 5 · The continuation length at actual context sizes

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 29 | Decide whether two appends can expose a one-append-hidden amplitude. Study \(c_1 e^{s_1}+c_2 e^{s_2}\) near a prescribed residual with both scores generated by the same query. | Each score's lattice spacing fails to control opposite-sign cancellation in their sum. |
| 30 | Replace the factor \(2^{128}\) in a corner-mass argument by the minimum fractional cover of *sensitive query directions*. Seek a bound \(H_{\min}>2\) already at \(T=2^{20}\). | Every omitted direction must have zero signal or an independent certificate of invisibility; a small angular net alone cannot ensure that. |
| 31 | Shorten the mirror by grouping multiplicities at identical query scores. Solve the per-score integer problem for the minimum number of legal suffix values that put the selected history on a common midpoint. | For all-distinct generic scores, no grouping is available. Express the result first in terms of the actual multiplicity profile. |
| 32 | Seek two-length separation between different hidden modes. Construct histories whose first distinguishable horizons are 2 and 3, then combine modes on keys addressable independently. | Combining histories changes their denominators. A witness for a component need not survive addition of the other component. |
| 33 | Use rational approximation of an optimal suffix mixture under the physical integer-token budget. Prove upper and lower bounds on first crossing using continued fractions in a two-score subsystem. | Extra legal scores in the complete dictionary can provide a shorter witness. A subsystem upper bound transfers; a lower bound needs control of all scores. |
| 34 | Determine the horizon law when both dimension and length grow, especially \(d_k\asymp\log T\). Compare the discrete support needed to dominate all exposed directions with the length budget. | Fixed-dimension constants may decay faster than \(1/T\) in precisely this regime. |
| 35 | Characterize the minimum horizon through the shortest additive representation that moves one residual across a tie. Seek a structural bound using signed additive bases and restrictions on coefficient multiplicities. | A real-valued convex combination or an integer representation with negative token counts is an illegal suffix. |

### Challenge 6 · Randomized and distributional guarantees

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 36 | Establish a per-query lower bound by giving each public bit address a decoder with other bits as side information. Bound average conditional bit entropy directly, without union-bounding failures across queries. | A pair-dependent distinguishing probe may leak the very bit it is meant to decode. The probe must be selectable from permitted side information. |
| 37 | Obtain an attention family where public-coin per-query compression is much smaller than simultaneous compression. Try to realize equality fingerprints as legal query answer functions. | Probes revealing prefixes or individual bits can make the per-query problem a random-access code and destroy the proposed separation. |
| 38 | Compare error under one fixed query with error under \(k\) adaptively chosen queries against the same retained state. Seek a quantitative transition with transcript length. | Reusing a public seed lets the observer condition on earlier outcomes. Bounds for independent probes need not compose. |
| 39 | Derive a distributional tradeoff for rare high-energy queries. Assign probability \(p\) to directions that expose different key payloads and derive the minimum rate as \(p/\delta_{\rm fail}\) changes. | If probabilities vary with the hidden history, the query itself can transmit information; fix their joint law explicitly. |
| 40 | Use a direct-sum information bound across independently addressable groups, conditioning on all other groups. Determine whether failure can concentrate on a small subset of hard addresses. | An expected per-group guarantee is weaker than a worst-case per-query one; track which quantifier actually follows. |
| 41 | Compare public and private coins under a strict bit budget by charging a privately shared hash seed. Look for a finite attention instance with a separation that survives the cost of describing the seed. | A legal deterministic dictionary of seeds can derandomize the construction once enough public advice is allowed. |
| 42 | Seek an explicit fractional covering LP for one-query success: a state decodes to a table of proposed query answers and a history mixes over states. Derive a dual hard distribution on history–query pairs. | A convex relaxation can implicitly let states depend on the future query. Keep a single encoder distribution for all queries of a history. |

### Challenge 7 · Retained bits, probes and computation

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 43 | In the static cell-probe model use \(S\) cells of \(w\) bits, \(t\) adaptive reads, free query computation, and no external history. Embed a hard range-counting instance into bounded-norm attention and transfer its space–probe curve. | The embedding must preserve legal scores, answers, dimension and query-description length. Row retrieval alone admits one-read indexing. |
| 44 | Study **systematic** storage: public keys, unchanged value words, and \(r\) additional advice bits. Use a family of overlapping subset-sum queries to relate redundancy to required raw-value reads. | A result requiring the original words to remain in place does not cover arbitrary encoded storage. |
| 45 | Charge archival access separately: \(B\) resident bits plus \(t\) reads of \(w\)-bit words from a read-only original history. Use adversarial changes among unread cells to obtain a frontier. | An uncharged data-dependent index or archive permutation can encode the answer before the first read. |
| 46 | Fix a straight-line arithmetic model and finite public advice. Embed multivariate polynomial evaluation into the numerator at fixed known denominator, and transfer a circuit or data-structure lower bound. | Real constants of unlimited precision can contain an entire discrete database. Specify constant precision and charged preprocessing. |
| 47 | Analyze update time and query time together via information transfer across time intervals. Updates append independent BF16 payloads; later queries must recover prescribed combinations of earlier epochs. | Autoregressive answers or free access to the input stream can carry the old state across epochs. |
| 48 | Quantify the benefit of offline query batches for public Boolean-cube keys. Tensor transforms provide an explicit batch upper bound; seek a matching bound in a bounded-coefficient linear circuit model. | A lower bound for calculating every output in a batch cannot be divided by the batch size to obtain a single-query latency lower bound. |
| 49 | Translate query communication bounds into a probe frontier by charging address bits, word bits and number of rounds separately. Compare adaptive and nonadaptive probes on the same attention family. | One-way cache lower bounds alone constrain total state; they need not constrain reads from an already preprocessed state. |

### Challenge 8 · Algebraic invariants beyond the earlier quotient

| Arm | Target and entry calculation | Decisive obstruction |
|---|---|---|
| 50 | Determine \(|nF|\) exactly using a base-two carry automaton for sums of signed eight-significant-bit integers with bounded exponents. Count each reachable integer once through a canonical expansion. | Counting paths overcounts integers with multiple signed representations, especially across subnormal and top-binade boundaries. |
| 51 | For a symmetric positive kernel on a finite group, diagonalize the public attention matrix in irreducible representations. Identify when an extremal character attains the full inverse sup-norm distance as parity does on the cube. | A smallest eigenvalue controls an \(\ell_2\) quantity; it need not give the sharp \(\ell_\infty\) distance for discrete values. |
| 52 | Determine how many BF16 query directions suffice for injectivity on T-sparse signed key differences, rather than for full column rank. Use discrete tomography and restricted null-space bounds. | A generic real direction with distinct projections may have no legal BF16 realization. Counts and vector-valued sums both need separation. |
| 53 | For rational nonnegative kernels compare the exact-state lattice with that of the exponential kernel. Characterize collisions by denominator arithmetic under one common append. | Degenerate zero denominators and scale-equivalent histories have to be removed or represented explicitly. |
| 54 | Model fixed-order R3 reductions by composition of finite maps on FP32 accumulator states. Seek a small quotient for suffix transformations on a specified score class. | The softmax maximum is recomputed after appending. A summary conditioned on the old maximum alone cannot represent every future query. |
| 55 | Determine how much associativity fails observationally in FP32. Construct two multisets with matching exact signatures and many permutations giving different response tables; count the observable permutation entropy. | Showing one nonassociative triple proves no extensive lower bound unless many independent order choices are readable. |
| 56 | Characterize kernels for which all fixed-key histories have suffix-invariant output distance. Start from additive positive numerator and denominator; seek a converse, under continuity and explicitly stated kernel symmetries. | Multiplying both numerator and denominator by a common positive representation factor can preserve every observation and defeat an unqualified uniqueness claim. |

## Primary reading and attribution

Haris–Onak already supplies retrieval and communication lower bounds. He–Yu develops real-output append identifiability, physical suffix masses and finite-horizon observation. Chen and collaborators study nearly tight streaming approximation bounds. The mathematical comparisons that matter here are output norm, fixed versus unknown keys, uniform versus per-query error, permitted continuations, arithmetic precision and what counts as stored state. The cube construction also uses the classical Boolean noise operator. These references establish precedents and model boundaries; they do not certify priority for the proposed targets.

- Haris and Onak, *Compression Barriers in Autoregressive Transformers*, COLT 2025. [Proceedings and full paper](https://proceedings.mlr.press/v291/haris25a.html)
- He and Yu, *Append-Observational Geometry and Nonlinear Widths of Softmax Attention States*. [Paper, version 2](https://arxiv.org/abs/2611.38381v2)
- He and Yu, *Finite-Horizon Observability and Streaming Complexity of Softmax Attention*. [Full text](https://arxiv.org/html/2612.10650v1)
- Chen et al., *Towards Tight Bounds for Streaming Attention*. [Full text](https://arxiv.org/html/2606.07205v1)
- Ryan O'Donnell, *Analysis of Boolean Functions*, for the noise operator and Walsh basis. [Author's edition](https://arxiv.org/abs/2105.10386)
