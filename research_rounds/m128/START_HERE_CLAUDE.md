# Claude handoff — BF16 Attention Memory, R6/R7 cumulative audit

**Purpose:** independently audit the latest candidate lower bound for R2(1), preserve both research branches separately, reproduce the numerical certificates, and integrate only validated statements into the manuscript.

## Start here

- `research/R7_M128_CERTIFICATE.md`: latest proof and mixed-support count. This supersedes the earlier numerical recommendation in `research/R6_R7_SESSION_REPORT.md`.
- `research/R6_R7_SESSION_REPORT.md`: earlier cumulative R6/R7 report, including rejected and empirical arms.
- `research/R7_1M_Theoretical_Arms.md` and `research/R7_Grand_Challenge_Gemini_Claude.md`: independent partition-function/midpoint research branch.
- `original_archives/`: original ZIP packages retained unchanged for provenance.

## Latest reported numerical ledger

| Construction | 128K | 512K | 1M | Status |
|---|---:|---:|---:|---|
| Round 5 | 533,964,665 | 2,134,750,805 | 4,268,271,607 | Reported baseline |
| R6-D adaptive | 534,064,043 | 2,135,113,952 | 4,268,862,786 | Earlier conditional certificate |
| R6-E mixed | — | — | 4,268,951,099 | Empirical projection only |
| R7-M128 mixed | 534,084,134 | 2,135,180,520 | 4,268,932,080 | Candidate theorem with integer certificate; independent audit pending |

Reported R1 exact width at 1M: 4,273,986,870 bits. M128 gain over Round 5: 660,473 bits; over R6-D: 69,294 bits. Remaining gap: 5,054,790 bits (4.820623397827148 bits/token). These are theoretical memory bounds, not observed compression or latency results.

## Separate the two branches

**Branch A (R6 / mixed-support M128):** local perturbation exposure, average-degree independent-set count, adaptive warm budgets, and deterministic mixed 3-Hot/4-Hot cross-conflict bound. M128 supplies a proposed complete local-exposure proof for the counted signed-indicator families. Audit that proof and all earlier within-family certificates before accepting the new number. The earlier R6-E projection is not itself certified.

**Branch B (R7 midpoint / partition-function):** exact cancellation at a rounding midpoint is an algebraic identity; the constructed hidden-key example does not yield a new 1M lower bound. M127 (arms 01+02+07) combines outer rounding thresholds with a fine legal append-score grid. Quantitative separation or an equivalence-class size bound for general histories remains open. M128 did not solve that open problem.

### M127 notes carried forward from the conversation

Let M be the largest finite BF16 number, c=(M-prev(M))/2, b=M-c. Exclude +/-M in one pilot value coordinate. For a query q and exact partition and numerator Z,N, the positive critical append weights are A+=(bZ-N)/c and A-=(bZ+N)/c, giving Z=c(A++A-)/(2b). The theoretical arms file describes a 35-digit legal BF16 append grid with step 2^-266 and range approximately +/-2^14. The conversation proposed restricting the largest digit-position stored key coordinate to |k| <=249*2^120 and using free queries in {0,+/-2^-129} on the remaining 93 positions. It reported a raw score bound 16047.3134765625 and transition headroom exceeding ln(1017*T)/alpha. Two disjoint digit charts would charge only two such key-coordinate restrictions and one pilot value restriction. Audit the constants, legal grid, endpoint conventions, and common-query coverage independently. R2(1) equivalence would then constrain log Z differences to the grid resolution on those charts; this alone does NOT prove injectivity, stable recovery, or a new memory lower bound.

## Audit instructions

1. Read the original Round 5 manuscript and theorem extensions supplied separately by the author. Verify the observation contract, alphabet, R1 optimum and baseline.
2. Check M128 local exposure: mass lock; dyadic amplification; exact maximum-score equality via opposite rounding midpoints; coordinate perturbations, including zero positions; finite BF16 legality and boundary values.
3. Check mixed graph counting: support disjointness, one-way immunity, Harris dominance with conditioned warm budgets, sign multiplicities, histogram rounding, self-exclusion, directed-to-undirected bound, average-degree clique inequality, and rational logarithm certificate.
4. Reproduce in a scratch copy of `research/` (Python 3 + NumPy). Run `python R6_D_verify_budget.py`, `python R6_E_exact_mass.py`, then `python R7_mixed_cert.py`; inspect the scripts for dependencies and output paths. Compare results against the frozen JSON files. Do not overwrite the supplied evidence in the original archive.
5. Give a verdict for every arm: PROVEN / CONDITIONAL / EMPIRICAL / OPEN / INCORRECT. Check novelty independently before publication. If an error is found, identify the precise line/lemma and recompute the bound or mark it invalid; do not silently substitute a weaker claim.

## Packaging limitations

This handoff preserves the available files and previous reported results. It verifies archive integrity, not the mathematical proofs or a fresh execution of every experiment. The original Round 5 manuscript PDF and theorem-extension MD are not present in the available session directory and are not bundled. Supply them separately. The older session report is preserved unchanged even where it is superseded by M128. No worldwide novelty or exact R1–R2 equality is claimed.
