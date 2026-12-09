# Round 3 package

Start with B3_3_Round3_Theorem_Extensions.md. It is a self-contained mathematical handoff, including the proofs and complete small-n BF16 cardinality table. The scripts and JSON files provide exact computational certificates. No production GPU or trained-model tests are claimed.

Dependencies: Python 3.9+ (3.10+ recommended), numpy, mpmath. Sumset scripts use only the standard library.

Commands from the extracted directory:

```
python B3_3_sumset_stability_check.py
python B3_3_round3_verify.py
python B3_3_sumset_stability_check.py --recompute
python B3_3_sumset_stability_check.py --cross-check
```

The first command checks the *stored* certificate arithmetic, not the full computation. The second regenerates the R3-ref, mirror, and address shell certificates. The third recomputes every required BF16 cardinality. The fourth compares three exact algorithms and brute force on small formats, and separately checks full BF16 at selected n. Full recomputation takes longer than the stored-data check. Use these commands instead of running either interval-automaton module directly, as their development-era main blocks write partial tables under the same JSON filename.

Novelty status: the eventual linear behavior of integer sumsets is classical; the specific BF16 cardinalities, onset n=29, constant and counting method are the prospective contribution. Full literature clearance and independent proof review remain pending. The R3-ref lower bound is for the manuscript's exact specified reference arithmetic only.
