# Reproducibility package for preprint V0.2.0

This package accompanies "Exact and Near-Exact Memory Bounds for BF16 Softmax Attention under Rounded Observation" (Fahad Alasmari, preprint V0.2.0, December 2026).

It runs on a CPU only. It needs no GPU, no network and no model downloads. It was tested with Python 3.12 (see `requirements.txt`) and needs `g++` only for `research_rounds/handoff_round7/cube_cert.py`.

## One command
```
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS.txt     # manifest of every file
python run_all.py               # every verifier; exit code 0 = all PASS (add --quick to skip the long sumset rerun)
```
`run_all.py` labels each script with the kind of check it performs:
- **CERT**: a rigorous certificate, using exact integer or rational arithmetic, or directed intervals.
- **EXH**: an exhaustive enumeration.
- **RAND**: a randomized regression test, which is supporting evidence only.

At the end it asserts the headline count of 4,268,932,080 bits.

## Where each result is checked
| Paper result | Script(s) |
|---|---|
| Cor 3.4 (R1 optimum 4,273,986,870) and interval ceilings | `B3_3_V0.1.1_verify.py`, `verify_v014.py` |
| Thm 4.1 mirror suffix, Thm 4.5 collision | `verify_v014.py`, `research_rounds/handoff/B3_3_round2_checks.py` |
| Prop 4.7 sumsets | `research_rounds/handoff/B3_3_sumset_stability_check.py --recompute --cross-check` |
| Thm 5.2 address-payload | `B3_3_V0.1.2_verify.py` |
| Thms 5.3–5.5 sparse and adaptive | `research_rounds/handoff/B3_3_round4_*`, `research_rounds/handoff_round5/*`, `research_rounds/independent/my_simplex.py`, `my_rand.py`, `my_r5.py` |
| Thms 5.6–5.8 local exposure and mixed supports | `research_rounds/m128/*`, `research_rounds/independent/my_m128.py` |
| Def 6.1 and Thms 6.2, 6.4 (FP32) | `REFERENCE_R3.py`, `verify_v013.py`, `research_rounds/handoff/B3_3_round3_verify.py` |
| Prop 6.5 order | `research_rounds/handoff_round6/*`, `research_rounds/handoff_round7/order_cert.py`, `independent_checks.py` |
| Thms 7.1–7.2 and Prop 7.3 (cube) | `research_rounds/handoff_round6/*`, `research_rounds/handoff_round7/cube_cert.py`, `research_rounds/independent/my_r67.py` |

## Individual scripts (top level)
Run these from this folder:
```
python B3_3_V0.1.1_verify.py   # R1 optimum and earlier code bounds (interval ceilings)
python B3_3_V0.1.2_verify.py   # Theorem 5.2 (address-payload) scalars and interval ceilings
python verify_v013.py          # value barrier, scaled remark, R3-ref cross-binade checks (39 checks)
python verify_v014.py          # V0.1.4 audit: 47 checks; writes TEST_RESULTS.json, NUMERICAL_CERTIFICATES.json
python REFERENCE_R3.py         # FP32 overflow/underflow demo of the reference implementation
```

Each script exits with code 0 only if every check passes. The expected console output is in EXPECTED_OUTPUTS.txt, and file hashes are in SHA256SUMS.txt.

## Files
- **REFERENCE_R3.py:** an executable implementation of Definition 6.1 (R3-ref). It uses IEEE binary32 RNE through numpy.float32 scalar operations, no FMA, a correctly rounded exp, configurable reduction trees, and an exact rational to binary32 rounding.
- **TEST_RESULTS.json:** every check run by verify_v014.py, with pass/fail.
- **NUMERICAL_CERTIFICATES.json:** a directed-interval enclosure for log2 of each bound, the certified integer ceiling, and the percentage of raw storage.

Finite tests support the proofs in the paper. They do not replace them.

## License

The code in this repository is released under the MIT License (see `LICENSE`). The paper, when included in this repository, is licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0).

## Citation

If you use this code, please cite the paper and this repository:

> Fahad Alasmari. "Exact and Near-Exact Memory Bounds for BF16 Softmax Attention under Rounded Observation." Preprint V0.2.0, December 2026. Code: https://github.com/fsn007fsn007/bf16-attention-memory-verification

Paper DOI: [10.5281/zenodo.25025802](https://doi.org/10.5281/zenodo.25025802). Machine-readable metadata is in `CITATION.cff`.
