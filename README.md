# Reproducibility package: B3.3 V0.1.4

This package accompanies "Exact Memory Complexity of BF16 Softmax Attention: Rounding-Threshold Observability and Finite-Horizon Lower Bounds" (preprint v0.1.4).

It runs on a CPU only. It needs no GPU, no network and no model downloads.

## Setup
```
python -m pip install -r requirements.txt
```

## Run
Run these from this folder:
```
python B3_3_V0.1.1_verify.py   # R1 optimum and earlier code bounds (interval ceilings)
python B3_3_V0.1.2_verify.py   # Theorem 5.5 (address-payload) scalars and interval ceilings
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
