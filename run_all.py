#!/usr/bin/env python3
"""Run every verification script of the paper in one go: python run_all.py [--quick]

Kinds of check:
  CERT  rigorous certificate (exact integer/rational arithmetic or directed intervals)
  EXH   exhaustive finite enumeration
  RAND  randomized regression test (supporting evidence only, not a proof)
--quick skips the long sumset recomputation (several minutes).
Exit code 0 means every script exited 0 and the asserted headline numbers matched.
"""
import subprocess, sys, json, time
from pathlib import Path
R = Path(__file__).resolve().parent
quick = "--quick" in sys.argv
JOBS = [
    ("CERT/EXH", ".", "B3_3_V0.1.1_verify.py", []),
    ("CERT/EXH", ".", "B3_3_V0.1.2_verify.py", []),
    ("CERT/RAND", ".", "verify_v013.py", []),
    ("CERT", ".", "verify_v014.py", []),
    ("RAND", ".", "REFERENCE_R3.py", []),
    ("CERT", "research_rounds/handoff", "B3_3_round2_checks.py", []),
    ("CERT", "research_rounds/handoff", "B3_3_round3_verify.py", []),
    ("CERT", "research_rounds/handoff", "B3_3_round4_verify.py", []),
    ("CERT", "research_rounds/handoff", "B3_3_round4_simplex_verify.py", []),
    ("CERT", "research_rounds/handoff", "B3_3_round4_joint_order.py", []),
    ("CERT", "research_rounds/handoff", "B3_3_sumset_stability_check.py", [] if quick else ["--recompute", "--cross-check"]),
    ("CERT", "research_rounds/handoff_round5", "B3_3_round5_verify.py", []),
    ("CERT", "research_rounds/handoff_round5", "B3_3_round5_refined_verify.py", []),
    ("CERT", "research_rounds/handoff_round5", "B3_3_round5_randomized.py", []),
    ("CERT/EXH", "research_rounds/handoff_round6", "B3_3_round6_verify.py", []),
    ("CERT", "research_rounds/handoff_round6", "B3_3_round6_cube_certificate.py", []),
    ("CERT", "research_rounds/handoff_round6", "B3_3_round6_joint_verify.py", []),
    ("CERT (needs g++)", "research_rounds/handoff_round7", "cube_cert.py", []),
    ("CERT", "research_rounds/handoff_round7", "order_cert.py", []),
    ("EXH/RAND", "research_rounds/handoff_round7", "independent_checks.py", []),
    ("CERT", "research_rounds/m128", "R6_D_verify_budget.py", []),
    ("CERT", "research_rounds/m128", "R6_E_exact_mass.py", []),
    ("CERT", "research_rounds/m128", "R7_mixed_cert.py", []),
]
JOBS += [("CERT/EXH (independent)", "research_rounds/independent", f.name, [])
         for f in sorted((R / "research_rounds/independent").glob("*.py"))]
fail = 0
for kind, d, f, args in JOBS:
    t = time.time()
    p = subprocess.run([sys.executable, "-W", "ignore", f, *args], cwd=R / d, capture_output=True, text=True)
    ok = p.returncode == 0
    fail += not ok
    print(f"[{'PASS' if ok else 'FAIL'}] {kind:22s} {d}/{f}  ({time.time()-t:.0f}s)", flush=True)
    if not ok:
        print(p.stdout[-1500:], p.stderr[-1500:])
m = json.loads((R / "research_rounds/m128/R7_mixed_cert_results.json").read_text())
assert m["bits"]["1048576"] == 4268932080, m["bits"]
print("headline R2(1) bound 4,268,932,080 bits: PASS")
sys.exit(1 if fail else 0)
