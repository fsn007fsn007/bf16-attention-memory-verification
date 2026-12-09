# Research rounds 1–4 (December 2026)

- `handoff/` holds the scripts, results and reports from research rounds 1–4, unchanged.
  - Exception: in `B3_3_exact_toy.py`, `B3_3_group_tests.py` and `B3_3_sumset_and_order.py` the hard-coded output path `/mnt/data` was replaced by the current directory `.`.
- `independent/` holds audit scripts written separately from the handoff code. They recompute the results that went into V0.1.5:

| Script | Checks | Paper result |
|---|---|---|
| `my_simplex.py` | C = 64,515, K = 2,306,624, and interval-certified bits | Thm `thm:sparse` (99.3184%) |
| `my_rand.py` | 376 feasible sums, ≤382 choices per magnitude, 2,027 steps, randomized bits | Thm `thm:sparserand` (98.2368%) |
| `audit.py` | mean, variance, N_can, C0 and bits | Thm `thm:r3full` (234 bands, 95.2864%) |
| `mirror.py` | BF16 enumeration, the 20 buckets and the 261,116 two-term splits | Remark `rem:shortmirror` |
| `sum2.py` | \|2F\| = 1,991,054,079 by 2-adic valuation | Prop `prop:sumset` |
| `g5.py` | toy horizon witnesses | not used as evidence in the paper |
| `joint.py` | joint content/order counts | Prop `prop:order` |

Run each script from its own folder:

```
python -I script.py
```

**Run order for the sumset scripts** (they share a results file):

```
cd handoff
python B3_3_sumset_stability_check.py --recompute --cross-check
```

Do not run `B3_3_sumset_interval_automaton.py` or `B3_3_sumset_interval_automaton_v1.py` by hand first. Each one overwrites `B3_3_sumset_interval_results.json` with a shorter run, and the stability check then fails. The sumset scripts import each other, so run them without `-I`.

Results of the audit run (9 Dec 2026): all 23 scripts exit with code 0, including the full stability check with every PASS.

## Round 5 (adaptive cold caps)

- `handoff_round5/`: the Round 5 package, unchanged. The `exploratory/` folder in it uses floating point and grids; it is **not** a proof dependency.
- `independent/my_r5.py`: an independent recount that reproduces every certified number:
  - the refined family: 18,679,755 ordered triples, 352 cold-alphabet sizes, 4,268,271,607 bits;
  - the conservative family: 4,268,246,974 bits, randomized 4,221,726,421 bits, 860 feasible sums, 960 feasible magnitudes.
