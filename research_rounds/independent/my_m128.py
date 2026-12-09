"""Independent recomputation of the M128 bit counts from (F_lower, a_upper).
Bits >= log2( prod_{j<t}(N - j(1+D)) / t! ) + t*log2(f^128 - 2^128),  N = F*f^128, a = t(1+D)/N."""
import json, sys, math
import numpy as np, mpmath as mp
from fractions import Fraction as Q
mp.mp.dps = 50
r = json.load(open(sys.argv[1] if len(sys.argv)>1 else '../m128/R7_mixed_cert_results.json'))
F = Q(r['F_lower']); a1M = Q(r['a_upper']); f = 65279
out = {}
for t in (2**17, 2**19, 2**20):
    a = mp.mpf(a1M.numerator) / a1M.denominator * t / 2**20
    j = np.arange(t, dtype=np.float64)
    s = float(np.sum(np.log1p(-j * float(a) / t)))          # natural log of prod(1 - j a/t)
    log2N = mp.log(mp.mpf(F.numerator) / F.denominator, 2) + 128 * mp.log(f, 2)
    vals = mp.log(mp.mpf(f) ** 128 - mp.mpf(2) ** 128, 2)
    bits = t * log2N + s / mp.log(2) - mp.loggamma(t + 1) / mp.log(2) + t * vals
    out[t] = (float(bits), int(mp.floor(bits)))
    print(t, out[t])
