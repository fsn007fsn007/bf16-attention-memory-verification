import bisect, sys
from fractions import Fraction as Fr
from mpmath import iv, mp
# finite BF16 alphabet (positive part) as exact rationals
def bf16_pos():
    out = []
    for e in range(0, 255):
        for m in range(128):
            if e == 0 and m == 0: continue
            out.append(Fr(m, 128) * Fr(2) ** -126 if e == 0 else (1 + Fr(m, 128)) * Fr(2) ** (e - 127))
    return out
P = bf16_pos()
assert len(P) == 32639 and 2 * len(P) + 1 == 65279
u = Fr(2) ** 112; M = 255 * Fr(2) ** 120; m = M / u; c = Fr(8256); S = 139259
assert m == 65280 and (8256 * u) in set(P)
C = 1 + 2 * sum(1 for x in P if x <= c * u)
hot = sorted(int(x / u) for x in P if x >= u and (x / u).denominator == 1 and x / u <= m)
hot = [h for h in hot if h > 8256]
K = 0
for a in hot:
    for b in hot:
        need = S - a - b
        K += len(hot) - bisect.bisect_left(hot, need)
print("C", C, "K", K, "min hot comp", S - 2 * m)
assert S - 2 * m > c
gap0 = S - (2 * m + c); gapi = (S - 2 * m - c) + Fr(S - 3 * m, 128)
print("gaps (units u)", gap0, gapi)
A = 8 * (128 * 127 * 126 // 6)
mp.dps = 90; iv.dps = 90
def lgfact_bounds(n):
    # Robbins: ln n! in (ln sqrt(2pi n) + n ln n - n + 1/(12n+1), ... + 1/(12n))
    n = iv.mpf(n)
    base = iv.log(iv.sqrt(2 * iv.pi * n)) + n * iv.log(n) - n
    return base + 1 / (12 * n + 1), base + 1 / (12 * n)
def bits(T):
    lo_A, hi_A = lgfact_bounds(A); lo_T, hi_T = lgfact_bounds(T); lo_D, hi_D = lgfact_bounds(A - T)
    lnbin = iv.mpf([lo_A.a, hi_A.b]) - iv.mpf([lo_T.a, hi_T.b]) - iv.mpf([lo_D.a, hi_D.b])
    per = iv.log(K) + 125 * iv.log(C) + iv.log(65277) + 127 * iv.log(65279)
    L = (lnbin + T * per) / iv.log(2)
    return L
for T in (2 ** 17, 2 ** 19, 2 ** 20):
    L = bits(T)
    lo, hi = int(mp.ceil(L.a)), int(mp.ceil(L.b))
    print(T, lo, hi, float(mp.mpf(lo) / (4096 * T) * 100))
