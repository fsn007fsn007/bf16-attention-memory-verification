import bisect, sys
from fractions import Fraction as Fr
from mpmath import iv, mp
# positive finite BF16 in units of delta (integers)
POS = []
for e in range(0, 255):
    for mm in range(128):
        if e == 0 and mm == 0: continue
        POS.append(mm if e == 0 else (128 + mm) << (e - 1))
POS.sort(); assert len(POS) == 32639
U = 2 ** 245  # u = 2^112 in units delta=2^-133
Mmax = 65280
assert POS[-1] == Mmax * U
def cold_count(c):  # |{v in F: |v| <= c u}|
    return 1 + 2 * bisect.bisect_right(POS, c * U)
# hot magnitudes in units u: BF16 values that are integer multiples of u (upper bands)
HOT = sorted(v // U for v in POS if v % U == 0 and v >= 128 * U)
assert len(HOT) == 1152
def family(S, m, cmin=1):
    hist = {}; ntrip = 0
    for ix, x in enumerate(HOT):
        for iy in range(ix + 1):
            y = HOT[iy]
            c = S - m - x - y
            if c < cmin: continue
            lo = S - x - y
            n = bisect.bisect_right(HOT, y) - bisect.bisect_left(HOT, lo)
            if n <= 0: continue
            mult = 3 * n - 2 if x == y else 6 * n - 3
            ntrip += mult
            C = cold_count(c)
            hist[C] = hist.get(C, 0) + mult
    return ntrip, hist
f = 65279; A = 8 * (128 * 127 * 126 // 6)
iv.dps = 90; mp.dps = 90
def lnfact(n):
    n = iv.mpf(n); base = iv.log(iv.sqrt(2 * iv.pi * n)) + n * iv.log(n) - n
    lo = base + 1 / (12 * n + 1); hi = base + 1 / (12 * n)
    return iv.mpf([lo.a, hi.b])
def bits(T, K, V):
    ln = lnfact(A) - lnfact(T) - lnfact(A - T) + T * (iv.log(K) + iv.log(V))
    L = ln / iv.log(2)
    a, b = int(mp.ceil(L.a)), int(mp.ceil(L.b)); assert a == b
    return a, L
for (S, m, cmin, tag) in ((80384, 158, 1, 'refined'), (80000, 256, 128, 'conservative')):
    nt, h = family(S, m, cmin)
    K = sum(cnt * C ** 125 for C, cnt in h.items())
    V = f ** 128 - 2 ** 128
    print(tag, 'ordered triples', nt, 'distinct C', len(h), 'Cmin/max', min(h), max(h))
    for T in (2 ** 17, 2 ** 19, 2 ** 20):
        b, L = bits(T, K, V)
        print(' ', T, b, round(b / (4096 * T) * 100, 10))
    if tag == 'conservative':
        h2 = lambda p: -p * mp.log(p, 2) - (1 - p) * mp.log(1 - p, 2)
        e = mp.mpf('0.001')
        for T in (2 ** 17, 2 ** 19, 2 ** 20):
            _, L = bits(T, K, V)
            lo = mp.mpf(L.a) - A * h2(2 * e) - T * (h2(e) + e * mp.log(V, 2) + 2030 * h2(2 * e))
            hi = mp.mpf(L.b) - A * h2(2 * e) - T * (h2(e) + e * mp.log(V, 2) + 2030 * h2(2 * e))
            print('  rand', T, int(mp.ceil(lo)), int(mp.ceil(hi)), float(mp.ceil(lo) / (4096 * T) * 100))
        # feasible sums and magnitudes
        sums = set(); mags = set()
        for x in HOT:
            for y in HOT:
                if y > x: break
                c = S - m - x - y
                if c < cmin: continue
                for z in HOT[bisect.bisect_left(HOT, S - x - y):bisect.bisect_right(HOT, y)]:
                    sums.add(x + y + z); mags.update((x, y, z))
        print('  feasible sums', len(sums), 'magnitudes', len(mags))
