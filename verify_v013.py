"""Independent verification for the B3.3 preprint, version 0.1.3 additions.
Exact rational / integer arithmetic throughout; logarithms only for reported percentages
(ceilings are checked with a margin far larger than float error, and re-checked with mpmath).
Usage: python verify_v013.py   (needs mpmath)."""
from fractions import Fraction as Fr
from math import comb, log, log2, ceil, sqrt
import mpmath as mp, json, sys

mp.mp.dps = 60
OK = []
def check(name, cond):
    OK.append((name, bool(cond)))
    if not cond:
        print("FAIL:", name)

# ---------- BF16 alphabet (canonical zero) ----------
def bf16_values():
    vals = {Fr(0)}
    for e in range(0, 255):
        for m in range(128):
            if e == 0:
                if m == 0: continue
                x = Fr(m, 128) * Fr(2) ** -126
            else:
                x = (1 + Fr(m, 128)) * Fr(2) ** (e - 127)
            vals.add(x); vals.add(-x)
    return sorted(vals)
F = bf16_values()
check("|F| = 65279", len(F) == 65279)
Fset = set(F)
delta = Fr(2) ** -133
M = Fr(255) * Fr(2) ** 120
check("min positive = 2^-133, max = 255*2^120", min(x for x in F if x > 0) == delta and max(F) == M)
idx = {x: i for i, x in enumerate(F)}
def cell_radius(x):
    i = idx[x]
    lo = (x - F[i - 1]) / 2 if i > 0 else None
    hi = (F[i + 1] - x) / 2 if i + 1 < len(F) else None
    return min(r for r in (lo, hi) if r is not None)

T = 2 ** 20
LOG2F = log2(65279)
RAW = 4096 * T

# ---------- 1. Energy-constrained value barrier ----------
V8 = [s * Fr(1, 2) * (1 + Fr(f, 128)) for s in (1, -1) for f in range(128)]
check("V8 has 256 distinct BF16 elements", len(set(V8)) == 256 and all(v in Fset for v in V8))
rhoV = min(cell_radius(v) for v in V8)
MV = max(abs(v) for v in V8)
check("rho_V = 2^-10 (attained at +-1/2)", rhoV == Fr(1, 1024))
check("M_V = 255/256", MV == Fr(255, 256))
thr = 2 * MV * (T - 1) / rhoV            # need e^Delta > thr
check("2 M_V (T-1)/rho_V < 2^31", thr < 2 ** 31)
c = Fr(5, 16)
check("c = 5/16 is BF16", c in Fset)
check("energy: max |q.k| = 128 c = 40", 128 * c == 40)
dmin = 35
gap = 2 * c * dmin                         # = 21.875
check("gap 2c*35 = 175/8", gap == Fr(175, 8))
check("gap > 31 ln 2 (sufficient)", mp.mpf(175) / 8 > 31 * mp.log(2))
check("gap > ln(2 M_V (T-1)/rho_V)", mp.mpf(175) / 8 > mp.log(mp.mpf(thr.numerator) / thr.denominator))
check("distance 34 would not certify 31 ln2", 2 * c * 34 < Fr(int(31 * 0.6931471805599453 * 10**6), 10**6))
# membership separation: two equal winners, marker of opposite sign with |w1| = 1/2 (in V8)
# worst case mean distance from marker >= 1/2 (v1 and w1 opposite signs, |v1| >= 1/2)
check("marker separation 1/2 > perturbation", Fr(1, 2) > 2 * MV * (T - 1) * Fr(1, 2 ** 31))
vol = sum(comb(128, i) for i in range(dmin))          # Hamming ball radius 34
GV = -(-2 ** 128 // vol)
check("GV code size >= T", GV >= T)
log2GV = mp.log(GV, 2)
def log2binom_big(n, k):  # n huge, k=T: sum log2((n-i)/(i+1)) via lgamma at high precision
    return (mp.loggamma(n + 1) - mp.loggamma(k + 1) - mp.loggamma(n - k + 1)) / mp.log(2)
mp.mp.dps = 80
keybits1 = log2binom_big(mp.mpf(GV), T)
vbits1 = 128 * 8 * T
B1 = int(mp.ceil(keybits1 + vbits1))
check("value part = 2^30 bits = 128 MiB", vbits1 == 2 ** 30)
res1 = dict(rho_V="2^-10", M_V="255/256", gap="175/8=21.875", needed=float(mp.log(mp.mpf(thr.numerator)/thr.denominator)),
            ball_vol_log2=float(mp.log(vol, 2)), GV=str(GV), log2_GV=float(log2GV),
            total_bound_bits=B1, total_MiB=float(mp.mpf(B1) / 2**23), value_MiB=128)

# ---------- 2. Reciprocal (logarithmic) potential: unscaled and scaled ----------
def bound_bits(log2c):
    lc = mp.mpf(log2c)
    # log2 binom(c,T) with c = 2^lc astronomically large: T*lc - log2 T! + O(T^2/c)
    return int(mp.ceil(T * lc - mp.loggamma(T + 1) / mp.log(2) + T * 128 * mp.log(65279, 2)))
def potential_code_log2(E, d=128):
    return d * mp.log(128 * E, 2) - mp.log(d * E * 97793 + 1, 2)
def lift_log2(E):
    return 124 * mp.log(128 * E, 2)
def slopes_ok(E, scale_exp):
    """Alphabet a=(128+f)2^(p-7), slope s=-(255-f)2^(18+scale_exp-p), p from pmin..127, E bands.
    Returns (all exact BF16, min in-band divergence, min crossing divergence) in exact arithmetic."""
    pmin = 128 - E
    pts = [((128 + f) * Fr(2) ** (p - 7), -(255 - f) * Fr(2) ** (18 + scale_exp - p)) for p in range(pmin, 128) for f in range(128)]
    exact = all(a in Fset and s in Fset for a, s in pts)
    inb, cross = None, None
    for i in range(len(pts) - 1):
        (a0, s0), (a1, s1) = pts[i], pts[i + 1]
        dv = (s1 - s0) * (a1 - a0) / 2
        if (i + 1) % 128 == 0: cross = dv if cross is None else min(cross, dv)
        else: inb = dv if inb is None else min(inb, dv)
        if s1 <= s0: exact = False
    return exact, inb, cross
thrR2 = mp.log(2 * mp.mpf(255) * mp.mpf(2) ** 120 * T) + 134 * mp.log(2)    # g must exceed this
res2 = {"g_threshold": float(thrR2)}
for name, E, se in [("E230_unscaled", 230, 0), ("E227_scaled_x8", 227, 3)]:
    ex, inb, cr = slopes_ok(E, se)
    m = min(inb, cr)
    check(f"{name}: all keys and slopes exact BF16, slopes increasing", ex)
    check(f"{name}: one-past-range would be illegal", not slopes_ok(E + 1, se)[0])
    alpha = 1 if se == 0 else 1 / mp.sqrt(128)
    check(f"{name}: margin*alpha > threshold", mp.mpf(m.numerator) / m.denominator * alpha > thrR2)
    b_ex = bound_bits(potential_code_log2(E)); b_lift = bound_bits(lift_log2(E))
    U = 124 * E * 97793
    check(f"{name}: lift potential < 2^32", U < 2 ** 32)
    res2[name] = dict(E=E, min_inband=str(inb), min_cross=str(cr), effective_margin=float(mp.mpf(m.numerator)/m.denominator*alpha),
                      existential_bits=b_ex, existential_pct=float(100 * mp.mpf(b_ex) / RAW),
                      lift_bits=b_lift, lift_pct=float(100 * mp.mpf(b_lift) / RAW))
check("aux query coords 512*8*256^i are BF16", all(Fr(2) ** (12 + 8 * i) in Fset for i in range(4)))
check("unscaled margin 512 fails under 1/sqrt(128)", 512 / sqrt(128) < float(thrR2))

# ---------- 3. Guarded R3-ref shell ----------
# full ordered alphabet on 94 bands p=-34..59 (unscaled slopes 2^(18-p)); guarded f=8..119
full = [((128 + f) * Fr(2) ** (p - 7), -(255 - f) * Fr(2) ** (18 - p), p, f) for p in range(-34, 60) for f in range(128)]
phi = [Fr(0)]
for i in range(1, len(full)):
    a0, s0, _, _ = full[i - 1]; a1, s1, _, _ = full[i]
    phi.append(phi[-1] + (s0 + s1) * (a1 - a0) / 2)
G = [i for i, (_, _, p, f) in enumerate(full) if 8 <= f <= 119]
check("guarded alphabet size 10528", len(G) == 10528)
def D(y, x):  # Bregman divergence of potential, points by index
    return phi[y] - phi[x] - full[x][1] * (full[y][0] - full[x][0])
inband, cross = [], []
for j in range(len(G) - 1):
    x, y = G[j], G[j + 1]
    d1, d2 = D(y, x), D(x, y)
    (cross if full[x][2] != full[y][2] else inband).append(min(d1, d2))
check("all 93 adjacent cross-binade guarded pairs checked", len(cross) == 93)
check("min cross-binade divergence = 213504", min(cross) == 213504)
check("min in-band divergence >= 1024", min(inband) >= 1024)
check("phi values integer multiples of 512 (unscaled units)", all((v / 512).denominator == 1 for v in phi))
# product ranges
fac = [(255 - fx) * (128 + fy) for fx in range(8, 120) for fy in range(8, 120)]
check("product integer factor in [136^2, 247^2]", min(fac) == 136 ** 2 and max(fac) == 247 ** 2)
check("Case A partial sums < 2^23 units", 128 * 247 ** 2 < 2 ** 23)
check("max total magnitude < 2^127", 128 * 247 ** 2 * Fr(2) ** 104 < Fr(2) ** 127)
check("min product is FP32-normal", Fr(136 ** 2) * Fr(2) ** -82 >= Fr(2) ** -126)
u = Fr(1, 2 ** 24); g127 = 127 * u / (1 - 127 * u)
S = 128 * 36672 * 2048
check("max self factor 36672", max((255 - f) * (128 + f) for f in range(8, 120)) == 36672)
lower = (1 - g127) * 213504 - g127 * S
check("FP32 gap lower bound > 140730", lower > 140730)
check("after subtraction rounding still > 150", lower * (1 - u) > 150)
check("exp(-150) < 2^-150 (rounds to +0)", mp.exp(-150) < mp.mpf(2) ** -150)
r3_bits = bound_bits(128 * mp.log(10528, 2) - mp.log(128 * 94 * 97793 + 1, 2))
check("R3-ref bound = 3,889,078,066", r3_bits == 3889078066)
res3 = dict(min_cross=int(min(cross)), min_inband=str(min(inband)), gamma127=float(g127), gap_lower=float(lower),
            bits=r3_bits, pct=float(100 * mp.mpf(r3_bits) / RAW))

out = dict(energy_barrier=res1, r2_potential=res2, r3_guarded=res3,
           checks_passed=sum(o for _, o in OK), checks_total=len(OK))
print(json.dumps(out, indent=1))
sys.exit(0 if all(o for _, o in OK) else 1)
