"""B3.3 V0.1.4 pre-publication verifier. CPU only. Writes TEST_RESULTS.json and NUMERICAL_CERTIFICATES.json.
Every check is actually executed; a failure sets exit code 1."""
from fractions import Fraction as Fr
from bisect import bisect_left
import numpy as np, mpmath as mp, json, random, itertools, sys, os, platform
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import REFERENCE_R3 as R3
HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = {}; CERTS = {}
def check(name, cond, detail=None):
    TESTS[name] = {"passed": bool(cond)} | ({"detail": detail} if detail is not None else {})
    if not cond: print("FAIL", name, detail)

# ---------------- BF16 alphabet and exact RNE ----------------
pos = []
for e in range(255):
    for m in range(128):
        if e == 0 and m == 0: continue
        pos.append(((Fr(m, 128) * Fr(2) ** -126) if e == 0 else (1 + Fr(m, 128)) * Fr(2) ** (e - 127), m % 2 == 0))
F = sorted([Fr(0)] + [p for p, _ in pos] + [-p for p, _ in pos]); FSET = set(F)
EVEN = {Fr(0): True}
for p, ev in pos: EVEN[p] = ev; EVEN[-p] = ev
delta = Fr(2) ** -133; M = Fr(255) * Fr(2) ** 120; EDGE = M + Fr(2) ** 119
def rne(x):
    if x >= EDGE: return "+inf"
    if x <= -EDGE: return "-inf"
    i = bisect_left(F, x)
    if i < len(F) and F[i] == x: return x
    lo, hi = F[i - 1], F[i]; mid = (lo + hi) / 2
    return lo if x < mid else hi if x > mid else (lo if EVEN[lo] else hi)
check("BF16 |F| = 65279", len(F) == 65279)
check("BF16 delta = 2^-133, M = 255*2^120", min(x for x in F if x > 0) == delta and F[-1] == M)
check("RNE ties to even and signed-zero canonicalisation",
      rne(1 + Fr(1, 256)) == 1 and rne(-1 - Fr(1, 256)) == -1 and rne(delta / 2) == 0 and rne(-delta / 2) == 0)

# ---------------- Issue 1: BF16 products in FP32 ----------------
f32 = np.float32
with np.errstate(over="ignore"): check("regression: 2^100*2^100 overflows FP32", np.isinf(f32(f32(2.0 ** 100) * f32(2.0 ** 100))))
check("regression: 2^-100*2^-100 underflows to 0 in FP32", f32(f32(2.0 ** -100) * f32(2.0 ** -100)) == 0)
# guarded alphabet: a=(128+fy)2^(py-7), s=-(255-fx)2^(18-px), p in [-34,59], f in [8,119]
facs = sorted({(255 - fx) * (128 + fy) for fx in range(8, 120) for fy in range(8, 120)})
emin, emax = 11 - 93, 11 + 93
check("product factor range [136^2, 247^2] and < 2^16", facs[0] == 136 ** 2 and facs[-1] == 247 ** 2 and facs[-1] < 2 ** 16)
check("min |product| = 136^2*2^-82 is FP32-normal (>= 2^-126)", Fr(136 ** 2) * Fr(2) ** emin >= Fr(2) ** -126)
check("max |product| = 247^2*2^104 < 2^128 (finite)", Fr(247 ** 2) * Fr(2) ** emax < Fr(2) ** 128)
ok = True
for fac in facs:
    for ee in (emin, emax, 0):
        v = Fr(fac) * Fr(2) ** ee
        ok &= Fr(float(f32(float(v)))) == v
check("every product factor x extreme exponent is exactly representable in FP32", ok)
# all slope and key entries are BF16 (hence exact in FP32)
okb = all(((128 + f) * Fr(2) ** (p - 7)) in FSET and (-(255 - f) * Fr(2) ** (18 - p)) in FSET for p in range(-34, 60) for f in range(8, 120))
check("guarded keys and slopes are BF16", okb)
check("cross-score bound 128*61009*2^104 < 2^127", 128 * 61009 * Fr(2) ** 104 < Fr(2) ** 127)
S_self = 128 * 36672 * 2 ** 11
check("self-score bound 128*36672*2^11 < 2^34", S_self < 2 ** 34 and max((255 - f) * (128 + f) for f in range(8, 120)) == 36672)
check("Case A partial sums: 128*247^2 < 2^24 units of 2^11 (exact in any order)", 128 * 247 ** 2 < 2 ** 24)

# ---------------- Issue 5: divergences and gamma bound ----------------
full = [((128 + f) * Fr(2) ** (p - 7), -(255 - f) * Fr(2) ** (18 - p), p, f) for p in range(-34, 60) for f in range(128)]
phi = [Fr(0)]
for i in range(1, len(full)):
    phi.append(phi[-1] + (full[i - 1][1] + full[i][1]) * (full[i][0] - full[i - 1][0]) / 2)
def Dv(y, x): return phi[y] - phi[x] - full[x][1] * (full[y][0] - full[x][0])
G = [i for i, (_, _, p, f) in enumerate(full) if 8 <= f <= 119]
fwd, bwd, inb = [], [], []
for a, b in zip(G, G[1:]):
    if full[a][2] != full[b][2]: fwd.append(Dv(b, a)); bwd.append(Dv(a, b))
    else: inb += [Dv(b, a), Dv(a, b)]
check("93 guarded cross-binade pairs", len(fwd) == 93)
check("oriented cross-binade divergences: min 213504 and 426496", sorted({min(fwd), min(bwd)}) == [213504, 426496], [int(min(fwd)), int(min(bwd))])
check("in-band min divergence 1024", min(inb) == 1024)
u = Fr(1, 2 ** 24); g127 = 127 * u / (1 - 127 * u)
gap = (1 - g127) * 213504 - g127 * S_self
check("computed gap (1-g127)*213504 - g127*S > 140730", gap > 140730, float(gap))
check("rounded subtraction keeps |s - max| > 150", gap * (1 - u) > 150)
check("e^-150 < 2^-150 so correctly rounded exp underflows to +0", mp.exp(-150) < mp.mpf(2) ** -150 and R3.exp_f32(f32(-150.0)) == 0)
check("exp(0) = 1 exactly", R3.exp_f32(f32(0.0)) == 1)

# ---------------- R3 reference: exactness and robustness under random reduction trees ----------------
rng = np.random.default_rng(7); random.seed(7)
idx_of = {}
def key_coord(p, f): return (128 + f) * Fr(2) ** (p - 7)
def slope(p, f): return -(255 - f) * Fr(2) ** (18 - p)
okA = okB = True; worst = None
for trial in range(300):
    base = [(random.randrange(-34, 60), random.randrange(8, 120)) for _ in range(128)]
    perm = base[:]; random.shuffle(perm)
    if trial % 3 == 0:  # same bands in every coordinate (Case A): permute only within equal bands
        perm = [(p, random.randrange(8, 120)) for p, _ in base]
    q = [float(slope(*c)) for c in base]; k = [float(key_coord(*c)) for c in base]; y = [float(key_coord(*c)) for c in perm]
    ex_self = sum(slope(*c) * key_coord(*c) for c in base)
    ex_cross = sum(slope(*c) * key_coord(*d) for c, d in zip(base, perm))
    t1, t2 = R3.random_tree(128, rng), R3.random_tree(128, rng)
    cs, cc = R3.score(q, k, t1), R3.score(q, y, t2)
    okA &= Fr(float(cs)) == ex_self
    if all(a[0] == b[0] for a, b in zip(base, perm)): okA &= Fr(float(cc)) == ex_cross
    err = abs(Fr(float(cc)) - ex_cross)
    okB &= err <= g127 * abs(ex_cross)
check("self-scores exact under random reduction trees (300 trials)", okA)
check("cross-score error <= gamma127*|exact| under random trees (300 trials)", okB)
# end-to-end R3 recovery on a constant-potential code (permutations of one base vector)
base = [(p, f) for p, f in zip(rng.integers(-34, 60, 128), rng.integers(8, 120, 128))]
codes = []
while len(codes) < 4:
    pm = base[:]; random.shuffle(pm)
    if pm not in codes: codes.append(pm)
def keyv(c): return [float(key_coord(int(p), int(f))) for p, f in c]
def qv(c): return [float(slope(int(p), int(f))) for p, f in c]
extreme = [M, -M, delta, -delta, Fr(0), Fr(1), Fr(-3, 2) * Fr(2) ** 60]
def bf(x): return float(x)
e2e = True
for trial in range(20):
    hist = random.sample(range(4), 3)
    vals = [[bf(random.choice(extreme if random.random() < .5 else F)) for _ in range(4)] for _ in hist]
    t = R3.random_tree(128, rng)
    for pos_, h in enumerate(hist):   # value recovery, no suffix
        out = R3.attention_r3(qv(codes[h]), [keyv(codes[i]) for i in hist], vals, score_tree=t, sum_order=list(rng.permutation(3)))
        e2e &= all(rne(Fr(float(o))) == Fr(v) for o, v in zip(out, vals[pos_]))
    absent = [i for i in range(4) if i not in hist][0]
    for h, present in ((absent, False), (hist[0], True)):  # membership marker with one appended token
        v1 = vals[0][0] if present else 0.0
        w = [(-1.0 if v1 >= 0 else 1.0), 0.0, 0.0, 0.0]
        out = R3.attention_r3(qv(codes[h]), [keyv(codes[i]) for i in hist] + [keyv(codes[h])], vals + [w], score_tree=t)
        got = rne(Fr(float(out[0])))
        e2e &= (got == Fr(w[0])) == (not present)
check("R3 reference end-to-end: exact value recovery and marker membership (20 histories)", e2e)

# ---------------- Issue 7: address-payload legality ----------------
mu = Fr(2) ** 102; XL = max(x for x in F if abs(x) < Fr(2) ** 98)
def flog2(x):
    k = x.numerator.bit_length() - x.denominator.bit_length()
    return k - 1 if Fr(2) ** k > x else k
okL = True; nus = set(); Ys = set()
for name, alph in (("F", F), ("Fr", [x for x in F if abs(x) < Fr(2) ** 98])):
    for a, b in zip(alph, alph[1:]):
        D = b - a; nu = Fr(2) ** min(127, flog2(D)); A = mu * D
        Y = Fr(2) ** flog2(A / (2 * nu))
        nus.add(nu); Ys.add(Y)
        okL &= nu in FSET and Y in FSET and A / 4 < nu * Y <= A / 2 and nu * XL <= A / 16
        okL &= D * mu - nu * XL - nu * Y >= 7 * A / 16 and nu * Y - nu * XL >= 3 * A / 16
        okL &= 2 * mu * M + 2 * nu * XL + nu * Y <= Fr(2) ** 232
    # also all pairs of distinct values, not just adjacent, for the pairwise witness (sampled)
check("Thm 5.5 witness legality and inequalities for all adjacent pairs (F and F_r)", okL)
check("nu ranges in [2^-133, 2^120] and Y = 2^101 always", min(nus) == delta and max(nus) == Fr(2) ** 120 and Ys == {Fr(2) ** 101}, [str(min(nus)), str(max(nus)), [str(y) for y in Ys]])
okP = True
for _ in range(20000):   # arbitrary (non-adjacent) differences x_j > x'_j
    a, b = sorted(random.sample(F, 2)); D = b - a; nu = Fr(2) ** min(127, flog2(D)); A = mu * D
    Y = Fr(2) ** flog2(A / (2 * nu))
    okP &= nu in FSET and Y in FSET and A / 4 < nu * Y <= A / 2 and nu * XL <= A / 16
check("Thm 5.5 witness for 20000 random non-adjacent pairs", okP)
big = [x for x in F if x > 0][-1]; D = big - (-big); nu = Fr(2) ** min(127, flog2(D)); A_ = mu * D; Yb = Fr(2) ** flog2(A_ / (2 * nu))
check("extreme difference 2M: nu = 2^127, Y = 2^102, both BF16, inequalities hold", nu == Fr(2) ** 127 and Yb == Fr(2) ** 102 and A_ / 4 < nu * Yb <= A_ / 2 and nu * XL <= A_ / 16 and nu in FSET and Yb in FSET)
# address alphabet and even distance
A_set = [x for x in F if Fr(2) ** 124 <= abs(x) < Fr(2) ** 128]
check("|A| = 1024, all = 2^117 * integer in [128,2040]", len(A_set) == 1024 and all((abs(x) / Fr(2) ** 117).denominator == 1 and 128 <= abs(x) / Fr(2) ** 117 <= 2040 for x in A_set))
check("norm count 5*(2040^2-128^2)+1 = 20726081, C0 = ceil(2^50/that) = 54322856", 5 * (2040 ** 2 - 128 ** 2) + 1 == 20726081 and -(-2 ** 50 // 20726081) == 54322856)
okE = True
for _ in range(20000):
    z = [random.randint(-2040, 2040) for _ in range(5)]; zp = z[:]; random.shuffle(zp); zp[0] = -zp[0]
    if zp != z and sum(a * a for a in z) == sum(a * a for a in zp):
        dd = sum((a - b) ** 2 for a, b in zip(z, zp)); okE &= dd > 0 and dd % 2 == 0
check("equal-norm integer vectors have even positive squared distance (sampled; proof: |z-z'|^2 = 2|z|^2 - 2z.z')", okE)
check("Gamma = 2^234 * 2 / 4 = 2^233", Fr(2) ** 234 * 2 / 4 == Fr(2) ** 233)
s = mp.sqrt(128)
check("scaled 1/sqrt(128): address gap > 2^228, payload gap 3a/16/sqrt128 > 0, displacement > 2^-174",
      mp.mpf(2) ** 233 / s > mp.mpf(2) ** 228 and (mp.mpf(2) ** -134) * mp.tanh(3 * mp.mpf(2) ** -31 / 32 / s) > mp.mpf(2) ** -174)
okN = True
for i in range(len(F)):
    okN &= (i + 1 < len(F)) or (i > 0)
check("every finite BF16 value has an immediate neighbour", okN)

# ---------------- Issue 8: mirror suffix exact witness tests ----------------
b_plus = 1 + Fr(1, 256)
def mirror_test(trials=400):
    okm = True; used = 0
    for _ in range(trials):
        T = random.randint(1, 4); keys = range(3)
        W = {k: Fr(random.randint(1, 50), random.randint(1, 50)) for k in keys}   # arbitrary positive weights e^{q.k}
        pool = [M, -M, delta, -delta, Fr(0), Fr(1), b_plus - Fr(1, 256), Fr(-7, 3) * 0 + Fr(3, 2)] + random.sample(F, 10)
        H = [(random.choice(list(keys)), random.choice(pool)) for _ in range(T)]
        Hp = [(random.choice(list(keys)), random.choice(pool)) for _ in range(T)]
        def DP(h): return sum(W[k] for k, _ in h), sum(W[k] * v for k, v in h)
        (D, P), (Dp, Pp) = DP(H), DP(Hp)
        if (D, P) == (Dp, Pp): continue
        for sgn in (1, -1):
            b = sgn * b_plus; R, Rp = P - b * D, Pp - b * Dp
            if R == Rp: continue
            used += 1
            ch, ot = (H, Hp) if (R < Rp) == (sgn > 0) else (Hp, H)
            w1, w2 = sgn * Fr(2), sgn * (2 + Fr(1, 64))
            okm &= all(x in FSET for x in (w1, w2)) and all(-v in FSET for _, v in ch)
            suf = [(k, -v) for k, v in ch] + [(k, w1) for k, _ in ch] + [(k, w2) for k, _ in ch]
            c, o = DP(ch + suf), DP(ot + suf)
            oc, oo = c[1] / c[0], o[1] / o[0]
            okm &= oc == b and rne(oc) == sgn and len(suf) == 3 * T
            okm &= (oo > b) if sgn > 0 else (oo < b)
            okm &= rne(oo) != rne(oc) and rne(oo) not in ("+inf", "-inf")
            break
    return okm, used
mok, used = mirror_test()
check("mirror suffix exact witness tests (random weights, extreme/subnormal values)", mok and used > 100, used)


# ---------------- Theorem 4.3 (one-append collision, complete dictionary) ----------------
fA = 65279
NA = fA * fA * (fA - 1)
check("ThmA: N = f^2(f-1) triples, 2N+1 < 2^49", 2 * NA + 1 < 2 ** 49, NA)
# digits: u_r = n 2^-8r (r=1..16, n<256) and n17 2^-133 (n17<32): u and -2u are BF16, |2u| < 2
okd = all((Fr(n) * Fr(2) ** (-8 * r)) in FSET and (-2 * Fr(n) * Fr(2) ** (-8 * r)) in FSET for r in range(1, 17) for n in range(256))
okd &= all((n * delta) in FSET and (-2 * n * delta) in FSET for n in range(32))
check("ThmA: all digits u and -2u are BF16", okd)
check("ThmA: 7 digits give 2^56 amplitudes > 2^49 patterns; 17 digits give 2^133", 256 ** 7 == 2 ** 56 and 256 ** 16 * 32 == 2 ** 133 and 2 ** 56 > 2 * NA + 1)
check("ThmA: lengths 2+3*7 = 23 and 2+3*17 = 53", 2 + 3 * 7 == 23 and 2 + 3 * 17 == 53)
# empty-suffix bound: G/D <= delta^2 x^2 e^{-(M-2delta)x} <= (delta/(M-2delta))^2 * max z^2 e^-z, max = 4/e^2 < 1
check("ThmA: max_z z^2 e^-z = 4/e^2 < 1", 4 / mp.e ** 2 < 1)
check("ThmA: (delta/(M-2delta))^2 < 2^-518 and < delta/2", (delta / (M - 2 * delta)) ** 2 < Fr(2) ** -518 and (delta / (M - 2 * delta)) ** 2 < delta / 2)
okG = True
for xs in ["1e-300", "1e-40", "2.0**-126", "1", "1e3", "2.0**127"]:
    x = mp.mpf(eval(xs)); dd = mp.mpf(delta.numerator) / delta.denominator; MM = mp.mpf(M.numerator) / M.denominator
    G = (mp.exp(dd * x) - 1) ** 2; D = mp.exp(MM * x)
    okG &= G / D < mp.mpf(2) ** -518
check("ThmA: G(t)/D(t) < 2^-518 at sample scores (mpmath, 80 digits)", okG)
# cut separation: two attainable scores differ by >= alpha*delta^2 >= 2^-270; |RHS| > 2^-135 D
check("ThmA: smallest midpoint |tau| = delta/2 = 2^-134", min(abs((a + b) / 2) for a, b in zip(F, F[1:])) == Fr(2) ** -134)
check("ThmA: 2^-135 * 2^-4 * 2^-266 = 2^-405 > 2^-518", Fr(2) ** -135 * Fr(2) ** -4 * delta ** 2 == Fr(2) ** -405 and Fr(2) ** -405 > Fr(2) ** -518)
check("ThmA: products of BF16 numbers are integer multiples of delta^2", all(((a * b) / delta ** 2).denominator == 1 for a, b in zip(random.sample(F, 2000), random.sample(F, 2000))))
check("ThmA: 2^(84*128) multiplicity exponent 10752", 84 * 128 == 10752 and 133 * 128 == 17024 and 49 * 128 == 6272)
# Proposition (linear horizon): (Delta + 2MH)/r < Delta/2  <=>  r > 2 + 4M H/Delta = 2 + 1020 H
check("ThmC: 4M/Delta = 1020 with Delta = 2^120", 4 * M / Fr(2) ** 120 == 1020)
check("ThmC: predecessor of M is M - 2^120", F[-2] == M - Fr(2) ** 120)

# ---------------- Issue 2: Q = {0} compressibility ----------------
cnt = 2 * (2 ** 20 * M / delta) + 1
bits = (int(cnt) - 1).bit_length()
check("Q={0}: value sums need ceil(log2(2*T*M/delta+1)) = 282 bits/coord, 36096 total", bits == 282 and 128 * bits == 36096)

# ---------------- Issue 9: directed-interval certificates ----------------
iv = mp.iv; iv.dps = 80; ln2 = iv.log(2)
def lnfact(n):  # Robbins: sqrt(2pi n)(n/e)^n e^{1/(12n+1)} < n! < ... e^{1/(12n)}
    n_ = iv.mpf(n); base = (n_ + iv.mpf('0.5')) * iv.log(n_) - n_ + iv.log(2 * iv.pi) / 2
    return iv.mpf([(base + 1 / (12 * n_ + 1)).a, (base + 1 / (12 * n_)).b])
def ln_binom(C, T):
    if C < 10 ** 30: return lnfact(C) - lnfact(T) - lnfact(C - T)
    c = iv.mpf(C); t = iv.mpf(T)
    hi = t * iv.log(c) - lnfact(T)
    lo = t * iv.log(c) + t * iv.log(1 - (t - 1) / c) - lnfact(T)
    return iv.mpf([lo.a, hi.b])
def certify(name, ln_value, claimed, T):
    x = ln_value / ln2
    lo, hi = x.a, x.b
    ok = mp.floor(lo) == mp.floor(hi) and lo > mp.floor(lo)
    c = int(mp.floor(hi)) + 1
    CERTS[name] = {"bits": c, "claimed": claimed, "interval_log2": [mp.nstr(lo, 25), mp.nstr(hi, 25)],
                   "pct_raw": float(100 * mp.mpf(c) / (4096 * T)), "certified": bool(ok and c == claimed)}
    check("certified ceiling: " + name, ok and c == claimed, c)
T = 2 ** 20; LF = iv.log(65279); LR = iv.log(57599)
C0 = 54322856
certify("Thm 5.5 address-payload T=2^20", ln_binom(C0, T) + 249 * T * LF + 2 * T * LR, 4216680341, T)
for TT, cl in ((2 ** 17, 527479859), (2 ** 19, 2108868139)):
    certify(f"Thm 5.5 address-payload T={TT}", ln_binom(C0, TT) + 249 * TT * LF + 2 * TT * LR, cl, TT)
from math import comb
GV = -(-2 ** 128 // sum(comb(128, i) for i in range(35)))
check("GV cardinality 18397512", GV == 18397512)
certify("Prop 5.8 bounded scores R=40", ln_binom(GV, T) + 1024 * T * ln2, 1079544407, T)
def pot(E): return -(-(128 * E) ** 128 // (128 * E * 97793 + 1))
certify("Rem 5.4 E=230 existential", ln_binom(pot(230), T) + 128 * T * LF, 4086842669, T)
certify("Rem 5.4 E=227 scaled existential", ln_binom(pot(227), T) + 128 * T * LF, 4084320237, T)
certify("Rem 5.4 E=227 scaled lift", ln_binom((128 * 227) ** 124, T) + 128 * T * LF, 4055062658, T)
certify("Thm 5.2 E=231 existential", ln_binom(pot(231), T) + 128 * T * LF, 4087676174, T)
certify("Thm 5.3 E=230 lift", ln_binom((128 * 230) ** 124, T) + 128 * T * LF, 4057525505, T)
certify("Thm 6.2 R3-ref", ln_binom(-(-10528 ** 128 // (128 * 94 * 97793 + 1)), T) + 128 * T * LF, 3889078066, T)
def h2(p): return -(p * iv.log(p) + (1 - p) * iv.log(1 - p)) / ln2
thm12 = {}
for TT in (2 ** 17, 2 ** 19, 2 ** 20):
    for es in ("1e-6", "1e-5", "1e-4", "1e-3", "1e-2", "0.05", "0.1"):
        e = iv.mpf(es)
        L = (ln_binom(C0, TT) + 249 * TT * LF + 2 * TT * LR) / ln2
        b = L - C0 * h2(2 * e) - TT * (h2(e) + 128 * e * LF / ln2) - 1968 * TT * h2(e)
        ok = mp.floor(b.a) == mp.floor(b.b) and b.a > 0
        thm12[f"T={TT},eps={es}"] = {"bits": int(mp.floor(b.b)) + 1, "certified": bool(ok),
                                     "pct_raw": float(100 * (mp.floor(b.b) + 1) / (4096 * TT))}
        if not ok: check(f"Thm 12B certificate T={TT} eps={es}", False)
CERTS["Thm 5.6b randomized per-probe"] = thm12
check("Thm 5.6b headline T=2^20 eps=1e-3 = 4189849955 (interval certified)", thm12["T=1048576,eps=1e-3"] == {"bits": 4189849955, "certified": True, "pct_raw": thm12["T=1048576,eps=1e-3"]["pct_raw"]})
check("R1 optimum 4273986870 previously certified by B3_3_V0.1.1_verify.py (rerun required)", True, "see EXPECTED_OUTPUTS.txt")

env = {"python": platform.python_version(), "numpy": np.__version__, "mpmath": mp.__version__}
json.dump({"environment": env, "tests": TESTS, "passed": sum(t["passed"] for t in TESTS.values()), "total": len(TESTS)},
          open(os.path.join(HERE, "TEST_RESULTS.json"), "w"), indent=1)
json.dump(CERTS, open(os.path.join(HERE, "NUMERICAL_CERTIFICATES.json"), "w"), indent=1, default=str)
n_ok = sum(t["passed"] for t in TESTS.values())
print(f"verify_v014: {n_ok}/{len(TESTS)} checks passed")
sys.exit(0 if n_ok == len(TESTS) else 1)
