"""Independent recount for Rounds 6-7 (written without reading the round scripts)."""
import itertools, math, sys
import numpy as np
import mpmath as mp
mp.mp.dps = 60
out = {}

# ---------- 1. C2 covering number: brute force vs formula ----------
def halfcubes(r):
    T = 1 << r
    hs = []
    for i in range(r):
        for s in (0, 1):
            hs.append(sum(1 << x for x in range(T) if ((x >> i) & 1) == s))
    return hs

def min_clique_cover_component(verts, adj):
    # exact via complement colouring on small components (brute force)
    verts = list(verts)
    n = len(verts)
    if n == 1:
        return 1
    idx = {v: k for k, v in enumerate(verts)}
    A = [[(verts[b] in adj[verts[a]]) for b in range(n)] for a in range(n)]
    for k in range(1, n + 1):
        col = [-1] * n
        def bt(i):
            if i == n:
                return True
            for c in range(k):
                if all(col[j] != c or A[i][j] for j in range(i)):
                    col[i] = c
                    if bt(i + 1):
                        return True
            col[i] = -1
            return False
        if bt(0):
            return k
    return n

def C2_brute(r):
    T = 1 << r
    full = (1 << T) - 1
    hs = halfcubes(r)
    adj = {s: set() for s in range(1 << T)}
    for s in range(1 << T):
        for h in hs:
            if s & h == 0:
                adj[s].add(s | h); adj[s | h].add(s)
    adj[0].add(full); adj[full].add(0)
    seen = set(); total = 0; maxcomp = 0
    for s in range(1 << T):
        if s in seen:
            continue
        comp = {s}; stack = [s]
        while stack:
            v = stack.pop()
            for w in adj[v]:
                if w not in comp:
                    comp.add(w); stack.append(w)
        seen |= comp
        maxcomp = max(maxcomp, len(comp))
        total += min_clique_cover_component(comp, adj)
    return total, maxcomp

def C2_formula(r):
    T = 1 << r
    def A(k):
        return sum((-1) ** (j + 1) * math.comb(r, j) * 2 ** j * math.comb(2 ** (r - j), k) for j in range(1, r + 1))
    M = sum(A(k) for k in range(1, T // 4))
    Q = A(T // 4)
    return 2 ** T - (2 * M + Q + 2)

for r in (2, 3, 4):
    f = C2_formula(r)
    b = C2_brute(r) if r <= 4 else None
    out[f"C2_r{r}"] = (f, b)
    print("C2", r, f, b)

# ---------- 2. essential-face lemma, exhaustive r=3 ternary, r=4 boolean ----------
def essential(g, r, coords=None):
    T = 1 << r
    return [i for i in range(r) if any(g[x] != g[x ^ (1 << i)] for x in range(T))]

def has_fully_essential_face(g, r, k):
    for dirs in itertools.combinations(range(r), k):
        rest = [i for i in range(r) if i not in dirs]
        for base_bits in range(1 << len(rest)):
            base = sum(((base_bits >> t) & 1) << rest[t] for t in range(len(rest)))
            pts = {}
            ok = True
            for d in dirs:
                ch = False
                for sub in range(1 << k):
                    x = base + sum(((sub >> t) & 1) << dirs[t] for t in range(k))
                    if g[x] != g[x ^ (1 << d)]:
                        ch = True; break
                if not ch:
                    ok = False; break
            if ok:
                return True
    return False

bad = 0
for g in itertools.product((-1, 0, 1), repeat=8):
    e = len(essential(g, 3))
    for k in range(1, e + 1):
        if not has_fully_essential_face(g, 3, k):
            bad += 1
cnt4 = 0
for gi in range(1 << 16):
    g = [(gi >> x) & 1 for x in range(16)]
    e = len(essential(g, 4))
    for k in range(1, e + 1):
        if not has_fully_essential_face(g, 4, k):
            bad += 1
print("essential-face failures", bad)
out["essential_face_failures"] = bad

# ---------- 3. junta bound sanity (Bessel) by random tests ----------
rng = np.random.default_rng(1)
def Wmat(r, rho):
    p = (1 + rho) / 2
    K = np.array([[p, 1 - p], [1 - p, p]])
    W = np.array([[1.0]])
    for _ in range(r):
        W = np.kron(W, K)
    return W
viol = 0
for trial in range(300):
    r = 5; rho = rng.uniform(0.3, 0.95)
    W = Wmat(r, rho)
    g = rng.integers(-1, 2, size=32).astype(float)
    J = np.array([(-1) ** bin(x).count("1") for x in range(32)], float)
    h = J * (W @ (J * g)); P = rho ** r
    c = np.max(np.abs(h)) / P
    lim = 4 * c * c * rho * rho / (1 - rho * rho)
    for x in range(32):
        s = sum((g[x] - g[x ^ (1 << i)]) ** 2 for i in range(r))
        if s > lim + 1e-9:
            viol += 1
print("Bessel sensitivity violations", viol)
out["bessel_violations"] = viol

# ---------- 4. order counts ----------
def log2fact(n):
    return mp.log(mp.factorial(n), 2)
def order_bits(T):
    n0 = 14641
    gs = [n0] * (T // n0) + ([T % n0] if T % n0 else [])
    tot = mp.mpf(0)
    for n in gs:
        tot += log2fact(n) - (n - bin(n).count("1"))
    return len(gs), int(mp.ceil(tot)), tot
for T in (2 ** 17, 2 ** 19, 2 ** 20):
    g, b, raw = order_bits(T)
    out[f"order_{T}"] = (g, b)
    print("order", T, g, b, float(raw - mp.floor(raw)))

# ---------- 5. joint count ----------
def Nd(d):
    num = 29824 ** d; den = d * 233 * 97793 + 1
    return -(-num // den)
assert Nd(3) >= 388073
N123 = Nd(123)
for T in (2 ** 17, 2 ** 19, 2 ** 20):
    g = T // 3
    val = g * (mp.log(3, 2) + 3 * mp.log(N123, 2) + 381 * mp.log(65279, 2))
    b = int(mp.ceil(val))
    out[f"joint_{T}"] = (b, float(mp.mpf(b) / (T * 256 * 16) * 100))
    print("joint", T, b, float(mp.mpf(b) / (T * 4096) * 100), float(val - mp.floor(val)))

# ---------- 6. midpoint representative ----------
def fl32(x):
    x = mp.mpf(x)
    if x == 0:
        return x
    e = mp.floor(mp.log(abs(x), 2))
    if e < -126:
        e = -126
    q = mp.mpf(2) ** (e - 23)
    n = x / q
    fn = mp.floor(n); fr = n - fn
    if fr > 0.5 or (fr == 0.5 and int(fn) % 2 == 1):
        fn += 1
    return fn * q
def bits32(x):
    return hex(int(np.array([float(x)], dtype=np.float32).view(np.uint32)[0]))
x = mp.mpf(-6281438) / 2 ** 18
y = mp.mpf(-10795972) / 2 ** 18
N = fl32(fl32(mp.exp(x)) * 1)
S = fl32(fl32(mp.exp(y)) * 1)
ulpN = mp.mpf(2) ** (mp.floor(mp.log(N, 2)) - 23)
pair_first = fl32(N + fl32(S + S))
n_first = fl32(fl32(N + S) + S)
def bf16(v):
    v = mp.mpf(v); e = mp.floor(mp.log(abs(v), 2)); q = mp.mpf(2) ** (e - 7)
    n = v / q; fn = mp.floor(n); fr = n - fn
    if fr > 0.5 or (fr == 0.5 and int(fn) % 2 == 1):
        fn += 1
    return fn * q
print("N", bits32(N), "S", bits32(S), "S/ulp", float(S / ulpN))
print("pair-first bf16", float(bf16(pair_first)), "N-first bf16", float(bf16(n_first)))
out["midpoint"] = (bits32(N), bits32(S), float(S / ulpN), float(bf16(pair_first)) != float(bf16(n_first)))
print(out)
