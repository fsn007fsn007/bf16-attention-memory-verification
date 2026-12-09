"""Executable reference implementation of the R3-ref contract (Definition 6.1, V0.1.4).
IEEE-754 binary32 with round-to-nearest-even via numpy.float32 scalar operations (no FMA, no
flush-to-zero, gradual underflow). exp is correctly rounded: computed with mpmath at 120 digits
and rounded exactly (Fraction) to binary32; inputs here are never 0 at a tie point, since e^x is
irrational for rational x != 0, and exp(0) = 1 exactly.
A reduction order is a binary tree over indices; `tree` is a nested tuple, or None for left-to-right."""
import numpy as np
from fractions import Fraction
import mpmath as mp
mp.mp.dps = 120
f32 = np.float32

def to_f32_exact(x: Fraction):
    """Round a rational to binary32, RNE, with overflow to +-inf and gradual underflow."""
    if x == 0: return f32(0.0)
    s = -1 if x < 0 else 1; a = abs(x)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if Fraction(2) ** e > a: e -= 1
    e = max(e, -126)                      # subnormal range keeps quantum 2^-149
    q = Fraction(2) ** (e - 23)
    m = a / q; n = m.numerator // m.denominator; r = m - n
    if r > Fraction(1, 2) or (r == Fraction(1, 2) and n % 2 == 1): n += 1
    v = n * q
    if v >= Fraction(2) ** 128: return f32(s * np.inf)
    return f32(s * float(v))              # v has <= 24 significant bits: float() is exact

def exp_f32(x):
    """Correctly rounded binary32 exp of a binary32 input."""
    x = float(x)
    if x == 0.0: return f32(1.0)
    if np.isinf(x): return f32(0.0) if x < 0 else f32(np.inf)
    if x < -200: return f32(0.0)          # e^-200 << 2^-150: rounds to +0
    if x > 100: return f32(np.inf)
    v = mp.exp(mp.mpf(x)); m, e = mp.frexp(v)
    fr = Fraction(int(mp.nint(m * mp.mpf(2) ** 300))) * Fraction(2) ** (int(e) - 300)
    return to_f32_exact(fr)

def reduce_sum(xs, tree=None):
    if tree is None:
        acc = xs[0]
        for t in xs[1:]: acc = f32(acc + t)
        return acc
    def ev(t):
        if isinstance(t, int): return xs[t]
        return f32(ev(t[0]) + ev(t[1]))
    return ev(tree)

def random_tree(n, rng):
    nodes = list(range(n))
    while len(nodes) > 1:
        i, j = sorted(rng.choice(len(nodes), 2, replace=False))
        b = nodes.pop(j); a = nodes.pop(i); nodes.append((a, b))
    return nodes[0]

def score(q, k, tree=None):
    q = np.asarray(q, dtype=np.float32); k = np.asarray(k, dtype=np.float32)
    prods = [f32(q[i] * k[i]) for i in range(len(q))]
    return reduce_sum(prods, tree)

def attention_r3(q, keys, values, score_tree=None, sum_order=None):
    """Two-pass softmax. Returns the BF16-rounded output vector as Fractions (or 'inf'/'nan' strings)."""
    s = [score(q, k, score_tree) for k in keys]
    m = s[0]
    for t in s[1:]: m = max(m, t)                          # max is exact
    w = [exp_f32(f32(t - m)) for t in s]                   # FP32 RNE subtraction, correctly rounded exp
    n = len(keys); order = list(range(n)) if sum_order is None else sum_order
    D = reduce_sum([w[i] for i in order])
    out = []
    for j in range(len(values[0])):
        P = reduce_sum([f32(w[i] * f32(values[i][j])) for i in order])
        o = f32(P / D)
        out.append(o)
    return out

if __name__ == "__main__":
    print("2^100*2^100 in FP32 ->", f32(f32(2.0**100) * f32(2.0**100)))
    print("2^-100*2^-100 in FP32 ->", f32(f32(2.0**-100) * f32(2.0**-100)))
