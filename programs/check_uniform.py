"""Checks of the steps behind Theorems 5 to 9 (Sections 11 to 16 of the paper): the identity with two multipliers, the explicit bound of Theorem 5,
the two lemmas on rotating vectors, the multiplier near the open side, k(k+1) in the eigenbasis of Y, singular values on S; for integer J the bounds of
Theorem 9 (i) and (ii), the means over the orbits and the mass outside Omega. Theorem 7 is not tested directly. Less than a minute.
Spins are passed doubled, as in tools.py. Five controls violate a hypothesis on purpose and must fail."""
import math, random
from fractions import Fraction as Fr
import numpy as np
from tools import *
random.seed(11); rng = np.random.default_rng(11)

def S_and_Z(tJ, t):
    """Nodes of S, all points of R next to them, and the matrix of Z = X + Y from S to these points."""
    A, Ap, B, Bp = shape(t); S = halves(tJ, t)[0]; P = {}; e = []
    for i, (L, K) in enumerate(S):
        for p, w in (((L - 2, K), x(L, A, Ap)), ((L + 2, K), x(L + 2, A, Ap)), ((L, K - 2), x(K, B, Bp)), ((L, K + 2), x(K + 2, B, Bp))):
            if w > 0: e.append((P.setdefault(p, len(P)), i, w))
    M = np.zeros((len(P), len(S)))
    for r, c, w in e: M[r, c] = w
    return S, P, M

def sigma_S(tJ, t):
    """Smallest singular value of Z from S to T (0 if there is a kernel), and the number of nodes of S."""
    S, P, M = S_and_Z(tJ, t); M = M[[i for p, i in P.items() if p[0] - p[1] <= tJ]] if S else M
    if not S: return math.inf, 0
    return (float(np.linalg.svd(M, compute_uv=False)[-1]) if M.shape[0] >= M.shape[1] else 0.), len(S)

def spins(n, half=True):
    """Random J and outer spins (p1, p2, p3, p0), doubled; half-odd J: p1 <= p2 <= p3 in one class, p0 in the other; integer J: one class, sorted."""
    while True:
        c = random.randint(0, 1); r = sorted(2 * random.randint(1, n) - c for _ in range(4 - half))
        if half: r.append(2 * random.randint(1, n) - 1 + c)
        tJ = random.randrange(1 if half else 2, sum(r) - 1, 2)
        if 2 * max(r) <= sum(r) + tJ: return tJ, tuple(r)

# 1. The identity with two multipliers, random alpha(s), beta(d) with beta(J+1) = 0.
err = n = 0
for i in range(200):
    tJ, t = spins(7, i % 3 > 0); A, Ap, B, Bp = shape(t); S, P, M = S_and_Z(tJ, t)
    if not S: continue
    a_, b_ = {}, {tJ + 2: 0.}; al = lambda s: a_.setdefault(s, random.uniform(-1, 1)); be = lambda d: b_.setdefault(d, random.uniform(-1, 1))
    F = {v: random.uniform(-1, 1) for v in S}; f = lambda *v: F.get(v, 0.); X = lambda L: x(L, A, Ap); Y = lambda K: x(K, B, Bp)
    left = right = 0
    for (L, K), g in F.items():
        s, d = L + K, L - K
        left += g * g * (X(L) ** 2 * (al(s - 2) + be(d - 2)) - X(L + 2) ** 2 * (al(s + 2) + be(d + 2)) + Y(K) ** 2 * (be(d + 2) - al(s - 2)) + Y(K + 2) ** 2 * (al(s + 2) - be(d - 2)))
    for L, K in P:
        p, r, u, w = X(L) * f(L - 2, K), X(L + 2) * f(L + 2, K), Y(K) * f(L, K - 2), Y(K + 2) * f(L, K + 2); s, d = L + K, L - K
        assert s >= tJ and -tJ <= d <= tJ + 2 and (d <= tJ or tJ % 2)                       # S is open only at d = J, and only for half-odd J
        if d == tJ + 2: left += al(s) * (p + r + u + w) ** 2
        else: right += (p + r + u + w) * (al(s) * (r + u - p - w) + be(d) * (r + w - p - u))
    err = max(err, abs(left - right) / (1 + abs(right))); n += 1
assert err < 1e-12
print(f"1. identity with two multipliers, {n} sets of spins: relative error {err:.0e}")

# 2. Theorem 5: the formula for q in fractions (with the edge cases k = 1/2 and k = 0), the bound for sigma and for the eigenvalues of Q = 2C, and the example of the paper.
n = edge = 0
for i in range(600):
    tJ, t = spins(30, i % 2)
    if i % 6 == 1: t = t[:3] + (t[2] + 1,)                                                   # b' = 1/2
    A, Ap, B, Bp = [Fr(v, 2) for v in shape(t)]; J = Fr(tJ, 2); l = Ap + random.randrange(int(A - Ap)); k = Bp + random.randrange(int(B - Bp)) * (i % 6 > 1)
    X2 = lambda z, a, ap: 0 if z == ap else (a * a - z * z) * (z * z - ap * ap) / (4 * z * z - 1); E = B * B + Bp * Bp - A * A - Ap * Ap; w = (k - Fr(1, 2)) * (k + Fr(1, 2)) * (k + Fr(3, 2))
    q = (2 * l - 1) * X2(l, A, Ap) - (2 * l + 3) * X2(l + 1, A, Ap) - (2 * k + 2 * J + 1) * X2(k, B, Bp) + (2 * k + 2 * J + 5) * X2(k + 1, B, Bp)
    assert q == E + 2 * (l * l - k * k) + 2 * (l - k) - 2 * (J + 1) * (X2(k, B, Bp) - X2(k + 1, B, Bp)); n += 1; edge += k == Fr(1, 2)
    assert k == Fr(1, 2) or 2 * (X2(k, B, Bp) - X2(k + 1, B, Bp)) == k + Fr(1, 2) - (B * B - Fr(1, 4)) * (Bp * Bp - Fr(1, 4)) / w
low, lowQ, cnt = [math.inf] * 2, [math.inf] * 2, [0, 0]
def excess(t): A, Ap, B, Bp = shape(t); return (B * B + Bp * Bp - A * A - Ap * Ap) / 4, B / 2
while min(cnt) < 80:
    h = int(cnt[1] >= cnt[0]) ^ 1; tJ, t = spins(26, h); E, b = excess(t); a = shape(t)[0] / 2
    if t[2] == t[3] or E < 8 * (tJ / 2 + 1) * (a + b): continue
    sg, m = sigma_S(tJ, t)
    if not 0 < m <= 400: continue
    cnt[h] += 1; low[h] = min(low[h], sg * 13 * b * b / E); lowQ[h] = min(lowQ[h], 2 * smallest(tJ, t) * 13 * math.pi * b * b / ((tJ + 1) * E))
assert min(low) > 1 and min(lowQ) > 1 and edge > 9
print(f"2. Theorem 5: formula for q exact in {n} cases, {edge} of them with k = 1/2; {cnt[0]} sets with integer J, {cnt[1]} with half-odd J: sigma/bound >= {low[0]:.1f}, {low[1]:.1f}; eigenvalue/bound >= {lowQ[0]:.0f}, {lowQ[1]:.0f}")
J, r = 4000, [10 ** 6 + i * 10 ** 4 for i in range(4)]; E, b = excess([2 * v for v in r]); a = r[0] + r[1] + 1
def K_and_need(t):                                                                            # Theorem 4 (v): K and 32 J / eps^2
    A, Ap, B, Bp = [v / 2 for v in shape(t)]; N = max(A, B); e = max(Ap, Bp) / N
    return abs(A * A + Ap * Ap - B * B - Bp * Bp) / (2 * N) + abs((A * A - .25) * (Ap * Ap - .25) - (B * B - .25) * (Bp * Bp - .25)) / N ** 3, 32 * J / e ** 2
worst = max(K_and_need([2 * r[i] for i in o])[0] / K_and_need([2 * r[i] for i in o])[1] for o in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)))
assert E >= 8 * (J + 1) * (a + b) and worst < 1
print(f"   example J = 4000, spins 10^6 + (0, 1, 2, 3) 10^4: E/(8(J+1)(a+b)) = {E / (8 * (J + 1) * (a + b)):.3f}, bound for Q {(2 * J + 1) * E / (13 * math.pi * b * b):.2f}; Theorem 4 (v) needs K {1 / worst:.0f} times larger")

# 3. Lemma on arcs: 0 <= r1 <= r2 < r4, 0 <= r3 <= r4. Control: r2 > r4.
al = 2 * np.pi * np.arange(3000) / 3000
def lk(r, chi): return abs(r[0] + r[1] * np.exp(1j * al)), abs(r[2] + r[3] * np.exp(1j * (al - chi)))
def arcs(r, chi):
    l, k = lk(r, chi); d = l - k; m = d[(d <= np.roll(d, 1)) & (d <= np.roll(d, -1))]; h = 5e-6
    return bool((m > h).any()) or bool(d.max() > -m.max() + h)
good, ctrl = [0, 0], [0, 0]
for _ in range(9000):
    r = rng.random(4); u = rng.random(3)
    if u[0] < .2: r[1] = r[0]
    if u[1] < .2: r[2] = r[3]
    if u[2] < .2: r[0] *= .02
    r = [min(r[0], r[1]), max(r[0], r[1]), min(r[2], r[3]), max(r[2], r[3])]
    if abs(r[1] - r[3]) < 1e-3: continue
    z = good if r[1] < r[3] else ctrl; z[0] += 1; z[1] += arcs(r, 2 * np.pi * rng.random())
assert good[1] == 0 and ctrl[1] > ctrl[0] / 2
print(f"3. lemma on arcs: {good[1]} violations on {good[0]} orbits; control with r2 > r4: {ctrl[1]} violations on {ctrl[0]} orbits")

# 4. Every orbit leaves: max|l-k| > min(l+k) if r1 <= r2 < r3 <= r4, and the product g+ g- of its proof. Control: r3 < r2.
good, ctrl, gap, perr = [0, 0], [0, 0], math.inf, 0
for i in range(9000):
    r = np.sort(rng.random(4)); chi = 2 * np.pi * rng.random()
    if i % 5 == 0: r[1] = r[0]
    if i % 7 == 0: r[3] = r[2]
    if i % 2: r = r[[0, 2, 1, 3]]
    l, k = lk(r, chi); m = abs(l - k).max() - (l + k).min()
    if i % 2: ctrl[0] += 1; ctrl[1] += m < 0; continue
    good[0] += 1; good[1] += m <= 0; gap = min(gap, m / (r[2] - r[1])); e = -np.exp(1j * chi); xi = r[0] * r[2] + r[1] * r[3] * e; P = r[0] * r[3] * e.imag
    Q = math.sqrt(max(0., abs(xi) ** 2 - P * P)); g = [(r[0] + r[1] * np.conj(w)) * (r[3] * e - r[2] * w) for w in ((Q + 1j * P) * xi / abs(xi) ** 2, (-Q + 1j * P) * xi / abs(xi) ** 2)]
    perr = max(perr, abs(g[0] * g[1] + (r[1] ** 2 - r[0] ** 2) * (r[3] ** 2 - r[2] ** 2))); assert g[0].real > -1e-12 and g[1].real < 1e-12
assert good[1] == 0 and ctrl[1] > 0 and perr < 1e-12
print(f"4. every orbit leaves: {good[1]} of {good[0]} orbits stay, (max|l-k| - min(l+k))/(r3-r2) >= {gap:.2f}, product formula {perr:.0e}; control with r3 < r2: {ctrl[1]} of {ctrl[0]} stay")

# 5. Multiplier near the side d = J: q/alpha(s-1) = v + (2 phi/N)(y_(k+1)^2 - x_(l+1)^2) >= c N on the strip d >= J - 0.02 N, with phi = 0 or 12 as in the paper.
def strip(tJ, t, K=12., ep=.02, eta=.02):
    A, Ap, B, Bp = shape(t); N = max(t) / 2; best = math.inf; X = lambda L: x(int(L), A, Ap); Y = lambda K_: x(int(K_), B, Bp)
    for L in range(Ap, A, 2):
        for D in range(tJ, int(tJ - 2 * ep * N) - 4, -4):
            K_ = L - D
            if not Bp <= K_ < B: continue
            kJ, lJ = (L + K_ - tJ) / 2, (L + K_ + tJ) / 2                                      # doubled
            fx = lambda z, a, ap: ((a + ap) ** 2 - (z + a * ap / z) ** 2) / 4 if z > 0 else -math.inf
            ph = K if (Bp < .1 * N and kJ < .3 * N) or fx(kJ, B, Bp) - fx(lJ, A, Ap) >= eta * N * N else 0.
            best = min(best, (X(L) ** 2 - X(L + 2) ** 2 - Y(K_) ** 2 + Y(K_ + 2) ** 2 + 2 * ph / N * (Y(K_ + 2) ** 2 - X(L + 2) ** 2)) / N)
    return best
val = []
while len(val) < 60:
    tJ, t = spins(150)
    if len(val) % 3 == 0: t = t[:3] + (t[2] + random.choice((-5, -3, -1, 1, 3, 5)),)             # the corner: p0 close to p3
    if (tJ + sum(t)) % 2 or min(t) < 1 or tJ < .3 * max(t) or max(t) < 120 or tJ > sum(t) - 2 or 2 * max(t) > sum(t) + tJ: continue
    v = strip(tJ, t)
    if v < math.inf: val.append(v)
assert min(val) > .05
print(f"5. multiplier near the open side: q/(alpha N) >= {min(val):.2f} on {len(val)} sets with J >= 0.3 N, N between 60 and 150")

# 6. k(k+1) in the eigenbasis of Y, for pairs in one class and in two classes, and the size of the commutator [c, w].
err = com = 0
for i in range(120):
    p, q = rng.integers(1, 60, 2); A, Ap, B, Bp = shape((1, 1, int(p), int(q))); ks = np.arange(Bp, B, 2); y = [x(int(k), B, Bp) for k in ks[1:]]
    ev, V = np.linalg.eigh(np.diag(y, 1) + np.diag(y, -1)); U = V.T @ np.diag(ks * (ks + 2) / 4) @ V; m = np.arange(-min(p, q), min(p, q) + 1, 2) / 2; j, j_ = p / 2, q / 2
    e = np.sqrt((j - m[:-1]) * (j + m[:-1] + 1) * (j_ - m[:-1]) * (j_ + m[:-1] + 1)); W = np.diag(j * (j + 1) + j_ * (j_ + 1) - 2 * m * m) + np.diag(e, 1) + np.diag(e, -1); N = max(j, j_)
    err = max(err, abs(ev - 2 * m).max(), abs(abs(U) - abs(W)).max() / (N + 1) ** 2); c = (np.diag(e, 1) + np.diag(e, -1)) / N ** 2; w = 1j * (np.diag(m) @ c - c @ np.diag(m)); com = max(com, N * np.linalg.norm(c @ w - w @ c, 2))
assert err < 1e-10 and com < 20
print(f"6. k(k+1) in the eigenbasis of Y: error {err:.0e} on 120 pairs; N |[c,w]| <= {com:.1f}")

# 7. Theorem 6: Z from S to T for p3 - p2 >= N/5 has no kernel. Control: the pairs {p2,p3}, {p1,p0} give kernels.
low, n = {}, 0
while n < 2500:
    tJ, t = spins(random.choice((5, 10, 18))); N = max(t)
    if t[2] - t[1] < N / 5: continue
    sg, m = sigma_S(tJ, t)
    if not 0 < m <= 300: continue
    n += 1; key = "p0 > p3" if t[3] > t[2] else "p0 < p3"; low[key] = min(low.get(key, math.inf), sg)
ker = tot = 0
while tot < 200:
    tJ, t = spins(10)
    if t[2] - t[1] < max(t) / 5: continue
    sg, m = sigma_S(tJ, (t[1], t[2], t[0], t[3]))
    if m: tot += 1; ker += sg < 1e-9
assert min(low.values()) > .5 and ker > 0
print(f"7. p3 - p2 >= N/5, {n} sets: smallest singular value on S " + ", ".join(f"{v:.3f} ({k})" for k, v in sorted(low.items())) + f"; control with the pairs {{p2,p3}}, {{p1,p0}}: kernel in {ker} of {tot} sets")

# 8. Theorem 9 (i), (ii) for integer J against the eigenvalues, the bound for the matrix B of (i), and kernel functions of Z on S without the row l = a'.
low, cnt = [math.inf] * 2, [0, 0]
while min(cnt) < 300:
    tJ, r = spins(random.choice((6, 14)), False); dl = (r[2] - r[1]) // 2; v = 2 * smallest(tJ, (r[1], r[2], r[0], r[3])) * math.pi / (tJ + 1)
    if v == math.inf: continue
    if dl == 1: cnt[0] += 1; low[0] = min(low[0], v * (math.pi + 2.5 + 2 * math.log(r[2])))
    if r[0] < r[1]: cnt[1] += 1; low[1] = min(low[1], v * (math.pi + .5) * (1 - r[0] / r[1]) ** (-dl / 2))
worst = 0
for t3 in range(3, 260, 9):                                                                    # doubled r3; m runs over |m| <= r3 - 1
    m = np.arange(2 - t3, t3 - 1, 2) / 2; b = np.sqrt(t3 * t3 / 4 - m * m); D = m[:, None] - m[None]; H = np.divide(1., D, out=np.zeros_like(D), where=D != 0)
    for m1 in {m[-1], m[-1] - int(m[-1]) // 2}:
        A0 = b[:, None] * H * np.where(abs(m) <= m1, .5 / b, 0.)[None]; worst = max(worst, np.linalg.norm(A0 - A0.T, 2) / (math.pi + 2 + 2 * math.log(t3)))
assert min(low) > 1 and worst < 1
def eig(p, q, n, a, ap):
    """Orthonormal eigenvectors of X for doubled spins p <= q, as columns with 2m = -p, ..., p."""
    e = [x(ap + 2 * i, a, ap) for i in range(1, n)]; return np.linalg.eigh(np.diag(e, 1) + np.diag(e, -1))[1]
def row_removed(r, tJ):
    """A function Phi in the kernel of Z on S (from the proof of the lemma on the kernel) without its row l = a', for the best k0: |Z F|/|F|. F lives on S and has F(a', k) = 0."""
    A, Ap, B, Bp = shape((r[1], r[2], r[0], r[3])); U = eig(r[1], r[2], r[1] + 1, A, Ap); V = eig(r[0], r[3], r[0] + 1, B, Bp)[:, ::-1]; o = (r[1] - r[0]) // 2
    pl = U[:, o:o + r[0] + 1] / U[0, o:o + r[0] + 1]; L = np.arange(Ap, A, 2)[:, None]; K = np.arange(Bp, B, 2)[None]; d, s = L - K, L + K; best = math.inf
    inS = (abs(d) <= tJ) & (s >= tJ) & ((d + tJ) % 4 == 2); y = [x(int(k), B, Bp) for k in K[0]] + [0.]
    for i in np.where(inS[0])[0]:
        P = (pl * V[i]) @ V.T; assert abs(np.where(inS, 0, P)).max() < 1e-7 * abs(P).max() and abs(P[0] - (np.arange(len(y) - 1) == i)).max() < 1e-7
        best = min(best, math.sqrt(x(Ap + 2, A, Ap) ** 2 + y[i] ** 2 + y[i + 1] ** 2) / np.linalg.norm(P[1:]))
    return best, 1 / (math.pi + 2.5 + 2 * math.log(r[2]))
near = lambda n, dl: (r := (2 * n, 2 * n + 2, 2 * n + 2 + 2 * dl, 2 * n + 4 + 2 * dl), 2 * round(math.sqrt(r[3] ** 2 - r[0] ** 2) / 2))
one, six = [min(q[0] / q[1] for q in (row_removed(*near(n, dl)) for n in (40, 200))) for dl in (1, 6)]
assert one > 1 and six < .2
print(f"8. Theorem 9: eigenvalue/bound >= {low[0]:.1f} (i) on {cnt[0]} sets, {low[1]:.1f} (ii) on {cnt[1]} sets; |B|/bound <= {worst:.2f}; kernel function without its first row: |ZF|/|F| divided by the bound of (i) >= {one:.1f} for r3 - r2 = 1; control with r3 - r2 = 6: {six:.2f}")

# 9. Integer J, means over the orbits. The matrix of P0 on the kernel of Z against its symbol, for both ways to split; the estimate near the ends of the range of m.
tt = 2 * np.pi * np.arange(16) / 16; ch = 2 * np.pi * np.arange(8) / 8
def symbol_error(r, tJ, split):
    N = r[3] / 2; t = [r[i] for i in split]; A, Ap, B, Bp = shape(t); j2 = (tJ / 2 / N) ** 2; M = lambda q: np.arange(-q, q + 1, 2) / 2
    def mat(p, q):                                                                             # matrix of l(l+1)/N^2 or k(k+1)/N^2 in the eigenbasis (part 6)
        m, p, q = M(min(p, q)), p / 2, q / 2; e = np.sqrt((p - m[:-1]) * (p + m[:-1] + 1) * (q - m[:-1]) * (q + m[:-1] + 1)); return (np.diag(p * (p + 1) + q * (q + 1) - 2 * m * m) + np.diag(e, 1) + np.diag(e, -1)) / N ** 2
    cut = lambda W: W[(g := (len(W) - r[0] - 1) // 2):len(W) - g, g:len(W) - g]                  # |m| <= r1
    u, v = mat(*t[:2]), mat(*t[2:]); I1 = np.eye(r[0] + 1); u1, u2, v1, v2 = cut(u), cut(u @ u), cut(v), cut(v @ v)
    P = 2 * u1 * v1 - u2 * I1 - v2 * I1 + 2 * j2 * (u1 + v1) * I1 - j2 ** 2 * I1                   # entrywise products; powers of one operator alone come with the unit matrix
    err = 0; lowest = math.inf
    for i, xx in enumerate(M(r[0]) / N):
        z = np.sqrt(np.maximum(0, np.array([q / 2 / N for q in t]) ** 2 - xx * xx)); l2 = abs(z[0] + z[1] * np.exp(1j * tt)) ** 2
        k2 = abs(z[2] + z[3] * np.exp(1j * (tt[None] - ch[:, None]))) ** 2; g = (4 * l2 * k2 - (l2 + k2 - j2) ** 2).mean(1); c = np.fft.fft(g).real / 8
        for q in range(-3, 4):
            if 0 <= i + q <= r[0]: err = max(err, abs(P[i + q, i] - c[q]))
        lowest = min(lowest, (c[0] + 2 * c[1] * np.cos(np.linspace(0, np.pi, 50)) + 2 * c[2] * np.cos(2 * np.linspace(0, np.pi, 50))).min())
    return err, lowest - np.linalg.eigvalsh(P)[0]
res = {n: [symbol_error((8 * n, 10 * n, 14 * n, 16 * n), 10 * n, s) for s in ((0, 1, 2, 3), (1, 2, 0, 3))] for n in (2, 32)}
assert all(res[32][i][0] < res[2][i][0] / 3 and res[32][i][1] < .05 for i in (0, 1))
ends = math.inf; n = 0
while n < 4000:
    e = random.uniform(.2, 1); kp = e * e / 40; h1 = random.random(); h2, h3 = sorted(min(1, h1 + random.random() * kp * kp / 4) for _ in range(2)); xx = h1 * (1 - random.random() * kp * kp / 4)
    c = math.sqrt(1 - h1 * h1); j = random.choice([c + e, random.uniform(c + e, 4)] + ([c - e, random.uniform(0, c - e)] if c >= e else [])); z = [math.sqrt(max(0, h * h - xx * xx)) for h in (h2, h3, h1, 1)]
    l, k = lk(z, 2 * np.pi * random.random()); ends = min(ends, ((l * l + k * k - j * j) ** 2 - 4 * l * l * k * k).min() / (e ** 4 / 2)); n += 1
assert ends >= 1
print(f"9. P0 on the kernel of Z against its symbol, N = 16 and 256: largest difference {res[2][0][0]:.3f}, {res[32][0][0]:.3f} (pairs A), {res[2][1][0]:.3f}, {res[32][1][0]:.3f} (pairs B); estimate near the ends: quotient >= {ends:.2f} on {n} orbits")

# 10. Theorem 8: the part outside Omega of the functions in the kernel of Z, pairs {r1,r2}, {r3,r4}, and the singular values on S. Control: r3 - r2 = 1, where this part tends to 0.
def outside(r, tJ):
    """Smallest eigenvalue of the mass outside Omega on the kernel of Z."""
    A, Ap, B, Bp = shape(r); U = eig(r[0], r[1], r[0] + 1, A, Ap); V = eig(r[2], r[3], r[2] + 1, B, Bp)[:, ::-1]; o = (r[2] - r[0]) // 2; V = V[:, o:o + r[0] + 1]
    G = 0
    for i, L in enumerate(range(Ap, A, 2)):
        K = np.arange(Bp, B, 2); W = V[(abs(L - K) > tJ) | (L + K < tJ)] * U[i]; G = G + W.T @ W
    return float(np.linalg.eigvalsh(G)[0])
def classical(h, j):
    """Smallest part of an orbit outside the region, over a grid of x and chi."""
    best = 1
    for xx in np.linspace(0, h[0], 25):
        z = [math.sqrt(max(0, q * q - xx * xx)) for q in h]
        for chi in np.linspace(0, np.pi, 25): l, k = lk(z, chi); best = min(best, float(((abs(l - k) > j) | (l + k < j)).mean()))
    return best
mass = [outside([2 * n * q for q in (4, 5, 7, 8)], 10 * n) for n in (2, 4, 8)]; lim = classical((4, 5, 7, 8), 5)
ctrl = [outside((2 * n, 2 * n, 2 * n + 2, 2 * n + 2), 12) for n in (10, 20, 40)]
low, n = math.inf, 0
while n < 1000:
    tJ, r = spins(random.choice((6, 14)), False)
    if r[2] - r[1] < r[3] / 5: continue
    sg, m = sigma_S(tJ, r)
    if 0 < m <= 300: n += 1; low = min(low, sg)
assert min(mass) > .9 * lim > .3 and ctrl[2] < ctrl[0] / 2 and low > .5
print("10. mass outside for spins n(4, 5, 7, 8), J = 5n, n = 2, 4, 8: " + ", ".join(f"{v:.3f}" for v in mass) + f" (orbits {lim:.3f}); control r = (N, N, N+1, N+1), J = 6, N = 10, 20, 40: " + ", ".join(f"{v:.4f}" for v in ctrl) + f"; smallest singular value on S {low:.3f} on {n} sets with r3 - r2 >= r4/5")
print("RESULT check_uniform: ALL CHECKS PASSED")
