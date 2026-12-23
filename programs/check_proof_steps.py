"""Checks of single steps of the proofs: the sum in the transport lemma, the chains of Section 5, the free levels of Section 6,
the formula for c0 in the middle region (Section 8, 45 digits), the limit of one large spin and its simple joint spectrum (Section 9). About half a minute."""
import itertools, math, random
from decimal import Decimal as Dec, getcontext
import numpy as np
from tools import *
random.seed(7); getcontext().prec = 45

# 1. Transport lemma: sum of 1/e(k)^2 <= pi, and e(k-1) e(k) = y_k.
gam = lambda q: math.exp(math.lgamma(q + 1) - math.lgamma(q + .5))
def e2(k, b, bp): return 4 * gam((b + k) / 2) * gam((b - 1 - k) / 2) * gam((k + bp) / 2) * gam((k - bp) / 2) / (2 * k + 1)
top = 0
for bp2 in list(range(0, 12)) + [25, 60, 201]:
    for n in (2, 3, 5, 9, 20, 60, 200):
        bp = bp2 / 2; b = bp + n; v = [e2(bp + i, b, bp) for i in range(n)]; top = max(top, sum(1 / q for q in v))
        for i in range(1, n): assert abs(v[i - 1] * v[i] / x(bp2 + 2 * i, bp2 + 2 * n, bp2) ** 2 - 1) < 1e-10
assert top <= math.pi
print(f"1. largest sum of 1/e(k)^2: {top:.4f} <= pi")

# 2. Section 5 (spread >= J): with the pairs {r3,r4},{r1,r2} the half with J-d odd has no kernel; on every chain the product of the numbers max(q,1) stays bounded.
low, chains, prod = math.inf, 0, 1.0
for _ in range(1500):
    tJ = random.randint(1, 8); r = sorted(random.randint(1, 60) for _ in range(4)); t = (r[2], r[3], r[0], r[1])
    if (tJ + sum(r)) % 2 or r[2] + r[3] - r[0] - r[1] < tJ or sum(r) < tJ: continue
    A, Ap, B, Bp = shape(t); nd = nodes(tJ, t); Sg = [v for v in nd if (tJ - v[0] + v[1]) % 4 == 2]; Tg = [v for v in nd if (tJ - v[0] + v[1]) % 4 == 0]
    if Sg: low = min(low, singular_values(Sg, Tg, tJ, t)[0])
    for D in {v[0] - v[1] for v in Sg}:
        c = sorted(v for v in Sg if v[0] - v[1] == D); assert c[-1][1] == B - 2 and (c[-1][0] + 2, c[-1][1]) in Tg
        Q = [x(K + 2, B, Bp) / x(L + 2, A, Ap) for L, K in c[:-1]]; chains += 1                    # Y_i / X_i
        from_left = c[0][0] == Ap and (c[0][0], c[0][1] - 2) in Tg and (Ap - Bp) > D
        if from_left:
            i = next((i for i, q in enumerate(Q) if q <= 1.2534), len(Q)); u = [1 / q for q in Q[:i]] + Q[i:]    # 1.2534 = (pi/2)^(1/2)
        else: u = Q
        prod = max(prod, math.prod(max(q, 1) for q in u))
assert low > .5 and prod < 4 ** 4
print(f"2. {chains} chains; smallest singular value on the half with J-d odd {low:.3f}; largest product {prod:.3f}")

# 3. Section 6 (spread <= J-1): the number of free levels is r3-r2 for integer J and one class mod 1.
n = 0
for tJ in range(2, 13, 2):
    for e in itertools.combinations_with_replacement(range(0, tJ, 2), 3):
        p = 30; r = (p, p + e[0], p + e[1], p + e[2]); t = (r[1], r[2], r[0], r[3]); A, Ap, B, Bp = shape(t)
        if r[2] + r[3] - r[0] - r[1] > tJ - 2: continue
        S, T = halves(tJ, t); Ts = set(T); lev = {L - K for L, K in S}
        free = [D for D in lev if D + B - A <= 0 and (min(L for L, K in S if L - K == D) - 2, min(K for L, K in S if L - K == D)) not in Ts]
        assert 2 * len(free) == r[2] - r[1] and len(lev) == tJ // 2; n += 1
print(f"3. free levels: {n} types")

# 4. Section 8: c0 on a slowly varying function in the middle region, (4/a^2)(c0 - g1 g2/2) -> K_y^2 - J(J+1) + 5/4 - a'^2 - b'^2 + d/dy y^2 d/dy.
def middle(tJ, off, p2, half):
    """Largest error over the levels of one half for phi_d = s^(-1/2) g_d with random g, at l about sqrt(p)."""
    t = (p2 + off[0], p2 + off[1], p2 + off[2], p2 + off[3]); A, Ap, B, Bp = shape(t); a = Dec(A) / 2; J = tJ / 2
    X = lambda L, A, Ap: (Dec((A * A - L * L) * (L * L - Ap * Ap)) / (16 * (L * L - 1))).sqrt()
    g1 = sum(Dec(q * (q + 2)) / 4 for q in t[:2]); g2 = sum(Dec(q * (q + 2)) / 4 for q in t[2:])
    lev = [D for D in range(-tJ, tJ + 1, 2) if (D + tJ) % 4 == half]; g = {D: random.uniform(-1, 1) for D in lev}; nrm = math.sqrt(sum(v * v for v in g.values()))
    L0 = 2 * int(math.isqrt(p2 // 2)) + (A % 2); phi = lambda L, K: Dec(g.get(L - K, 0.0)) / (Dec(L + K) / 2).sqrt(); err = 0
    m = {D: math.sqrt(max(0, (J - D / 2) * (J + D / 2 + 1))) for D in range(-tJ - 8, tJ + 9, 2)}                                # K+ from d to d+1
    for D in lev:
        S0 = 2 * L0 - lev[0]; L = (S0 + D) // 2; K = L - D; s2 = L + K                                                     # the same s on every level
        def h1(L, K): z = L + K; return -X(L, A, Ap) * X(K, B, Bp) * (Dec((z + tJ + 2) * (z + tJ) * (z - tJ) * (z - tJ - 2)) / 16).sqrt() / 4   # (l-1,k-1)-(l,k)
        def h2(L, K): d = L - K; return X(L, A, Ap) * X(K, B, Bp) * (Dec((tJ + d) * (tJ + d + 2) * (tJ - d) * (tJ - d + 2)) / 16).sqrt() / 4    # (l-1,k)-(l,k-1)
        v = (Dec(L * (L + 2)) / 4 - g1) * (Dec(K * (K + 2)) / 4 - g2) / 2 * phi(L, K) - h1(L, K) * phi(L - 2, K - 2) - h1(L + 2, K + 2) * phi(L + 2, K + 2)
        v -= h2(L, K + 2) * phi(L - 2, K + 2) + h2(L + 2, K) * phi(L + 2, K - 2)                                            # gauge (-1)^k: every hop changes sign
        got = float(4 / a ** 2 * (v - g1 * g2 / 2 * phi(L, K)) * (Dec(s2) / 2).sqrt())
        ky2 = sum(g[E] * c for E, c in ((D, (m[D] ** 2 + m[D - 2] ** 2) / 4), (D + 4, -m[D] * m[D + 2] / 4), (D - 4, -m[D - 4] * m[D - 2] / 4)) if E in g)
        err = max(err, abs(got - ky2 - g[D] * (1 - J * (J + 1) - Ap * Ap / 4 - Bp * Bp / 4)) / nrm)
    return err
rows = []
for p2 in (10 ** 4, 10 ** 6, 10 ** 8, 10 ** 10):
    rows.append(max(middle(tJ, off, p2, h) for tJ, off in ((3, (0, 1, 1, 1)), (5, (0, 1, 2, 2)), (7, (0, 2, 3, 4))) for h in (0, 2)))
assert all(v < u / 5 for u, v in zip(rows, rows[1:])) and rows[-1] < 1e-2
print("4. error of the formula for c0, 2p = 10^4, 10^6, 10^8, 10^10: " + ", ".join(f"{v:.1e}" for v in rows))

# 5. Section 9: one spin large. C1, c1 on the weight spaces of three spins: they commute, have simple joint spectrum, and C/j5 tends to C1.
def limit(t3, w2):
    dims = [q + 1 for q in t3]; S = []
    for i, q in enumerate(t3): S.append([np.kron(np.kron(np.eye(int(np.prod(dims[:i]))), m), np.eye(int(np.prod(dims[i + 1:])))) for m in spin(q)])
    z = np.rint(2 * np.real(np.diag(S[0][2] + S[1][2] + S[2][2]))).astype(int); ix = np.where(z == w2)[0]
    dot = lambda A, B: sum(A[i] @ B[i] for i in range(3)); cz = lambda A, B: A[0] @ B[1] - A[1] @ B[0]
    C1 = cz(S[0], S[1]) + cz(S[0], S[2]) + cz(S[1], S[2]); c1 = dot(S[0], S[1]) @ S[2][2] - dot(S[0], S[2]) @ S[1][2] + dot(S[1], S[2]) @ S[0][2]
    return C1[np.ix_(ix, ix)], c1[np.ix_(ix, ix)]
dist, comm, n, conv = math.inf, 0, 0, []
for t3 in itertools.combinations_with_replacement(range(1, 6), 3):
    for w2 in range(-sum(t3), sum(t3) + 1, 2):
        C1, c1 = limit(t3, w2); n += 1; comm = max(comm, np.abs(C1 @ c1 - c1 @ C1).max())
        _, V = np.linalg.eigh(C1 + .618034 * c1); P = np.stack([np.real(np.diag(V.conj().T @ M @ V)) for M in (C1, c1)], 1)
        assert max(np.abs(V.conj().T @ M @ V - np.diag(np.diag(V.conj().T @ M @ V))).max() for M in (C1, c1)) < 1e-8
        if len(P) > 1: dist = min(dist, min(np.linalg.norm(P[i] - P[j]) for i in range(len(P)) for j in range(i)))
for j5 in (40, 160, 640): conv.append(max(np.abs(np.linalg.eigvalsh(matrix(j5 + w2, t3 + (j5,)) / (j5 / 2)) - np.linalg.eigvalsh(limit(t3, w2)[0])).max() for t3, w2 in (((2, 2, 2), 0), ((1, 2, 3), 2), ((2, 3, 3), 0), ((3, 3, 4), -2))))
assert comm < 1e-10 and dist > 1 and conv[2] < conv[1] < conv[0] < .5 and conv[2] < .03
print(f"5. {n} weight spaces, commutator {comm:.0e}, smallest distance in the joint spectrum {dist:.3f}; distance of the spectra of C/j5 and C1 for 2j5 = 40, 160, 640: " + ", ".join(f"{v:.3f}" for v in conv))
print("RESULT check_proof_steps: ALL CHECKS PASSED")
