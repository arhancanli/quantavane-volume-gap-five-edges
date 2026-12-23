"""Common functions. All spins are passed doubled: tJ = 2J, t = (2j2, 2j3, 2j4, 2j5).
C = sum of J_a.(J_b x J_c) over 2 <= a < b < c <= 5, on the states of four spins with total spin J. Q = +-2C."""
import math, itertools, random
import numpy as np

# ---------- the operator from spin matrices ----------
def spin(t):
    """Matrices Jx, Jy, Jz of spin t/2."""
    j = t / 2; m = j - np.arange(t + 1)
    up = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1).astype(complex)
    return (up + up.T) / 2, (up - up.T) / 2j, np.diag(m).astype(complex)

def from_spin_matrices(tJ, t):
    """C and c0 on the highest weight vectors (M = J) of total spin J, as Hermitian matrices."""
    dims = [x + 1 for x in t]; S = []
    for i, x in enumerate(t):
        L, R = np.eye(int(np.prod(dims[:i]))), np.eye(int(np.prod(dims[i + 1:])))
        S.append([np.kron(np.kron(L, m), R) for m in spin(x)])
    dot = lambda A, B: sum(A[i] @ B[i] for i in range(3))
    cross = lambda A, B: [A[1] @ B[2] - A[2] @ B[1], A[2] @ B[0] - A[0] @ B[2], A[0] @ B[1] - A[1] @ B[0]]
    C = sum(dot(S[a], cross(S[b], S[c])) for a, b, c in itertools.combinations(range(4), 3))
    c0 = 2 * (dot(S[0], S[1]) @ dot(S[2], S[3]) - dot(S[0], S[2]) @ dot(S[1], S[3]) + dot(S[0], S[3]) @ dot(S[1], S[2]))
    tot = [sum(S[a][i] for a in range(4)) for i in range(3)]
    mz = np.rint(2 * np.real(np.diag(tot[2]))).astype(int)
    idx = np.where(mz == tJ)[0]; up = np.where(mz == tJ + 2)[0]
    if len(idx) == 0: return np.zeros((0, 0)), np.zeros((0, 0))
    raise_ = (tot[0] + 1j * tot[1])[np.ix_(up, idx)]
    if len(up):
        _, s, vh = np.linalg.svd(raise_); V = vh[int(np.sum(s > 1e-9)):].conj().T
    else: V = np.eye(len(idx))
    P = np.zeros((len(mz), V.shape[1]), complex); P[idx] = V
    return P.conj().T @ C @ P, P.conj().T @ c0 @ P

# ---------- the operator from the closed formulas ----------
def shape(t):
    return t[0] + t[1] + 2, abs(t[0] - t[1]), t[2] + t[3] + 2, abs(t[2] - t[3])     # 2a, 2a', 2b, 2b'

def sq(L, A, Ap):
    """x_l^2 as numerator, denominator (L = 2l); 0 at the ends."""
    return (0, 1) if L <= Ap or L >= A else ((A * A - L * L) * (L * L - Ap * Ap), 16 * (L * L - 1))

def x(L, A, Ap):
    n, d = sq(L, A, Ap); return math.sqrt(n / d)

def nodes(tJ, t):
    A, Ap, B, Bp = shape(t)
    out = []
    for L in range(Ap, A, 2):
        lo = max(Bp, abs(tJ - L)); lo += (lo - Bp) % 2
        out += [(L, K) for K in range(lo, min(B, tJ + L + 1), 2)]
    return out

def halves(tJ, t):
    """Nodes with d + J odd (S) and with d + J even (T), d = l - k."""
    n = nodes(tJ, t)
    return [v for v in n if (v[0] - v[1] + tJ) % 4 == 2], [v for v in n if (v[0] - v[1] + tJ) % 4 == 0]

def hop(u, v, tJ, t):
    """Element of C between neighbours u = v - (one step) and v."""
    A, Ap, B, Bp = shape(t); s, d, J = (v[0] + v[1]) / 2, (v[0] - v[1]) / 2, tJ / 2
    w = (s + J + 1) * (s - J)
    if u[0] < v[0]: return x(v[0], A, Ap) * math.sqrt(max(0, w * (J + 1 - d) * (J + d))) / 4
    return x(v[1], B, Bp) * math.sqrt(max(0, w * (J + 1 + d) * (J - d))) / 4

def block(cols, rows, tJ, t):
    """Block of C with the given columns and rows (one half each)."""
    ix = {n: i for i, n in enumerate(rows)}; M = np.zeros((len(rows), len(cols)))
    for j, (L, K) in enumerate(cols):
        for nb in ((L - 2, K), (L + 2, K), (L, K - 2), (L, K + 2)):
            if nb in ix: M[ix[nb], j] = hop(min(nb, (L, K)), max(nb, (L, K)), tJ, t)
    return M

def matrix(tJ, t):
    n = nodes(tJ, t); ix = {v: i for i, v in enumerate(n)}; M = np.zeros((len(n), len(n)))
    for (L, K), i in ix.items():
        for nb in ((L - 2, K), (L, K - 2)):
            if nb in ix: M[i, ix[nb]] = M[ix[nb], i] = hop(nb, (L, K), tJ, t)
    return M

def c0_matrix(tJ, t):
    """c0 from its closed formula, same basis as matrix()."""
    A, Ap, B, Bp = shape(t); J = tJ / 2; n = nodes(tJ, t); ix = {v: i for i, v in enumerate(n)}
    g1 = sum(q / 2 * (q / 2 + 1) for q in t[:2]); g2 = sum(q / 2 * (q / 2 + 1) for q in t[2:]); M = np.zeros((len(n), len(n)))
    for (L, K), i in ix.items():
        l, k = L / 2, K / 2; M[i, i] = (l * (l + 1) - g1) * (k * (k + 1) - g2) / 2
        s, d = l + k, l - k; xy = x(L, A, Ap) * x(K, B, Bp) / 4
        if (L - 2, K - 2) in ix:
            o = ix[(L - 2, K - 2)]; M[i, o] = M[o, i] = -xy * math.sqrt((s + J + 1) * (s + J) * (s - J) * (s - J - 1))
        if (L - 2, K) in ix and (L, K - 2) in ix:
            p, o = ix[(L - 2, K)], ix[(L, K - 2)]; M[p, o] = M[o, p] = xy * math.sqrt((J + d) * (J + d + 1) * (J - d) * (J - d + 1))
    return M

def singular_values(cols, rows, tJ, t):
    """Singular values of the block, one for each column (zeros added)."""
    if not cols: return np.zeros(0)
    s = np.linalg.svd(block(cols, rows, tJ, t), compute_uv=False) if rows else np.zeros(0)
    return np.sort(np.concatenate([s, np.zeros(max(0, len(cols) - len(s)))]))

def smallest(tJ, t):
    """Smallest non-zero |eigenvalue| of C (inf if C = 0)."""
    S, T = halves(tJ, t)
    if not S or not T: return math.inf
    s = np.linalg.svd(block(S, T, tJ, t), compute_uv=False); s = s[s > 1e-7 * max(1.0, s[0])]
    return float(s[-1]) if len(s) else math.inf

# ---------- exact kernel dimension ----------
PRIME = 2 ** 61 - 1
def kernel(cols, rows, tJ, t):
    """Dimension of the kernel of C on the half `cols`, by elimination modulo a prime.
    C = D Z D/4 with D diagonal and invertible; the rows and columns of Z can be rescaled so that a hop upwards has the entry x^2 and a hop downwards 1.
    The rank modulo a prime is at most the true rank, so the result is at least the true dimension."""
    A, Ap, B, Bp = shape(t); ix = {n: i for i, n in enumerate(rows)}; M = [{} for _ in rows]
    for j, (L, K) in enumerate(cols):
        for nb, (n, d), up in (((L - 2, K), sq(L, A, Ap), 0), ((L + 2, K), sq(L + 2, A, Ap), 1), ((L, K - 2), sq(K, B, Bp), 0), ((L, K + 2), sq(K + 2, B, Bp), 1)):
            if nb in ix and n: M[ix[nb]][j] = n * pow(d, -1, PRIME) % PRIME if up else 1
    piv = {}
    for w in M:
        while w:
            j = min(w); f = w[j]
            if j not in piv:
                g = pow(f, -1, PRIME); piv[j] = {k: v * g % PRIME for k, v in w.items()}; break
            for k, v in piv[j].items():
                y = (w.get(k, 0) - f * v) % PRIME
                if y: w[k] = y
                else: w.pop(k, None)
    return len(cols) - len(piv)
