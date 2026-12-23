"""Checks of the main statements against the operator: permutation symmetry, exact kernels, explicit bounds, table for fixed J. About half a minute.
Every statement below is asserted; the last line is RESULT check_class52: ALL CHECKS PASSED."""
import itertools, math, random
import numpy as np
from tools import *
random.seed(52); pi = math.pi
f = lambda v: "inf" if v == math.inf else f"{v:.3f}"

# 1. Closed formulas for C and c0 against the spin matrices; symmetry under all 24 orders of the four outer spins.
worst = [0, 0, 0]; sets = 0
while sets < 40:
    t = tuple(random.randint(1, 4) for _ in range(4)); tJ = random.randint(1, sum(t))
    if (tJ + sum(t)) % 2 or len(nodes(tJ, t)) < 2: continue
    sets += 1; C, c0 = from_spin_matrices(tJ, t); assert C.shape[0] == len(nodes(tJ, t))
    worst[0] = max(worst[0], np.abs(C @ c0 - c0 @ C).max())
    w = 0.37                                                              # a combination of the two commuting operators sees the joint spectrum
    worst[1] = max(worst[1], np.abs(np.linalg.eigvalsh(C + w * c0) - np.linalg.eigvalsh(matrix(tJ, t) + w * c0_matrix(tJ, t))).max())
    ref = np.linalg.eigvalsh(C)
    for o in (sorted(set(itertools.permutations(t))) if sets <= 12 else [tuple(random.sample(t, 4))]):
        worst[2] = max(worst[2], np.abs(ref - np.linalg.eigvalsh(from_spin_matrices(tJ, o)[0])).max())
assert max(worst) < 1e-9
print(f"1. {sets} sets of spins from spin matrices: [C,c0] {worst[0]:.0e}, closed formulas {worst[1]:.0e}, permuted spins {worst[2]:.0e}")

# 2. Exact kernels for integer J and four outer spins in one class mod 1, pairs {r2,r3},{r1,r4}: dim ker on S = number of nodes of S with l = r3-r2.
n = window = 0
for tJ in range(2, 15, 2):
    for r in itertools.combinations_with_replacement(range(1, 12), 4):
        if len({q % 2 for q in r}) > 1 or sum(r) < tJ: continue
        t = (r[1], r[2], r[0], r[3]); S, T = halves(tJ, t)
        if len(S) * len(T) == 0: continue
        nu = sum(L == r[2] - r[1] for L, K in S); assert kernel(S, T, tJ, t) == nu, (tJ, t); n += 1
        if r[2] + r[3] - r[0] - r[1] <= tJ - 2 and 2 * r[0] >= tJ - 2: assert 2 * nu == r[2] - r[1]; window += 1
print(f"2. {n} sets with integer J: kernel dimension as stated; {window} of them near (spread <= J-1), dimension r3-r2")

# 3. Explicit bounds, as |lambda(C)| = |lambda(Q)|/2 divided by the proved bound.
low = dict(mixed=math.inf, equal=math.inf, one_class=math.inf, pairs=math.inf, generic=math.inf, half_odd_equal=math.inf); cnt = dict.fromkeys(low, 0)
def note(key, value, bound):
    if value < math.inf: low[key] = min(low[key], value / bound); cnt[key] += 1
for tJ in range(1, 13):
    J = tJ / 2
    for r in itertools.combinations_with_replacement(range(1, 11), 4):
        if (tJ + sum(r)) % 2 or sum(r) < tJ: continue
        v = smallest(tJ, r)
        if tJ % 2 == 0:
            odd = sum(q % 2 for q in r)
            if odd == 2: note('mixed', v, (J + .5) / pi)
            else: note('one_class', v, (J + .5) / (pi * (pi * 2 ** (r[0] / 2) + .5)))
            if len(set(r)) < 4: note('equal', v, (J + .5) / pi ** 2)
        else:
            for i, j in ((0, 1), (1, 2), (2, 3)):
                if r[i] == r[j]: u, v2 = [r[q] / 2 for q in range(4) if q not in (i, j)]; note('half_odd_equal', v, J ** 2 / (19 * (r[i] + 1) * (u + v2 + 1 + J)))
        for p in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (2, 3, 0, 1), (1, 3, 0, 2), (1, 2, 0, 3)):
            i, j, k, l = (r[q] for q in p)
            if tJ >= i + j + abs(k - l) or abs(i - j) >= tJ + abs(k - l) or tJ + i + j <= k + l: note('pairs', v, (J + .5) * math.exp(-pi * min(i, j)) / pi ** 2)
while cnt['generic'] < 60:                                                # part (v), larger spins
    tJ = random.randint(1, 4); t = tuple(random.randint(1, 260) for _ in range(4)); a, ap, b, bp = (q / 2 for q in shape(t)); N = max(a, b); eps = max(ap, bp) / N; J = tJ / 2
    if (tJ + sum(t)) % 2 or eps == 0 or not nodes(tJ, t): continue
    K = abs(a * a + ap * ap - b * b - bp * bp) / (2 * N) + abs((a * a - .25) * (ap * ap - .25) - (b * b - .25) * (bp * bp - .25)) / N ** 3
    if K >= 32 * J / eps ** 2: note('generic', smallest(tJ, t), 2 / (3 * pi) * math.sqrt(K / 8)); assert math.sqrt(K / 8) >= 2 * math.sqrt(J) / eps * (1 - 1e-12)
assert min(low.values()) >= 1 and min(cnt.values()) > 50
print("3. smallest |lambda|/bound: " + ", ".join(f"{k} {low[k]:.2f} ({cnt[k]} cases)" for k in low))

# 4. Table of the paper: smallest |lambda(Q)| at fixed J. First over all outer spins <= 9/2, then over all near sets (spread <= J-1) with smallest spin p.
print("4. smallest |lambda(Q)|\n   2J    outer spins <= 9/2     near sets, p = 5, 10, 20, 40")
for tJ in range(1, 9):
    best = min((2 * smallest(tJ, r), r) for r in itertools.combinations_with_replacement(range(1, 10), 4) if (tJ + sum(r)) % 2 == 0 and sum(r) >= tJ)
    row = []
    for p in (10, 20, 40, 80):
        m = math.inf
        for e in itertools.combinations_with_replacement(range(0, tJ), 3):
            r = (p, p + e[0], p + e[1], p + e[2])
            if r[2] + r[3] - r[0] - r[1] <= tJ - 2 and (tJ + sum(r)) % 2 == 0: m = min(m, 2 * smallest(tJ, r))
        row.append(m)
    assert best[0] > 1 and all(u < v for u, v in zip(row, row[1:]) if v < math.inf)
    print(f"   {tJ}     {best[0]:.3f} at {best[1]}/2      " + "  ".join(f(v) for v in row))
print("RESULT check_class52: ALL CHECKS PASSED")
