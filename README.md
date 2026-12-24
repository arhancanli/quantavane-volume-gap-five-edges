# The volume gap at five-valent vertices: the last sign class at fixed common spin

**Arhan Canli** (Quantavane). Preprint, version 1.3, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, not formalised in Lean.

In loop quantum gravity the volume of a region of space can take only certain values. The [previous paper](https://github.com/arhancanli/quantavane-volume-gap-many-edges) asked at which vertices of a spin network the volume operator of Ashtekar and Lewandowski has a smallest non-zero eigenvalue, a gap.
For five edges in general position it left one class of signs undecided, called 5.2. In this class one edge is distinguished, with spin J (the common spin). The other four edges are called outer.

**Earlier work.** John Zachary Fitch, [The Volume Gap at Five-Valent Vertices](https://doi.org/10.5281/zenodo.23589734), dated 22 October 2026, public since 23 October 2026 ([code](https://github.com/johnzfitch/five-valent-volume-gap)), has results on the same class. We found this work on 23 December 2026, after version 1.1 was public.
Fitch's paper contains result 2 below, result 1 for J ≤ 2 with explicit constants, result 3 for one outer spin ½, and the second bound of result 4 with a better constant. It also proves the gap if three outer spins are at most 3, and, by certified computation, if all spins are at most 19. It conjectures that one bound holds for all spins.
We did not find in that paper: result 1 for J ≥ 5/2, result 3 for larger N, the other bounds of result 4, and results 5 to 8.

**Results.** All statements are about the non-zero eigenvalues λ of the operator Q; the volume is a constant times √|Q|.

1. **Fixed common spin (for J ≤ 2 due to Fitch).** For every J there is a constant c_J > 0 with |λ| ≥ c_J, for all values of the four outer spins.
2. **Permutations (due to Fitch).** The spectrum does not change when the four outer spins are permuted, although the class of signs has no such symmetry.
3. **One bounded outer spin.** For every N there is a constant c_N > 0 with |λ| ≥ c_N (J + ½) as soon as one outer spin is at most N, for all J and all values of the other three.
4. **Explicit bounds, uniform in J, for several families.** For integer J: |λ| ≥ (2J + 1)/π² if two outer spins are equal, and |λ| ≥ (2J + 1)/π if exactly two outer spins are integers (due to Fitch, with the larger bound √(2J(J+1)/π)). Four more families are in Theorem 4 of the paper.
5. **One pair larger than the other by a multiple of J + 1 (new in 1.1).** Split the outer spins into p, q with p − q an integer and p′ ≠ q′. Put a = p + q + 1, b = p′ + q′ + 1 and E = 2[p′(p′+1) + q′(q′+1) − p(p+1) − q(q+1)]. If E ≥ 8(J+1)(a+b), then |λ| ≥ (2J+1)E/(13πb²). This holds for every J.
6. **Half-odd J, two bounds with constants that do not depend on the spins, on parts of the class (new in 1.1).** Three of the outer spins, p₁ ≤ p₂ ≤ p₃, differ by integers; p₀ is the fourth, and r₄ is the largest of the four. For every ε > 0 there are constants c, δ > 0 with
   - |λ| ≥ c√J if p₃ − p₂ ≥ εr₄, and |λ| ≥ cJ if also J ≥ εr₄;
   - |λ| ≥ c√J if J ≤ δr₄ and |p₀ − p₁| ≥ εr₄.
7. **Integer J, the two middle spins apart (new in 1.1).** Let r₁ ≤ r₂ ≤ r₃ ≤ r₄ be the outer spins in increasing order. For every ε > 0 there is a constant c > 0 with |λ| ≥ c (J + ½) if r₃ − r₂ ≥ εr₄.
8. **Integer J, the two middle spins close (new in 1.1).** Let the outer spins differ by integers.
   - If r₃ − r₂ = 1, then |λ| ≥ (2J + 1)/(π(π + 5/2 + 2 log(2r₃))).
   - If r₁ ≤ (1 − ε)r₂ with 0 < ε < 1, then |λ| ≥ (2J + 1) ε^((r₃−r₂)/2)/(π(π + ½)).
   - For every ε > 0 there is a constant A ≥ 1 with |λ| ≥ (2J + 1)/A^(1+r₃−r₂) if J differs from √(r₄² − r₁²) by at least εr₄.

So a family of spins without a gap would need all five spins to go to infinity. For half-odd J it would also need p₃ − p₂ to be small compared with r₄, for integer J r₃ − r₂. Table 1 of the paper says which spins are covered by which theorem.

**What stays open.** Whether c_J can be chosen independent of J. The spins that this paper does not cover satisfy: for half-odd J, p₃ − p₂ = o(r₄), and also p₀ − p₁ = o(r₄) if J = o(r₄); for integer J, the outer spins are pairwise different and differ by integers, r₃ − r₂ = o(r₄), and also r₄ − r₁ = o(r₄) if J = o(r₄). Section 17 of the paper lists more conditions. We do not claim that every such set of spins is undecided. A gap needs one constant for all spins, so **class 5.2 is still undecided in the strict sense**, and with it the classes 6.7, 6.9, 7.11, 7.16, 7.20 and 7.30 at six and seven edges.

**Which constants are explicit.** All constants in items 4 and 5 and in the first two lines of item 8. Those in item 6 are not explicit, because the proof is by contradiction with a limit of the spins. Those in item 7 and in the last line of item 8 are not explicit, because the proofs use compactness. Item 3 has an explicit constant for integer J only. In item 1 no constant is computed here, except that J ≤ 2 has explicit bounds in Fitch's paper; for half-odd J ≥ 5/2 a part of the proof is a compactness argument that gives no constant.

**What is used from others.** The factorisation of the operator, which is in Fitch's paper (Theorem 6.2) and in our previous paper. For item 3 with half-odd J, a theorem of Mukhin, Tarasov and Varchenko on the Yangian of gl(2) ([arXiv 1303.1578](https://arxiv.org/abs/1303.1578), Corollary 5.4).
Fitch's paper is the only earlier proof about a gap for this class that we know of. Brunnemann and Rideout ([0706.0469](https://arxiv.org/abs/0706.0469)) have numerical results for all sign configurations at five edges. If you know another, please open an issue and it will be credited.

## Programs
Python 3 with numpy. Each program ends with the line `RESULT <name>: ALL CHECKS PASSED` and takes less than a minute.

- `python programs/check_class52.py`: the operator from spin matrices against the closed formulas, permutations of the outer spins, kernel dimensions by exact elimination modulo a prime, the bounds of Theorem 4, Table 2 of the paper.
- `python programs/check_proof_steps.py`: single steps of the proofs of Theorems 1 to 4.
- `python programs/check_uniform.py` (new in 1.1): the steps behind Theorems 5 to 9. The identities behind Theorem 5 and its bound, the lemmas on rotating vectors, the multiplier near the open side, singular values for half-odd J; for integer J the bounds of Theorem 9 (i) and (ii), the means over the orbits and the part of the kernel functions outside the region of the triangle inequalities. Theorem 7 is not tested directly. Five controls violate a hypothesis on purpose and must fail.

The proofs do not depend on the programs. `programs/tools.py` has the common functions. The workflow in `.github/workflows/checks.yml` runs the three programs on a GitHub machine and requires the RESULT line of each.

## Versions
- 1.3 (24 December 2026): wording only; no statement, proof, number or program is changed.
- 1.2 (23 December 2026): credits to J. Z. Fitch in the abstract, the introduction, the theorem headings and the last section. The theorems, the proofs and the programs are unchanged.
- 1.1 (23 December 2026): Theorems 5 to 9 with proofs (Sections 11 to 16), Table 1, more conditions on a family of spins without a gap (Section 17), the program `check_uniform.py`. Theorems 1 to 4 and their proofs are unchanged.
- 1.0 (23 December 2026): first version.

## Use of AI
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.
Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
