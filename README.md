# The volume gap at five-valent vertices: the last sign class at fixed common spin

**Arhan Canli** (Quantavane). Preprint, version 1.0, 23 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, not formalised in Lean.

In loop quantum gravity the volume of a region of space can take only certain values. The [previous paper](https://github.com/arhancanli/quantavane-volume-gap-many-edges) asked at which vertices of a spin network the volume operator of Ashtekar and Lewandowski has a smallest non-zero eigenvalue, a gap.
For five edges in general position it left one class of signs undecided, called 5.2. In this class one edge is distinguished, with spin J (the common spin). The other four edges are called outer.

**Results.** All statements are about the non-zero eigenvalues λ of the operator Q; the volume is a constant times √|Q|.

1. **Fixed common spin.** For every J there is a constant c_J > 0 with |λ| ≥ c_J, for all values of the four outer spins.
2. **Permutations.** The spectrum does not change when the four outer spins are permuted, although the class of signs has no such symmetry.
3. **One bounded outer spin.** For every N there is a constant c_N > 0 with |λ| ≥ c_N (J + ½) as soon as one outer spin is at most N, for all J and all values of the other three.
4. **Explicit bounds, uniform in J, for several families.** For integer J: |λ| ≥ (2J + 1)/π² if two outer spins are equal, and |λ| ≥ (2J + 1)/π if exactly two outer spins are integers. Four more families are in Theorem 4 of the paper.

So a family of spins without a gap would need all five spins to go to infinity.

**What stays open.** Whether c_J can be chosen independent of J. A gap needs one constant for all spins, so **class 5.2 is still undecided in the strict sense**, and with it the classes 6.7, 6.9, 7.11, 7.16, 7.20 and 7.30 at six and seven edges.

**Which constants are explicit.** All constants in item 4. Item 3 has an explicit constant for integer J only. In item 1 no constant is computed here, except that J = ½ and J = 1 have explicit bounds in the previous paper; for half-odd J ≥ 3/2 a part of the proof is a compactness argument that gives no constant.

**What is used from others.** The factorisation of the operator from the previous paper. For item 3 with half-odd J, a theorem of Mukhin, Tarasov and Varchenko on the Yangian of gl(2) ([arXiv 1303.1578](https://arxiv.org/abs/1303.1578), Corollary 5.4).
We looked through the titles of papers that cite the works of Brunnemann, Rideout, Thiemann, Bianchi and Haggard on this operator and found no earlier proof about a gap for this class. Brunnemann and Rideout ([0706.0469](https://arxiv.org/abs/0706.0469)) have numerical results for all sign configurations at five edges. If you know a proof, please open an issue and it will be credited.

## Programs
Python 3 with numpy. Each program ends with `ALL CHECKS PASSED` and takes less than a minute.

- `python programs/check_class52.py`: the operator from spin matrices against the closed formulas, permutations of the outer spins, kernel dimensions by exact elimination modulo a prime, the explicit bounds, the table of the paper.
- `python programs/check_proof_steps.py`: single steps of the proofs.

The proofs do not depend on the programs. `programs/tools.py` has the common functions. The workflow in `.github/workflows/checks.yml` runs both programs on a GitHub machine.

## Use of AI
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.
Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
