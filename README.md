# How much several small static black holes shrink the cosmological horizon

**Arhan Canli** (Quantavane). Preprint, version 1.1, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A static region with cosmological constant Λ > 0 contains several small black holes and perhaps matter. It is bounded by a cosmological horizon of area A_c (units G = c = 1). In empty de Sitter space A_c = 12π/Λ. How much smaller is A_c with the black holes inside? In particular, is

(T) A_b + A_c + √(A_b A_c) ≤ 12π/Λ,

where A_b is the total area of the black holes? For small masses m_i this asks for a relative loss of A_c of at least 2√(Λ/3)·√(Σ m_i²).

## The results
**Theorem 1 (linear theory).** Point masses m_i at any places of the static patch of de Sitter space are held by matter with the null energy condition, and the energy density on the cosmological horizon is not negative. At first order the relative loss of A_c is at least 0.94 times 2√(Λ/3)·Σ m_i, and at least 2√(Λ/3)·Σ m_i if the masses lie on a line through the centre. It is always at least 2√(Λ/3)·√(Σ m_i²), so (T) holds at first order. This is for fixed positions, fixed mass ratios and a fixed profile of the matter.

**Theorem 2 (exact states).** The corresponding bounds hold for sequences of exact static states with the null energy condition and nonnegative energy density on the cosmological horizon, whose black holes shrink to points, under explicit hypotheses on the convergence (H1 to H3 in the paper). No symmetry is assumed.

**Proposition 9 (states with an axis, new in version 1.1).** If the states in Theorem 2 have an axis of symmetry, the relative loss of A_c is at least 2√(Λ/3)·Σ m_i to leading order, without a further hypothesis on the shape of the cosmological horizon. So (T) holds strictly for all fixed mass ratios if N ≥ 2 and the black holes are small enough. For the vacuum states below this was known from Theorem 4. New are states with matter; we have no example of such a sequence.

**Theorem 4 (vacuum).** For McCormick's static vacuum states near de Sitter space, with N black holes of masses μ_a m and Λ = 3, A_c = 4π − 8πm Σμ_a + o(m). (T) holds strictly, if the masses are small enough,
- for these states with N ≥ 2 black holes, for all fixed μ_1, ..., μ_N,
- for McCormick's states with one or more small black holes near a Schwarzschild-de Sitter solution,
- for the states of LeFloch and Rozoy with two small black holes in de Sitter space ([arXiv:2610.34555](https://arxiv.org/abs/2610.34555)), equal or not, uniformly for mass fractions in [θ_0, 1 − θ_0].

The order of the limits matters: first the mass ratios are fixed, then the masses go to zero. How small they have to be is not said.

## Why it is true
Away from the centre a mass has less energy with respect to the static time, but it is driven outwards, and something has to hold it. Test the balance of forces with a rotation of the half sphere in the plane of one space direction and the lapse, multiplied by the tangent of the angle. Then the stresses of the matter enter only through one combination, energy density plus stress in one direction, and this is nonnegative. On a line through the centre the supporting matter costs at least as much as the masses gain by their places. For masses all around the centre it can cost a little less, but the energy is never below 0.94 times the sum of the masses. For exact states an integral identity of Li and Xia takes the place of the balance of forces, and each small black hole contributes a fixed amount to it.

## What was known
- G. W. Gibbons, S. W. Hawking (Phys. Rev. D 15, 1977): the first law, by which energy inside lowers the area of the cosmological horizon. See also M. Urano, A. Tomimatsu, H. Saida ([arXiv:0903.4230](https://arxiv.org/abs/0903.4230)) and B. Banihashemi, T. Jacobson, A. Svesko, M. Visser ([arXiv:2208.11706](https://arxiv.org/abs/2208.11706)).
- K. Maeda, T. Koike, M. Narita, A. Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029)) and G. W. Gibbons ([arXiv:hep-th/9809167](https://arxiv.org/abs/hep-th/9809167)): the inequality (T) for one black hole.
- R. A. Mittermeier ([doi:10.5281/zenodo.25608167](https://doi.org/10.5281/zenodo.25608167)): (T) for one black hole in spherical symmetry with an exact identity; (T) at first order around every Schwarzschild-de Sitter solution (Proposition 9.2 there, Proposition 5 here); and time symmetric data that are not static, close to these solutions, for which (T) fails. For such data see also [an earlier paper](https://github.com/arhancanli/quantavane-horizon-area-counterexample).
- [The case of one mass in the linear theory, and the bound 12π/Λ for the total area](https://github.com/arhancanli/quantavane-horizon-area-bound); [(T) for two black holes on an axis with equal areas, of every size, and for unequal areas up to a factor that depends on their quotient](https://github.com/arhancanli/quantavane-two-black-holes-axis).
- S. McCormick ([arXiv:2612.13691](https://arxiv.org/abs/2612.13691)); P. G. LeFloch, L. Rozoy ([arXiv:2610.34555](https://arxiv.org/abs/2610.34555), [arXiv:2611.31019](https://arxiv.org/abs/2611.31019)): static vacuum states with several small black holes.
- O. J. C. Dias, G. W. Gibbons, J. E. Santos, B. Way ([arXiv:2303.07361](https://arxiv.org/abs/2303.07361)): numerical binaries with two equal black holes.
- J. Li, C. Xia ([arXiv:1603.02201](https://arxiv.org/abs/1603.02201)): the integral identity.
- M. Engman (Manuscripta Math. 93, 1997, and [arXiv:math/9910038](https://arxiv.org/abs/math/9910038)) and M. Abreu, P. Freitas ([arXiv:math/9909181](https://arxiv.org/abs/math/9909181)): the area as a coordinate on a sphere with an axis. The identity for such spheres that Proposition 9 needs (Lemma 8) follows in two lines from formulas in either of the two arXiv papers.

## What is not shown
- (T) for large black holes of unequal area.
- How small the black holes have to be, and a bound that is uniform in the mass ratio.
- The bounds of Theorem 1 for exact states outside of the hypotheses of Theorem 2, for example with strings or thin shells, or with black holes that approach the cosmological horizon.
- The states of LeFloch and Rozoy with two small black holes in a Schwarzschild-de Sitter region (not checked).
- Which states give equality, rotating black holes, degenerate horizons, other dimensions.

## Programs
Python 3.9 or newer; numpy (version 2) and scipy. Each program ends with one RESULT line and contains controls: wrong statements that it has to reject. No proof depends on a program.

| Program | What it tests |
|---|---|
| `linear_bound.py` | exact arithmetic: the formula for the energy for smooth spherically symmetric matter, and the Einstein equations for the C-metric at random rational points; floating point: strings, a shell, random configurations, the areas of the C-metric |
| `axis_sphere.py` | exact arithmetic and floating point: the identity of Lemma 8 for spheres with an axis, with cones at the poles as a control |
| `horizons.py` | exact arithmetic: the contribution of one small black hole; floating point: the identity of Li and Xia for Schwarzschild-de Sitter solutions, and the first order change of both horizons when a shell of dust is added |

    cd programs && ./run_and_check.sh python3 linear_bound.py

The paper compiles with any LaTeX: `pdflatex main.tex` twice.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Versions
- 1.1 (25 December 2026): Lemma 8 and Proposition 9 on states with an axis, the program `axis_sphere.py`, references to M. Engman and to M. Abreu and P. Freitas. All earlier statements and their numbers are unchanged.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
