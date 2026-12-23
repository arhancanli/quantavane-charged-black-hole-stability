# Scalar-type gravitational modes of charged static black holes with a cosmological constant

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Kodama and Ishibashi reduced the linear perturbations of charged static black holes in D dimensions to master equations. For perturbations of scalar type, Table I of the review ([arXiv:1103.6148](https://arxiv.org/abs/1103.6148)) has question marks for charged holes with a cosmological constant Λ < 0 in D ≥ 5 and Λ > 0 in D ≥ 6. The paper proves which way the answer goes for Λ < 0 and for extremal holes with Λ > 0.

## Results
Metric function f = K − λr² − 2M/r^(D−3) + Q²/r^(2D−6), λ = 2Λ/((D−1)(D−2)), K = 1, 0, −1. "Extremal" means that the event horizon and the inner (Cauchy) horizon coincide. r_h is the event horizon, r_c the cosmological horizon.

**Theorem 1 (Λ < 0).** For every D ≥ 4, every charge up to and including extremality and K = 1, 0, −1, no scalar-type mode grows if the metric and the electric potential at infinity are kept fixed. The paper derives what this condition means for the two master fields.

**Theorem 2 (Λ > 0, D ≥ 7, round horizon).** Every extremal hole has a growing scalar-type mode with l = 2, and so have the non-extremal holes near it.

**Theorem 3 (Λ > 0, D = 6, round horizon).** The extremal hole has a growing scalar-type mode if and only if

(67 − 4√10)/108 < Q²/r_h⁶ < (67 + 4√10)/108,

that is 0.4217 < r_h/r_c < 0.6485. This is the range in which the near-horizon mass violates the Breitenlohner–Freedman bound of AdS₂. For extremal holes outside it no scalar-type mode grows.

## Limits
- Single modes of the linearised equations. "Unstable" means one regular growing mode. "No growing mode" is not decay; there is no rate, no bound for sums of infinitely many modes and no non-linear statement.
- In D = 6 the instability is extremely weak: σ r_h is about 8 × 10⁻¹⁵ at Q²/r_h⁶ = 0.62, and the mode is gone when r_h f′(r_h) exceeds about 1.15 × 10⁻¹³ (both numerical).
- Theorems 2 and 3 are for the round sphere. For other horizons Theorem 3 is false; an example is S² × S² with Q²/r_h⁶ = 1/2.
- Open: the threshold curve for non-extremal holes with Λ > 0, and the non-extremal holes in D = 6 away from the interval.
- For Λ < 0 in D = 4, 5, 6 other conditions at infinity exist and are not treated.

## Credits
- Kodama and Ishibashi: the master equations, the method of S-deformation, tensor and vector modes, charged holes in D = 4, 5 (Λ ≥ 0) and D = 4 (Λ < 0).
- Konoplya and Zhidenko (2008, 2009, 2014): numerical stability for Λ < 0, D = 5 to 11; discovery of the instability for Λ > 0, D ≥ 7.
- Cardoso, Lemos and Marques (2009): the instability near r_h = r_c and its threshold. Bousso, DeWolfe and Myers (2002): the masses on products of (anti-)de Sitter space and a sphere, with the same threshold.
- Tanabe (2015): the critical charge at large D.
- Liu, Su and Zeng (2025): the condition on the master fields for fixed metric and field strength at infinity in D = 4.
- Dias and Santos (2020): the near-horizon origin of the instability, its presence at extremality for all r_h/r_c in D ≥ 7 (numerical), and the window and growing modes in D = 6.
- Hinterbichler, Levin and Zukowski (2013): the D = 6 window for the product AdS₂ × S⁴, in words.
- Durkee and Reall; Hollands and Wald; Hollands and Ishibashi: violation of the near-horizon bound implies instability.
- E. Vitchev (2026): charged holes with Λ = 0 in D = 6 to 11.

We have not found an earlier proof of Theorem 1 for D ≥ 5, of Theorem 2, or of Theorem 3. Section 1.5 of the paper lists where we looked, what was refused and what we did not search.

## Programs
Details are in `programs/README.txt`. Python; only the third program needs numpy. The proofs do not depend on them.

| Program | What it does |
|---|---|
| `check_identities.py` | the identities and finite inequalities of the proofs, exact rational numbers |
| `check_static.py` | separate floating-point code: counts zeros of the static solution for up to 2565 holes |
| `check_einstein_maxwell.py` | the master equations and the formulas for metric and potential, from the linearised Einstein–Maxwell equations of the full metric, modulo a prime |
| `check_growth.py` | the growth rates and thresholds quoted in the paper (numerical) |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

A companion paper treats neutral holes: [quantavane-black-hole-stability](https://github.com/arhancanli/quantavane-black-hole-stability).

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
