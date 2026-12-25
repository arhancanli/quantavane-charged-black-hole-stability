# Charged static black holes with a cosmological constant: exactly one critical charge in every dimension D ≥ 7

**Arhan Canli** (Quantavane). Preprint, version 3.4, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Main result.** Static black holes with a positive cosmological constant Λ and a large electric charge are unstable in D ≥ 7 dimensions; Konoplya and Zhidenko discovered this numerically in 2009. The paper proves: for every D ≥ 7 and every ratio 0 < r_h/r_c < 1 of the radii of the event and the cosmological horizon there is exactly one critical charge. A growing mode of scalar type exists if and only if the charge is larger. The proof uses no computer.

Known before: the critical charge as a numerical curve for D = 7 to 11 (Dias and Santos 2020), for r_h → r_c (Cardoso, Lemos and Marques 2009) and at leading order in 1/D, one for each harmonic (Tanabe 2015), who also noted that the one of l = 2 is the smallest. The method rests on the master equations and the S-deformation of Kodama and Ishibashi, and on the deformation built from a static solution (Kimura and Tanaka 2018). New is that the deformation of one hole works for all holes with less charge.

The paper also contains the results of the earlier versions: Λ < 0, extremal holes, and D = 6.

## Results
Metric function f = K − λr² − 2M/r^(D−3) + Q²/r^(2D−6), λ = 2Λ/((D−1)(D−2)), K = 1, 0, −1. "Extremal" means that the event horizon and the inner (Cauchy) horizon coincide. r_h is the event horizon, r_c the cosmological horizon.

**Theorem 1 (Λ < 0).** For every D ≥ 4, every charge up to and including extremality and K = 1, 0, −1, no scalar-type mode grows if the metric and the electric potential at infinity are kept fixed. The paper derives what this condition means for the two master fields.

**Theorem 2 (Λ > 0, D ≥ 7, round horizon).** Every extremal hole has a growing scalar-type mode with l = 2, and so have the non-extremal holes near it.

**Theorem 3 (Λ > 0, D = 6, round horizon).** The extremal hole has a growing scalar-type mode if and only if

(67 − 4√10)/108 < Q²/r_h⁶ < (67 + 4√10)/108,

that is 0.4217 < r_h/r_c < 0.6485. This is the range in which the near-horizon mass violates the Breitenlohner–Freedman bound of AdS₂. For extremal holes outside it no scalar-type mode grows.

### The critical charge (Λ > 0; new in version 3.0)
**Theorem 11 (order of the holes, D ≥ 4).** If one hole has a growing mode with a given harmonic, so has every hole with a larger charge and the same r_h/r_c, or the same Λ r_h². This holds for every compact Einstein horizon with K = 1.

**Theorem 12 (round horizon).** (a) D ≥ 7: exactly one critical charge 0 < Q_* < Q_ext for every 0 < r_h/r_c < 1. (b) The same for given horizon radius and Λ, if Λ r_h² is below ((D−2)/2)(D − 3 − 2/(D−4)); above this value nothing grows. (c) For given r_h/r_c each single harmonic has at most one critical charge, in every D ≥ 4. (d) At the critical charge nothing grows, and there is a static solution without zeros that is bounded at both horizons.

**Theorem 14 (the same mass, D ≥ 7).** For given mass M and Λ there is exactly one critical charge if M is below an explicit mass M_c, and every charged hole has a growing mode if M ≥ M_c. The three families have the same critical holes, and these form one continuous curve.

**Corollary 13.** Without a growing mode the static solution that is bounded at the cosmological horizon has no zero.

**Computed here, not proved in this paper** (a [later preprint](https://github.com/arhancanli/quantavane-l2-decides-charged-black-holes) proves it for every D ≥ 7, for D ≥ 8 with the help of a computer)**:** l = 2 is the first harmonic to grow in D = 7 to 12, 14, 17 and 20, wherever the computation resolves it. That higher harmonics are more stable was stated before from numerical work by Konoplya and Zhidenko (2007, 2014, D up to 11), and at leading order in 1/D by Tanabe (2015), Chen and Li (2017) and Li, Zhang and Chen (2019). Versions up to 3.0 did not say this. A computer-assisted proof for every D is in a separate paper, https://github.com/arhancanli/quantavane-l2-decides-charged-black-holes; it uses Theorems 2, 6 and 12 of this one.

### Non-extremal holes (Λ > 0, round horizon; version 2.0)
**Theorem 7.** The special cases D = 6 and D = 7 of Theorem 12, with bounds. In D = 6 there is one critical charge for 0.4217 < r_h/r_c < 0.6485, and for all other ratios no hole has a growing mode.

**Theorem 8 (D = 6).** Every unstable non-extremal hole has r_h f′(r_h) < 10⁻⁹. Extremal holes outside the closed interval of Theorem 3 have a neighbourhood of holes without growing modes.

**Theorem 9 (D ≥ 7).** A closed formula for an upper bound of the critical charge as a function of r_h/r_c, and a linear condition for the absence of growing modes. Both are sharp for r_h → r_c.

**Theorems 5, 6 and 10.** For a fixed harmonic l the holes lie on segments that end at an extremal hole or in the limit r_c → r_h; if nothing grows at an extremal end, nothing grows on the segment. Harmonics l ≥ D − 3 never grow, and in D = 7 only l = 2 can. In every D ≥ 8 there are extremal holes in which l = 3 grows. Which harmonics grow in D = 6 to 11 was found numerically by Dias and Santos.

**Enclosures by interval arithmetic.** Two values of Q/Q_ext for each r_h/r_c. At the first one no scalar-type mode with any l grows, at the second one a mode with l = 2 grows. By Theorem 12 the one critical charge lies between them, in all 35 cases.

| r_h/r_c | D = 7 | D = 8 | D = 9 | D = 10 | D = 11 |
|---|---|---|---|---|---|
| 0.4 | 0.99765–0.99800 | 0.9851–0.9864 | 0.9699–0.9735 | 0.9546–0.9614 | 0.9310–0.9512 |
| 0.5 | 0.99106–0.99176 | 0.9622–0.9652 | 0.9343–0.9395 | 0.9119–0.9188 | 0.8944–0.9026 |
| 0.6 | 0.9800–0.9816 | 0.9304–0.9359 | 0.8877–0.8964 | 0.8553–0.8665 | 0.8308–0.8440 |
| 0.7 | 0.9679–0.9704 | 0.8957–0.9038 | 0.8372–0.8498 | 0.7938–0.8097 | 0.7613–0.7798 |
| 0.8 | 0.9572–0.9606 | 0.8610–0.8718 | 0.7871–0.8036 | 0.7330–0.7536 | 0.6923–0.7161 |
| 0.9 | 0.9451–0.9494 | 0.8217–0.8355 | 0.7344–0.7549 | 0.6715–0.6968 | 0.6239–0.6530 |
| 0.95 | 0.9331–0.9383 | 0.7964–0.8121 | 0.7042–0.7271 | 0.6380–0.6660 | 0.5879–0.6197 |

## Limits
- Single modes of the linearised equations. "Unstable" means one regular growing mode. "No growing mode" is not decay; there is no rate, no bound for sums of infinitely many modes and no non-linear statement.
- In D = 6 the instability is extremely weak: numerically σ r_h is at most about 1.4 × 10⁻¹⁴, and the mode is gone when r_h f′(r_h) exceeds about 2 × 10⁻¹³ at the most favourable charge. The proved bound 10⁻⁹ is not sharp. The width behaves like exp(−π/ν), where ν² ≤ 0.0085 measures how far the near-horizon bound is violated.
- Theorems 2, 3, 5 to 10, 12 and 14 are for the round sphere. For other horizons Theorem 3 is false; an example is S² × S² with Q²/r_h⁶ = 1/2.
- Open: explicit bounds of the critical charge for small r_h/r_c; other families of holes, such as fixed charge and Λ with a falling mass.
- For Λ < 0 in D = 4, 5, 6 other conditions at infinity exist and are not treated.

## Credits
- Kodama and Ishibashi: the master equations, the method of S-deformation, tensor and vector modes (charged holes with K = −1 in their review of 2011), charged holes in D = 4, 5 (Λ ≥ 0) and D = 4 (Λ < 0). The condition in Theorem 9 for the absence of growing modes is positivity of their deformed potential.
- Konoplya and Zhidenko (2008, 2009, 2014): numerical stability for Λ < 0, D = 5 to 11; discovery of the instability for Λ > 0, D ≥ 7, with the static mode at the threshold.
- Kodama (2004): neutral holes with horizons of constant curvature have no regular static perturbation except changes of the mass and rotations. Not cited in versions 1.0 to 2.1.
- Cardoso, Lemos and Marques (2009): the instability near r_h = r_c and its threshold, and a sufficient criterion that, evaluated numerically in D = 7 to 11, is stronger than the closed bound of Theorem 9. Bousso, DeWolfe and Myers (2002): the masses on products of (anti-)de Sitter space and a sphere, with the same threshold.
- Tanabe (2015): the critical charge at leading order in 1/D, one for each harmonic, and that the one of l = 2 is the smallest.
- Kimura (2017), Kimura and Tanaka (2018): S-deformations built from static solutions; one exists for every stable potential. Not cited in versions 1.0 to 2.1.
- Liu, Su and Zeng (2025): the condition on the master fields for fixed metric and field strength at infinity in D = 4.
- Dias and Santos (2020): the near-horizon origin of the instability, its presence at extremality for all r_h/r_c in D ≥ 7 (numerical), the critical charge as a numerical curve in D = 7 to 11, the harmonics that grow in D = 6 to 11, and the window and growing modes in D = 6.
- Hinterbichler, Levin and Zukowski (2013): the D = 6 window for the product AdS₂ × S⁴, in words.
- Durkee and Reall; Hollands and Wald; Hollands and Ishibashi: violation of the near-horizon bound implies instability.
- E. Vitchev (2026): charged holes with Λ = 0 in D = 6 to 11.

We know of no earlier proof of Theorem 1 for charged holes in D ≥ 5, of Theorems 2 and 3, or of Theorems 5, 7, 8, 10, 11, 12 and 14. For holes without charge (Q = 0, Λ < 0, D ≥ 5) two parts of Theorem 1 were known: Birmingham and Mokhtari solved the massless hyperbolic hole, and P. T. Chruściel, E. Delay and P. Klinger ([arXiv:1710.07597](https://arxiv.org/abs/1710.07597), 2017) found positive deformed potentials for ranges of small masses (flat horizons; spherical ones in D = 6 and 7; hyperbolic ones if the first eigenvalue of the horizon is large enough). They do not treat charged holes. All masses without charge are in the companion paper. Theorem 6 for D = 5 is due to Kodama and Ishibashi. For Λ > 0 and D = 7 to 11 the instability at extremality, the critical charge and the unstable harmonics were known numerically. Section 1.7 of the paper lists where we looked, what was refused and what we did not search. Theorems 12 and 14 use the stability of holes without charge from the companion paper.
- P. Hintz (2017, [arXiv:1702.05239](https://arxiv.org/abs/1702.05239)): in D = 4 every stationary solution close to a non-degenerate Reissner–Nordström–de Sitter solution is a slowly rotating Kerr–Newman–de Sitter solution. Not cited in versions 1.0 to 3.2. Slowly rotating charged black holes with a positive cosmological constant in D ≥ 5, and the growing mode that they inherit for D ≥ 7 above the critical charge, are the subject of two later preprints: [odd D, equal angular momenta](https://github.com/arhancanli/quantavane-rotating-black-hole-instability) and [every D, all rotation planes](https://github.com/arhancanli/quantavane-rotating-black-holes-every-dimension).

## Programs
Details are in `programs/README.txt`. Python; programs 3, 7, 8 and 12 need numpy. The proofs of Theorems 11, 12 and 14 use no program. The other proofs do not depend on them either, with two exceptions: Theorem 6 (D = 7, l = 3) and Theorem 8 use the signs of explicit polynomials that `check_order.py` verifies in exact arithmetic, and Theorem 8(d) and the enclosures of the critical charge are computations with interval arithmetic.

| Program | What it does |
|---|---|
| `check_identities.py` | the identities and finite inequalities of the proofs, exact rational numbers |
| `check_static.py` | separate floating-point code: counts zeros of the static solution for up to 2565 holes |
| `check_einstein_maxwell.py` | the master equations and the formulas for metric and potential, from the linearised Einstein–Maxwell equations of the full metric, modulo a prime |
| `check_growth.py` | the growth rates and thresholds quoted in the paper (numerical) |
| `check_order.py` | exact rational numbers, polynomials for Theorems 6 and 8 |
| `check_charge.py` | exact rational numbers, Theorems 9 and 10, and the proof of Theorem 7 in version 2.0 |
| `strip_d6.py` | interval arithmetic, three unstable non-extremal holes in D = 6 |
| `critical_charge.py` | interval arithmetic, the enclosures in the table above |
| `check_unique.py`, `check_mass.py` | new: exact rational numbers, the identities and inequalities behind Theorems 11, 12 and 14 |
| `check_core.py` | new: exact, a separate program for the same core, starting from the long potential as printed by Cardoso, Lemos and Marques |
| `numerics_unique.py` | new: floating point, an attempt to refute Theorems 12 and 14 (D = 7 to 12, 14, 17 and 20, all harmonics up to D − 4); it found no contradiction. It proves nothing |
| `certify_boxes.py`, `random_holes.py` | extra: the threshold on a range of parameters; a floating-point test at random holes |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

A companion paper treats neutral holes: [quantavane-black-hole-stability](https://github.com/arhancanli/quantavane-black-hole-stability).

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
