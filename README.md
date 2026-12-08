# Resurgence data for complex Chern–Simons theory on hyperbolic knots

This repository contains **data only**. For hyperbolic knots K ⊂ S³ and gauge group SL(2, ℂ) it records:

- the asymptotic (perturbative) series of complex Chern–Simons theory around every flat connection, at meridian holonomy x = 1 and on a grid of x near 1;
- the q-series that resum them: holomorphic blocks, inverted Habiro series, F_K, the 3D index;
- the Stokes automorphisms between the cones of the τ-plane, as exact series in q̃ = e^{−2πi/τ} (upper half-plane) and y = q̃⁻¹ (lower half-plane), both at x̃ = 1 and as Laurent polynomials in x̃ = e^{U/τ};
- for 4_1 and 5_2, the data at the critical points of the x-plane (branch points and Alexander zeros): critical series and critical Stokes automorphisms.

The data were produced with exact arithmetic where possible, and with stated precision otherwise. Each file carries a `status` and a `label` that say how much of it is proved, computed exactly, numerical, or conjectural. **The Stokes data are recorded, not proved.** They come from the exact radial resummation of the perturbative series by holomorphic blocks, and that identification is supported numerically, as in Garoufalidis–Gu–Mariño(–Wheeler). The files say so: their label is `conjectural (radial formula)`.

Repository: https://github.com/zE-witX/Twist-knots (data release; the code that produced the data is not part of it).

## Knots

Generated from `MANIFEST.json` (294 files). Masbaum's twist knots: 4_1 = K₋₁, 5_2 = K₂, 6_1 = K₋₂, 7_2 = K₃, 8_1 = K₋₃, 9_2 = K₄, 10_1 = K₋₄.

| knot | family | non-abelian sectors at x = 1 | files | content |
|---|---|---|---|---|
| 4_1 | twist knot K₋₁ | 2 | 29 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, blocks, q-difference modules, A± (q̃^30), Γ±, F_K, index, critical |
| 5_2 | twist knot K₂ | 3 | 29 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, blocks, q-difference modules, A± (q̃^60), Γ±, F_K, index, critical |
| 6_1 | twist knot K₋₂ | 4 | 27 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, blocks, q-difference modules, A± (q̃^30), Γ±, F_K, index |
| 7_2 | twist knot K₃ | 5 | 27 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, blocks, q-difference modules, A± (q̃^30), Γ±, F_K, index |
| 8_1 | twist knot K₋₃ | 6 | 23 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, q-difference modules, A± (q̃^60), Γ± (partial), F_K, index |
| 9_2 | twist knot K₄ | 7 | 25 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, q-difference modules, A± (q̃^60), Γ±, F_K, index |
| (−2,3,7) | pretzel (−2,3,7) | 6 | 24 | classical, colored Jones / Habiro / recurrence, Φ₀, φ_σ, inverted Habiro, blocks, q-difference modules, A± (q̃^60), F_K, index |
| 10_1 | twist knot K₋₄ | 8 | 17 | classical, colored Jones / Habiro / recurrence, Φ₀ (partial), φ_σ, inverted Habiro, F_K, index |
| 6_2 | double twist knot | – | 20 | classical, colored Jones / Habiro / recurrence, Φ₀ (partial), φ_σ, inverted Habiro, blocks (partial), q-difference modules, F_K, index |
| 7_3 | double twist knot | – | 16 | classical, colored Jones / Habiro / recurrence, Φ₀ (partial), φ_σ, inverted Habiro, F_K, index |
| 7_4 | double twist knot | – | 15 | classical, colored Jones / Habiro / recurrence, Φ₀ (partial), φ_σ, F_K, index |
| 8_3 | double twist knot | – | 12 | classical, colored Jones / Habiro / recurrence, Φ₀ (partial), φ_σ, F_K, index |
| 9_3 | double twist knot | – | 9 | classical, colored Jones / Habiro / recurrence (partial), Φ₀ (partial), φ_σ, F_K, index |
| (−2,3,9) | pretzel (−2,3,9) | – | 9 | classical, colored Jones / Habiro / recurrence (partial), Φ₀ (partial), φ_σ, F_K, index |
| (−2,3,11) | pretzel (−2,3,11) | – | 12 | classical, colored Jones / Habiro / recurrence (partial), Φ₀ (partial), φ_σ, F_K, index |

"(partial)" means that only some of the files of the group exist for that knot.

## Layout

```
data/knots/<knot>/SL2/cs/<item>.json        Chern–Simons side
data/knots/<knot>/SL2/dual/<item>.json      dual side (F_K, 3D index)
data/knots/<knot>/SL2/critical/<item>.json  critical points (4_1, 5_2)
MANIFEST.json                               path, sha256, schema, status, label, order of every file
kdb_data.py                                 reader (Python standard library)
```

Every file is one JSON object. It contains:
- the common header `schema`, `knot`, `group` ({"family": "SL", "N": 2}), `side`, `refs`, `status`, `label` (and, where the label was summarised, the original label as `label_detail`);
- one or more `convention` fields;
- the data.

## Items

| file | content | form of the data |
|---|---|---|
| `knot.json` | names (census, Rolfsen, two-bridge, twist parameter), triangulation isosig, volume, Chern–Simons invariant | strings (decimal values with their digits) |
| `nz.json` | Neumann–Zagier gluing data and shape field | integer matrices, polynomials |
| `classical.json` | Alexander and Riley polynomials, classical limit of the A-polynomial, the sectors at x = 1 with their actions V_σ | polynomials as strings; decimals |
| `classical_xgrid.json` | V_σ on the x-grid | decimals |
| `colored_jones.json`, `habiro.json`, `recurrence.json` | colored Jones polynomials, cyclotomic (Habiro) coefficients, inhomogeneous recurrence | exponent → coefficient maps; `refs` gives the source |
| `series_trivial_x1.json` | Φ₀(x = 1; h), h = 2πiτ | list of exact rationals "a/b", index = power of h; `extension` holds the longer list (300 orders) where computed |
| `series.json`, `series_trivial_xgrid.json` | Φ₀ exact in x, and on the x-grid (`grid`) | rationals, or rational functions of x; certified decimals on the grid |
| `series_nonabelian_x1.json`, `series_nonabelian_x<a>-<b>.json` | φ_σ(x; h) for each non-abelian sector σ = s1, s2, …, at x = 1 and x = a/b | per sector: exponential data V_σ, one-loop data, coefficient list (exact or decimal with digits) |
| `inverted_habiro.json`, `inverted_habiro_x1.json` | the inverted Habiro series (trivial block) | q-exponent → coefficient maps |
| `blocks_x1.json`, `blocks_x.json` | holomorphic blocks: q-side and q̃-side series | {q-exponent: {x-exponent: coefficient}} |
| `qdiff_module_reduced.json`, `qdiff_module_extended.json` | (x,q)-difference systems of the non-abelian sectors, without and with the trivial connection | matrices of Laurent polynomials |
| `stokes_x.json`, `stokes_x1.json` | Stokes automorphisms A⁺ (upper half-plane, cones I → II) and A⁻ (lower, III → IV) of the non-abelian block, field `reduced` | `coefficients[k][i][j]` = Laurent polynomial in x̃ (exponent → integer) of q̃^(first_order + k) (resp. y), for k ≤ K; at x̃ = 1 an integer |
| `trivial_radial.json`, `trivial_radial_x1.json`, `stokes_phi0.json` | the trivial-connection rows Γ^± of the full Stokes matrices [[1, Γ^±], [0, A^±]] | same format as A^± |
| `fk.json` | F_K(x, q) | {x-power: {q-exponent: integer}} |
| `index.json` | 3D index I(m, e)(q) and Ind^rot(m, x; q) | Laurent polynomials in x, per power of q^{1/2} |
| `critical_series.json` | critical series at the critical points (below) | per point: position, merging sectors, classes of coefficients |
| `critical_stokes.json` | critical Stokes automorphisms (below) | per point: S_plus, S_minus as dicts "k,n" → integer coefficient of q̃^k x̃^n |

## Conventions

These are the conventions used in every file. A file states it explicitly where it deviates.

- **Variables.** h = 2πiτ, q = e^h, q̃ = e^{−2πi/τ}, y = 1/q̃, x = e^U, x̃ = e^{U/τ}, w = x̃ + x̃⁻¹.
- **Sectors.**
  - `0` = trivial connection.
  - s1, s2, … = non-abelian flat connections at x = 1, ordered geometric, conjugate, other complex pairs, real (for 4_1: g, c).
  - Π = complex conjugation of the sectors.
- **Chirality.** The twist knots K_p are in Masbaum's chirality, fixed by d log ℓ / dU = 6p/(p + 1) at the Alexander root on the bifurcating branch. A file in another chirality says so and gives the map (h ↦ −h). The trivial rows of 8_1 are stored in the frame h_family = −h; `trivial_radial.json` of 8_1 says so in `frame_note`.
- **Cones** of the τ-plane:
  - I and II lie in the upper half-plane, next to the positive and the negative real axis;
  - III and IV lie in the lower half-plane, next to the negative and the positive real axis.
  - A⁺ maps the cone-I Borel sums to the cone-II ones; A⁻ maps III to IV.
- **Two versions.** Every object with a deformation in x is stored at x = 1 (or x̃ = 1) and x-deformed.
- **Numbers.** Exact numbers are strings "a/b" or polynomials. Numerical numbers are decimal strings, with the number of correct digits in a `digits` or `label` field. Complex decimals are written "a + b*I".

## Status labels

| label | meaning |
|---|---|
| `known` | taken from the literature and recomputed; see `refs` |
| `[exact]` | computed in exact arithmetic to the stated order |
| `[num]` | numerical, with the stated precision |
| `[num-strong]` | numerical, confirmed by an independent computation (for example two different integrands) |
| `conjectural (radial formula)` | exact series, given the identification of the radial resummation with the Borel sums, which is not proved |

## Critical data (4_1 and 5_2)

`data/knots/<knot>/SL2/critical/` holds the data at the critical points of the x-plane:
- branch points of the A-polynomial curve over the x-line (folds, where two sectors merge);
- zeros of the Alexander polynomial (nodes, where a sector meets the trivial connection).

| file | content |
|---|---|
| `critical_series.json` | for each critical point: its position x_* and u_* = log x_* (30 digits), the merging sectors, and the critical series. At a fold these are the three classes A, B, Q of the uniform (Airy) expansion, each a prefactor (`class_prefactors`) times a series in h; at a node, the classes S and Q. |
| `critical_stokes.json` | for each critical point with Stokes data: the critical Stokes automorphisms S_plus (upper half-plane) and S_minus (lower), as series in q̃ (resp. y) with coefficients Laurent in x̃, the axis factor of the imaginary τ-axis and its series, with the closed form where one is known. |

Points in this release:
- **4_1**: series at x_± = (3 ± √5)/2 (fold and node at once) and at the folds x = e^{±2πi/3}; Stokes data at x_±: the automorphism across the positive real axis and the imaginary-axis factor, with 1 + c = θ₃(q̃²)/(q̃;q̃)²_∞ and e = θ₃(q̃²)/(q̃;q̃)²_∞ − θ₃(q̃)/(q̃;q̃)_∞ through q̃¹².
- **5_2**: series at the three folds u_R, u_c, u_ω (one representative per orbit; 60, 40, 40 orders) and at the node u_Δ (exact); Stokes data S_plus, S_minus to q̃⁶⁰ at u_R, u_c, u_ω, with axis series T = θ₃(q̃)/(q̃;q̃)²_∞ (u_R), P = 1/(q̃;q̃)_∞ (u_c) and U (u_ω, not identified in closed form). The node has no critical Stokes data in this release.

Each point carries its own `label`. Where the series of an axis factor is given by its closed form only, the field `coefficients_from` says so.

Two conventions for reading these files:
- **Leading part at complex points.** At u_c and u_ω, x̃ = e^{u_*/τ} is not of modulus one, so a monomial q̃^k x̃^n has size e^{(−2πk + n Im u_*)/s} on the upper imaginary τ-axis τ = is (and e^{(−2πk − n Im u_*)/s} for y^k x̃^n on τ = −is). The leading part of S_plus, S_minus is the sum of the monomials of size one, not the coefficient of q̃⁰. Every stored monomial has size ≤ 1, and the leading part is unipotent at all six (point, side) pairs. At u_R (real u_*) this is the coefficient of q̃⁰.
- **Sheet labels.** `fold_sheets` and `regular_sheet` in `critical_stokes.json` number the columns of the critical lift at the point (basis J0, J1, G); `merging_sectors` in `critical_series.json` names the sectors at x = 1 continued to the point. The two labellings are independent.

## Reading the data

The files are plain JSON, readable by any language. `kdb_data.py`, a single Python file that uses only the standard library, gives exact access (integers and `fractions.Fraction`; decimal values stay strings):

```python
import kdb_data as kd
kd.knots()                                      # list of knots
kd.items("5_2")                                 # its files, e.g. "cs/stokes_x", "critical/critical_series"
phi0 = kd.series("7_2", "trivial", x="1")       # list of Fractions, coefficient of h^n
s1 = kd.series("7_2", "s1", x="6/5")            # sector s1 at x = 6/5 (dict)
A = kd.stokes("5_2", "plus", x="symbol")        # A[k][i][j] = {x~ exponent: integer}, coefficient of q~^k
G = kd.trivial_row("5_2", "minus", x="1")       # G[k][j] = Fraction, coefficient of y^k
F = kd.critical_series("5_2", point="u_Delta")  # classes S, Q as Fractions
S = kd.critical_stokes("5_2", point="u_R", side="plus")   # S[k][i][j] = {x~ exponent: integer}
```

Run `python3 kdb_data.py --selftest` to check that every file listed in `MANIFEST.json` parses, has the stated sha256 and a complete header.

## Releases

- **v1.0.0** (294 data files, 44.9 MB). Perturbative series, blocks, inverted Habiro series, F_K, 3D index, (x,q)-difference modules, and the Stokes data A^± and Γ^± for the knots of the table; A^± of 8_1 and 9_2 raised to q̃⁶⁰ / y⁶⁰; critical series and critical Stokes data of 4_1 and 5_2.

## How to cite

If you use the data, please cite this repository (see `CITATION.cff`, version v1.0.0) together with
- S. Garoufalidis, J. Gu, M. Mariño, *Peacock patterns and resurgence in complex Chern–Simons theory*;
- S. Garoufalidis, J. Gu, M. Mariño, C. Wheeler, *Resurgence of Chern–Simons theory at the trivial flat connection*.

The literature data (colored Jones polynomials, Habiro coefficients, recurrences) are cited in each file's `refs` and `source` fields.

## Licence

The data are released under the Creative Commons Attribution 4.0 International licence (CC-BY-4.0).
