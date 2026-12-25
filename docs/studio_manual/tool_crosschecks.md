# Cross-checks with other scattering tools

The SASfit functions of pySASstudio were compared with independent implementations of the same physics in
other packages and in the other pySASfit tools (2026-12-24). The regression tests are in
`tests/studio/test_tool_crosschecks.py`. Each test is skipped when the other package is missing. The function
sheets list the counterparts under "See also".

Earlier checks, kept in their own test files:

- SasView (sasmodels), the SasView marketplace, BornAgain polyhedra and the oriented primitive objects:
  `test_model_crosschecks.py`.
- pySEBpolymers: `test_polymer_seb_crosscheck.py`.
- Jscatter's RMSA and two-Yukawa, and the Jscatter models ported into pySASstudio: `test_jscatter_models.py` and
  `test_model_crosschecks.py`.

Versions used: mixscatter 0.2.5, Jscatter 1.9.0.5, sasmodels 1.1.0, periodictable 2.x. Lengths are in nm for
Jscatter and mixscatter and in Å for sasmodels; the ports accept any unit.

## What was compared

| field | pySASfit side | other side |
|---|---|---|
| hard spheres | `sq_hard_sphere__py_`, `sq_hard_sphere__gh_` | mixscatter `PercusYevick`, `VerletWeis`; Jscatter `sf.PercusYevick`; pyOZsolver (PY closure) |
| polydisperse hard spheres | `pysasfit.oz.gazzillo_msa` (no charges) | mixscatter `PercusYevick` of a `FlorySchulzMixture` (Vrij) |
| 1D rods, 2D disks | `sq_one_d_hard_spheres_aligned`, `sq__d_hard_disks__rosenfeld_aligned` | Jscatter `PercusYevick1D`, `PercusYevick2D` |
| sticky / adhesive spheres | `sq_sticky_hard_sphere`, `sq_sticky_hard_sphere_2` | Jscatter `adhesiveHardSphere`, `stickyHardSphere` |
| Yukawa fluids | `sq_one_yukawa`, `sq_two_yukawa`, `sq_RMSA` | Jscatter `RMSA`, `twoYukawa`; pyOZsolver and Jscatter `OrnsteinZernikeSolver` (MSA) |
| square well | (numerical) | pyOZsolver against Jscatter `OrnsteinZernikeSolver` (HNC) |
| fractals, correlation | `sq_mass_fractal__exp_cut_off_`, `ff_ornstein_zernike` | Jscatter `sf.fractal`, `ff.ornsteinZernike` |
| layered spheres | `ff_sphere_with_3_shells`, `ff_linshell`, `ff_hollow_sphere` | mixscatter layer profiles; Jscatter `multiShellSphere`; sasmodels `onion` |
| Schulz size averages | pySCAtter `Sphere(R, σ)` | mixscatter `FlorySchulzMixture`; Jscatter `parDistributedAverage`; quadrature reference |
| bodies | sphere, spheroid, triaxial ellipsoid, cylinder, cuboid, fuzzy sphere and cylinder, superball | Jscatter `ff.*` |
| polymers | `ff_gauss`, `ff_generalized_gaussian_coil`, rings, `ff_kholodenko_worm`, `ff_linear_pearls` | Jscatter `gaussianChain`, `ringPolymer`, `wormlikeChain`, `linearPearls` |
| shape independent | DAB, Teubner–Strey, Beaucage, generalised Guinier, Guinier–Porod | Jscatter `DAB`, `teubnerStrey`, `beaucage`, `genGuinier`, `guinierPorod` |
| lamellar stacks | `sq_modifiedcaille`, `sq_thermaldisorder`, `sq_paracrystalline` | Jscatter `diffuseLamellarStack` |
| CAD meshes | pyCADsas (`pysasfit.cad`) on triangle meshes | BornAgain polyhedra ports, `ff_parallelepiped_abc`, Jscatter `cuboid`, `ff_sphere` |
| SLD tables | pySLDcalculator data (periodictable) | Jscatter `scatteringLengthDensityCalc` |
| SLD calculator | pySLDcalculator (`pysasfit.sld`) | online: NIST NCNR calculator, ORSO SLD database, NIST FFAST, CXRO, MULCh (see the pySLDcalculator page) |

## Results

Agreement is the largest relative deviation over the q range of the test.

**At rounding level (10⁻⁹ or better):**

- Jscatter `PercusYevick1D` and `PercusYevick2D` (Rosenfeld) against the aligned SASfit functions.
- Jscatter `fractal` against `sq_mass_fractal__exp_cut_off_`; `ornsteinZernike` against `ff_ornstein_zernike`.
- Jscatter `RMSA(rescale='no')` against `sq_one_yukawa`, with γ = −K exp(1/λ) and screening length 2Rλ (10⁻⁸).
- mixscatter layers against `ff_sphere_with_3_shells`, `ff_hollow_sphere` and `ff_linshell`.
- Jscatter `multiShellSphere`, `sphere`, `ellipsoid`, `triaxialEllipsoid`, `cuboid`, `sphereFuzzySurface` against
  the ports.
- Jscatter `gaussianChain` (with ν), `ringPolymer` (ν = 1/2), `DAB`, `teubnerStrey`, `beaucage`, `genGuinier`
  against the ports.
- Jscatter `guinierPorod` against sasmodels `guinier_porod`.
- Jscatter `diffuseLamellarStack` kinds 'caille' and 'diffuse' against `sq_modifiedcaille` and `sq_thermaldisorder`
  (Δ = dc·d, dN = 0).
- Schulz-averaged spheres: pySCAtter `Sphere` (weighting 'volume'), mixscatter `FlorySchulzMixture` (200
  components) and the quadrature reference.
- pyCADsas against the BornAgain cube, tetrahedron, octahedron, icosahedron, dodecahedron and triangular prism,
  against `ff_parallelepiped_abc` and Jscatter `cuboid` (10⁻¹²), and the oriented amplitude of a box against the
  sinc product. This needs `oversampling=1.5`; the default 1.0 gives about 10⁻⁶.

**Close (10⁻⁸ to 10⁻³), with the reason:**

- mixscatter `PercusYevick` against `sq_hard_sphere__py_`: 10⁻⁶.
- Jscatter `PercusYevick`: 10⁻⁴. Jscatter loses digits at small q.
- mixscatter Vrij polydisperse PY against the Gazzillo MSA without charges: 10⁻⁸ to 10⁻⁶.
- Jscatter `twoYukawa` against `sq_two_yukawa`: 10⁻⁸, except where Jscatter's polynomial has the old A22 error
  (below).
- Jscatter `cylinder` (orientation quadrature): 3·10⁻⁵. Jscatter `wormlikeChain` against `ff_kholodenko_worm`
  (N = L, a = l_b/2): 3·10⁻⁴.
- Jscatter `adhesiveHardSphere` with well width δ → 0 against Baxter's `sq_sticky_hard_sphere`: the difference is
  ∝ δ, 10⁻⁵ at δ = 10⁻⁴.
- pyOZsolver against the analytic S(q), on its own grid:
  - hard spheres PY 1.4·10⁻⁴;
  - repulsive Yukawa MSA 3·10⁻⁵;
  - attractive Yukawa MSA 5·10⁻⁴;
  - two-Yukawa MSA 1–2·10⁻⁴.
- pyOZsolver against Jscatter's OZ solver: square well HNC 8·10⁻⁵, hard spheres HNC 3·10⁻³ (Jscatter grid).
- pyCADsas icosphere (5120 triangles) against the sphere of equal volume: 10⁻⁶. The mesh error decreases as h².
- Jscatter `linearPearls` against `ff_linear_pearls`: 3·10⁻⁶, but only with `smooth=0` and `relError=1500`.

**SLD calculator against the calculators on the internet** (`tests/sld/test_sld_online_crosscheck.py`, details
and reasons in the section "Cross-check with other calculators" of the pySLDcalculator page):

- NIST NCNR calculator (same library): all values equal to the 3 decimals shown (proteins with the NIST
  residue table); match points 0.1–0.35 % D₂O lower there because its D₂O has the molar volume of H₂O.
- NIST FFAST: f₂ equal; f₁ of xraydb includes the relativistic and nuclear Thomson corrections that NIST
  prescribes.
- CXRO: δ equal; CXRO's β contains Compton scattering, pySLDcalculator's β photoabsorption only. Since
  2026-12-24 pySLDcalculator's μ and transmission contain Compton and Rayleigh scattering (as NIST XCOM,
  scattering parts equal to 0.1 %); photoabsorption only is a preference.
- ORSO SLD database: neutron values equal for the elements, older Sears b for H, D, C, O, Li. Its X-ray SLDs
  omit the f₁ corrections and extrapolate f(E) from the two tabulated points above E, which is up to 4 % off
  next to absorption edges.
- MULCh and ORSO (proteins): smaller residue volumes than periodictable.fasta (lysozyme v̄ 0.723 and 0.719
  against 0.758 cm³/g). pySLDcalculator's MULCh table (the default since 2026-12-24, NIST selectable in the
  preferences) reproduces MULCh's volumes, formulas and SLDs.

**SLD tables (Jscatter against periodictable, the data of pySLDcalculator):**

- X-ray (Thomson) SLDs: equal to 2·10⁻¹⁰.
- Neutron SLDs: within 5·10⁻⁴ for SiO₂, H₂O, D₂O, polystyrene (H and D), Fe₃O₄, glycerol, NaCl and Si.
- Gold differs by 3.4 % and TiO₂ by 0.8 %: the two packages use different tables of bound coherent scattering
  lengths.
- For the absorbing nuclei (Gd, B, Cd) Jscatter gives complex thermal-neutron values; periodictable uses the
  wavelength-dependent tables, so the two do not compare.

## Deviations found in the other packages

None of these affect pySASfit; they explain where the other package differs. To report upstream.

**Jscatter 1.9.0.5**

1. `sf.stickyHardSphere`: 20–50 % off `sq_sticky_hard_sphere_2` and sasmodels' `stickyhardsphere`.
   - It uses η = φ(1 − ε)³ instead of φ/(1 − ε)³.
   - Its λ = (1 + η/2)/(1 − η)² / (η²/(1 − η) − η/12 + τ) is not the root of Menon's quadratic.
   - Re-coding its formula reproduces it to 10⁻¹⁶.
2. `sf.twoYukawa`: the coefficient `TY.A22` has −2φ·qc112·qc122·(Z1 + Z2)·Z1² instead of −12φ. This is the same
   transcription error SASfit fixed on 2026-12-23.
   - With −12φ it equals `sq_two_yukawa` to 10⁻¹⁰.
   - As shipped it is 2.4·10⁻³ off at K = (2, −0.5), λ = (0.2, 1.0), φ = 0.15, where pyOZsolver confirms SASfit.
   - At K = (1, −0.5), λ = (1/3, 1), φ = 0.2 it is 43 % off.
   - Its `scl` is used as λ = 1/Z in units of σ for any R; the docstring says nm.
3. `sf.RMSA`, large-screening branch (κσ > 15): `W56 = M5*L6 - L5*L6` should be `M5*L6 - L5*M6`. SASfit's `rmsa.c`
   had taken this typo over and was fixed in 2026-12.
   - At κσ = 16.9 Jscatter is 1.2 % off the exact one-Yukawa MSA; SASfit is within 5·10⁻⁵.
4. `ff.fuzzyCylinder` multiplies the amplitude by `exp(-sig**2*q**2/2)**2`, which is exp(−σ²q²), and squares it:
   the intensity is damped by exp(−2σ²q²).
   - `sphereFuzzySurface` (and SASfit's fuzzy sphere and fuzzy cylinder) use exp(−σ²q²) for the intensity.
   - The same interface is therefore σ/√2 in `fuzzyCylinder`, despite "as in fuzzySphere".
5. `ff.prism` (triangular prism) uses `np.sinc(qz*H/2)`. NumPy's sinc is the normalised sin(πx)/(πx), so the
   q-dependence is that of a prism of height πH; only `I0` is right.
   - The docstring calls R the edge length; the code (`fq_prism`, V = √3 R² H) uses 2R.
   - With sin(x)/x and edge 2R it equals `ff_ba_prism3` to 6·10⁻⁴ (its Fibonacci orientation average).
6. `sf.diffuseLamellarStack(kind='para')` damps the k-th neighbour with exp(−k²q²Δ²/2), the law of correlated
   spacings. The paracrystal of the 2nd kind it describes has exp(−kq²Δ²/2), as in `sq_paracrystalline`.
7. `ff.ringPolymer` for ν ≠ 1/2 follows Hammouda (2016), ⟨r²(s)⟩ ∝ s^(2ν)(1 − s^(2ν)). This is not symmetric in
   s ↔ 1 − s, as a ring requires. `ff_ringpolymerBMB` uses [s(1 − s)]^(2ν); the two are 20 % apart at ν = 0.6.
   A model choice rather than a bug. `flowerlikeMicelle` uses this ring, so for ν ≠ 1/2 it differs from the
   port `ff_js_flowerlike_micelle` (mode 1), which uses the symmetric ring: 21 % at ν = 0.6. With Jscatter's ring
   inserted, the two formulas agree to 10⁻¹⁵.
8. Settings that limit the accuracy, as documented in Jscatter:
   - `ff.superball` with the default `nGrid=12` is up to 320 % off at qR ≈ 15 (7·10⁻³ at `nGrid=48`).
   - `formel.parDistributedAverage` integrates the probabilities 0.001…0.999 only. With the R⁶ weight of a Schulz
     average this loses 1 % (σ = 0.1) to 5 % (σ = 0.3) of I(0); it equals the truncated average to 5·10⁻⁶.
   - `ff.linearPearls` averages I(q) over 7 neighbouring q points by default (`smooth=7`).
   - The R_g formula in the `sf.fractal` docstring lacks the square.

**ORSO SLD database** (slddb.reflectometry.org, orsopy.slddb, December 2026)

1. `Element.f_of_E` extrapolates linearly from the two tabulated points at or above E instead of
   interpolating between the points around E. Near an absorption edge this is badly off: Ni at Cu Kα
   (8.041 keV) gets f₁ = 25.95 instead of 24.95, Cu 27.80 instead of 27.06 (X-ray SLD 4 % and 2.8 % high).
2. The X-ray f₁ is FFAST's tabulated f₁ without the relativistic and nuclear Thomson corrections that NIST
   subtracts for the real part of f: +0.006 e per O, +1.04 e per Au (gold 1.4 % high).

**mixscatter 0.2.5**

- `VerletWeis` is PY at φ(1 − φ/16) with R(1 − φ/16)^(1/3), without the Henderson–Grundke tail of
  `sq_hard_sphere__gh_`. This is by design. The two are 5·10⁻³ (φ = 0.2) to 5 % (φ = 0.45) apart; only
  `sq_hard_sphere__gh_` reaches the Carnahan–Starling S(0).
- `FlorySchulzMixture` uses Gauss–Laguerre nodes. At σ = 0.3 and qR = 20, 60 components are 28 % off; 200 are exact.

**sasmodels 1.1.0**

- `onion` with A = 0 is a constant shell at ρ_in (documented), not the linear profile. The linear limit needs a
  small A: 10⁻⁵ matches `ff_linshell` to 7·10⁻⁵.

**pySASfit tools**

- pyOZsolver: the attractive one-Yukawa state K = 1, λ = 0.5, φ = 0.2 with the MSA closure does not converge with
  the solver 'scipy Anderson', the default when SUNDIALS is missing (residual 0.99).
  - MDIIS, Picard and Biggs–Andrews converge.
  - The tests name the solver explicitly.

## Running the checks

```bash
pip install mixscatter jscatter trimesh   # optional packages; sasmodels comes with pySASstudio's extras
pytest tests/studio/test_tool_crosschecks.py
```

The 48 tests take about 5 s.
