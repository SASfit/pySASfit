# pySCAtter: theory and formulas

This page gives the formulas behind pySCAtter, with the conventions of the CrystalScatter (SasScatter2) C++ code
that the program follows. All lengths are in nm and q is in 1/nm. Equation numbers in brackets refer to the papers
in the [references](#references).

## Intensity

Without a lattice, pySCAtter computes the intensity as

$$
I(\mathbf q) = I_0 \left[ \langle P(\mathbf q)\rangle + \beta(q)\,\langle P(\mathbf q)\rangle\,\bigl(S(q) - 1\bigr)\right] + B,
\qquad \beta(q) = \frac{\langle F(q)\rangle^2}{\langle P(q)\rangle},
$$

where:

* P = |F|² is the particle form factor, normalised to P(0) = 1;
* F is the amplitude;
* ⟨…⟩ is the average over the size and orientation distributions;
* S(q) is an optional structure factor (Percus–Yevick, sticky hard spheres or mass fractal), used in the decoupling
  approximation (Kotlarchyk & Chen 1983);
* I₀ is the scale (`I0`) and B the flat background (`Base`).

With a lattice, the structure factor is replaced by the lattice factor Z(q) in the form of SASfit's plugin
*ordered_particle_systems* (Förster et al. 2005; see [Lattice factor](conventions-of-the-lattice-factor)):

$$
I(\mathbf q) = I_0 \left[ S_\mathrm{lat}(\mathbf q)\,\langle P(\mathbf q)\rangle \right] + B,
\qquad
S_\mathrm{lat} = 1 + \beta(q)\,\bigl(Z(\mathbf q) - 1\bigr)\,G(q),
\qquad
G(q) = \exp\!\left(-\sigma_a^2\,\bar a^2 q^2\right).
$$

G(q) is the Debye–Waller factor (Förster 2005, eq. 25). σ_a (`EditDebyeWaller`, dimensionless) is the relative
root-mean-square displacement of a particle from its lattice point, in units of the nearest-neighbour distance ā of
the lattice (table below). At high q it damps the Bragg peaks and returns the intensity to the diffuse ⟨P⟩.
`EditBFactor` in `.ini` files is not used by the C++ code, and pySCAtter ignores it too.

:::{note}
Until 2026-12-13 pySCAtter used the CrystalScatter convention G = exp(−σ²q²/3) with the absolute displacement σ
in nm. σ_a = σ/(√3 ā) gives the same damping. Values of `EditDebyeWaller` in older `.ini` and session files are
read as σ_a and must be converted by hand.
:::

## Size distribution

All sizes follow a Schulz–Zimm distribution of the reduced size x = R/R̄:

$$
h(x) = \frac{(z+1)^{z+1}}{\Gamma(z+1)}\, x^{z}\, e^{-(z+1)x},
\qquad \sigma = \frac{\sigma_R}{\bar R} = \frac{1}{\sqrt{z+1}} .
$$

The relative width σ is the parameter `EditSigma` (or `SigmaL` for the second length). The averages ⟨Rⁿ⟩ have the
closed form ⟨xⁿ⟩ = Γ(z+1+n)/(Γ(z+1)(z+1)ⁿ). This makes the size-averaged form factors expandable as hypergeometric
series in q (Wagener & Förster 2023).

### Hypergeometric algorithm

Wagener & Förster (2023) write each form factor as a product of generalised hypergeometric functions. The amplitude of a sphere is
F = ₀F₁(5/2; −q²R²/4). With the Schulz average, every pixel is evaluated by one of three routes, chosen by its own
error estimate:

1. a power series in (qR)² with the Schulz moments as coefficients, used for small qR;
2. closed-form asymptotics, which are the large-q expansions of the averaged Bessel products and are exact for
   σ → 0;
3. Gauss–Laguerre quadrature over x, for the region in between.

For very narrow distributions (z + s > 140) the Laguerre nodes overflow. A uniform grid of x over ±9 standard
deviations is then used instead, and also as a last resort whenever the other routes return a non-finite value.

## Particles

The form factors below are for monodisperse particles. pySCAtter averages them over the Schulz distributions
above and over the orientation distribution.

| particle | form factor / amplitude | parameters (C++ meaning) |
|---|---|---|
| sphere | F = 3[sin(qR) − qR cos(qR)]/(qR)³ | R = `EditRadius` |
| ellipsoid of revolution | F = F_sphere(q r(μ)), r² = R²(1−μ²) + L²μ² | R equatorial, L = `Length` polar semi-axis |
| triaxial ellipsoid | F_sphere(q r), r² = a²μ_a² + b²μ_b² + c²μ_c² | R, L, R₂ |
| cylinder | F = [2J₁(q_⊥R)/(q_⊥R)] · [sin(q_∥L)/(q_∥L)] | R radius, **L = half-length** |
| disk | same as the cylinder | **`EditRadius` = half-thickness, `Length` = disk radius** |
| vesicle (thin shell) | F = [V_o F_s(qR_o) − V_i F_s(qR_i)]/(V_o − V_i) | **`EditRadius` = inner radius, `Length` = outer radius** |
| cube / parallelepiped | F = Π_k sin(q_k a_k)/(q_k a_k) | half-edges a, b, c |
| superball | \|x\|^{2p} + \|y\|^{2p} + \|z\|^{2p} ≤ R^{2p}, tabulated | R, p |
| excluded-volume chain | Regime I series (Förster & Burger 1998), Regime II ∝ q^{−1/ν} | R = R_g |
| Kratky–Porod chain | Kholodenko (1993) interpolation between rod and Gaussian coil | Kuhn length b, contour length L |
| Teubner–Strey | P ∝ 1/(a₂ + c₁q² + c₂q⁴) with peak at q² = k² − ξ⁻², k = 2π/d | ξ, d |

Here q_∥ = q·n and q_⊥ = |q − q_∥ n| for the particle axis n, and μ is the cosine of the angle between q and n.

### Cylinders and disks (C++ conventions)

* **Length.** The C++ code takes `Length` as the half-length. This holds for cylinders and for the
  `Length` of disks, which is their radius.
* **Two distributions.** σ (`EditSigma`) on the radius and σ_L (`SigmaL`) on the length are independent Schulz
  distributions. The orientation-averaged form factor is
  $$
  \langle P\rangle = \int_0^1 d\mu\;\Bigl\langle \bigl[2J_1(qR\sqrt{1-\mu^2})/(qR\sqrt{1-\mu^2})\bigr]^2\Bigr\rangle_R
  \Bigl\langle \bigl[\sin(qL\mu)/(qL\mu)\bigr]^2\Bigr\rangle_L .
  $$
  pySCAtter evaluates this exactly (`CylinderRL`), with each factor computed by the hypergeometric blocks.
* **C++ factorisation.** For L/R ≥ 2 the C++ code uses P ≈ P_rod(q)·P_cs(q), and evaluates the cross-section factor
  at |q| even for oriented cylinders. The isotropic curves differ from the exact average by 1–2 %. In oriented
  patterns, the streak perpendicular to the axis is much weaker in the C++ code than it physically is. pySCAtter
  keeps the exact form; see the validation page.
* **Disks.** A disk is the same cylinder with the roles exchanged: radius = `Length`, half-thickness =
  `EditRadius`. The C++ disk formula fails (gives wrong values) for `Length` < `EditRadius`, which is a rod, not a
  disk.

### Vesicles

The shell amplitude is

$$
F(q) = \frac{R_o^3 F_s(qR_o) - R_i^3 F_s(qR_i)}{R_o^3 - R_i^3},
\qquad F_s(x) = 3\frac{\sin x - x\cos x}{x^3},
$$

with inner radius R_i (`EditRadius`) and outer radius R_o (`Length`). The mean radius and the half-thickness carry
independent Schulz distributions (σ, σ_L), as in the C++ `polyvesicle` routine. pySCAtter averages the exact shell
amplitude (`VesicleRD`), while the C++ code uses a thin-shell closed form. The two differ by an overall factor 1.02
and by less than 2 % in shape.

### Interiors

* **Core + shell.** The amplitude is
  $$
  F = \frac{(\rho_c - \rho_s) V_c F_c(qR_c) + \rho_s V F(qR)}{(\rho_c - \rho_s) V_c + \rho_s V},
  $$
  with the core contrast set to 1 and the shell contrast ρ_s (`EditRho`). This form holds for spheres, cylinders,
  disks and ellipsoids. For core–shell cylinders the shell ratio is ν = L/R_t.
* **Power-law shell.** The shell density is ρ(r) ∝ (r/R_c)^α, built from 20–120 thin homogeneous sub-shells.
  α = −4/3 describes star polymers in a good solvent (Förster & Burger 1998).
* **Multi-shell / myelin.** These use the exact multilayer sum Σ_k Δρ_k V_k F_s(qR_k).

## Orientation distributions

The particle axis n makes the angle δ with the director n₀. The distributions h(δ) are:

| `Ordis` | h(δ) |
|---|---|
| Gaussian | exp(−δ²/(2w²)) |
| exponential, Laguerre | exp(−\|δ\|/w) |
| Onsager | cosh(cos δ /(2w²)) |
| Maier–Saupe | exp(cos²δ / w²) |
| cut-off | 1 for δ < w (smoothed edge) |
| mirrored … | h(δ) + h(π − δ): the same pattern, since all particles have a centre of symmetry |
| z-dir | δ = 0 (perfect alignment) |
| isotropic | 1 (powder average) |
| fiber pattern | uniform rotation about the fibre axis (the beam) |

The width w is `EditDbeta` in degrees; values below 0.5° are taken as 0.5°.

The distributions h(δ) are calculated for particles with one axis: cylinder, disk and ellipsoid, with or without
a core + shell interior. The cube is calculated for the isotropic and the perfectly aligned case only. The
triaxial ellipsoid, the super ellipsoid and the superball are orientation averaged whatever `Ordis` is. With a
lattice, h(δ) acts on the particle term ⟨P⟩ only; the orientation of the lattice is described under
[Lattices](#lattices).

The oriented pattern is
$$
\langle P(\mathbf q)\rangle = \frac{\int h(\delta)\,P(\mathbf q, \mathbf n)\, d\Omega_n}{\int h(\delta)\, d\Omega_n}.
$$
### Quadrature of the orientation averages

No general spherical grid (Lebedev, Fibonacci, spherical t-design) is used. Every average uses the symmetry of
the problem to reduce the dimension, then applies product Gauss–Legendre rules.

* **Isotropic, axisymmetric particles** (ellipsoid, cylinder, disk, core–shell, lens, dumbbell): a 1D
  Gauss–Legendre rule in μ = cos∠(q, n) on [0, 1]. The number of nodes is n = clip(60 + 6 qR_max ν, 80, 1500),
  at most 400–600 per particle, so the count grows with the number of oscillations in μ. `CylinderRL` uses
  n = clip(80 + 8 q max(R, L), 120, 2000). The size averages are done inside the integrand by the hypergeometric
  blocks.
* **Isotropic, non-axisymmetric particles** (triaxial ellipsoid, parallelepiped / cube, superball, super-ellipsoid):
  a product Gauss–Legendre rule in μ ∈ [0, 1] × φ ∈ [0, π/2]. One octant suffices because of the mirror symmetry.
* **Orientation distributions h(δ) about a director**: the averaged particle is axially symmetric about the
  director, so ⟨P⟩ depends on (q_∥, q_⊥) only. pySCAtter tabulates it on a 56 × 36 grid and interpolates bilinearly
  to the pixels. At each grid node the average uses:
  * Gauss–Legendre in δ ∈ [0, π] (40 nodes, weight h(δ) sin δ);
  * the midpoint rule in the azimuth ψ (16 points; spectrally accurate for the periodic integrand);
  * 7–21 nodes of the size distribution.

  The fibre pattern is the same table with h = 1 about the beam axis. Perfect orientation (z-dir) needs no average.
* **Lattices**: the powder average is analytic in the radial form above, with the azimuthal normalisation N(g)
  computed by a 200-node Gauss–Legendre rule. The fibre texture of a lattice averages 240 uniform rotations about
  the fibre axis. An oriented single crystal needs no average.

The moment series of Wagener & Förster (2023, eqs. 13–15) for oriented cylinders is in
`pysasfit.scatter.orient.pattern_series`. The engine does not use it at present.

### Frames

In the C++ frame, q_x and q_y lie in the detector plane (horizontal and vertical) and z is along the beam. The
director is

$$
\mathbf n_C = (\sin\theta\cos\varphi,\ \sin\theta\sin\varphi,\ \cos\theta).
$$

The pySCAtter engine uses x along the beam, y horizontal and z vertical, so n = (n_{C,z}, n_{C,x}, n_{C,y}):

* θ = 0: the axis is along the beam;
* θ = 90°, φ = 0: the axis is horizontal in the detector plane;
* θ = 90°, φ = 90°: the axis is vertical. The streak of long cylinders is then horizontal.

The q map of a 2D image is built in one of two ways:

* **Preset mode** (Qmax): q_x = q_max·i/N and q_y = q_max·j/N.
* **Detector mode**: q is computed from the detector distance, the pixel size and the wavelength. The beam
  component q_beam = −q²/(2k) comes from the Ewald sphere.

(conventions-of-the-lattice-factor)=
## Lattice factor

pySCAtter and the pySASstudio ports of SASfit's *ordered_particle_systems* (`sq_<lattice>_<iso|aniso>_<shape>`)
compute the lattice factor with one shared module, `pysasfit.scatter.ops_core`. Since 2026-12-13 it follows the
conventions of SASfit and of Förster et al. (2005), eqs. 23–28; before, pySCAtter used those of CrystalScatter
(`sc_gpu_generic.h`). The changes are listed at the end of this section.

For every reflection **G** (Miller indices hkl, structure factor f_hkl, g = |**G**|) the lattice factor adds a
radial peak L in |q| − g. An oriented crystal multiplies it by an azimuthal peak L_ψ in the arc length |q|ψ, ψ being
the angle between **q** and **G**:

$$
Z(\mathbf q) = \frac{(2\pi)^3}{n V_d} \sum_{\mathbf G} |f_{hkl}|^2\; L\bigl(|\mathbf q| - g\bigr)\;
L_\psi\bigl(|\mathbf q|\psi\bigr),
\qquad
L_\psi = \frac{f(|\mathbf q|\psi)}{2\pi g^2 K(g)},
\qquad
K = \int_0^\pi f(g\psi)\,\sin\psi\,d\psi .
$$

* V_d is the volume (3D), area (2D) or period (1D) of the unit cell and n the number of particles per cell.
* f is the azimuthal profile of the chosen peak shape with width δ_ψ = 4/`EditAzi` (1/nm), for example
  f = exp(−4x²/(π δ_ψ²)) (Gaussian), 1/(1 + 4x²/δ_ψ²) (Lorentzian), (1 + (Bx/δ_ψ)²)^−ν (Pearson VII,
  B = B(ν − ½, ½)). `EditAzi` is an azimuthal domain size in nm, the analogue of D for the radial width.
* L_ψ is normalised on the sphere of radius g. **K is evaluated in closed form**, as in SASfit's C function `K()`:
  - Gaussian, f = exp(−aψ²) with a = 4g²/(πδ_ψ²):
    K = F(y)/√a + √π/(2√a) · e^{−π²a} · Im w(y + iπ√a), y = 1/(2√a), with Dawson's integral F and the Faddeeva
    function w;
  - power laws f = (1 + aψ²)^−b (Lorentzian b = 1, a = 4g²/δ_ψ²; Pearson VII b = ν, a = (Bg/δ_ψ)²): the Taylor
    series of sin ψ with the exact moments ∫₀^π ψ^{2n+1}(1 + aψ²)^−b dψ (Gauss hypergeometric or incomplete beta
    function).

  Both are exact to ≤ 4·10⁻¹³ for 10⁻¹⁰ ≤ a ≤ 10¹⁰ (tests/scatter/test_ops_core.py). Förster et al. (2011) and
  CrystalScatter normalise numerically; pySCAtter used 200-point Gauss–Legendre quadrature until 2026-12-13, which
  is exact up to a ≈ 10⁴ but off by 0.2 % at a = 10⁶, 19 % at 10⁷ and 83 % at 10⁸ (narrow azimuthal peaks, large
  `EditAzi` and g).
* With `EditAzi` = 0 there is no azimuthal dependence and the pattern is the powder pattern.

**Powder (isotropic orientation, and always the 1D curve).** Every reflection is spread uniformly over its sphere
|q| = g, which gives Debye–Scherrer rings in 2D (Förster 2005, eq. 23):

$$
Z(q) = \left(\frac{2\pi}{q}\right)^{d-1} \frac{c_L}{n V_d\, \Omega_d} \sum_{\mathbf G} |f_{hkl}|^2\, L(q - g),
\qquad c_L = 2\pi,
$$

with Ω₃ = 4π, Ω₂ = 2π and Ω₁ = 2 (the sum runs over ±h; SASfit sums over h > 0 with Ω₁ = 1). c_L = 2π normalises
the average of Z over q to 1; in SASfit c_L is a fit parameter (`cL`). For d = 3 this is the textbook powder average
with 1/q²; lamellae (d = 1) have no Lorentz factor 1/q² in Z, as in SASfit.

### Peak shapes

With x = |q| − g and the width δ, all radial shapes have unit area (SASfit convention, `ops_core.radial_peak`):

| `ComboBoxPeak` | L(x) | δ is |
|---|---|---|
| 0 Lorentzian | 2/(πδ) · 1/(1 + 4x²/δ²) | FWHM |
| 1 Gaussian | 2/(πδ) · exp(−4x²/(πδ²)) | FWHM/√(π ln 2) (σ = √(π/8) δ) |
| 2 modified Lorentzian I | Pearson VII with ν = 2 | integral breadth |
| 3 modified Lorentzian II | Pearson VII with ν = 3/2 | integral breadth |
| 4 pseudo-Voigt | η·Lorentzian + (1 − η)·Gaussian, same δ, η = PeakPar/100 | — |
| 5 Pearson VII | (1 + (Bx/δ)²)^−ν / δ, B = B(ν − ½, ½), ν = PeakPar > ½ | integral breadth (area/height) |
| 6 Gamma | Förster 2005 generalised shape (eq. 27) | Lorentzian FWHM (ν → 0) |
| 7 anisotropic Gaussian | Gaussian with δ = \|(4/σ_x, 4/σ_y, 4/σ_z)\|/3, powder form | as Gaussian |

The azimuthal profiles have the same forms in |q|ψ with δ_ψ (pseudo-Voigt: both parts normalised separately).
Gamma, the anisotropic Gaussian with an oriented crystal and the fibre pattern (`Ordis` = 13) use the peak shapes
of the `Crystal` class (3D-normalised peaks of the same FWHM; Pearson VII converted from the integral breadth).

### Peak width

The width δ is set by two radio buttons, as in the C++ code:

| mode | δ |
|---|---|
| Debye–Scherrer (`RadButDebyeScherrer`, default) | δ = 4/D |
| paracrystal (`RadioButtonPara`) | δ(q) = 4/D + σ_a²·ā·q² |
| neither | δ = 1 nm⁻¹ (fixed) |

D (`EditDomainSize`) is the domain size in nm, an absolute length and not a multiple of the unit cell. The relation
D = N a = 4/δ is Förster 2011, eqs. 91–92: a domain of N cells has peaks of width ∝ 1/(N a), whatever the
lattice. δ is therefore the same for every reflection and every lattice constant. For a Gaussian the FWHM is
√(π ln 2)·4/D = 5.90/D. The C++ code does not check D against the lattice constant. A domain smaller than about
three unit cells has no physical meaning, and the peaks then merge into a broad hump.

The paracrystal width grows as q², so higher orders broaden (Hosemann's paracrystal, cumulative disorder);
σ_a (`EditDebyeWaller`) sets both this width and the Debye–Waller factor. It equals CrystalScatter's
(σ/d_nn)²·d_nn·q² with the absolute displacement σ = σ_a ā.

Nearest-neighbour distance ā (Förster 2005, Table 3, and SASfit):

| lattice | ā |
|---|---|
| sc, hcp, lamellae, hexagonal and square cylinders, Pn3m | a |
| bcc, bct, Ia3d, Im3m | a√3/2 |
| fcc | a√2/2 |
| Fd3m (diamond) | a√3/4 (CrystalScatter: a√2/2) |
| centred rectangular | min(a, b) |
| orthorhombic | min(a, b, c) |

### Changes of 2026-12-13 (CrystalScatter → SASfit conventions)

| item | before (CrystalScatter) | now (SASfit / Förster 2005) |
|---|---|---|
| Debye–Waller | exp(−σ²q²/3), σ in nm | exp(−σ_a²ā²q²), σ_a relative (σ_a = σ/(√3 ā)) |
| paracrystal width | 4/D + (σ/d_nn)² d_nn q² | 4/D + σ_a² ā q² |
| `EditDebyeWaller` default | 2 nm | 0.05 |
| powder 1/q^(d−1) | 1/g² for all d (g₃ = 2π/g²) | (2π/q)^(d−1) c_L/(nV_dΩ_d), c_L = 2π |
| lamellae, rod packings (powder) | 3D spreading 1/(2g²) with the cell period/area | Förster eq. 23 with d = 1, 2 |
| modified Lorentzians | C++ constants c₁…c₃: areas 0.64 and 0.77 | Pearson VII ν = 2, 3/2, area 1, δ = integral breadth |
| Pearson VII | δ = FWHM, area √(c₄/π) | δ = integral breadth, area 1 |
| pseudo-Voigt | Gaussian part exp(−x²/δ²), intensity ∝ 1/η | SASfit Gaussian, area 1 |
| azimuthal norm K | 200-point Gauss–Legendre | closed form |
| narrow azimuthal peaks | cos ψ ≤ 1 − 10⁻⁹/q (unit vector with offset) cut the peak top | exact unit vector |

Gaussian and Lorentzian peaks (radial and azimuthal), the oriented prefactor and the 3D powder lattice factor at a
reflection are unchanged. The powder lattice factor equals the SASfit functions `sq_<lattice>_iso_<shape>` with
c_L = 2π and the same δ (test `test_powder_is_sasfit_iso_with_cL_2pi`).

### Lattices

pySCAtter generates the reflections from the lattice type, its cell parameters and hkl up to
`HKLmax`. It applies the structure factor of the motif and the extinction rules of CrystalScatter:

* sc, bcc, fcc, hcp, bct, Fd3m and orthorhombic;
* lamellae and the 2D cylinder packings (hexagonal, square, centred rectangular);
* gyroid (Ia3d), OBDD (Pn3m) and Plumber's Nightmare (Im3m), with the reflection conditions of the bicontinuous
  phases;
* the GISAXS entries, calculated as the same lattices in transmission.

Each lattice type takes only the cell parameters that define it:

| lattice | cell |
|---|---|
| sc, bcc, fcc, Fd3m, Ia3d, Pn3m, Im3m | a = b = c, α = β = γ = 90° |
| bct | a = b, c; angles 90° |
| hcp | a = b, c (c = a in the file: c = 1.633 a), γ = 120° |
| lamellae | a (1D lattice along **a**) |
| hexagonally packed cylinders | a = b, γ = 120° (2D lattice in the **a**, **b** plane, rods along **c**) |
| square, centred-rectangular cylinders | a, b, γ (rods along **c**) |
| orthorhombic | a, b, c, α, β, γ (any cell) |

The cell is built in its own frame with **a** along x, **b** in the x–y plane and **c** completing it; without
a rotation this frame is the laboratory frame (x along the beam, y horizontal, z vertical).

**Orientation.** The cell is oriented by a zone axis [uvw] and a rotation ψ about it (Förster 2011, section 3).
The real-space direction **v** = u**a** + v**b** + w**c** is turned onto the beam by the rotation about
**v** × **x̂** through the angle between them; the crystal is then rotated by ψ about the beam:

$$
\mathsf R = \mathsf R_{\hat{\mathbf x}}(\psi)\;\mathsf R_{\mathbf v\times\hat{\mathbf x}}\bigl(\angle(\mathbf v, \hat{\mathbf x})\bigr),
\qquad \mathbf G_\mathrm{lab} = \mathsf R\,\mathbf G .
$$

The same rotation applies to the 1D and 2D lattices, for which **b** and **c** (lamellae) or **c** (rods) are
the non-periodic directions:

* cylinder packings with the zone axis [001] have the rods along the beam, and the reflections hk0 lie in the
  detector plane; with [100] and ψ = 0 the rods are vertical;
* lamellae with the zone axis [010] (layer normal horizontal at ψ = 0) or [001] (vertical) are edge-on, and
  the reflections h00 lie in the detector plane, turned by ψ; with [100] the layer normal is along the beam and
  no reflection reaches the detector.

For the isotropic orientation the rotation drops out, and for the fibre pattern the lattice is averaged over
240 rotations about the beam after it. The fibre average uses point-like 3D peaks; the modified Lorentzian II
(exponent 3/2) cannot be normalised in 3D and is not available there.

## Fitting

The fit minimises

$$
\chi^2 = \sum_i \left(\frac{I_\mathrm{model}(q_i) - I_i}{\sigma_i}\right)^2
$$

by trust-region-reflective least squares, within the parameter ranges of the SasScatter GUI.

* In 1D the model is folded with the Gaussian q resolution σ_q (Qdev) by 15-point Gauss–Hermite quadrature.
* In 2D the model is evaluated at the q vector of every used pixel.
* The standard errors are √diag((JᵀJ)⁻¹ χ²ᵣ).
* The optional relative residuals use ln I·|I|/σ in place of I.

## References

1. M. Wagener, S. Förster, *Fast calculation of scattering patterns using hypergeometric function algorithms*,
   Sci. Rep. **13**, 780 (2023).
2. S. Förster, A. Timmann, M. Konrad, C. Schellbach, A. Meyer, S. S. Funari, P. Mulvaney, R. Knott, *Scattering
   curves of ordered mesoscopic materials*, J. Phys. Chem. B **109**, 1347 (2005).
3. S. Förster, S. Fischer, K. Zielske, C. Schellbach, M. Sztucki, P. Lindner, J. Perlich, *Calculation of
   scattering-patterns of ordered nano- and mesoscale materials*, Adv. Colloid Interface Sci. **163**, 53 (2011).
4. S. Förster, L. Apostol, W. Bras, *Scatter: software for the analysis of nano- and mesoscale small-angle
   scattering*, J. Appl. Cryst. **43**, 639 (2010).
5. S. Förster, C. Burger, *Scattering functions of polymeric core-shell structures and excluded volume chains*,
   Macromolecules **31**, 879 (1998).
6. M. Kotlarchyk, S.-H. Chen, *Analysis of small angle neutron scattering spectra from polydisperse interacting
   colloids*, J. Chem. Phys. **79**, 2461 (1983).
7. G. V. Schulz, Z. Phys. Chem. B **43**, 25 (1939); B. H. Zimm, J. Chem. Phys. **16**, 1099 (1948).
8. R. Hosemann, S. N. Bagchi, *Direct Analysis of Diffraction by Matter*, North-Holland (1962).
9. J. K. Percus, G. J. Yevick, Phys. Rev. **110**, 1 (1958); R. J. Baxter, J. Chem. Phys. **49**, 2770 (1968).
10. J. Teixeira, J. Appl. Cryst. **21**, 781 (1988); M. Teubner, R. Strey, J. Chem. Phys. **87**, 3195 (1987);
    A. L. Kholodenko, Macromolecules **26**, 4179 (1993).
11. K. G. Yager, Y. Zhang, F. Lu, O. Gang, J. Appl. Cryst. **47**, 118 (2014).
