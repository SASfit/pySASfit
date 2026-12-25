# pySLDcalculator: Scattering Length Density calculator

```{image} ../pySASfit-logo-bundle/logos/pySLDcalculator/svg/pySLDcalculator-light.svg
:alt: pySLDcalculator
:height: 70px
:class: only-light
```

```{image} ../pySASfit-logo-bundle/logos/pySLDcalculator/svg/pySLDcalculator-dark.svg
:alt: pySLDcalculator
:height: 70px
:class: only-dark
```

pySLDcalculator calculates for neutrons as well as x-rays scattering length densities.
Scattering length densities of materials and biomolecules for neutrons and X-rays, with the quantities
one needs around them: molecular volume, electron density, cross sections and transmissions, the
contrast to a matrix, the **excess scattering length**, and the D₂O match point.

```bash
pysasfit-sld                                   # the window (also a tab of pysasfit-gui)
pysasfit-sld SiO2 -d 2.2                       # values on the command line
pysasfit-sld "C8H8@1.05" --matrix "C7D8@0.943"
pysasfit-sld --aa KVFGRCELAAAMKR... --d2o 0.4
pysasfit-sld --aa KVFGRCELAAAMKR... --volumes nist    # residue volumes of the NIST calculator
pysasfit-sld H2O -d 1 -E 17.48 --attenuation photo    # μ from photoabsorption only
pip install pysasfit[sld]                      # periodictable and xraydb
```

## Input

**Formula** in the grammar of `periodictable` (the NIST calculator): `SiO2`, `C6H5CH3`, `Pd1.3Si`,
`CaCO3 + 6H2O`; isotopes `D2O`, `C7D8`, `Ca[44]CO3`; mixtures `3%wt NaCl // H2O`. Exchangeable
(labile) hydrogen is written `H[1]`: `C2H5OH[1]`.

**Size**: the mass density (g/cm³) of the formula as written, or the volume of one formula unit (Å³).
They are related by V = M / (ρ N_A). The volume is kept for all isotopic variants (deuteration, H/D
exchange); the density then follows from the mass.

Densities are usually known for the protonated material. For a deuterated one either

- write the protonated formula with its density and set the *deuteration* (0 … 1), or
- write the deuterated formula and tick *density is that of the protonated material* (Python:
  `natural_density=True`, command line `-n`, in a formula `C7D8@0.867n`), or
- give the measured density of the deuterated material.

A deuterated formula with the protonated density and without the tick gets a volume that is too large:
for toluene-d8 with 0.867 g/cm³ the SLD would be 5.21 instead of 5.66 · 10⁻⁶ Å⁻².

**Sequences**: protein, DNA or RNA in one-letter codes, chains separated by `/` or new lines, FASTA
headers ignored. The volume is the sum of the residue volumes, or is set by a density (use 1/v̄ for a
known partial specific volume) or a volume. Each sequence has its residue table, chosen in the editor
(*residue volumes*): **MULCh** (Tsai et al. 1999, the default) or **NIST / periodictable** (Jacrot
1976); see [Data](#data). New sequences get the table set under
[Settings → Preferences → pySLDcalculator](#preferences).

**Radiation**: neutron wavelength; X-ray energy, wavelength or the Kα line of an anode (Cu, Mo, Ag, Ga,
Cr, Co, Fe, In); X-ray table.

**Matrix**: an H₂O/D₂O mixture, vacuum, or one of the materials.

## Searching a material

*Search…* (Ctrl+F, or `pysasfit-sld --search toluene`) looks a name up and lists formula, density, source
and a note; a double click adds the hit to the materials.

| source | | content |
|---|---|---|
| built-in library | offline | common solvents (also deuterated), polymers, inorganic materials |
| xraydb materials | offline | about 90 entries: elements, solvents, minerals, window materials |
| ORSO SLD database | online | slddb.reflectometry.org: materials collected for reflectometry and SAS, with reference and validation flag; name or formula |
| Wikipedia | online | formula and density of the infobox of the English articles found for the name |
| PubChem | online | formula of a named compound and its experimental densities (handbook values with temperature and source); exact compound names work best |

The densities of Wikipedia and PubChem are read from free text, which is shown in the note: look at it
(temperature, phase, a range) before using the value. A hit without density is added with density 0.
A source that cannot be reached is named below the table and does not stop the others.

```python
from pysasfit.sld.lookup import search, hit_entry
hits, errors = search("toluene", sources=("builtin", "xraydb", "orso"))
```

## Data

| | source | remarks |
|---|---|---|
| neutron scattering lengths, cross sections | `periodictable`: Rauch & Waschkowski (2003), Sears (1992) | per isotope; absorption ∝ wavelength; energy-dependent b of rare-earth isotopes (Lynn & Seeger 1990) |
| X-ray f′, f″ (default) | `xraydb`: Chantler | fine energy grid at the absorption edges, Z ≤ 98 |
| X-ray f₁, f₂ (alternative) | `periodictable`: Henke, Gullikson & Davis (CXRO) | 30 eV – 30 keV, Z ≤ 92 |
| residue table **MULCh** (default) | conventions of MULCh (Whitten, Cai & Trewhella 2008): amino-acid volumes of Tsai, Taylor, Chothia & Gerstein (1999); nucleotides Nadassy et al. (2001) / Voss & Gerstein (2005) | Asp, Glu ionised; Lys, Arg protonated; His neutral; Cys with S-H; chain ends H + OH 19.46 Å³; nucleic acids with n − 1 phosphates. Lysozyme v̄ = 0.723 cm³/g |
| residue table **NIST / periodictable** | `periodictable.fasta` (as the NIST calculator and SasView): Perkins (1988), volumes as in Jacrot (1976); nucleotides Buckin (1989), Durchschlag & Zipper (1997) | Asp, Glu ionised; Lys, Arg, His protonated; Cys without S-H. Lysozyme v̄ = 0.758 cm³/g. The default before 2026-12-24 |
| X-ray Compton and Rayleigh scattering | `xraydb`: Elam, Ravel & Sieber (2002), from Hubbell's scattering functions | free atoms; within 0.1 % of NIST XCOM |
| water | 0.99821 (H₂O) and 1.10536 g/cm³ (D₂O) at 20 °C, ideal mixing | |

Both X-ray tables are for free atoms. Within some 10 eV of an edge the real f′, f″ depend on the
chemical state (XANES) and should be measured. The X-ray SLD is the forward value (q = 0, f₀ = Z).
The tabulated bound-atom incoherent cross sections underestimate the scattering of hydrogen for cold
neutrons (H₂O: 5.6 cm⁻¹ calculated, about 7 cm⁻¹ measured), so real transmissions are lower.

Sequences of sessions saved before 2026-12-24 keep the NIST table they were calculated with; the
editor shows it and can change it.

## Quantities

With V the volume of the formula unit, b = Σ nᵢ b_c,ᵢ (neutrons) or b = r_e Σ nᵢ (Z + f′ + i f″)ᵢ
(X-rays, r_e = 2.818 fm):

| | |
|---|---|
| SLD | ρ = b / V |
| contrast | Δρ = ρ − ρ₀ (ρ₀: matrix) |
| excess scattering length | Δb = b − ρ₀ V = Δρ V |
| forward scattering | I(0)/c = N_A (Δb)² / M (dilute particles of one formula unit, c in g/cm³) |
| X-rays | δ = λ² Re ρ / 2π, β = λ² Im ρ / 2π |
| X-ray attenuation | μ = 4πβ/λ + μ_Compton + μ_Rayleigh (photoabsorption and incoherent and coherent scattering, as NIST XCOM); μ/ρ, attenuation length 1/μ and transmission e^(−μd) follow from it. The table lists the three parts. Photoabsorption alone (the value before 2026-12-24) is selected under [preferences](#preferences) |
| critical q | q_c = 4 √(π ρ) |
| magnetic SLD | 2.695 fm × (moment in μ_B) / V |

## Hydrogen exchange

In a solvent with the D₂O fraction x a labile hydrogen of class c is deuterium with the probability
x·p_c:

| class | default p | |
|---|---|---|
| backbone amide N-H of proteins | 0.9 | one per residue, except proline and the first residue (Perkins 1986; `DNEXCH` = 0.1 of CRYSON) |
| all other labile H | 1.0 | side-chain and terminal N-H, O-H, S-H; nucleic acids; `H[1]` of formulas |
| H bound to carbon (written `H`) | — | does not exchange; the *deuteration* of the material replaces that fraction by D |

For lysozyme this gives an exchanging fraction of 0.954 of its 271 labile hydrogens (MULCh table), the
usual 0.95 of sequence-based calculators (MULCh, SCOMAP-XD), and a match point of 47.0 % D₂O (MULCh:
46.7 %, see the D₂O density below). SLD of material and solvent are linear in x, so the match point is
exact. With the NIST table (264 labile hydrogens, larger volumes) the match point is 44.7 %.

## Preferences

Two choices of pySLDcalculator can be changed under **Settings → Preferences… → pySLDcalculator**
(in the pySLDcalculator window, and in the pySASfit window when pySLDcalculator is in front). **Save**
keeps them for later sessions and recalculates the table at once; *Factory values* restores them.
All preferences of pySASfit are described in [Preferences](../preferences.md).

| setting | key in `settings.json` | factory value | alternative |
|---|---|---|---|
| attenuation μ, attenuation length and transmission | `sld.xray.attenuation` | photoabsorption + Compton + Rayleigh scattering | photoabsorption only (4πβ/λ), the value before 2026-12-24 |
| residue volumes of new sequences | `sld.bio.volumes` | MULCh (Tsai et al. 1999; nucleotides Voss & Gerstein 2005) | NIST / periodictable (Jacrot 1976), the table before 2026-12-24 |

The residue table applies to sequences added afterwards and to materials turned into a sequence; each
sequence keeps its table, which the editor shows and can change. The command line has the options
`--attenuation {total,photo}` and `--volumes {mulch,nist}`; in Python the arguments are
`Probe(xray_attenuation=...)` and `Material.from_sequence(..., volumes=...)`.

## Cross-check with other calculators

pySLDcalculator was compared on 2026-12-24 with the SLD calculators available on the internet. The values
are kept as regression tests in `tests/sld/test_sld_online_crosscheck.py`.

| calculator | data | result |
|---|---|---|
| [NIST NCNR activation and scattering calculator](https://ncnr.nist.gov/resources/activation/) | periodictable 2.1.0 (as here), Henke | neutron SLD (real, imaginary, incoherent) and X-ray SLD equal to the 3 decimals shown, for 21 materials and lysozyme |
| [ORSO SLD database](https://slddb.reflectometry.org) | its own tables: NIST n-lengths, NIST FFAST | neutron SLD of the elements equal (2·10⁻⁵); compounds with H, D, C, O, Li 10⁻⁴ … 10⁻³ apart (LiF 0.8 %); X-ray SLD 0.05 % … 4 % apart |
| [NIST FFAST](https://physics.nist.gov/PhysRefData/FFast/html/form.html) (Chantler) | the source of xraydb's table | f₂ equal (5·10⁻⁴); f₁ differs by the relativistic and nuclear Thomson corrections |
| [CXRO](https://henke.lbl.gov/optical_constants/getdb2.html) (Henke) | the source of periodictable's table | δ equal (3·10⁻⁵); β of heavier materials within 1 %, of light materials lower (see below) |
| [MULCh](https://smb-research.smb.usyd.edu.au/NCVWeb/) Contrast | Tsai et al. (1999) residue volumes | with the MULCh table (the default since 2026-12-24) volumes and formulas equal (lysozyme 17205.3 Å³, C613 H967 N193 O185 S10 with 271 labile H; peptides, DNA, RNA to 0.01 Å³), SLD in H₂O 1.956 and X-ray SLD 12.507 equal, match point 47.6 % (MULCh 47.4 %, all labile H; D₂O density). With the NIST table: 18021.5 Å³, SLD 1.882 |
| [NIST XCOM](https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html) | Hubbell's scattering functions, Scofield's photoabsorption | coherent and incoherent scattering (xraydb, Elam) equal to 0.1 % for H, C, N, O, Si, Fe, Au at 8 and 17.5 keV. The total μ/ρ is up to 5 % (Chantler) or 4 % (Henke) below XCOM, because the photoabsorption tables differ: for C, N, O Chantler's is 4 … 6 % lower than Scofield's in XCOM |

The differences have these reasons:

- **Neutron scattering lengths.** periodictable 2.1 has the newer values of Rauch & Waschkowski (2003)
  for H (−3.7409 fm), D (6.6681), C, O and Li (−1.93). The ORSO database uses the older values of
  Sears (1992) for these elements (H −3.739, D 6.671, Li −1.90). Both use the same values for the
  heavier elements (Au 7.90, Ti −3.37, V −0.443 fm).
- **Rare earths.** periodictable, and therefore pySLDcalculator and the NCNR calculator, use
  wavelength-dependent scattering lengths for Gd, Sm and the other resonant nuclei. ORSO uses the
  thermal values. Gd₂O₃ at 1.798 Å: 3.49 (here) against 4.48 (ORSO); Sm₂O₃ 2.73 against 2.51.
- **X-ray f₁ (Chantler).** NIST gives the real part of the forward scattering factor as the tabulated f₁
  minus the relativistic correction f_rel and the nuclear Thomson term f_NT. xraydb, and with it
  pySLDcalculator, includes both corrections. The ORSO database takes the tabulated f₁ alone, which makes
  its X-ray SLD too high by 0.006 e per O atom (water 6.8·10⁻⁴), 0.29 e per Ag atom and 1.04 e per Au atom
  (gold 1.4 %).
- **ORSO's interpolation.** The ORSO database evaluates f(E) by extrapolating linearly from the two
  tabulated points above E, instead of interpolating between the points around E. Away from absorption
  edges the error is about 10⁻⁴. Near an edge it is large: at Cu Kα (8.041 keV) Ni gets f₁ = 25.95
  instead of 24.95 (the K edge is at 8.33 keV), and Cu gets 27.80 instead of 27.06. To report upstream.
- **β and attenuation.** The β of CXRO's index-of-refraction calculator contains most of the Compton
  (incoherent) scattering: water 1.5 % above photoabsorption at 8 keV and 21 % at 17.5 keV, polystyrene
  4 % and 58 %. pySLDcalculator keeps β (and the imaginary SLD) as photoabsorption, from f″. Since
  2026-12-24 its μ, μ/ρ, attenuation length and transmission add Compton and Rayleigh scattering, as NIST
  XCOM does: water 5 % above photoabsorption at 8 keV and 35 % at 17.5 keV, polystyrene 9 % and 83 %,
  silica 2 % and 11 %. Before, the transmissions of thick light samples at Mo Kα were overestimated.
  Photoabsorption alone can still be selected under [preferences](#preferences).
- **Match point.** periodictable's `D2O_match`, and so the NCNR calculator, uses D₂O with the molar
  volume of H₂O at 20 °C: 1.1097 g/cm³, SLD 6.387. MULCh's D₂O SLD is 6.389. pySLDcalculator uses the
  measured density of D₂O at 20 °C, 1.10536 g/cm³ (SLD 6.362), which makes its match points 0.1 … 0.35 %
  D₂O higher. With periodictable's water the match points agree to 0.06 %.
- **Proteins.** periodictable.fasta (NCNR, SasView, and pySLDcalculator's NIST table) uses the crystal
  residue volumes of Jacrot (1976). This gives lysozyme v̄ = 0.758 cm³/g. MULCh (Tsai et al. 1999
  volumes, v̄ = 0.723) and ORSO (17086 Å³, v̄ = 0.719) come closer to measured values (about 0.70–0.72).
  MULCh also counts His as neutral and Cys with its S-H (271 labile H instead of 264; ORSO 270.5).
  pySLDcalculator's default table follows MULCh and reproduces its volumes, formulas and SLDs. For
  quantitative work give the volume from a measured v̄ (density 1/v̄).

## Python

```python
from pysasfit.sld import Material, Probe, Exchange, water, contrast, match_point, energy_scan

probe = Probe(neutron_wavelength=6.0, xray_energy=8.048, xray_table="chantler",
              xray_attenuation="total")        # "photo": photoabsorption only
silica = Material.from_formula("SiO2", density=2.2)
p = silica.properties(probe)
p.volume, p.n_sld, p.x_sld, p.x_mu                 # Å³, 1e-6 Å^-2, 1e-6 Å^-2, 1/cm
p.x_mu_photo, p.x_mu_incoh, p.x_mu_coh            # photoabsorption, Compton, Rayleigh (1/cm)
c = contrast(silica, water(0.4), probe)
c["n_drho"], c["n_excess"], c["x_excess_electrons"]

lys = Material.from_sequence("KVFGRCELAAAMKRHG...", kind="aa", deuteration=0.0)   # volumes="mulch"
lys_nist = Material.from_sequence("KVFGRCELAAAMKRHG...", volumes="nist")
match_point(lys, probe, Exchange(backbone=0.9, side=1.0))

import numpy as np
scan = energy_scan(Material.from_formula("Fe3O4", density=5.17), np.linspace(6.9, 7.3, 800))
scan["sld"], scan["sld_imag"], scan["edges"]
```

*Copy Python code* (File menu, Ctrl+Shift+C) writes the script of the current table.

Library functions and the command line keep their documented defaults (MULCh table, attenuation with
Compton and Rayleigh scattering); the preferences apply to the window only.
