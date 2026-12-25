"""pySLDcalculator against the SLD calculators on the internet (reference values taken 2026-12-24).

- NIST NCNR activation and scattering calculator (ncnr.nist.gov/resources/activation, periodictable 2.1.0 in the
  browser): neutron 1.798 Å, X-rays Cu K-alpha (8.0415 keV, Henke table), 3 decimals.
- NIST FFAST (physics.nist.gov/PhysRefData/FFast, Chantler): tabulated f1, f2 of free atoms.
- CXRO (henke.lbl.gov/optical_constants/getdb2.html, Henke): δ, β.
- ORSO SLD database (slddb.reflectometry.org/api?formula=...&density=...&sldcalc=true).
- MULCh Contrast (smb-research.smb.usyd.edu.au/NCVWeb, v1.1.1) for lysozyme.

The tolerances and the reasons for the differences are in docs/sld/index.md ("Cross-check with other calculators").
"""

import pytest

pytest.importorskip("periodictable")

from pysasfit.sld import (Exchange, Material, Probe, have_xraydb, match_point, water, xray_factors,
                          xray_source_energy)

LYSOZYME = ("KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSD"
            "GNGMNAWVAWRNRCKGTDVQAWIRGCRL")
xraydb = pytest.mark.skipif(not have_xraydb(), reason="xraydb is not installed")

# NCNR: formula, density, neutron SLD (real, |imag|, incoherent), X-ray SLD (real, |imag|), match point (% D2O)
NCNR = [
    ("H2O", 1.0, -0.561, 0.000, 21.180, 9.469, 0.032, None),
    ("D2O", 1.107, 6.371, 0.000, 3.320, 9.429, 0.032, 99.8),
    ("SiO2", 2.2, 3.475, 0.000, 0.516, 18.866, 0.244, 58.1),
    ("Si", 2.329, 2.073, 0.000, 0.063, 20.062, 0.458, 37.9),
    ("Al2O3", 3.95, 5.671, 0.000, 1.357, 33.254, 0.385, 89.7),
    ("TiO2", 4.23, 2.627, 0.001, 4.921, 34.466, 1.742, 45.9),
    ("Fe3O4", 5.17, 6.934, 0.000, 2.021, 40.452, 3.704, None),
    ("Au", 19.32, 4.667, 0.016, 0.000, 124.823, 12.864, 75.2),
    ("Cu", 8.96, 6.554, 0.001, 1.768, 64.679, 1.456, None),
    ("Ni", 8.908, 9.414, 0.001, 5.862, 64.448, 1.352, None),
    ("Ti", 4.506, -1.910, 0.001, 2.734, 35.531, 2.988, None),
    ("C8H8", 1.05, 1.412, 0.000, 18.077, 9.607, 0.013, 28.4),
    ("C8D8", 1.13, 6.461, 0.000, 2.772, 9.597, 0.013, None),
    ("C7H8", 0.867, 0.941, 0.000, 16.294, 8.005, 0.011, 21.6),
    ("NaCl", 2.165, 2.947, 0.002, 2.687, 17.922, 0.517, 50.5),
    ("LiF", 2.635, 2.278, 0.012, 5.187, 20.819, 0.095, 40.9),
    ("B4C", 2.52, 7.649, 0.234, 4.585, 20.169, 0.020, None),
    ("Gd2O3", 7.41, 3.492, 3.379, 4.139, 46.234, 9.238, 58.3),
    ("Sm2O3", 8.35, 2.732, 0.474, 1.871, 55.685, 10.748, 47.4),
    ("Cd", 8.65, 2.238, 0.325, 2.448, 62.884, 6.183, 40.3),
    ("C3H4H[1]NO", 1.29, 1.793, 0.000, 20.431, 11.747, 0.025, 40.5),
]
NCNR_PROBE = dict(neutron_wavelength=1.798, xray_table="henke")


@pytest.mark.parametrize("f, rho, nr, ni, ninc, xr, xi, mp", NCNR, ids=[r[0] for r in NCNR])
def test_ncnr_calculator(f, rho, nr, ni, ninc, xr, xi, mp):
    """Same library (periodictable): equal to the 3 decimals shown. NCNR prints the imaginary parts negative."""
    p = Material.from_formula(f, density=rho).properties(Probe(xray_energy=xray_source_energy("Cu"), **NCNR_PROBE))
    for ours, theirs in ((p.n_sld, nr), (p.n_sld_imag, ni), (p.n_sld_inc, ninc), (p.x_sld, xr), (p.x_sld_imag, xi)):
        assert ours == pytest.approx(theirs, abs=6e-4)


def _ncnr_match(m):
    """Match point with periodictable's solvents (nsf.D2O_match): H2O@0.9982n and D2O@0.9982n, i.e. D2O with the
    molar volume of H2O at 20 °C (1.1097 g/cm3, SLD 6.387)."""
    pr = Probe(neutron_wavelength=1.798)
    h = Material.from_formula("H2O", density=0.9982, natural_density=True).properties(pr).n_sld
    d = Material.from_formula("D2O", density=0.9982, natural_density=True).properties(pr).n_sld
    full = Exchange(backbone=1.0, side=1.0)
    a, b = m.properties(pr, 0.0, full).n_sld, m.properties(pr, 1.0, full).n_sld
    return 100 * (a - h) / ((d - h) - (b - a))


@pytest.mark.parametrize("f, rho, mp", [(r[0], r[1], r[7]) for r in NCNR if r[7] is not None])
def test_ncnr_match_point_differs_only_by_the_water(f, rho, mp):
    """pySLDcalculator's match points are 0.1-0.35 % D2O higher than NCNR's: its D2O has the measured density at
    20 °C (1.10536 g/cm3, SLD 6.362), periodictable's D2O the molar volume of H2O (1.1097 g/cm3, SLD 6.387). With
    periodictable's water they agree."""
    m = Material.from_formula(f, density=rho)
    assert _ncnr_match(m) == pytest.approx(mp, abs=0.06)
    assert 0.05 < 100 * match_point(m, Probe(neutron_wavelength=1.798), Exchange(1.0, 1.0)) - mp < 0.45


def test_ncnr_lysozyme():
    """NCNR's aa: sequences use the same residue table (periodictable.fasta): SLD in H2O 1.882, X-ray 11.978,
    match point 45.0 % (all labile H exchanged, NCNR's water)."""
    m = Material.from_sequence(LYSOZYME, volumes="nist")
    p = m.properties(Probe(neutron_wavelength=6.0, xray_energy=xray_source_energy("Cu"), xray_table="henke"))
    assert p.n_sld == pytest.approx(1.882, abs=6e-4)
    assert p.x_sld == pytest.approx(11.978, abs=6e-4)
    assert _ncnr_match(m) == pytest.approx(45.0, abs=0.06)


# ORSO SLD database: neutron SLD (1e-6 Å^-2) of elements; its b values are those of periodictable for these
ORSO_ELEMENTS = [("Au", 19.32, 4.666514), ("Ag", 10.49, 3.468178), ("Cu", 8.96, 6.553533), ("Ni", 8.908, 9.414106),
                 ("Ti", 4.506, -1.910450), ("V", 6.11, -0.319981), ("Pt", 21.45, 6.356642), ("Cd", 8.65, 2.238173),
                 ("Si", 2.329, 2.072815)]


@pytest.mark.parametrize("f, rho, sld", ORSO_ELEMENTS)
def test_orso_neutron_sld_of_elements(f, rho, sld):
    assert Material.from_formula(f, density=rho).properties().n_sld == pytest.approx(sld, rel=2e-5)


@pytest.mark.parametrize("f, rho, sld", [("H2O", 1.0, -0.560520), ("D2O", 1.107, 6.375382), ("SiO2", 2.2, 3.475268),
                                         ("C8H8", 1.05, 1.412190), ("C8D8", 1.13, 6.464188), ("LiF", 2.635, 2.296582)])
def test_orso_neutron_sld_of_compounds(f, rho, sld):
    """ORSO's b of H, D, C, O, Li are the older values (Sears 1992: H -3.739, D 6.671, Li -1.90 fm), periodictable
    2.1 has -3.7409, 6.6681, -1.93 fm: 1e-4 to 1e-3 apart (LiF 0.8 %)."""
    assert Material.from_formula(f, density=rho).properties().n_sld == pytest.approx(sld, rel=1e-2)


# NIST FFAST (Chantler): E (keV), f1, f2 as tabulated
FFAST = {
    "O": [(8.44789, 8.04808, 0.028976), (17.59961, 8.01434, 0.0058934)],
    "Si": [(8.44789, 14.2537, 0.30059), (17.59961, 14.0947, 0.068113)],
    "Fe": [(8.44789, 25.2655, 2.9475), (17.59961, 26.4094, 0.82587)],
    "Ag": [(8.44789, 47.3467, 3.93), (17.59961, 46.3552, 1.0755)],
    "Au": [(8.0438952, 75.4046, 7.2084), (17.59961, 77.8742, 8.619)],
}


@xraydb
@pytest.mark.parametrize("el", list(FFAST))
def test_ffast_chantler_factors(el):
    """f2 equals the FFAST table. f1 = Z + f' of xraydb is the FFAST f1 minus the relativistic and nuclear Thomson
    corrections (NIST: Re f = f1 - |f_rel| - |f_NT|): 0.006 e for O, 0.019 for Si, 0.074 for Fe, 0.29 for Ag,
    1.03-1.05 for Au. FFAST's f1 alone (ORSO uses it) is 6.8e-4 (water) to 1.4 % (gold) too high."""
    for E, f1, f2 in FFAST[el]:
        a1, a2 = xray_factors(el, E, "chantler")
        assert float(a2) == pytest.approx(f2, rel=5e-4)
        corr = f1 - float(a1)
        assert 0.0 < corr < 1.1
        assert corr == pytest.approx({"O": 0.0064, "Si": 0.0194, "Fe": 0.0745, "Ag": 0.294, "Au": 1.04}[el],
                                     rel=0.03)


# CXRO (Henke): density, delta and beta at 8047.8 and 17479.3 eV
CXRO = {"SiO2": (2.2, 7.12611791e-06, 9.23772916e-08, 1.49790958e-06, 4.28123048e-09),
        "H2O": (1.0, 3.57688418e-06, 1.21714798e-08, 7.55169083e-07, 5.57214663e-10),
        "Si": (2.329, 7.57817588e-06, 1.72993012e-07, 1.58683997e-06, 8.09980261e-09),
        "Au": (19.32, 4.71491185e-05, 4.85407918e-06, 1.02866943e-05, 1.17928971e-06),
        "Fe3O4": (5.17, 1.52841258e-05, 1.39786903e-06, 3.37178699e-06, 7.8116507e-08),
        "TiO2": (4.23, 1.30196186e-05, 6.57593432e-07, 2.7575295e-06, 3.36641506e-08),
        "Ni": (8.908, 2.43282448e-05, 5.10731411e-07, 5.8483688e-06, 2.31702927e-07),
        "Cu": (8.96, 2.4427216e-05, 5.49986737e-07, 5.62203013e-06, 2.46692025e-07),
        "Gd2O3": (7.41, 1.748248e-05, 3.48490585e-06, 4.22894573e-06, 2.37408912e-07),
        "C8H8": (1.05, 3.62902256e-06, 5.14791765e-09, 7.67575386e-07, 2.77360884e-10)}


@pytest.mark.parametrize("f", list(CXRO))
def test_cxro_index_of_refraction(f):
    """δ equals CXRO's (3e-5). β of the heavier materials agrees to 1 % (8 keV) and 1 % (17.5 keV); for light
    materials CXRO's β is larger (water +1.5 % / +21 %, polystyrene +4 % / +58 %): it contains most of the Compton
    scattering, pySLDcalculator's β (and μ) photoabsorption only."""
    rho, d1, b1, d2, b2 = CXRO[f]
    m = Material.from_formula(f, density=rho)
    p1 = m.properties(Probe(xray_energy=8.0477998, xray_table="henke"))
    p2 = m.properties(Probe(xray_energy=17.4793008, xray_table="henke"))
    assert p1.x_delta == pytest.approx(d1, rel=1e-4)
    assert p2.x_delta == pytest.approx(d2, rel=1e-4)
    if f in ("Au", "Fe3O4", "TiO2", "Ni", "Cu", "Gd2O3"):
        assert p1.x_beta == pytest.approx(b1, rel=1e-2)
        assert p2.x_beta == pytest.approx(b2, rel=1e-2)
    else:
        assert p1.x_beta < b1 and p2.x_beta < b2


def test_lysozyme_volume_of_other_calculators():
    """MULCh (Tsai et al. 1999 residue volumes: 17205 Å3, v̄ = 0.723 cm3/g) and ORSO (17086 Å3) use smaller volumes
    than periodictable.fasta (18021.5 Å3, v̄ = 0.758), and neutral His and Cys with S-H (271 and 270.5 labile H
    instead of 264). With their volume the NIST table gives their SLDs within the 7 hydrogen (0.8 %): MULCh 1.956
    (neutrons, H2O) and 12.507 (X-rays, Z only), ORSO 1.9714. The MULCh table (the default since 2026-12-24)
    reproduces MULCh exactly: test_sld_attenuation_volumes.py."""
    m = Material.from_sequence(LYSOZYME, volumes="nist")
    assert m.volume == pytest.approx(18021.5, abs=0.1)
    mulch = m.with_(volume=17205.32).properties(d2o=0.0, exchange=Exchange(1.0, 1.0))
    assert mulch.n_sld == pytest.approx(1.956, rel=1e-2)
    assert mulch.x_sld_thomson == pytest.approx(12.507, rel=2e-3)
    orso = m.with_(volume=17086.0).properties(d2o=0.0, exchange=Exchange(1.0, 1.0))
    assert orso.n_sld == pytest.approx(1.9714, rel=1e-2)


def test_water_of_pysldcalculator():
    """20 °C densities: H2O -0.560, D2O 6.362 (MULCh 6.389 and NCNR 6.387: D2O with the molar volume of H2O)."""
    assert water(0.0).properties().n_sld == pytest.approx(-0.5600, abs=2e-4)
    assert water(1.0).properties().n_sld == pytest.approx(6.3617, abs=2e-4)
