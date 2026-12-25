"""pySLDcalculator: X-ray attenuation with Compton and Rayleigh scattering, and the choice of the residue table
(2026-12-24). Reference values: NIST XCOM (physics.nist.gov/PhysRefData/Xcom) and MULCh Contrast v1.1.1
(smb-research.smb.usyd.edu.au/NCVWeb), taken 2026-12-24."""
import math

import numpy as np
import pytest

pytest.importorskip("periodictable")

from pysasfit.sld import (XRAY_ATTENUATION, Exchange, Material, Probe, energy_scan, have_xraydb,  # noqa: E402
                          xray_scattering)
from pysasfit.sld import core as C  # noqa: E402
from pysasfit.sld import entries as E  # noqa: E402
from pysasfit.sld.bio import DEFAULT_VOLUMES, VOLUME_TABLES, residue_table, sequence  # noqa: E402

LYSOZYME = ("KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSD"
            "GNGMNAWVAWRNRCKGTDVQAWIRGCRL")
xraydb = pytest.mark.skipif(not have_xraydb(), reason="xraydb is not installed")

# NIST XCOM, cm^2/g: element -> {energy (keV): (coherent, incoherent)}
XCOM = {"H": {8.0478: (0.03622, 0.3492), 17.4793: (0.00867, 0.3638)},
        "C": {8.0478: (0.2082, 0.1255), 17.4793: (0.07908, 0.1559)},
        "O": {8.0478: (0.3420, 0.1185), 17.4793: (0.1201, 0.1503)},
        "Si": {8.0478: (0.7988, 0.09541), 17.4793: (0.2864, 0.1354)},
        "Fe": {8.0478: (1.532, 0.07426), 17.4793: (0.6168, 0.1111)},
        "Au": {8.0478: (5.818, 0.03896), 17.4793: (2.652, 0.06577)}}


# ---------------------------------------------------------------------------------------------- attenuation
@xraydb
@pytest.mark.parametrize("el", list(XCOM))
def test_scattering_cross_sections_are_xcom(el):
    for E_, (coh, inc) in XCOM[el].items():
        c, i = xray_scattering(el, E_)
        assert float(c) == pytest.approx(coh, rel=1.5e-3)
        assert float(i) == pytest.approx(inc, rel=1.5e-3)


# NIST XCOM photoabsorption (Scofield), cm^2/g
XCOM_PHOTO = {"H": (0.005746, 0.0003977), "C": (4.161, 0.3387), "O": (10.96, 0.9448), "Si": (62.69, 6.182),
              "Fe": (299.5, 36.68), "Au": (198.2, 108.2)}


@xraydb
@pytest.mark.parametrize("el", list(XCOM))
def test_total_attenuation_against_xcom(el):
    """Total μ/ρ (with coherent scattering) up to 5 % below XCOM: Chantler's photoabsorption is 4 ... 6 % below
    Scofield's for C, N, O; the scattering parts agree to 0.1 %."""
    for k, E_ in enumerate(XCOM[el]):
        ref = sum(XCOM[el][E_]) + XCOM_PHOTO[el][k]
        p = Material.from_formula(el, density=1.0).properties(Probe(xray_energy=E_))
        assert 0.94 < p.x_mu_mass / ref < 1.005


@xraydb
def test_total_attenuation_is_photoabsorption_plus_scattering():
    m = Material.from_formula("H2O", density=0.99821)
    for E_ in (8.0478, 17.4793):
        t = m.properties(Probe(xray_energy=E_))
        p = m.properties(Probe(xray_energy=E_, xray_attenuation="photo"))
        assert t.x_attenuation == XRAY_ATTENUATION["total"] and p.x_attenuation == XRAY_ATTENUATION["photo"]
        assert p.x_mu == pytest.approx(4 * math.pi * p.x_beta / (p.probe.xray_wavelength * 1e-8), rel=1e-10)
        assert t.x_mu_photo == pytest.approx(p.x_mu, rel=1e-12)
        assert t.x_mu == pytest.approx(t.x_mu_photo + t.x_mu_coh + t.x_mu_incoh, rel=1e-12)
        assert t.x_transmission == pytest.approx(math.exp(-t.x_mu * 0.1), rel=1e-12)
        assert t.x_delta == p.x_delta and t.x_beta == p.x_beta          # the refractive index is unchanged
        # scattering of water from XCOM's element values (mass fractions)
        wh = 2 * 1.00794 / 18.0153
        ref = wh * sum(XCOM["H"][E_]) + (1 - wh) * sum(XCOM["O"][E_])
        assert (t.x_mu_coh + t.x_mu_incoh) / t.density == pytest.approx(ref, rel=3e-3)
    # light materials at Mo K-alpha: Compton scattering adds a third (water) and 80 % (polystyrene)
    for f, rho, lo, hi in (("H2O", 0.99821, 1.30, 1.40), ("C8H8", 1.05, 1.75, 1.90)):
        m = Material.from_formula(f, density=rho)
        r = m.properties(Probe(xray_energy=17.4793)).x_mu / m.properties(
            Probe(xray_energy=17.4793, xray_attenuation="photo")).x_mu
        assert lo < r < hi


@xraydb
def test_scattering_per_atom_does_not_depend_on_the_isotope():
    h = Material.from_formula("H2O", density=0.99821).properties(Probe(xray_energy=17.4793))
    d = Material.from_formula("D2O", density=1.10536).properties(Probe(xray_energy=17.4793))
    ratio = h.volume / d.volume                     # D2O has the same atoms in a slightly larger volume
    assert d.x_mu_incoh == pytest.approx(h.x_mu_incoh * ratio, rel=1e-10)
    assert d.x_mu_coh == pytest.approx(h.x_mu_coh * ratio, rel=1e-10)


@xraydb
def test_energy_scan_attenuation():
    m = Material.from_formula("SiO2", density=2.2)
    en = np.array([8.0478, 17.4793])
    s = energy_scan(m, en)
    sp = energy_scan(m, en, attenuation="photo")
    np.testing.assert_allclose(s["mu"], s["mu_photo"] + s["mu_coh"] + s["mu_incoh"], rtol=1e-12)
    np.testing.assert_allclose(sp["mu"], s["mu_photo"], rtol=1e-12)
    for k, E_ in enumerate(en):
        assert s["mu"][k] == pytest.approx(m.properties(Probe(xray_energy=E_)).x_mu, rel=1e-9)
    with pytest.raises(ValueError):
        energy_scan(m, en, attenuation="compton")


def test_attenuation_without_xraydb(monkeypatch):
    monkeypatch.setattr(C, "have_xraydb", lambda: False)
    p = Material.from_formula("H2O", density=0.99821).properties(Probe(xray_energy=8.0478, xray_table="henke"))
    assert p.x_mu == p.x_mu_photo and p.x_mu_coh == 0 and p.x_mu_incoh == 0
    assert "needs xraydb" in p.x_attenuation


def test_unknown_attenuation_is_an_error():
    with pytest.raises(ValueError):
        Material.from_formula("H2O", density=1.0).properties(Probe(xray_attenuation="compton"))


def test_rows_name_the_attenuation():
    rows = {(g, q): v for g, q, v, _u in Material.from_formula("Si", density=2.329).properties().rows()}
    assert rows[("X-rays", "attenuation μ contains")] in [XRAY_ATTENUATION["total"],
                                                          XRAY_ATTENUATION["photo"] + " (scattering needs xraydb)"]
    assert ("X-rays", "  Compton (incoherent) scattering") in rows


# ---------------------------------------------------------------------------------------------- residue tables
def test_default_residue_table_is_mulch():
    """Default since 2026-12-24: MULCh (Tsai et al. 1999); NIST / periodictable stays selectable, and entries
    without the key (sessions and scripts from before) keep the NIST volumes they were computed with."""
    assert list(VOLUME_TABLES) == ["mulch", "nist"] and DEFAULT_VOLUMES == "mulch"
    assert Material.from_sequence(LYSOZYME).volume == pytest.approx(17205.32, abs=0.1)
    assert sequence(LYSOZYME).n_labile == 271
    e = E.new_entry("lys", LYSOZYME, "aa", "residues", 0.0)
    assert e["volumes"] == "mulch" and E.material(e).volume == pytest.approx(17205.32, abs=0.1)
    m = Material.from_sequence(LYSOZYME, volumes="nist")
    assert m.volume == pytest.approx(18021.5, abs=0.05) and m.n_labile == 264
    e.pop("volumes")
    assert E.material(e).volume == pytest.approx(18021.5, abs=0.05)


def test_mulch_table_reproduces_mulch():
    """MULCh Contrast v1.1.1: lysozyme 17205.32 Å3, H967 C613 N193 O185 S10 with 271 exchangeable H, ρ_N in H2O
    1.956, ρ_X 12.507 (10^10 cm^-2); its D2O SLD is 6.389 (here 6.362), so the match points differ by 0.2 %."""
    m = Material.from_sequence(LYSOZYME, volumes="mulch")
    assert m.volume == pytest.approx(17205.32, abs=0.1)
    p = m.properties(Probe(), 0.0, Exchange(1.0, 1.0))
    assert p.formula == "C613H696H[1]271N193O185S10"
    assert p.n_sld == pytest.approx(1.956, abs=1e-3)
    assert p.x_sld_thomson == pytest.approx(12.507, abs=2e-3)
    assert m.mass() == pytest.approx(14321.0, abs=1.0)


@pytest.mark.parametrize("kind, seq, volume, formula", [
    ("aa", "ACDEFGHIKLMNPQRSTVWY", 2897.03, "C107H120H[1]39N29O30S2"),
    ("aa", "W", 245.83, "C11H8H[1]4N2O2"),
    ("dna", "ACGT", 1190.81, "C39H37H[1]10N15O22P3"),
    ("rna", "ACGU", 1204.01, "C38H31H[1]14N15O26P3"),
    ("dna", "A", 290.73, "C10H9H[1]4N5O3"),
    ("rna", "A", 304.03, "C10H8H[1]5N5O4"),
])
def test_mulch_small_chains(kind, seq, volume, formula):
    """Volumes and formulas of MULCh for short chains: every chain closed with H + OH (19.46 Å3), nucleic acids
    with n - 1 phosphates."""
    m = Material.from_sequence(seq, kind=kind, volumes="mulch")
    assert m.volume == pytest.approx(volume, abs=0.1)
    assert m.properties().formula == formula


def test_mulch_residue_table_and_entries():
    rows = {r["code"]: r for r in residue_table("aa", volumes="mulch")}
    assert rows["C"]["n_labile"] == 2 and rows["H"]["n_labile"] == 2 and rows["G"]["volume"] == 63.76
    assert residue_table("aa") == list(rows.values())                        # the default
    nist = {r["code"]: r for r in residue_table("aa", volumes="nist")}
    assert nist["C"]["n_labile"] == 1 and nist["H"]["n_labile"] == 3
    assert {r["code"] for r in residue_table("dna", volumes="mulch")} >= set("ACGTN")
    e = E.new_entry("lys", LYSOZYME, "aa", "residues", 0.0, volumes="mulch")
    assert E.material(e).volume == pytest.approx(17205.3, abs=0.1)
    with pytest.raises(ValueError):
        Material.from_sequence("AAA", volumes="crystal")


def test_cli_options(capsys):
    from pysasfit.sld.cli import main
    assert main(["--aa", "ACDEFGHIKLMNPQRSTVWY", "--attenuation", "photo"]) == 0
    out = capsys.readouterr().out
    assert "2897.03" in out and "photoabsorption only" in out
    assert main(["--aa", "ACDEFGHIKLMNPQRSTVWY", "--volumes", "nist"]) == 0
    out = capsys.readouterr().out
    assert "2897.03" not in out and "Compton" in out


def test_settings_entries():
    from pysasfit.core import settings as prefs
    from pysasfit.core.settings_help import HELP
    a, v = prefs.find("sld.xray.attenuation"), prefs.find("sld.bio.volumes")
    assert a.default == "total" and [c[0] for c in a.choices] == list(XRAY_ATTENUATION)
    assert v.default == "mulch" and [c[0] for c in v.choices] == list(VOLUME_TABLES)
    assert HELP["sld.xray.attenuation"] and HELP["sld.bio.volumes"]
