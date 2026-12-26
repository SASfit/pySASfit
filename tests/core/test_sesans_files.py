"""SESANS files: the SasView format, also as Mantid writes it at ISIS, with the largest angles on the detector."""
import numpy as np
import pytest

from pysasfit.core.sesans_io import is_sesans_file, load_sesans, save_sesans

# header of SaveSESANS (Mantid): thickness in mm, G = ln(P)/(lambda^2 t), names that are no data
MANTID = """FileFormatVersion       1.0
DataFileTitle           PMMA particles: run 2
Sample                  poly(methyl methacrylate), 10 % in decalin
Thickness               2
Thickness_unit          mm
Theta_zmax              {zmax}
Theta_zmax_unit         {unit}
Theta_ymax              0.0063
Theta_ymax_unit         {unit}
Orientation             Z
SpinEchoLength_unit     A
Depolarisation_unit     A-2 cm-1
Wavelength_unit         A
Echo_constant           125.0
Instrument              LARMOR
Date                    2017-06-02T10:00:00

BEGIN_DATA
SpinEchoLength Depolarisation Depolarisation_error SpinEchoLength_error Wavelength Wavelength_error Polarisation Polarisation_error
{rows}
"""


def _rows(n=20):
    lam = np.linspace(2.5, 12.0, n)
    d = 125.0 * lam**2
    G = -2e-3 * (1 - np.exp(-d / 4000))
    P = np.exp(G * lam**2 * 0.2)
    return np.column_stack([d, G, 0 * G + 1e-5, 0.05 * d, lam, 0 * d + 0.1, P, 0 * d + 1e-3])


def _write(path, zmax=0.0048, unit="radians"):
    rows = "\n".join(" ".join(f"{v:.10g}" for v in r) for r in _rows())
    path.write_text(MANTID.format(zmax=zmax, unit=unit, rows=rows), encoding="utf-8")
    return path


def test_time_of_flight_file(tmp_path):
    d, r = load_sesans(_write(tmp_path / "run.ses")), _rows()
    assert np.allclose(d.delta, r[:, 0] / 10) and np.allclose(d.wavelength, r[:, 4] / 10)         # one wavelength per point
    assert np.allclose(d.G, 100 * r[:, 1]) and np.allclose(d.dG, 1e-3) and np.allclose(d.P, r[:, 6])
    assert np.allclose(d.delta_error, r[:, 3] / 10) and np.allclose(d.wavelength_error, 0.01)
    assert d.thickness == pytest.approx(0.2) and (d.theta_max, d.theta_max_y) == (0.0048, 0.0063)
    assert d.header["DataFileTitle"] == "PMMA particles: run 2" and d.header["Date"].startswith("2017-06-02")
    assert np.allclose(d.G, np.log(d.P) / (d.wavelength**2 * d.thickness))


def test_angles(tmp_path):
    assert load_sesans(_write(tmp_path / "a.ses", 4.8, "mrad")).theta_max == pytest.approx(4.8e-3)
    assert load_sesans(_write(tmp_path / "b.ses", 0.275, "degrees")).theta_max == pytest.approx(np.radians(0.275))
    with pytest.raises(ValueError, match="unit 'furlong'"):
        load_sesans(_write(tmp_path / "c.ses", 1, "furlong"))
    f = _write(tmp_path / "d.ses")
    d = load_sesans(f, theta_max=2e-3, theta_max_y=0)
    assert d.theta_max == 2e-3 and d.theta_max_y is None       # 0: every scattered neutron is detected


def test_round_trip(tmp_path):
    lam = np.linspace(0.25, 1.2, 30)
    d, G = 4000 * (lam / 1.2) ** 2, -np.linspace(0.01, 0.3, 30)
    p = save_sesans(tmp_path / "x.ses", d, G, 0 * G + 1e-3, lam, 0.05, 4.8e-3, 6.3e-3, sample="glass: air", Instrument="Larmor")
    x = load_sesans(p)
    for a, b in ((x.delta, d), (x.G, G), (x.wavelength, lam), (x.theta_max, 4.8e-3), (x.theta_max_y, 6.3e-3), (x.thickness, 0.05)):
        assert np.allclose(a, b, rtol=1e-6)
    assert x.header["Sample"] == "glass: air" and x.header["Instrument"] == "Larmor" and is_sesans_file(p)


def test_unknown_version_is_refused(tmp_path):
    f = _write(tmp_path / "new.ses")
    f.write_text(f.read_text(encoding="utf-8").replace("1.0", "2.0", 1), encoding="utf-8")
    with pytest.raises(ValueError, match="version 2"):
        load_sesans(f)
