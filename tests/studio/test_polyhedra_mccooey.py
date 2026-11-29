# SPDX-License-Identifier: GPL-3.0-or-later
"""Solids from D. McCooey's Visual Polyhedra: download into a cache (synthetic site, no network) and, if the cache has
been built (python -m pysasfit.studio.polyhedra._mccooey_fetch), checks of the real solids."""

import os

import numpy as np
import pytest

from pysasfit.studio.polyhedra import _catalog as C
from pysasfit.studio.polyhedra import _mccooey as M
from pysasfit.studio.polyhedra import _mccooey_fetch as Fetch
from pysasfit.studio.polyhedra import specs
from pysasfit.studio.polyhedra._orient import orientational_average

_SPEC = {s["name"]: s for s in specs.SPECS}
_IDS = [r[0] for r in M.INDEX]
needs_cache = pytest.mark.skipif(len(M.INDEX) < 600, reason="McCooey cache not built (python -m pysasfit.studio.polyhedra._mccooey_fetch)")


def _euler_and_edges(F):
    edges = {}
    for f in F:
        for k in range(len(f)):
            a, b = f[k], f[(k + 1) % len(f)]
            edges.setdefault((min(a, b), max(a, b)), []).append((a, b))
    return edges


@needs_cache
def test_index_is_unique_and_categorised():
    assert len(_IDS) == len(set(_IDS)) > 600
    assert all(cat for _, _, cat in M.INDEX)
    cats = {c for _, _, c in M.INDEX}
    assert {"Self-Intersecting Quasi-Regular Polyhedra", "Regular Hexagonal Toroidal Solids", "Geodesic Icosahedra"} <= cats


@needs_cache
@pytest.mark.parametrize("sid", _IDS[::12])
def test_every_edge_is_shared_by_two_faces_with_opposite_direction(sid):
    V, F = M.geometry(sid)
    for (a, b), uses in _euler_and_edges(F).items():
        assert len(uses) == 2 and uses[0] == uses[1][::-1]


@needs_cache
@pytest.mark.parametrize("sid", _IDS[::25])
def test_isotropic_limit_is_the_squared_volume_and_scales_with_the_edge(sid):
    sh = M.mccooey(sid, 2.0)
    if abs(sh.volume) < 1e-9:
        pytest.skip("no net volume")
    I, A = orientational_average(sh, np.array([1e-7, 0.2]))
    assert I[0] == pytest.approx(sh.volume**2, rel=1e-6)
    assert M.mccooey(sid, 1.0).volume * 8 == pytest.approx(sh.volume, rel=1e-12)
    assert np.all(np.isfinite(I)) and np.all(I >= 0)


@needs_cache
@pytest.mark.parametrize("kind", ["snub cube", "snub dodecahedron"])
def test_chiral_pairs_agree_with_the_catalogue_solid(kind):
    """Independent data (McCooey's exact coordinates, Hart seeds polished by Newton): same volume and I(q); the
    laevo and dextro solids are mirror images, so their orientation averages are equal."""
    ref_sh = C.archimedean(C.ARCHIMEDEAN_NAMES.index(kind.capitalize()) + 1, 1.0)
    q = np.linspace(0.05, 3.0, 25)
    ref = orientational_average(ref_sh, q)[0]
    for hand in ("laevo", "dextro"):
        sh = M.mccooey(f"{kind.replace(' ', '_')}_{hand}", 1.0)
        assert sh.volume == pytest.approx(ref_sh.volume, rel=1e-12)
        assert np.allclose(orientational_average(sh, q)[0], ref, rtol=1e-9)


@needs_cache
def test_volume_of_a_self_intersecting_solid_from_its_face_list():
    sid = "dodecadodecahedron"
    V, F = M.geometry(sid)
    a = min(np.linalg.norm(V[f[k]] - V[f[(k + 1) % len(f)]]) for f in F for k in range(len(f)))
    c = V.mean(0)
    vol = sum(np.dot(V[f[0]] - c, np.cross(V[f[k]] - c, V[f[k + 1]] - c)) for f in F for k in range(1, len(f) - 1)) / 6
    assert M.mccooey(sid, 1.0).volume == pytest.approx(vol / a**3, rel=1e-12)


@needs_cache
def test_specs_are_registered_with_menu_paths_and_complex_amplitude():
    name = "ff_ba_mc_" + "dodecadodecahedron"
    s, so = _SPEC[name], _SPEC[name + "_oriented"]
    assert s["group"] == "menu:Polyhedra/Self-Intersecting Quasi-Regular Polyhedra"
    assert so["group"] == s["group"] + "/oriented"
    p = np.zeros(50)
    p[:2] = (1.5, 1.0)
    po = np.zeros(50)
    po[:6] = (1.5, 1.0, 10.0, 20.0, 30.0, 40.0)
    q = np.array([0.1, 0.6])
    F = so["amplitude"](q, po)
    assert np.iscomplexobj(F) and np.allclose(so["intensity"](q, po), np.abs(F) ** 2)
    assert s["intensity"](q, p)[0] > 0


def test_unknown_solid_is_rejected():
    with pytest.raises(ValueError):
        M.mccooey("no_such_solid", 1.0)


# ------------------------------------------------------------------------------ download and cache (synthetic site)
def _viewer(title, V, F, link=None):
    vv = ",".join(" ".join(str(x) for x in v) for v in V)
    ff = ",".join(" ".join(map(str, f)) + " #" for f in F)
    nav = f"<A href={link}.html>{title}</A>" if link else ""
    return (f'<!--\n\t{title}\n\n\tEDGE = 1\n-->\n<DIV name="convex">\n<INPUT type=hidden class=Counts value="0 8 6">\n'
            f'<INPUT type=hidden class=Constants value="0.5, 0.25">\n<INPUT type=hidden class=Vertices value="{vv}">\n'
            f'<INPUT type=hidden class=Faces value="{ff}">\n</DIV>\n{nav}\n')


_CUBE_V = [(0.5, 0.5, 0.5), (0.5, 0.5, -0.5), (0.5, -0.5, 0.5), (0.5, -0.5, -0.5), (-0.5, 0.5, 0.5), (-0.5, 0.5, -0.5), (-0.5, -0.5, 0.5), (-0.5, -0.5, -0.5)]
_CUBE_F = [(0, 1, 5, 4), (0, 4, 6, 2), (0, 2, 3, 1), (7, 3, 2, 6), (7, 6, 4, 5), (7, 5, 1, 3)]
_OCT_V = [("C0", 0, 0), ("-C0", 0, 0), (0, "C0", 0), (0, "-C0", 0), (0, 0, "C0"), (0, 0, "-C0")]  # constants C0 = 0.5
_OCT_F = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4), (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]


def _site(robots="User-agent: *\nDisallow:\n"):
    def page(title, body, cat=None):
        hdr = f'<A href=Tests.html><B>{cat}</B></A>' if cat else ""
        return f"<HTML><HEAD><TITLE>{title}</TITLE></HEAD><BODY>{hdr}{body}</BODY></HTML>"

    site = {
        "/robots.txt": robots,
        "index.html": page("Visual Polyhedra", '<A href=Tests.html>Tests</A> <A href=TestCube.html>Cube</A> <A href="http://example.org/x.html">x</A>'),
        "Tests.html": page("Tests", _viewer("Test Cube", _CUBE_V, _CUBE_F, "TestCube") + _viewer("Test Octahedron", _OCT_V, _OCT_F, "TestOctahedron")),
        "TestCube.html": page("Test Cube", _viewer("Test Cube", _CUBE_V, _CUBE_F), cat="Test Solids"),
        "TestOctahedron.html": page("Test Octahedron", _viewer("Test Octahedron", _OCT_V, _OCT_F), cat="Test Solids"),
    }
    calls = []

    def fetch(url):
        calls.append(url)
        key = "/robots.txt" if url.endswith("/robots.txt") else url.rsplit("/", 1)[1]
        if key not in site:
            raise KeyError(key)
        return site[key].encode()

    return fetch, calls


def test_download_builds_a_cache_from_a_synthetic_site(tmp_path):
    fetch, calls = _site()
    Fetch.download(str(tmp_path), fetch=fetch, delay=0)
    assert sorted(os.listdir(tmp_path / "pages")) == ["TestCube.html.gz", "TestOctahedron.html.gz", "Tests.html.gz", "index.html.gz"]
    assert not any("example.org" in u for u in calls)  # stays on the site
    n_first = len(calls)
    Fetch.download(str(tmp_path), fetch=fetch, delay=0)  # cached pages are not fetched again
    assert len(calls) == n_first + 1  # only robots.txt
    old = M._DIR
    try:
        assert Fetch.build_cache(directory=str(tmp_path)) == 2
        assert sorted(M.INDEX) == [("test_cube", "Test Cube", "Test Solids"), ("test_octahedron", "Test Octahedron", "Test Solids")]
        assert M.mccooey("test_cube", 2.0).volume == pytest.approx(8.0)
        assert M.mccooey("test_octahedron", 1.0).volume == pytest.approx(np.sqrt(2) / 3)  # regular octahedron, edge 1
        I, _ = orientational_average(M.mccooey("test_cube", 2.0), np.array([1e-7]))
        assert I[0] == pytest.approx(64.0, rel=1e-6)
    finally:
        M.reload(old)


def test_robots_txt_that_forbids_access_stops_the_download(tmp_path):
    fetch, calls = _site(robots="User-agent: *\nDisallow: /\n")
    with pytest.raises(PermissionError):
        Fetch.download(str(tmp_path), fetch=fetch, delay=0)
    assert not any(u.endswith(".html") for u in calls)


def test_no_cache_means_no_solids(tmp_path, monkeypatch):
    monkeypatch.setenv("PYSASFIT_MCCOOEY_DIR", str(tmp_path / "nothing"))
    old = M._DIR
    try:
        assert M.reload() == 0 and M.INDEX == []
        with pytest.raises(ValueError):
            M.mccooey("test_cube", 1.0)
    finally:
        monkeypatch.undo()
        M.reload(old)
