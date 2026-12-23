"""Sheets of the Jscatter models without SASfit counterpart (Python-only ports in pysasfit.studio.ports.jscatter_polymers
and jscatter_shapes, 2026-12-23): polymers, micelles with a polymer corona, multi-shell bodies, decorated and
inhomogeneous particles and bead models. The models follow the literature; where Jscatter 1.9 (Biehl 2019) deviates,
the notes say how and by how much (checked in tests/studio/test_jscatter_models.py)."""

import math

import numpy as np
from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle

from .. import sketches
from ..model import P, Plot, Ref
from ..sketches import CORE, CORE_EDGE, INK, MUTED, SHELL, SHELL_EDGE
from .common import PEDERSEN, curves, mk
from .polymer_rings import CASASSA65

JSCATTER = Ref("Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, "
               "e0218789.", doi="10.1371/journal.pone.0218789")
GUENZA93 = Ref("Guenza, M. & Perico, A. (1993). Static and dynamic structure factors for star polymers in θ "
               "conditions. Macromolecules 26, 4196–4202.", doi="10.1021/ma00068a020")
PERICO87 = Ref("Perico, A., Ganazzoli, F. & Allegra, G. (1987). A hierarchy of models for the dynamics of polymer chains "
               "in dilute solution. J. Chem. Phys. 87, 3677–3686.", doi="10.1063/1.452966")
ZWANZIG74 = Ref("Zwanzig, R. (1974). Theoretical basis for the Rouse-Zimm model in polymer solution dynamics. J. Chem. "
                "Phys. 60, 2717–2720.", doi="10.1063/1.1681433")
RUBINSTEIN03 = Ref("Rubinstein, M. & Colby, R. H. (2003). Polymer Physics. Oxford University Press.")
BENOIT53 = Ref("Benoit, H. (1953). On the effect of branching and polydispersity on the angular distribution of the "
               "light scattered by Gaussian coils. J. Polym. Sci. 11, 507–510.", doi="10.1002/pol.1953.120110512")
HAMMOUDA93 = Ref("Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. In: Polymer "
                 "Characteristics, Adv. Polym. Sci. 106, 87–133. Springer.", doi="10.1007/BFb0025862")
HAMMOUDA04 = Ref("Hammouda, B., Ho, D. L. & Kline, S. (2004). Insight into clustering in poly(ethylene oxide) "
                 "solutions. Macromolecules 37, 6932–6937.", doi="10.1021/ma049623d")
HAMMOUDA07 = Ref("Hammouda, B. & Ho, D. L. (2007). Insight into chain dimensions in PEO/water solutions. J. Polym. Sci. "
                 "B 45, 2196–2200.", doi="10.1002/polb.21221")
HAMMOUDA16 = Ref("Hammouda, B. (2016). Form factors for branched polymers with excluded volume. J. Res. NIST 121, "
                 "139–164.", doi="10.6028/jres.121.006")
PEDERSEN96 = Ref("Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. "
                 "Macromolecules 29, 1363–1365.", doi="10.1021/ma9512115")
PEDERSEN00 = Ref("Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and "
                 "cylindrical cores. J. Appl. Cryst. 33, 637–640.", doi="10.1107/S0021889899012248")
BORUE88 = Ref("Borue, V. Yu. & Erukhimovich, I. Ya. (1988). A statistical theory of weakly charged polyelectrolytes: "
              "fluctuations, equation of state and microphase separation. Macromolecules 21, 3240–3249.",
              doi="10.1021/ma00189a019")
JOANNY90 = Ref("Joanny, J. F. & Leibler, L. (1990). Weakly charged polyelectrolytes in a poor solvent. J. Phys. France "
               "51, 545–557.", doi="10.1051/jphys:01990005106054500")
MUTHUKUMAR17 = Ref("Muthukumar, M. (2017). 50th anniversary perspective: a perspective on polyelectrolyte solutions. "
                   "Macromolecules 50, 9528–9560.", doi="10.1021/acs.macromol.7b01929")
KAYA04 = Ref("Kaya, H. & de Souza, N.-R. (2004). Scattering from capped cylinders. Addendum. J. Appl. Cryst. 37, "
             "508–509.", doi="10.1107/S0021889804005709")
BARTLETT92 = Ref("Bartlett, P. & Ottewill, R. H. (1992). A neutron scattering study of the structure of a bimodal "
                 "colloidal crystal. J. Chem. Phys. 96, 3306–3318.", doi="10.1063/1.461926")
FEIGIN87 = Ref("Feigin, L. A. & Svergun, D. I. (1987). Structure Analysis by Small-Angle X-Ray and Neutron Scattering. "
               "New York: Plenum Press.", doi="10.1007/978-1-4757-6624-0")
MORAIS17 = Ref("Dos Santos Morais, R., Delalande, O., Pérez, J., Mouret, L., Bondon, A., Martel, A., Appavou, M.-S., Le "
               "Rumeur, E., Hubert, J.-F. & Combet, S. (2017). Contrast-matched isotropic bicelles: a versatile tool to "
               "specifically probe the solution structure of peripheral membrane proteins using SANS. Langmuir 33, "
               "6572–6580.", doi="10.1021/acs.langmuir.7b01369")
NALLET93 = Ref("Nallet, F., Laversanne, R. & Roux, D. (1993). Modelling X-ray or neutron scattering spectra of lyotropic "
               "lamellar phases: interplay between form and structure factors. J. Phys. II France 3, 487–502.",
               doi="10.1051/jp2:1993146")
PABST00 = Ref("Pabst, G., Rappolt, M., Amenitsch, H. & Laggner, P. (2000). Structural information from multilamellar "
              "liposomes at full hydration: full q-range fitting with high quality X-ray data. Phys. Rev. E 62, "
              "4000–4009.", doi="10.1103/PhysRevE.62.4000")
HOFFMANN14 = Ref("Hoffmann, I., Michel, R., Sharp, M., Holderer, O., Appavou, M.-S., Polzer, F., Farago, B. & Gradzielski, "
                 "M. (2014). Softening of phospholipid membranes by the adhesion of silica nanoparticles – as seen by "
                 "neutron spin-echo (NSE). Nanoscale 6, 6945–6952.", doi="10.1039/C4NR00774C")
CHAKRABORTY20 = Ref("Chakraborty, S. et al. (2020). How cholesterol stiffens unsaturated lipid membranes. Proc. Natl. "
                    "Acad. Sci. USA 117, 21896–21905.", doi="10.1073/pnas.2004807117")
KOSTYURINA22 = Ref("Kostyurina, E. et al. (2022). Controlled LCST behavior and structure formation of alternating "
                   "amphiphilic copolymers in water. Macromolecules 55, 1552–1565.", doi="10.1021/acs.macromol.1c02324")
SIEFKER18 = Ref("Siefker, J., Biehl, R., Kruteva, M., Feoktystov, A. & Coppens, M.-O. (2018). Confinement facilitated "
                "protein stabilization as investigated by small-angle neutron scattering. J. Am. Chem. Soc. 140, "
                "12720–12723.", doi="10.1021/jacs.8b08454")
KOTLARCHYK83 = Ref("Kotlarchyk, M. & Chen, S.-H. (1983). Analysis of small angle neutron scattering spectra from "
                   "polydisperse interacting colloids. J. Chem. Phys. 79, 2461–2469.", doi="10.1063/1.446055")
WERTHEIM63 = Ref("Wertheim, M. S. (1963). Exact solution of the Percus-Yevick integral equation for hard spheres. Phys. "
                 "Rev. Lett. 10, 321–323.", doi="10.1103/PhysRevLett.10.321")
DEBYE15 = Ref("Debye, P. (1915). Zerstreuung von Röntgenstrahlen. Ann. Phys. 351, 809–823.",
              doi="10.1002/andp.19153510606")
PAULING51 = Ref("Pauling, L. & Corey, R. B. (1951). Atomic coordinates and structure factors for two helical "
                "configurations of polypeptide chains. Proc. Natl. Acad. Sci. USA 37, 235–240.",
                doi="10.1073/pnas.37.5.235")
SPAAR04 = Ref("Spaar, A., Münster, C. & Salditt, T. (2004). Conformation of peptides in lipid membranes studied by X-ray "
              "grazing incidence scattering. Biophys. J. 87, 396–407.", doi="10.1529/biophysj.104.040667")

JS_NOTE = ("Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the "
           "menu **Jscatter models**.")
I0 = P("forward scattering I(q = 0)", "[I]", "[0, ∞)")
FLAG = P("switch", "–")


# ============================================================================================== sketches
def _ax(fig, xlim, ylim):
    return sketches._ax(fig, xlim, ylim)


def _sk_copolymer(fig, p):
    rng = np.random.default_rng(7)
    N, na, nb = max(2, min(round(p[0]), 10)), max(3, min(round(p[1]), 30)), max(3, min(round(p[2]), 30))
    steps = rng.normal(size=(N * max(na, nb), 2))
    steps /= np.linalg.norm(steps, axis=1)[:, None]
    pos = [np.zeros(2)]
    seg = []
    k = 0
    for blk in range(N):
        n = na if blk % 2 == 0 else nb
        for _ in range(n):
            pos.append(pos[-1] + steps[k])
            seg.append(blk % 2)
            k += 1
    pos = np.array(pos)
    lo, hi = pos.min(0) - 1, pos.max(0) + 1
    ax = _ax(fig, (lo[0], hi[0]), (lo[1] - 0.12 * (hi[1] - lo[1]), hi[1]))
    for i, s in enumerate(seg):
        ax.plot(pos[i : i + 2, 0], pos[i : i + 2, 1], color=CORE_EDGE if s == 0 else SHELL_EDGE, lw=1.6)
    ax.plot(pos[:, 0], pos[:, 1], "o", ms=2.0, color=INK)
    sketches.caption(ax, 0.5 * (lo[0] + hi[0]), lo[1] - 0.08 * (hi[1] - lo[1]), "alternating A (blue) and B (orange) blocks")
    return ax


def _sk_flower(fig, p):
    R, d = float(p[0]), float(p[9])
    rng = np.random.default_rng(4)
    from pysasfit.studio.ports.jscatter_polymers import ring_rg

    rg = ring_rg(float(p[4]), float(p[2]), float(p[5]))
    s = 1.0 / (R + 2.5 * rg)
    ax = _ax(fig, (-1.25, 1.25), (-1.3, 1.15))
    sketches.ball(ax, (0, 0), R * s, equator=False)
    for k in range(9):
        a = 2 * math.pi * k / 9 + 0.2
        c = np.array([math.cos(a), math.sin(a)])
        t = np.linspace(0, 2 * math.pi, 80)
        w = 1.0 + 0.0 * rng.uniform(0, 1)
        # loop: anchored on the surface, extending outwards
        loc = (np.c_[(1 - np.cos(t)) * 1.1 * rg * w, np.sin(t) * 0.6 * rg * w]) * s
        rot = np.array([[c[0], -c[1]], [c[1], c[0]]])
        pts = loc @ rot.T + R * s * c
        ax.plot(pts[:, 0], pts[:, 1], color=SHELL_EDGE, lw=1.0)
    ax.add_patch(Circle((0, 0), (R + d * rg) * s, fc="none", ec=MUTED, ls=(0, (3, 2)), lw=0.8))
    sketches.dim(ax, (0, 0), (R * s * math.cos(-0.5), R * s * math.sin(-0.5)), "R", both=False, offset=(0.05, 0.1))
    sketches.caption(ax, 0, -1.25, "loops anchored on the sphere; dashed: R + d·R_g,ring")
    return ax


def _cum(p, i0, n):
    return np.cumsum(np.abs(np.asarray(p[i0 : i0 + n], float)))


def _sk_ms_sphere(fig, p):
    n = round(p[0])
    R = _cum(p, 1, n)
    return sketches.multi_shell(fig, p, radii=R, labels=[f"t{i + 1}" for i in range(n)],
                                texts=[f"η{i + 1}" for i in range(n)])


def _profile_ms_sphere(p):
    n = round(p[0])
    R = _cum(p, 1, n)
    eta = np.asarray(p[7 : 7 + n], float)
    r = np.r_[0.0, np.repeat(R, 2), 1.15 * R[-1]]
    e = np.r_[np.repeat(eta, 2), float(p[13]), float(p[13])]
    return r, e, "r [nm]", r"$\eta(r)$"


_FILLS = [(CORE, CORE_EDGE), (SHELL, SHELL_EDGE), ("#cfe6c8", "#3e7d32"), ("#e3d4f2", "#6a3d9a"), ("#f6e7a8", "#9a7b06"),
          ("#d9d9d9", "#555555")]


def _sk_ms_ellipsoid(fig, p):
    n = round(p[0])
    Rp, Re = _cum(p, 1, n), _cum(p, 5, n)
    s = 1.0 / max(Rp[-1], Re[-1])
    ax = _ax(fig, (-1.15, 1.15), (-1.25, 1.15))
    for k in range(n - 1, -1, -1):
        fc, ec = _FILLS[k % len(_FILLS)]
        ax.add_patch(Ellipse((0, 0), 2 * Re[k] * s, 2 * Rp[k] * s, fc=fc, ec=ec, lw=1.0))
    sketches.dim(ax, (0, 0), (0, Rp[0] * s), "tp1", both=False, offset=(0.12, 0))
    sketches.dim(ax, (0, 0), (Re[0] * s, 0), "te1", both=False, offset=(0, 0.08))
    sketches.caption(ax, 0, -1.2, "cut through the axis of revolution (vertical)")
    return ax


def _cyl_outline(ax, r, L, caps, h, s, fc, ec):
    if caps:
        R = math.hypot(r, h)
        # right cap: sphere centre at x = L/2 + h, from the flat end (x = L/2, y = ±r) outwards
        a0 = math.atan2(r, -h)
        th = np.linspace(-a0, a0, 80)
        cx = L / 2 + h
        right = np.c_[cx + R * np.cos(th), R * np.sin(th)]
        left = np.c_[-cx - R * np.cos(th), R * np.sin(th)][::-1]
        pts = np.r_[[[-L / 2, -r], [L / 2, -r]], right, [[L / 2, r], [-L / 2, r]], left] * s
        ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=ec, lw=1.0))
    else:
        ax.add_patch(Rectangle((-L / 2 * s, -r * s), L * s, 2 * r * s, fc=fc, ec=ec, lw=1.0))


def _sk_ms_cylinder(fig, p):
    n, L = round(p[0]), float(p[1])
    R = _cum(p, 2, n)
    caps, h = round(p[11]) != 0, float(p[12])
    ext = L / 2 + ((math.hypot(R[-1], h) + h) if caps else 0.0)
    s = 1.2 / max(ext, R[-1] * 1.6)
    ax = _ax(fig, (-1.3, 1.3), (-max(R[-1] * s, 0.3) - 0.35, max(R[-1] * s, 0.3) + 0.2))
    for k in range(n - 1, -1, -1):
        fc, ec = _FILLS[k % len(_FILLS)]
        _cyl_outline(ax, R[k], L, caps, h, s, fc, ec)
    sketches.dim(ax, (-L / 2 * s, -R[-1] * s - 0.12), (L / 2 * s, -R[-1] * s - 0.12), "L")
    sketches.dim(ax, (0, 0), (0, R[0] * s), "t1", both=False, offset=(0.1, 0))
    sketches.caption(ax, 0, -R[-1] * s - 0.32, "cut through the axis" + (", spherical caps" if caps else ", flat ends"))
    return ax


def _sk_ms_disc(fig, p):
    n = round(p[0])
    R, T = _cum(p, 1, n), _cum(p, 5, n)
    s = 1.2 / max(R[-1], 2 * T[-1])
    ax = _ax(fig, (-1.3, 1.3), (-T[-1] * s - 0.45, T[-1] * s + 0.25))
    for k in range(n - 1, -1, -1):
        fc, ec = _FILLS[k % len(_FILLS)]
        ax.add_patch(Rectangle((-R[k] * s, -T[k] * s), 2 * R[k] * s, 2 * T[k] * s, fc=fc, ec=ec, lw=1.0))
    sketches.dim(ax, (0, -T[-1] * s - 0.15), (R[0] * s, -T[-1] * s - 0.15), "r1", both=False)
    sketches.caption(ax, 0, -T[-1] * s - 0.4, "cut through the disc axis (vertical)")
    return ax


def _sk_bicelle(fig, p):
    n, R = round(p[0]), float(p[1])
    D, rr, pr = 2 * _cum(p, 2, n), _cum(p, 6, n), float(p[10])
    s = 1.2 / (R + rr[-1])
    ax = _ax(fig, (-1.3, 1.3), (-D[-1] / 2 * s - 0.45, D[-1] / 2 * s + 0.25))
    for k in range(n - 1, -1, -1):
        fc, ec = _FILLS[k % len(_FILLS)]
        z = np.linspace(-D[k] / 2, D[k] / 2, 120)
        u = np.clip(1 - np.abs(z / (D[k] / 2)) ** (2 * pr), 0, None)
        x = R + rr[k] * u ** (1 / (2 * pr))
        ax.add_patch(Polygon(np.c_[np.r_[x, -x[::-1]], np.r_[z, z[::-1]]] * s, closed=True, fc=_FILLS[(k + 1) % 6][0],
                             ec=_FILLS[(k + 1) % 6][1], lw=0.9))
        ax.add_patch(Rectangle((-R * s, -D[k] / 2 * s), 2 * R * s, D[k] * s, fc=fc, ec=ec, lw=1.0))
    sketches.dim(ax, (0, -D[-1] / 2 * s - 0.15), (R * s, -D[-1] / 2 * s - 0.15), "R", both=False)
    sketches.caption(ax, 0, -D[-1] / 2 * s - 0.4, "cut: flat layers (disc) and superellipse rim layers")
    return ax


def _profile_multilayer(p):
    from pysasfit.studio.ports.jscatter_shapes import _multilayer_profile

    edges, deb, zg, sg, deg, _ds = _multilayer_profile(np.asarray(p, float))
    lo = min([*edges, *(zg - 3 * sg)]) - 1.0
    hi = max([*edges, *(zg + 3 * sg)]) + 1.0
    z = np.linspace(lo, hi, 1200)
    e = np.zeros_like(z)
    for k in range(deb.size):
        e += np.where((z >= edges[k]) & (z < edges[k + 1]), deb[k], 0.0)
    for k in range(deg.size):
        e += deg[k] / math.sqrt(2 * math.pi) * np.exp(-0.5 * ((z - zg[k]) / sg[k]) ** 2)
    return z, e, "z [nm]", r"$\eta(z)-\eta_{\rm solv}$"


def _cs_radii(p):
    nsh = round(p[1])
    return np.r_[float(p[0]), float(p[0]) + _cum(p, 2, nsh)]


def _sk_core_shells(ax, radii, s):
    for k in range(len(radii) - 1, -1, -1):
        fc, ec = _FILLS[k % len(_FILLS)]
        ax.add_patch(Circle((0, 0), radii[k] * s, fc=fc, ec=ec, lw=0.9))


def _sk_drop(fig, p):
    radii = _cs_radii(p)
    Rd, H, cut = float(p[10]), float(p[12]), round(p[14])
    D = radii[-1] + H
    s = 1.0 / (D + Rd)
    ax = _ax(fig, (-1.25, 1.25), (-1.3, 1.15))
    _sk_core_shells(ax, radii, s)
    for k in range(8):
        a = 2 * math.pi * k / 8 + 0.35
        c = (D * s * math.cos(a), D * s * math.sin(a))
        ax.add_patch(Circle(c, Rd * s, fc="#cfe6c8", ec="#3e7d32", lw=0.9, alpha=0.9 if not cut else 0.6))
    a = 0.35
    sketches.dim(ax, (0, 0), (D * s * math.cos(a), D * s * math.sin(a)), "R_out + H", both=False, offset=(0.0, -0.1),
                 fontsize=9)
    sketches.caption(ax, 0, -1.25, "drops (green) on a core-shell sphere" + (" (only the outer part)" if cut else ""))
    return ax


def _sk_raft(fig, p):
    radii = _cs_radii(p)
    Rr = float(p[10])
    s = 1.0 / radii[-1]
    ax = _ax(fig, (-1.15, 1.15), (-1.25, 1.1))
    _sk_core_shells(ax, radii, s)
    ax.add_patch(Circle((0, 0), radii[0] * s, fc="white", ec=CORE_EDGE, lw=0.9))
    for k in range(5):
        a = 2 * math.pi * k / 5 + 0.5
        half = math.asin(min(1.0, Rr / radii[-1]))
        th = np.linspace(a - half, a + half, 30)
        th_in = np.linspace(a + math.asin(min(1.0, Rr / radii[0])), a - math.asin(min(1.0, Rr / radii[0])), 30)
        pts = np.r_[np.c_[np.cos(th), np.sin(th)] * radii[-1], np.c_[np.cos(th_in), np.sin(th_in)] * radii[0]] * s
        ax.add_patch(Polygon(pts, closed=True, fc="#e3d4f2", ec="#6a3d9a", lw=0.9))
    sketches.caption(ax, 0, -1.2, "rafts (purple): patches of radius R_raft through the shells")
    return ax


def _sk_inh_sphere(fig, p):
    Rc, t, Rd, Dd, where = float(p[0]), float(p[1]), float(p[2]), float(p[3]), round(p[8])
    Ro = Rc + t
    s = 1.0 / Ro
    rng = np.random.default_rng(5)
    ax = _ax(fig, (-1.15, 1.15), (-1.25, 1.1))
    if t > 0:
        ax.add_patch(Circle((0, 0), 1.0, fc=SHELL, ec=SHELL_EDGE, lw=1.0))
    ax.add_patch(Circle((0, 0), Rc * s, fc=CORE, ec=CORE_EDGE, lw=1.0))
    lo, hi = {0: (0, Rc), 1: (Rc, Ro), 2: (0, Ro)}[where]
    n = int(min(400, max(10, 2 * (hi - lo) * Ro / Dd**2 * 3)))
    r = np.sqrt(rng.uniform((lo / Ro) ** 2, (hi / Ro) ** 2, n))
    a = rng.uniform(0, 2 * math.pi, n)
    for x, y in zip(r * np.cos(a), r * np.sin(a), strict=True):
        ax.add_patch(Circle((x, y), max(Rd * s, 0.008), fc="#3e7d32", ec="none", alpha=0.75))
    sketches.caption(ax, 0, -1.2, "drops (green) at random positions (2D cut)")
    return ax


def _sk_inh_cyl(fig, p):
    Rc, t, L, Rd, Dd = float(p[0]), float(p[1]), float(p[2]), float(p[5]), float(p[6])
    caps, h = round(p[3]) != 0, float(p[4])
    Ro = Rc + t
    ext = L / 2 + ((math.hypot(Ro, h) + h) if caps else 0.0)
    s = 1.2 / max(ext, 1.6 * Ro)
    ax = _ax(fig, (-1.3, 1.3), (-Ro * s - 0.35, Ro * s + 0.2))
    if t > 0:
        _cyl_outline(ax, Ro, L, caps, h, s, SHELL, SHELL_EDGE)
    _cyl_outline(ax, Rc, L, caps, h, s, CORE, CORE_EDGE)
    rng = np.random.default_rng(3)
    n = int(min(500, max(20, L * Rc / Dd**2 * 2)))
    x = rng.uniform(-L / 2, L / 2, n)
    y = rng.uniform(-Rc, Rc, n)
    for xx, yy in zip(x, y, strict=True):
        ax.add_patch(Circle((xx * s, yy * s), max(Rd * s, 0.006), fc="#3e7d32", ec="none", alpha=0.75))
    sketches.caption(ax, 0, -Ro * s - 0.3, "drops (green) at random positions (cut through the axis)")
    return ax


def _sk_efc(fig, p):
    R, L, Ra, Rb, phi = (float(v) for v in p[:5])
    s = 1.2 / max(L / 2, 1.6 * R)
    ax = _ax(fig, (-1.3, 1.3), (-R * s - 0.35, R * s + 0.2))
    ax.add_patch(Rectangle((-L / 2 * s, -R * s), L * s, 2 * R * s, fc=CORE, ec=CORE_EDGE, lw=1.0))
    rng = np.random.default_rng(11)
    area = L * 2 * R
    n = int(min(300, phi * area / (math.pi * Ra * Rb)))
    placed = []
    for _ in range(20 * n):
        if len(placed) >= n:
            break
        c = (rng.uniform(-L / 2 + Rb, L / 2 - Rb), rng.uniform(-R + Rb, R - Rb))
        if all((c[0] - q[0]) ** 2 + (c[1] - q[1]) ** 2 > (2 * max(Ra, Rb)) ** 2 for q in placed):
            placed.append(c)
            ax.add_patch(Ellipse((c[0] * s, c[1] * s), 2 * Rb * s, 2 * Ra * s, angle=rng.uniform(0, 180), fc=SHELL,
                                 ec=SHELL_EDGE, lw=0.6))
    sketches.dim(ax, (-L / 2 * s, -R * s - 0.12), (L / 2 * s, -R * s - 0.12), "L")
    sketches.caption(ax, 0, -R * s - 0.3, "ellipsoids (orange) inside a cylinder (cut through the axis)")
    return ax


def _sk_helix(fig, p):
    from pysasfit.studio.ports.jscatter_shapes import helix_beads

    L, R, P_, n, Rb = (float(v) for v in p[:5])
    N, dphi, dh = helix_beads(L, R, P_, n)
    j = np.arange(N)
    x, y, z = R * np.cos(j * dphi), R * np.sin(j * dphi), j * dh
    s = 2.2 / max(L, 4 * R)
    ax = _ax(fig, (-0.6 - 2 * R * s, 0.6 + 2 * R * s), (-0.15 - z.max() * s / 2 - 0.2, z.max() * s / 2 + 0.15))
    order = np.argsort(y)
    rb = max(Rb, 0.25 * min(dh * 2, R * dphi if R > 0 else dh)) * s
    zc = z.max() / 2
    tt = np.linspace(0, j[-1] * dphi, 400)
    ax.plot(R * np.cos(tt) * s, (tt / dphi * dh - zc) * s, color=MUTED, lw=0.6)
    for k in order:
        shade = 0.55 + 0.45 * (y[k] + R) / (2 * R + 1e-12)
        ax.add_patch(Circle((x[k] * s, (z[k] - zc) * s), rb, fc=CORE, ec=CORE_EDGE, lw=0.6, alpha=shade))
    sketches.caption(ax, 0, -zc * s - 0.25, f"{N} beads, {n:g} per turn (side view)")
    return ax


def _sk_polygon(fig, p):
    from pysasfit.studio.ports.jscatter_shapes import polygon_points

    L, n, N, Rb = float(p[0]), round(p[1]), round(p[2]), float(p[3])
    x = polygon_points(L, n, N)
    x = x - x.mean(0)
    s = 1.0 / np.max(np.abs(x)) * 0.95
    ax = _ax(fig, (-1.15, 1.15), (-1.3, 1.1))
    ax.add_patch(Polygon(np.r_[x, x[:1]] * s, closed=True, fc="none", ec=MUTED, lw=0.6))
    rb = max(Rb * s, 0.02)
    for c in x * s:
        ax.add_patch(Circle(c, rb, fc=CORE, ec=CORE_EDGE, lw=0.6))
    sketches.caption(ax, 0, -1.25, f"{N * n} beads, side L, {n} per side")
    return ax


# ================================================================================================== sheets
_ORZ_MATH = r"""
The bead positions of a Gaussian bead-spring chain are Gaussian distributed; the static structure factor needs only
the mean square distances $\langle r_{ij}^2\rangle$ between beads $i$ and $j$:

$$
I(q) = \frac{I_0}{N^2}\sum_{i,j=1}^{N} \exp\!\left(-\frac{q^2\langle r_{ij}^2\rangle}{6}\right).
$$

The *optimized Rouse–Zimm* (ORZ) model (Zwanzig 1974; Perico, Ganazzoli & Allegra 1987) uses for the chain statistics
the freely rotating chain (FRC): bonds of length $l$ with $\langle \mathbf l_i\cdot\mathbf l_j\rangle = l^2 g^{|i-j|}$,
$g = \langle\cos\theta\rangle$. Summing the bond correlations,

$$
\frac{\langle r^2(n)\rangle}{l^2} = n\,\frac{1+g}{1-g} - \frac{2g\,(1-g^n)}{(1-g)^2}
$$

for two beads $n$ bonds apart ($g = 0$: freely jointed, $\langle r^2\rangle = nl^2$; large $n$: Kuhn length
$l(1+g)/(1-g)$). The double sum is evaluated exactly as $\sum_n w_n e^{-q^2\langle r^2(n)\rangle/6}$ with the
multiplicities $w_0 = N$, $w_n = 2(N-n)$.
"""

SHEETS = [
    mk("ff_js_linear_chain_orz", "Linear bead chain (freely rotating chain, ORZ statics)",
       "Static form factor of a linear chain of N Gaussian beads with freely-rotating-chain bond correlations, as used "
       "in the optimized Rouse–Zimm model of chain dynamics; exact sum over the beads (from short oligomers to the "
       "Debye limit of long chains).",
       {0: ("number N of beads", "–", "[1, ∞)"), 1: ("bond length l", "nm", "(0, ∞)"),
        2: ("bond correlation g = ⟨cos θ⟩ of consecutive bonds (0: freely jointed)", "–", "(-1, 1)"), 3: I0},
       _ORZ_MATH + r"""
$R_g^2 = N^{-2}\sum_{n=1}^{N-1}(N-n)\langle r^2(n)\rangle$; for $N\to\infty$ and $g = 0$ the function becomes the
Debye function of `ff_gauss` with $R_g^2 = Nl^2/6$.
""",
       Plot(kind="ff", q=(1e-2, 20.0), vary=(2, [0.0, 0.5, 0.8])),
       sketch=lambda fig, p: sketches.polymer_coil(fig, p, note="bead chain; dashed: R_g"),
       notes=[JS_NOTE,
              ("Jscatter `linearChainORZ` omits the factor 1/6 in the Gaussian: its I(q) equals this function at "
              "q·√6 (its attribute Rg is correct). It also sets bond correlations below 10⁻³ to zero (relative "
              "deviation ~3·10⁻⁴ for g = 0.5)."),
              "The bead model has no internal bead structure; multiply by a bead form factor if q l ≳ 1 matters."],
       refs=[ZWANZIG74, PERICO87, RUBINSTEIN03, JSCATTER], kw=["polymer", "bead chain", "freely rotating chain", "ORZ"],
       see=["ff_gauss", "ff_js_star_orz", "ff_js_ring_orz"],
       extra_plots=[("debye", "Long chain (N = 2000, g = 0) and the Debye function with R_g² = N l²/6: equal for q l ≪ 1.",
                     curves([("ff_js_linear_chain_orz", "bead chain N = 2000", lambda p: [2000, 0.5, 0.0, 1.0]),
                             ("ff_gauss", "Debye (ff_gauss)", lambda p: [math.sqrt(2000 * 0.25 / 6), 0, 1.0])],
                            np.logspace(-2, 1, 300), r"$q$ [nm$^{-1}$]", r"$I(q)/I_0$"), (5.2, 3.2))]),
    mk("ff_js_star_orz", "Star of bead chains (freely rotating chain, ORZ statics)",
       "Static form factor of a star polymer of f arms with n Gaussian beads each, joined at a central bead, with "
       "freely-rotating-chain bond correlations along the arms and the inter-arm correlations of Guenza & Perico.",
       {0: ("number f of arms", "–", "[1, ∞)"), 1: ("number n of beads per arm (without the centre)", "–", "[1, ∞)"),
        2: ("bond length l", "nm", "(0, ∞)"), 3: ("bond correlation g = ⟨cos θ⟩", "–", "(-1, 1)"), 4: I0},
       _ORZ_MATH + r"""
For the star ($N = fn + 1$ beads, bead $k$ of an arm $k$ bonds from the centre, bonds pointing outwards) the bond
correlations of different arms are (Guenza & Perico 1993, $a = 1/(1-f)$)

$$
\langle\mathbf l_{a,k}\cdot\mathbf l_{b,m}\rangle = -\frac{l^2 g^{k+m-1}}{f-1}, \qquad a\neq b ,
$$

so that $f = 2$ is the linear chain of $2n+1$ beads. Beads on arms $a\neq b$ are then
$\langle r^2\rangle = \langle r^2(k)\rangle + \langle r^2(m)\rangle + \frac{2l^2g}{f-1}\,
\frac{(1-g^k)(1-g^m)}{(1-g)^2}$ apart. For $g = 0$ and large $n$ the function becomes Benoit's Gaussian star
(`ff_benoitstar`) with $R_g^2 = nl^2(3f-2)/(6f)$.
""",
       Plot(kind="ff", q=(1e-2, 20.0), vary=(0, [2.0, 4.0, 8.0])),
       sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[0], note="bead arms on a central bead"),
       notes=[JS_NOTE,
              ("Jscatter `multiArmStarORZ` omits the 1/6 (its I(q) equals this function at q·√6) and uses positive "
              "inter-arm correlations +g^(k+m-2)/(f-1) (f > 2) or +g^(k+m-1) (f = 2): for g > 0 its f = 2 star is "
              "not the linear chain (R_g 2.51 instead of 2.67 nm for n = 10, l = 1, g = 0.4). Both agree for g = 0.")],
       refs=[GUENZA93, BENOIT53, PERICO87, JSCATTER], kw=["star polymer", "bead chain", "ORZ"],
       see=["ff_benoitstar", "ff_js_linear_chain_orz"],
       extra_plots=[("benoit", "Star with long arms (f = 5, n = 400, g = 0) and Benoit's Gaussian star.",
                     curves([("ff_js_star_orz", "bead star", lambda p: [5, 400, 0.5, 0.0, 1.0]),
                             ("ff_benoitstar", "Benoit (ff_benoitstar)",
                              lambda p: [1.0, math.sqrt(400 * 0.25 * 13 / 30), 0, 0, 5])],
                            np.logspace(-2, 1, 300), r"$q$ [nm$^{-1}$]", r"$I(q)/I_0$"), (5.2, 3.2))]),
    mk("ff_js_ring_orz", "Ring of Gaussian beads (ORZ statics)",
       "Static form factor of a closed ring of N Gaussian beads (flexible ring), exact sum over the beads.",
       {0: ("number N of beads", "–", "[3, ∞)"), 1: ("bond length l", "nm", "(0, ∞)"), 2: I0},
       r"""
Two beads $n$ bonds apart on a Gaussian ring of $N$ bonds are connected by two Gaussian paths of $n$ and $N-n$ bonds
in parallel, $\langle r^2(n)\rangle = l^2\,n(N-n)/N$:

$$
I(q) = \frac{I_0}{N}\sum_{n=0}^{N-1}\exp\!\left(-\frac{q^2l^2n(N-n)}{6N}\right),\qquad
R_g^2 = \frac{l^2(N^2-1)}{12N}.
$$

For $N\to\infty$ this is Casassa's ring (`ff_ringpolymerCasassa`, $R_g^2 = Nl^2/12$).
""",
       Plot(kind="ff", q=(1e-2, 20.0), vary=(0, [10.0, 50.0, 200.0])),
       sketch=lambda fig, p: sketches.polymer_rings(fig, p, kind="single", note="bead ring; dashed: R_g"),
       notes=[JS_NOTE, "Jscatter `ringORZ` omits the 1/6 in the Gaussian: its I(q) equals this function at q·√6."],
       refs=[ZWANZIG74, CASASSA65, JSCATTER], kw=["ring polymer", "bead chain", "ORZ"],
       see=["ff_ringpolymerCasassa", "ff_js_linear_chain_orz"]),
    mk("ff_js_alternating_copolymer", "Alternating (AB)ₙ block copolymer (Hammouda)",
       "Absolute scattering of a single alternating block copolymer chain A-B-A-B… of N blocks with n_a and n_b "
       "monomers, contrasts b_a and b_b per monomer and Flory exponents ν_a, ν_b (Hammouda 1993).",
       {0: ("number N of blocks (A first)", "–", "[1, ∞)"), 1: ("monomers n_a per A block", "–", "[1, ∞)"),
        2: ("monomers n_b per B block", "–", "[1, ∞)"), 3: ("excess scattering length b_a of an A monomer", "[b]"),
        4: ("excess scattering length b_b of a B monomer", "[b]"), 5: ("segment length l_a", "nm", "[0, ∞)"),
        6: ("segment length l_b", "nm", "[0, ∞)"), 7: ("Flory exponent ν_a", "–", "(0, 1]"),
        8: ("Flory exponent ν_b", "–", "(0, 1]")},
       r"""
With $a_X = q^2l_X^2/6$ and, for a block of $n$ monomers with Flory exponent $\nu$ (Hammouda 1993, eqs. 2.13–2.15),

$$
E_X = e^{-a_X(n_X-1)^{2\nu_X}},\quad F_X = \frac1{n_X}\sum_{i=1}^{n_X}e^{-a_X(i-1)^{2\nu_X}},\quad
P_X = \frac1{n_X^2}\sum_{i,j}e^{-a_X|i-j|^{2\nu_X}} ,
$$

the chain of $N_A = \lceil N/2\rceil$ A blocks and $N_B = \lfloor N/2\rfloor$ B blocks scatters (eqs. 3.9–3.13)

$$
\begin{aligned}
I(q) ={}& N_A b_a^2n_a^2P_A + N_B b_b^2n_b^2P_B
+ 2b_a^2n_a^2F_A^2\sum_{k=1}^{N_A-1}(N_A-k)E_A^{k-1}E_B^{k}
+ 2b_b^2n_b^2F_B^2\sum_{k=1}^{N_B-1}(N_B-k)E_A^{k}E_B^{k-1}\\
&+ 2b_ab_bn_an_bF_AF_B\sum_{k\ge1}\big[(N_A-k)_+ + (N_B-k+1)_+\big](E_AE_B)^{k-1},
\end{aligned}
$$

$I(0) = (N_An_ab_a + N_Bn_bb_b)^2$. The model connects blocks without an extra junction bond (relative error
$O(1/n)$ for short blocks).
""",
       Plot(kind="ff", q=(1e-2, 20.0), vary=(4, [-0.5, 0.0, 0.5, 1.0])),
       sketch=_sk_copolymer,
       notes=[JS_NOTE, "Identical to Jscatter `alternatingCoPolymer` (relative deviation < 10⁻¹⁴).",
              ("With b_b = -b_a·n_a/n_b (zero average contrast) the forward scattering vanishes and a correlation peak "
              "at the block period appears.")],
       refs=[HAMMOUDA93, JSCATTER], kw=["block copolymer", "alternating copolymer", "RPA"],
       see=["ff_js_linear_chain_orz", "ff_generalized_gaussian_coil"]),
    mk("ff_js_polymer_cor_length", "Polymer correlation length (generalized Lorentzian)",
       "Scattering of semidilute polymer solutions or gels at length scales below the mesh size: a Lorentzian with a "
       "free Porod exponent m (Hammouda & Ho).",
       {0: ("correlation length ξ", "nm", "[0, ∞)"), 1: ("Porod exponent m (2: Ornstein–Zernike; 5/3 swollen chains)",
                                                       "–", "(0, ∞)"), 2: I0},
       r"""
$$
I(q) = \frac{I_0}{1 + (q\xi)^m}
$$

For $m = 2$ this is the Ornstein–Zernike Lorentzian (`ff_ornstein_zernike`); $m = 1/\nu$ gives the high-$q$ decay of
chains with Flory exponent $\nu$.
""",
       Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [5.0 / 3.0, 2.0, 3.0])),
       notes=[JS_NOTE, "Identical to Jscatter `polymerCorLength`."],
       refs=[HAMMOUDA07, HAMMOUDA04, JSCATTER], kw=["correlation length", "Lorentzian", "semidilute"],
       see=["ff_ornstein_zernike"]),
    mk("ff_js_core_shell_gaussian_corona", "Core-shell sphere with polymer corona",
       "Block copolymer micelle or grafted nanoparticle: a core-shell sphere with N_agg polymer chains (N_mon monomers, "
       "Flory exponent ν) grafted to its outer surface, in the form of Pedersen & Gerstenberg; optionally with "
       "Jscatter's approximation of the chain amplitude.",
       {0: ("core radius R_c", "nm", "[0, ∞)"), 1: ("outer radius R_s of the shell", "nm", "[R_c, ∞)"),
        2: ("number N_agg of chains", "–", "[0, ∞)"), 3: ("monomers N_mon per chain", "–", "[1, ∞)"),
        4: ("monomer volume V_mon", "nm³", "[0, ∞)"), 5: ("monomer segment length a", "nm", "[0, ∞)"),
        6: ("Flory exponent ν of the chains", "–", "(0, 1)"), 7: ("SLD η_core of the core", "[η]"),
        8: ("SLD η_shell of the shell", "[η]"), 9: ("SLD η_coil of the chain material", "[η]"),
        10: ("SLD η_solv of the solvent", "[η]"), 11: ("chains start at R_s + d R_g", "–", "[0, ∞)"),
        12: ("0: chain amplitude about the grafted end, 1: √P (Jscatter)", "–", "{0, 1}")},
       r"""
With the core-shell amplitude
$A_{cs} = \tfrac{4\pi}{3}\big[(\eta_{core}-\eta_{shell})R_c^3\Phi(qR_c) + (\eta_{shell}-\eta_{solv})R_s^3\Phi(qR_s)\big]$,
the chain excess $F_c = N_{mon}V_{mon}(\eta_{coil}-\eta_{solv})$ and $R_d = R_s + dR_g$,

$$
I(q) = A_{cs}^2 + N_{agg}F_c^2P(q) + 2N_{agg}A_{cs}F_c\,\psi(q)\frac{\sin qR_d}{qR_d}
+ N_{agg}(N_{agg}-1)F_c^2\,\psi^2(q)\left(\frac{\sin qR_d}{qR_d}\right)^2 .
$$

For chains with $\langle r^2(n)\rangle = a^2n^{2\nu}$ and $x = q^2a^2N_{mon}^{2\nu}/6$,
$R_g^2 = a^2N_{mon}^{2\nu}/[(2\nu+1)(2\nu+2)]$,

$$
P = 2\int_0^1(1-t)e^{-xt^{2\nu}}\mathrm dt, \qquad
\psi = \int_0^1 e^{-xt^{2\nu}}\mathrm dt = \frac{\gamma\!\left(\frac1{2\nu},x\right)}{2\nu\,x^{1/(2\nu)}}
\quad(\text{mode } 0)
$$

($\psi$ is the amplitude of a chain about its grafted end; for $\nu = 1/2$, $\psi = (1-e^{-x})/x$, Pedersen &
Gerstenberg 1996). Mode 1 uses $\psi = \sqrt P$ as Jscatter.
""",
       Plot(kind="ff", q=(1e-2, 10.0), vary=(2, [0.0, 10.0, 30.0, 100.0])),
       sketch=lambda fig, p: sketches.micelle_brush(fig, p, r=p[1], rg=float(p[5]) * float(p[3]) ** float(p[6])
                                                    / math.sqrt((2 * p[6] + 1) * (2 * p[6] + 2)), d=p[11],
                                                    note="core-shell sphere with grafted chains"),
       notes=[JS_NOTE,
              ("For R_s = R_c, ν = 1/2 and mode 0 identical to `ff_sphere_chains_rw_` (n_agg = N_agg/(4π R_c²), "
              "V_brush = N_mon V_mon)."),
              ("Mode 1 equals Jscatter `sphereCoreShellGaussianCorona` except for the chain volume: Jscatter uses "
              "N_agg·V_mon instead of N_mon·V_mon (a typo; its `sphereGaussianCorona` uses N_mon)."),
              ("Chains do not interact (no excluded volume between chains); for dense coronas use the models with a "
              "corona profile.")],
       refs=[PEDERSEN96, PEDERSEN00, HAMMOUDA16, JSCATTER], kw=["micelle", "block copolymer", "grafted chains", "corona"],
       see=["ff_sphere_chains_rw_", "ff_sphere_chains_saw_", "ff_js_flowerlike_micelle", "ff_js_multishell_sphere"]),
    mk("ff_js_flowerlike_micelle", "Flower-like micelle (sphere with polymer loops)",
       "Micelle of telechelic polymers (both chain ends in the core): a sphere decorated with N_ring polymer loops "
       "whose ends are anchored on the surface.",
       {0: ("sphere radius R", "nm", "[0, ∞)"), 1: ("number N_ring of loops", "–", "[0, ∞)"),
        2: ("monomers N_mon per loop", "–", "[1, ∞)"), 3: ("monomer volume V_mon", "nm³", "[0, ∞)"),
        4: ("monomer segment length a", "nm", "[0, ∞)"), 5: ("Flory exponent ν", "–", "(0, 1)"),
        6: ("SLD η_sphere", "[η]"), 7: ("SLD η_ring of the loop material", "[η]"), 8: ("SLD η_solv", "[η]"),
        9: ("loops anchored at R + d R_g,ring", "–", "[0, ∞)"),
        10: ("0: loop amplitude about its anchor, 1: √P (Jscatter)", "–", "{0, 1}")},
       r"""
As for grafted chains (see `ff_js_core_shell_gaussian_corona`), with the sphere amplitude
$A = \tfrac{4\pi}{3}R^3(\eta_{sphere}-\eta_{solv})\Phi(qR)$, the loop excess
$F = N_{mon}V_{mon}(\eta_{ring}-\eta_{solv})$ and $R_d = R + dR_{g,ring}$:

$$
I(q) = A^2 + N_rF^2P_{ring} + 2N_rAF\psi\frac{\sin qR_d}{qR_d} + N_r(N_r-1)F^2\psi^2\left(\frac{\sin qR_d}{qR_d}\right)^2.
$$

A loop of $N$ monomers with $\langle r^2\rangle = a^2[Nt(1-t)]^{2\nu}$ between points a contour fraction $t$ apart has

$$
P_{ring} = \int_0^1 e^{-x[t(1-t)]^{2\nu}}\mathrm dt,\qquad x = \frac{q^2a^2N^{2\nu}}6,\qquad
R_{g,ring}^2 = \frac{a^2N^{2\nu}}2B(2\nu+1,2\nu+1),
$$

and, by the symmetry of the ring, the amplitude about any monomer — the anchor — is the same integral:
$\psi = P_{ring}$ (mode 0). Mode 1 uses $\psi = \sqrt{P_{ring}}$ about the loop centre as Jscatter. For $\nu = 1/2$
$P_{ring}$ is Casassa's ring.
""",
       Plot(kind="ff", q=(1e-2, 10.0), vary=(1, [0.0, 10.0, 30.0, 100.0])),
       sketch=_sk_flower,
       notes=[JS_NOTE,
              ("Mode 1 with ν = 1/2 equals Jscatter `flowerlikeMicelle`. For ν ≠ 1/2 Jscatter's `ringPolymer` uses "
              "Hammouda's 2∫(1-t) exp(-x t^{2ν}(1-t^{2ν})) dt, which is not symmetric in t ↔ 1-t; this model uses "
              "the symmetric form [t(1-t)]^{2ν}.")],
       refs=[PEDERSEN96, PEDERSEN00, CASASSA65, HAMMOUDA16, JSCATTER],
       kw=["flower micelle", "telechelic", "loops", "micelle"],
       see=["ff_js_core_shell_gaussian_corona", "ff_ringpolymerCasassa", "ff_sphere_chains_rw_"]),
    mk("ff_js_weak_polyelectrolyte", "Weak polyelectrolyte solution (Borue–Erukhimovich RPA)",
       "Scattering of a semidilute solution of weakly charged flexible polyelectrolytes with salt: random phase "
       "approximation of Borue & Erukhimovich, showing the polyelectrolyte peak at low salt.",
       {0: ("monomer concentration c_p", "mol/l", "(0, ∞)"), 1: ("monomer length l", "nm", "(0, ∞)"),
        2: ("fraction f of charged monomers", "–", "[-1, 1], ≠ 0"), 3: ("monovalent salt concentration c_s", "mol/l",
                                                                       "[0, ∞)"),
        4: ("additional inverse osmotic compressibility h = v + w² c", "nm³"),
        5: ("relative dielectric constant ε_r", "–", "[1, ∞)"), 6: ("temperature T", "K", "(0, ∞)"),
        7: ("monomer contrast Δη (0: S(q) only)", "nm⁻²"), 8: ("monomer volume V_mon (0: S(q) only)", "nm³", "[0, ∞)")},
       r"""
With the Bjerrum length $l_B = e^2/(4\pi\varepsilon_r\varepsilon_0k_BT)$, the Debye–Hückel screening
$\kappa^2 = 4\pi l_B(2c_s + fc_p)$ and the screening length without salt
$r_0^2 = l/(f\sqrt{48\pi l_Bc_p})$ (concentrations as number densities in nm⁻³), Borue & Erukhimovich (1988, eq. 39)
give the monomer structure factor

$$
S(q) = \frac{1}{4\pi l_Bf^2}\,\frac{q^2+\kappa^2}{1 + r_0^4(q^2+\kappa^2)(q^2 - 12hc_p/l^2)},
\qquad I(q) = (\Delta\eta\,V_{mon})^2S(q).
$$

For $\kappa < 1/r_0$ the peak lies at $(q^{*2}+\kappa^2)^2 = r_0^{-4}$; it disappears for $\kappa > 1/r_0$.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(3, [0.0, 0.001, 0.01, 0.1])),
       sketch=lambda fig, p: sketches.polymer_coil(fig, p, lengths=[70, 70, 70], note="semidilute charged chains"),
       notes=[JS_NOTE, ("q must be in nm⁻¹ (the Bjerrum length is computed in nm); I(q) is in nm⁻¹ for Δη in nm⁻² and "
              "V_mon in nm³ (multiply by 10⁷ for cm⁻¹). Identical to Jscatter `weakPolyelectrolyte`."),
              "The RPA overestimates the peak for strongly charged chains (Muthukumar 2017)."],
       refs=[BORUE88, JOANNY90, MUTHUKUMAR17, JSCATTER], kw=["polyelectrolyte", "RPA", "salt", "Debye-Hückel"],
       see=["ff_ornstein_zernike", "ff_js_polymer_cor_length"]),
]

_MS_MATH = r"""
Nested bodies: shell $i$ (outermost $n$) has the outer size of body $i$ and SLD $\eta_i$; with
$\eta_{n+1} = \eta_{solv}$ the amplitude is

$$
F(\mathbf q) = \sum_{i=1}^n(\eta_i - \eta_{i+1})V_if_i(\mathbf q),
$$

$f_i$ the normalised amplitude of body $i$, and $I(q) = \langle F^2\rangle$ over random orientations
($\mu = \cos$ of the angle between $\mathbf q$ and the axis, Gauss–Legendre).
"""

SHEETS += [
    mk("ff_js_multishell_sphere", "Multi-shell sphere",
       "Sphere of up to six concentric shells of constant scattering length density (core = shell 1).",
       {0: ("number n of shells", "–", "[1, 6]"), **{i: (f"thickness t{i} of shell {i} (t1: core radius)", "nm", "[0, ∞)")
                                                  for i in range(1, 7)},
        **{6 + i: (f"SLD η{i} of shell {i}", "[η]") for i in range(1, 7)}, 13: ("SLD η_solv of the solvent", "[η]")},
       _MS_MATH + r"""
For spheres $R_i = \sum_{j\le i}t_j$, $V_i = \tfrac{4\pi}3R_i^3$, $f_i = \Phi(qR_i)$ (no orientation average needed).
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(8, [0.0, 1.0, 2.0])), sketch=_sk_ms_sphere, profile=_profile_ms_sphere,
       notes=[JS_NOTE, ("n = 1 is `ff_sphere`; identical to Jscatter `multiShellSphere` (which also allows linear SLD "
              "ramps by sub-shells).")],
       refs=[BARTLETT92, JSCATTER], kw=["multishell", "core-shell", "onion"],
       see=["ff_sphere", "ff_js_multishell_ellipsoid", "ff_js_multishell_cylinder"]),
    mk("ff_js_multishell_ellipsoid", "Multi-shell ellipsoid of revolution",
       "Ellipsoid of revolution with up to four shells whose thickness differs along the pole (tp) and the equator (te).",
       {0: ("number n of shells", "–", "[1, 4]"), **{i: (f"polar thickness tp{i} of shell {i}", "nm", "[0, ∞)")
                                                  for i in range(1, 5)},
        **{4 + i: (f"equatorial thickness te{i} of shell {i}", "nm", "[0, ∞)") for i in range(1, 5)},
        **{8 + i: (f"SLD η{i} of shell {i}", "[η]") for i in range(1, 5)}, 13: ("SLD η_solv", "[η]")},
       _MS_MATH + r"""
With $R_{p,i} = \sum_{j\le i}tp_j$, $R_{e,i} = \sum_{j\le i}te_j$: $V_i = \tfrac{4\pi}3R_{e,i}^2R_{p,i}$ and
$f_i = \Phi\big(q\sqrt{R_{e,i}^2(1-\mu^2) + R_{p,i}^2\mu^2}\big)$.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [3.0, 8.0, 15.0])), sketch=_sk_ms_ellipsoid,
       notes=[JS_NOTE, "n = 2 equals `ff_ellipsoidal_shell_0`; identical to Jscatter `multiShellEllipsoid`."],
       refs=[FEIGIN87, KOTLARCHYK83, JSCATTER], kw=["ellipsoid", "multishell", "core-shell"],
       see=["ff_ellipsoidal_shell_0", "ff_js_multishell_sphere"]),
    mk("ff_js_multishell_cylinder", "Multi-shell cylinder with optional spherical caps",
       "Cylinder of length L with up to four radial shells; optionally every shell ends in spherical caps (Kaya & "
       "Souza), from lens-shaped to barbell-like ends.",
       {0: ("number n of shells", "–", "[1, 4]"), 1: ("length L of the flat part", "nm", "[0, ∞)"),
        **{1 + i: (f"radial thickness t{i} of shell {i} (t1: core radius)", "nm", "[0, ∞)") for i in range(1, 5)},
        **{5 + i: (f"SLD η{i} of shell {i}", "[η]") for i in range(1, 5)}, 10: ("SLD η_solv", "[η]"),
        11: ("0: flat ends, 1: spherical caps", "–", "{0, 1}"),
        12: ("cap centres lie h beyond the flat ends (h < 0: lens, h > 0: barbell)", "nm")},
       _MS_MATH + r"""
Body $i$ has radius $r_i = \sum_{j\le i}t_j$ and length $L$:
$V_if_i = \pi r_i^2L\,\Lambda(qr_i\sqrt{1-\mu^2})\,\frac{\sin(q\mu L/2)}{q\mu L/2}$, $\Lambda(x) = 2J_1(x)/x$. The caps
are spheres of radius $R_i = \sqrt{r_i^2+h^2}$ centred at $\pm(L/2 + h)$ (Kaya & Souza 2004):

$$
A_{caps} = 4\pi R_i^3\int_{-h/R_i}^1\cos\!\big[q\mu(R_it + h + L/2)\big](1-t^2)\,
\frac{J_1\!\big(qR_i\sqrt{1-\mu^2}\sqrt{1-t^2}\big)}{qR_i\sqrt{1-\mu^2}\sqrt{1-t^2}}\,\mathrm dt ,
$$

one cap has the volume $\pi(R_i+h)^2(2R_i-h)/3$.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(12, [-2.0, 0.0, 3.0]), params={11: 1.0}), sketch=_sk_ms_cylinder,
       notes=[JS_NOTE,
              ("n = 1 equals `ff_cylinder` (flat) and `ff_capped_cylinder` with σ = 0 (caps, any h); n = 2 with flat "
              "ends equals `ff_cylshell1`."),
              ("Equals Jscatter `multiShellCylinder` for flat ends and h = 0 (Jscatter's orientation weights are "
              "interpolated: ~3·10⁻⁵). For h ≠ 0 Jscatter uses the cylinder radius r instead of the cap radius R in "
              "the cap integrand, so its caps have the wrong volume (I(0) 29 % low for r = 3, h = 2).")],
       refs=[KAYA04, JSCATTER], kw=["cylinder", "multishell", "capped cylinder", "spherocylinder"],
       see=["ff_cylinder", "ff_capped_cylinder", "ff_cylshell1", "ff_js_multishell_disc"]),
    mk("ff_js_multishell_disc", "Multi-shell disc",
       "Disc whose up to four shells enclose it on all sides: radial thicknesses r_i and axial thicknesses t_i on "
       "both faces.",
       {0: ("number n of shells", "–", "[1, 4]"), **{i: (f"radial thickness r{i} of shell {i} (r1: core radius)", "nm",
                                                         "[0, ∞)") for i in range(1, 5)},
        **{4 + i: (f"axial thickness t{i} of shell {i} on each face (t1: half the core thickness)", "nm", "[0, ∞)")
           for i in range(1, 5)},
        **{8 + i: (f"SLD η{i} of shell {i}", "[η]") for i in range(1, 5)}, 13: ("SLD η_solv", "[η]")},
       _MS_MATH + r"""
Body $i$ is a cylinder of radius $R_i = \sum_{j\le i}r_j$ and thickness $D_i = 2\sum_{j\le i}t_j$:
$V_if_i = \pi R_i^2D_i\Lambda(qR_i\sqrt{1-\mu^2})\frac{\sin(q\mu D_i/2)}{q\mu D_i/2}$.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [5.0, 10.0, 20.0])), sketch=_sk_ms_disc,
       notes=[JS_NOTE, "n = 1 is `ff_cylinder` with L = 2 t1; identical to Jscatter `multiShellDisc`."],
       refs=[MORAIS17, JSCATTER], kw=["disc", "bicelle", "nanodisc", "multishell"],
       see=["ff_cylinder", "ff_js_multishell_bicelle", "ff_js_multishell_cylinder"]),
    mk("ff_js_multishell_bicelle", "Multi-shell bicelle (disc with superellipse rim)",
       "Bicelle or nanodisc: a flat disc of radius R built from layers along its axis (e.g. tails and heads of a "
       "bilayer) and a rim of up to four layers whose cross section is a superellipse (round to rectangular).",
       {0: ("number n of layers", "–", "[1, 4]"), 1: ("radius R of the flat disc (inner radius of the rim)", "nm",
                                                      "[0, ∞)"),
        **{1 + i: (f"axial thickness t{i} of layer {i} on each face (t1: half the core)", "nm", "[0, ∞)")
           for i in range(1, 5)},
        **{5 + i: (f"rim thickness r{i} of layer {i} at the equator", "nm", "[0, ∞)") for i in range(1, 5)},
        10: ("superellipse exponent p of the rim (1: round, ≫1: rectangular)", "–", "(0, ∞)"),
        **{10 + i: (f"SLD η{i} of disc layer {i}", "[η]") for i in range(1, 5)},
        **{14 + i: (f"SLD ηr{i} of rim layer {i}", "[η]") for i in range(1, 5)}, 19: ("SLD η_solv", "[η]")},
       _MS_MATH + r"""
The flat part: cylinders of radius $R$ and thickness $D_i = 2\sum_{j\le i}t_j$ with contrasts $\eta_i - \eta_{i+1}$.
The rim of layer $i$ occupies, for $|z| < D_i/2$, the annulus $R < \rho < R + r_i^{\rm cum}\,[1 - (2|z|/D_i)^{2p}]^{1/(2p)}$
($r_i^{\rm cum} = \sum_{j\le i}r_j$), contrast $\eta r_i - \eta r_{i+1}$:

$$
A_{rim,i} = 2\int_0^{D_i/2}\cos(q\mu z)\,\frac{2\pi}{k}\big[\rho_{out}(z)J_1(k\rho_{out}(z)) - RJ_1(kR)\big]\,
\mathrm dz,\qquad k = q\sqrt{1-\mu^2}
$$

(tanh-sinh quadrature in $z$, which resolves the infinite slope of the rim at $z = D_i/2$). The rim volume is
$2\pi(D_i/2)\big[2Rr\,I(\tfrac1{2p}) + r^2I(\tfrac1p)\big]$, $I(m) = \Gamma(1+m)\Gamma(1+\tfrac1{2p})/\Gamma(1+m+\tfrac1{2p})$.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(10, [0.7, 1.0, 3.0])), sketch=_sk_bicelle,
       notes=[JS_NOTE,
              ("Equals Jscatter `multiShellBicelle` with dR = 0 (Jscatter's default smears R by 1 %). Jscatter "
              "integrates the rim with 17 fixed Gauss points over the thickest layer: deviations of 0.3 % (p = 1) to "
              "2 % (p = 2.5) for two rim layers and 1.6 % at q = 2 nm⁻¹ for one; this port is converged (checked "
              "against the analytic rim volume).")],
       refs=[MORAIS17, KAYA04, JSCATTER], kw=["bicelle", "nanodisc", "disc", "rim", "superellipse"],
       see=["ff_js_multishell_disc", "ff_cylinder"]),
    mk("ff_js_multilayer", "Multilayer profile (boxes and Gaussians)",
       "Planar cross section of a layered object (lipid bilayer, lamella, coating): |F(q)|² of a one-dimensional "
       "profile of up to four box layers and three Gaussian layers, with optional thickness fluctuations of the "
       "central layer.",
       {0: ("number of box layers", "–", "[0, 4]"), **{i: (f"thickness d{i} of box {i}", "nm", "[0, ∞)") for i in range(1, 5)},
        **{4 + i: (f"SLD η{i} of box {i}", "[η]") for i in range(1, 5)}, 9: ("number of Gaussian layers", "–", "[0, 3]"),
        **{9 + i: (f"centre z{i} of Gaussian {i}", "nm") for i in range(1, 4)},
        **{12 + i: (f"width s{i} of Gaussian {i}", "nm", "[0, ∞)") for i in range(1, 4)},
        **{15 + i: (f"SLD ηg{i} of Gaussian {i} (area ηg s)", "[η]") for i in range(1, 4)},
        19: ("Gaussian fluctuation (σ) of the central layer thickness", "nm", "[0, ∞)"), 20: ("SLD η_solv", "[η]"),
        21: ("1: box layers centred around z = 0", "–", "{0, 1}")},
       r"""
A box of thickness $d_i$ centred at $a_i$ and a Gaussian
$\rho(z) = \frac{\eta g_i}{\sqrt{2\pi}}e^{-(z-z_i)^2/(2s_i^2)}$ have the amplitudes

$$
F_{box} = (\eta_i - \eta_{solv})\,d_i\,\frac{\sin(qd_i/2)}{qd_i/2}e^{iqa_i},\qquad
F_{gauss} = (\eta g_i - \eta_{solv})\,s_i\,e^{-q^2s_i^2/2}e^{iqz_i},
$$

$I(q) = |\sum F|^2$ (units $[\eta]^2$nm²; no Lorentz factor — multiply by $2\pi A/q^2$ for randomly oriented sheets of
area $A$). With $\sigma_d > 0$ the thickness of the central layer fluctuates by $\delta\sim N(0,\sigma_d)$: every edge
and centre beyond the middle moves by $+\delta/2$, the others by $-\delta/2$; $I$ is averaged by Gauss–Hermite
quadrature. The returned amplitude is $\mathrm{Re}\,F$.
""",
       Plot(kind="ff", q=(1e-2, 10.0), vary=(19, [0.0, 0.3, 0.6])), profile=_profile_multilayer,
       notes=[JS_NOTE,
              ("Identical to Jscatter `multilayer` for ds = 0. With ds > 0 Jscatter averages over 23 points within "
              "±2σ and moves the centre of the central layer by -δ/2 together with its left edge (its centre is not "
              "beyond the middle), which breaks the symmetry of a symmetric profile; here the central layer stays "
              "centred (deviations up to 25 % near minima).")],
       refs=[NALLET93, PABST00, JSCATTER], kw=["bilayer", "lamella", "profile", "planar", "membrane"],
       see=["ff_pcs_layeredcentrosymmetricxs", "ff_js_multishell_disc"]),
]

_DEC_MATH = r"""
The decorations sit at $N$ independent, uniformly distributed positions (overlaps between decorations neglected).
Averaging over positions and orientations,

$$
I(q) = A_{cs}^2 + 2NA_{cs}\langle a\rangle + N\langle|a|^2\rangle + N(N-1)\langle a\rangle^2 ,
$$

$A_{cs}$ the amplitude of the core-shell sphere (radii $R_1 = R_{core} < R_2 < \dots < R_{out}$). The excess density
$\Delta\rho$ of one decoration (its SLD minus that of the region it occupies) is axially symmetric about the radius
through it:

* $\langle a\rangle = \int 4\pi r^2\frac{\sin qr}{qr}w(r)\Delta\rho(r)\,\mathrm dr$, with $w(r)$ the fraction of the
  sphere of radius $r$ covered by the decoration (its amplitude spherically averaged about the particle centre);
* $\langle|a|^2\rangle = \int_0^1|A(q,\mu)|^2\mathrm d\mu$ from slices perpendicular to the axis: at height $z$ the
  decoration is a set of annuli between the crossings $\sqrt{R_j^2-z^2}$ of the shell boundaries, each with its own
  $\Delta\rho_j$,
  $A = \int\mathrm dz\,e^{iq\mu z}\sum_j\Delta\rho_j\frac{2\pi}{k}\big[\rho J_1(k\rho)\big]_{\rho_j}^{\rho_{j+1}}$,
  $k = q\sqrt{1-\mu^2}$.
"""

SHEETS += [
    mk("ff_js_drop_decorated_core_shell", "Core-shell sphere decorated with drops",
       "Liposome or core-shell particle with adsorbed nanoparticles: up to three shells around a core and N_drop "
       "spheres whose centres lie at R_out + H_drop; drops may dip into the shells.",
       {0: ("core radius R_core", "nm", "[0, ∞)"), 1: ("number n_sh of shells", "–", "[0, 3]"),
        2: ("thickness t1 of shell 1", "nm", "[0, ∞)"), 3: ("thickness t2 of shell 2", "nm", "[0, ∞)"),
        4: ("thickness t3 of shell 3", "nm", "[0, ∞)"), 5: ("SLD η_core", "[η]"), 6: ("SLD η1 of shell 1", "[η]"),
        7: ("SLD η2 of shell 2", "[η]"), 8: ("SLD η3 of shell 3", "[η]"), 9: ("SLD η_solv", "[η]"),
        10: ("drop radius R_drop", "nm", "(0, ∞)"), 11: ("number N_drop of drops", "–", "[0, ∞)"),
        12: ("drop centres at R_out + H_drop", "nm"), 13: ("SLD η_drop of the drops", "[η]"),
        14: ("0: drops replace core/shell where they overlap, 1: only the part outside R_out", "–", "{0, 1}")},
       _DEC_MATH + r"""
For a drop of radius $R_d$ centred at $D = R_{out} + H$: $w(r) = \tfrac12\big[1 - \mathrm{clip}\big(\frac{r^2+D^2-R_d^2}
{2rD}\big)\big]$; $\Delta\rho = \eta_{drop} - \eta(r)$ (cut = 0) or $\eta_{drop}-\eta_{solv}$ outside $R_{out}$ and 0
inside (cut = 1). A drop entirely outside gives $\langle a\rangle = (\eta_{drop}-\eta_{solv})V_d\Phi(qR_d)
\frac{\sin qD}{qD}$, $\langle|a|^2\rangle = [(\eta_{drop}-\eta_{solv})V_d\Phi(qR_d)]^2$.
""",
       Plot(kind="ff", q=(1e-2, 3.0), vary=(11, [0.0, 10.0, 40.0])), sketch=_sk_drop,
       notes=[JS_NOTE,
              ("Jscatter `dropDecoratedCoreShell` builds the drops from hcp grid points but gives every point the "
              "scattering length η·V_cell of a whole hcp unit cell, which holds two points: its drop excess is twice "
              "too large. With the excess doubled the two agree to 0.2 % at low q; at q ≳ 2π/(drop distance) the "
              "Fibonacci or quasi-random placement of Jscatter adds inter-drop structure that this model (independent "
              "positions) does not have."),
              "Size polydispersity of the core (Jscatter's dR) is done in pySASfit by a size distribution."],
       refs=[HOFFMANN14, PEDERSEN, JSCATTER], kw=["decorated", "liposome", "nanoparticles", "golf ball", "raspberry"],
       see=["sq_s_pp_pickering", "ff_js_raft_decorated_core_shell", "ff_js_multishell_sphere"]),
    mk("ff_js_raft_decorated_core_shell", "Core-shell sphere with rafts in the shell",
       "Vesicle with lipid rafts: patches of the shell (columns of radius R_raft along a radius through all shell "
       "layers) whose layers have their own SLD.",
       {0: ("core radius R_core", "nm", "[0, ∞)"), 1: ("number n_sh of shells", "–", "[1, 3]"),
        2: ("thickness t1 of shell 1", "nm", "[0, ∞)"), 3: ("thickness t2 of shell 2", "nm", "[0, ∞)"),
        4: ("thickness t3 of shell 3", "nm", "[0, ∞)"), 5: ("SLD η_core", "[η]"), 6: ("SLD η1 of shell 1", "[η]"),
        7: ("SLD η2 of shell 2", "[η]"), 8: ("SLD η3 of shell 3", "[η]"), 9: ("SLD η_solv", "[η]"),
        10: ("raft radius R_raft", "nm", "(0, ∞)"), 11: ("number N_raft of rafts", "–", "[0, ∞)"),
        12: ("SLD of the raft in shell 1", "[η]"), 13: ("SLD of the raft in shell 2", "[η]"),
        14: ("SLD of the raft in shell 3", "[η]")},
       _DEC_MATH + r"""
A raft is the part of the shell ($R_{core} < r < R_{out}$, one side) within the distance $R_r$ from its axis:
$w(r) = \tfrac12\big[1 - \sqrt{1-(R_r/r)^2}\big]$ ($\tfrac12$ for $r < R_r$), $\Delta\rho = \eta r_j - \eta_j$ in shell
layer $j$.
""",
       Plot(kind="ff", q=(1e-2, 3.0), vary=(11, [0.0, 10.0, 30.0])), sketch=_sk_raft,
       notes=[JS_NOTE,
              ("Jscatter `raftDecoratedCoreShell` has the same doubled excess as dropDecoratedCoreShell (hcp cell "
              "volume for each of its two points); with the raft excess doubled the two agree to 0.3 % at low q.")],
       refs=[CHAKRABORTY20, JSCATTER], kw=["raft", "vesicle", "liposome", "membrane domains"],
       see=["ff_js_drop_decorated_core_shell", "ff_js_multishell_sphere"]),
]

_INH_MATH = r"""
$N_k = V_k/D_{drops}^3$ drops (sphere amplitude $a_k = (\eta_{drop}-\eta_k)V_d\Phi(qR_d)$) at independent uniform
positions in region $k$ (core or shell) whose normalised amplitude — the Fourier transform of the uniform position
density — is $F_k$:

$$
I = \Big\langle\Big|A_{host} + \sum_kN_ka_kF_k\Big|^2 + \sum_kN_ka_k^2\big(1 - F_k^2\big)\Big\rangle_{\rm orient}.
$$

The first term is the particle with the mean density of host and drops, the second the incoherent scattering of the
drops about it.
"""

SHEETS += [
    mk("ff_js_inhomogeneous_sphere", "Inhomogeneous sphere (drops inside a core-shell sphere)",
       "Sphere (optionally with a shell) containing small drops of another SLD at random positions, e.g. "
       "hydrophobic domains in a microgel or polymer aggregate.",
       {0: ("core radius R_core", "nm", "(0, ∞)"), 1: ("shell thickness t_shell", "nm", "[0, ∞)"),
        2: ("drop radius R_drop", "nm", "[0, ∞)"), 3: ("mean drop distance D_drops (one drop per D³)", "nm", "(0, ∞)"),
        4: ("SLD η_core", "[η]"), 5: ("SLD η_shell", "[η]"), 6: ("SLD η_drop", "[η]"), 7: ("SLD η_solv", "[η]"),
        8: ("drops in 0: core, 1: shell, 2: core and shell", "–", "{0, 1, 2}")},
       _INH_MATH + r"""
Core: $F = \Phi(qR_c)$; shell: $F = [R_o^3\Phi(qR_o) - R_c^3\Phi(qR_c)]/(R_o^3-R_c^3)$.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(6, [1.0, 0.5, 0.0])), sketch=_sk_inh_sphere,
       notes=[JS_NOTE,
              ("Jscatter `inhomogeneousSphere` places the drops on a random, quasi-random or fcc lattice: agreement "
              "to 0.3 % at q < 1/R_drop with the random lattice; ordered lattices add their structure near "
              "q ~ 2π/D_drops.")],
       refs=[KOSTYURINA22, JSCATTER], kw=["inhomogeneous", "microgel", "domains", "drops"],
       see=["ff_js_inhomogeneous_cylinder", "ff_js_multishell_sphere"]),
    mk("ff_js_inhomogeneous_cylinder", "Inhomogeneous cylinder (drops inside a cylinder)",
       "Cylinder (optionally with a radial shell and spherical caps) containing small drops at random positions.",
       {0: ("core radius R_core", "nm", "(0, ∞)"), 1: ("radial shell thickness t_shell", "nm", "[0, ∞)"),
        2: ("length L of the flat part", "nm", "[0, ∞)"), 3: ("0: flat ends, 1: spherical caps", "–", "{0, 1}"),
        4: ("cap centres lie h beyond the flat ends", "nm"), 5: ("drop radius R_drop", "nm", "[0, ∞)"),
        6: ("mean drop distance D_drops", "nm", "(0, ∞)"), 7: ("SLD η_core", "[η]"), 8: ("SLD η_shell", "[η]"),
        9: ("SLD η_drop", "[η]"), 10: ("SLD η_solv", "[η]"),
        11: ("drops in 0: core, 1: shell, 2: core and shell", "–", "{0, 1, 2}")},
       _INH_MATH + r"""
$F_k(q,\mu)$ is the normalised amplitude of the core (shell) region of the (capped) cylinder, as in
`ff_js_multishell_cylinder`; the orientation average runs over both terms.
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(9, [1.0, 0.5, 0.0])), sketch=_sk_inh_cyl,
       notes=[JS_NOTE, ("Jscatter `inhomogeneousCylinder` averages nconf grid configurations: agreement to 1.5 % at "
              "q < 1/R_drop (random lattice).")],
       refs=[KOSTYURINA22, KAYA04, JSCATTER], kw=["inhomogeneous", "cylinder", "domains", "drops"],
       see=["ff_js_inhomogeneous_sphere", "ff_js_multishell_cylinder"]),
    mk("ff_js_ellipsoid_filled_cylinder", "Cylinder filled with ellipsoids (Percus–Yevick)",
       "Proteins or particles confined in cylindrical pores: a randomly oriented cylinder containing randomly "
       "oriented ellipsoids at volume fraction φ with hard-sphere correlations.",
       {0: ("cylinder radius R", "nm", "(0, ∞)"), 1: ("cylinder length L", "nm", "(0, ∞)"),
        2: ("ellipsoid semi-axis R_a of revolution", "nm", "(0, ∞)"), 3: ("ellipsoid equatorial semi-axis R_b", "nm",
                                                                          "(0, ∞)"),
        4: ("volume fraction φ of ellipsoids in the cylinder", "–", "[0, 1)"), 5: ("SLD η_cyl", "[η]"),
        6: ("SLD η_ell", "[η]"), 7: ("SLD η_matrix outside the cylinder", "[η]"),
        8: ("hard-sphere radius / volume-equivalent radius f_PY", "–", "(0, ∞)")},
       r"""
$N = \phi V_{cyl}/V_{ell}$ ellipsoids, isotropic amplitude moments $\bar a = (\eta_{ell}-\eta_{cyl})V_{ell}
\langle\Phi\rangle$, $\overline{a^2} = (\eta_{ell}-\eta_{cyl})^2V_{ell}^2\langle\Phi^2\rangle$, normalised cylinder
amplitude $F_c$ ($\langle F_c^2\rangle$ over orientations); decoupling approximation (Kotlarchyk & Chen 1983) with
the Percus–Yevick $S_{PY}(q; R_{PY} = f_{PY}(R_aR_b^2)^{1/3}, \phi_{PY} = f_{PY}^3\phi)$:

$$
I = \big[(\eta_{cyl}-\eta_{matrix})V_{cyl} + N\bar a\big]^2\langle F_c^2\rangle
+ N\big(\overline{a^2} - \bar a^2\langle F_c^2\rangle\big) + N\bar a^2\big(S_{PY}-1\big).
$$
""",
       Plot(kind="ff", q=(1e-2, 5.0), vary=(4, [0.0, 0.1, 0.3])), sketch=_sk_efc,
       notes=[JS_NOTE,
              ("Jscatter `ellipsoidFilledCylinder` treats one cylinder orientation and convolves S_PY with the "
              "cylinder form factor numerically; its cylinder amplitude uses the Bessel function J₀ instead of "
              "sin(x)/x for the length factor. This model is the isotropic decoupling approximation instead.")],
       refs=[SIEFKER18, KOTLARCHYK83, WERTHEIM63, JSCATTER], kw=["confinement", "pores", "proteins", "Percus-Yevick"],
       see=["ff_cylinder", "sq_hard_sphere__py_", "ff_js_inhomogeneous_cylinder"]),
    mk("ff_js_ideal_helix", "Ideal helix of beads",
       "Finite helix of N beads (e.g. the backbone atoms of an α-helix): exact Debye sum over the bead pairs.",
       {0: ("length L along the helix axis", "nm", "(0, ∞)"), 1: ("helix radius R", "nm", "[0, ∞)"),
        2: ("pitch P", "nm", "(0, ∞)"), 3: ("beads n per turn", "–", "(0, ∞)"),
        4: ("bead radius R_bead (0: point scatterers)", "nm", "[0, ∞)"), 5: ("scattering length b per bead", "[b]")},
       r"""
$N = \mathrm{round}(Ln/P)$ beads at $(R\cos j\varphi, R\sin j\varphi, j\Delta h)$, $\varphi = 2\pi/n$,
$\Delta h = P/n$. Beads $d$ apart along the helix are $r_d = \sqrt{(2R\sin\frac{d\varphi}2)^2 + (d\Delta h)^2}$
apart, so (Debye 1915)

$$
I(q) = b^2\Phi^2(qR_{bead})\Big[N + 2\sum_{d=1}^{N-1}(N-d)\frac{\sin qr_d}{qr_d}\Big],\qquad I(0) = (Nb)^2 .
$$

An α-helix: $P = 0.54$ nm, $n = 3.6$, $R \approx 0.23$ nm (Cα).
""",
       Plot(kind="ff", q=(1e-1, 30.0), vary=(1, [0.1, 0.3, 0.6])), sketch=_sk_helix,
       notes=[JS_NOTE,
              ("Jscatter `idealHelix` (point beads) averages the orientation numerically (relative error ~10⁻³) and "
              "normalises by its value at the first q of the call, not at q = 0."),
              ("`ff_beads_helix` is the continuous version (infinitely long helix of smeared beads); both agree for "
              "q below the first helix layer line when the helix is long.")],
       refs=[PAULING51, SPAAR04, DEBYE15, JSCATTER], kw=["helix", "alpha helix", "beads", "Debye sum"],
       see=["ff_beads_helix", "ff_js_polygon_beads"]),
    mk("ff_js_polygon_beads", "Regular polygon of beads",
       "Regular N-gon of side L with n beads per side (ring-like aggregates, cyclic proteins): exact Debye sum.",
       {0: ("side length L", "nm", "(0, ∞)"), 1: ("beads n per side", "–", "[1, ∞)"),
        2: ("number N of sides", "–", "[3, ∞)"), 3: ("bead radius R_bead (0: point scatterers)", "nm", "[0, ∞)"),
        4: ("scattering length b per bead", "[b]")},
       r"""
$Nn$ beads at spacing $L/n$ along the perimeter (every corner carries one bead):

$$
I(q) = b^2\Phi^2(qR_{bead})\sum_{i,j}\frac{\sin qr_{ij}}{qr_{ij}},\qquad I(0) = (Nnb)^2 .
$$
""",
       Plot(kind="ff", q=(1e-2, 20.0), vary=(2, [3.0, 6.0, 12.0])), sketch=_sk_polygon,
       notes=[JS_NOTE, ("Jscatter `polygonPoints` repeats the first bead at the end (N n + 1 points; 2–3 % difference at "
              "the first minimum for N n ≈ 30); its `polygon` ignores the argument R.")],
       refs=[DEBYE15, JSCATTER], kw=["polygon", "ring", "beads", "Debye sum"],
       see=["ff_js_ideal_helix", "ff_js_ring_orz"]),
]

for _s in SHEETS:
    _s.family = "Jscatter models"
