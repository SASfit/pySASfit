"""Logo files of pyCADsas in the format of the pySASfit logo bundle.

    python make_pycadsas_logo.py <pysasfit/resources>  <output folder>

Writes  menu-icons/pyCADsas/pyCADsas-menu.{svg,ico}, icons/pyCADsas/pyCADsas-icon{,-small}.svg + pyCADsas.ico,
logos/pyCADsas/svg/pyCADsas-{light,dark}.svg.  The wordmark is built from the outlined glyphs of the existing logos
(p, y, s, a: pyATsas; C, A: pySCAtter; D: pyDENsity), so that type, weight and size are exactly those of the suite.
"""
import math, os, re, sys

TOOL = "#3A3F47"          # graphite: the tile colour of pyCADsas (no other tool is grey)
TOOL_DARK = "#B8BEC8"     # core of the wordmark on dark backgrounds
GREY, GREY_DARK = "#5E7388", "#9FB6CC"
AMBER, AMBER_ICON, LIGHT_BLUE, NAVY = "#FFC857", "#FFB547", "#7FD3E8", "#0E2740"


# ---------------------------------------------------------------- tiny SVG path tools (absolute M L H V Q C Z)
def tokens(d):
    return [(m.group(1), None) if m.group(1) else (None, float(m.group(2)))
            for m in re.finditer(r"([MLHVQCZ])|(-?\d+\.?\d*(?:e-?\d+)?)", d)]


def subpaths(d):
    """[[(cmd, [numbers]), ...], ...] one list per subpath."""
    out, cur, cmd, nums = [], None, None, []
    def flush():
        nonlocal cmd, nums
        if cmd is not None and cur is not None:
            cur.append((cmd, nums))
        cmd, nums = None, []
    for c, n in tokens(d):
        if c is not None:
            flush()
            if c == "M":
                cur = []
                out.append(cur)
            cmd = c
        else:
            nums.append(n)
    flush()
    return out


NARGS = {"M": 2, "L": 2, "H": 1, "V": 1, "Q": 4, "C": 6, "Z": 0}


def points(sp):
    """Sampled outline points of one subpath (for bounding boxes)."""
    pts, x, y = [], 0.0, 0.0
    for cmd, nums in sp:
        k = NARGS[cmd]
        for i in range(0, max(len(nums), 1), max(k, 1)):
            a = nums[i:i + k]
            if cmd in "ML":
                nx, ny = a
                pts.append((nx, ny)); x, y = nx, ny
            elif cmd == "H":
                x = a[0]; pts.append((x, y))
            elif cmd == "V":
                y = a[0]; pts.append((x, y))
            elif cmd == "Q":
                cx, cy, nx, ny = a
                for t in (i / 12 for i in range(1, 13)):
                    pts.append(((1 - t) ** 2 * x + 2 * (1 - t) * t * cx + t * t * nx,
                                (1 - t) ** 2 * y + 2 * (1 - t) * t * cy + t * t * ny))
                x, y = nx, ny
            elif cmd == "C":
                c1x, c1y, c2x, c2y, nx, ny = a
                for t in (i / 12 for i in range(1, 13)):
                    u = 1 - t
                    pts.append((u ** 3 * x + 3 * u * u * t * c1x + 3 * u * t * t * c2x + t ** 3 * nx,
                                u ** 3 * y + 3 * u * u * t * c1y + 3 * u * t * t * c2y + t ** 3 * ny))
                x, y = nx, ny
    return pts


def bbox(sps):
    p = [q for sp in sps for q in points(sp)]
    xs, ys = [a for a, _ in p], [b for _, b in p]
    return min(xs), min(ys), max(xs), max(ys)


def shift(sps, dx):
    """d string of the subpaths translated by dx (absolute commands)."""
    out = []
    for sp in sps:
        for cmd, nums in sp:
            if cmd in "MLQC":
                nums = [v + dx if i % 2 == 0 else v for i, v in enumerate(nums)]
            elif cmd == "H":
                nums = [v + dx for v in nums]
            out.append(cmd + " ".join(f"{v:.2f}" for v in nums))
    return "".join(out)


def glyphs(d):
    """Group the subpaths of a text path into glyphs (a hole lies inside the bounding box of its outer contour)."""
    gl = []
    for sp in subpaths(d):
        b = bbox([sp])
        if gl:
            gb = bbox(gl[-1])
            if b[0] >= gb[0] - 0.01 and b[2] <= gb[2] + 0.01 and b[1] >= gb[1] - 0.01 and b[3] <= gb[3] + 0.01:
                gl[-1].append(sp)
                continue
        gl.append([sp])
    return gl


def text_paths(res, tool):
    s = open(os.path.join(res, "logos", tool, "svg", f"{tool}-light.svg"), encoding="utf-8").read()
    ps = [re.search(r'\bd="([^"]+)"', m.group(1)).group(1) for m in re.finditer(r"<path\b([^>]*)/>", s)]
    vb = [float(v) for v in re.search(r'viewBox="([^"]+)"', s).group(1).split()]
    return [glyphs(d) for d in ps[-3:]], vb           # py, core, suffix


def build_wordmark(res):
    atsas, _ = text_paths(res, "pyATsas")
    scat, vb_s = text_paths(res, "pySCAtter")
    sred, _ = text_paths(res, "pySASred")
    dens, _ = text_paths(res, "pyDENsity")
    stud, _ = text_paths(res, "pySASstudio")
    sld, _ = text_paths(res, "pySLDprofile")
    p, y = atsas[0]
    A_, T_ = atsas[1]
    s1, a_, s2 = atsas[2]
    C_, A2 = scat[1][1], scat[1][2]
    D_ = dens[1][0]
    B = bbox
    gap = lambda g1, g2: B(g2)[0] - B(g1)[2]
    cap = B(A2)[3] - B(A2)[1]                       # cap height
    em = cap / 0.70
    g_py = gap(p, y)
    g_yC = gap(sred[0][1], sred[1][0])              # y -> bold round capital (S)
    g_CA = gap(scat[1][1], scat[1][2])
    g_AD = gap(A_, T_) + gap(sld[1][1], sld[1][2]) - 0.05 * em       # rsb(A) + lsb(D) (stem)
    g_AD = max(g_AD, 0.058 * em)                     # a stem next to a diagonal needs at least ~0.06 em
    g_Ds = 0.5 * (gap(dens[1][2], dens[2][0]) + gap(stud[1][2], stud[2][0]))   # bold -> regular s
    g_sa, g_as = gap(s1, a_), gap(a_, s2)
    if os.environ.get('LOGO_DEBUG'):
        print({k: round(v, 2) for k, v in dict(py=g_py, yC=g_yC, CA=g_CA, AD=g_AD, Ds=g_Ds, sa=g_sa, As=g_as, em=em, cap=cap).items()})
    seq = [("py", p, 0), ("py", y, g_py), ("core", C_, g_yC), ("core", A2, g_CA), ("core", D_, g_AD),
           ("suf", s1, g_Ds), ("suf", a_, g_sa), ("suf", s2, g_as)]
    x = B(p)[0]
    parts = {"py": [], "core": [], "suf": []}
    right = x
    for i, (kind, g, gp) in enumerate(seq):
        left = B(g)[0]
        if i:
            x = right + gp
        parts[kind].append(shift(g, x - left))
        right = x + (B(g)[2] - left)
    # viewBox width: right margin as in the reference logo (pySCAtter)
    ref_right = max(B(g)[2] for g in scat[2])
    width = right + (vb_s[2] + vb_s[0] - ref_right)
    return {k: "".join(v) for k, v in parts.items()}, width - vb_s[0]


# ---------------------------------------------------------------- icons
def cube(cx, cy, R):
    pt = {k: (cx + R * math.cos(math.radians(a)), cy + R * math.sin(math.radians(a)))
          for k, a in dict(top=-90, ur=-30, lr=30, bottom=90, ll=150, ul=210).items()}
    pt["c"] = (cx, cy)
    return pt


def pts(*ps):
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in ps)


def arc(cx, cy, r, a0, a1, color, w, op=1.0):
    p0 = (cx + r * math.cos(math.radians(a0)), cy + r * math.sin(math.radians(a0)))
    p1 = (cx + r * math.cos(math.radians(a1)), cy + r * math.sin(math.radians(a1)))
    o = f' opacity="{op}"' if op != 1.0 else ""
    return (f'<path d="M{p0[0]:.2f} {p0[1]:.2f}A{r} {r} 0 0 1 {p1[0]:.2f} {p1[1]:.2f}" fill="none" stroke="{color}" '
            f'stroke-width="{w}" stroke-linecap="round"{o}/>')


def menu_inner():
    """Menu icon (120x120, tile in the tool colour): bold white cube with an amber scattering ring."""
    c = cube(46, 50, 33)
    return (f'<rect width="120" height="120" rx="26" fill="{TOOL}"/>'
            + arc(46, 50, 50, 6, 84, AMBER, 9)
            + f'<polygon points="{pts(c["ul"], c["c"], c["bottom"], c["ll"])}" fill="#E4E7EB" stroke="{TOOL}" stroke-width="3.2" stroke-linejoin="round"/>'
            + f'<polygon points="{pts(c["c"], c["ur"], c["lr"], c["bottom"])}" fill="#BFC5CD" stroke="{TOOL}" stroke-width="3.2" stroke-linejoin="round"/>'
            + f'<polygon points="{pts(c["top"], c["ur"], c["c"], c["ul"])}" fill="#FFFFFF" stroke="{TOOL}" stroke-width="3.2" stroke-linejoin="round"/>')


def tile_inner(small=False):
    """Navy tile (rx 28): light-blue wire-frame cube, amber bore, thin scattering rings."""
    c = cube(46, 52, 32)
    w = 4.2 if small else 2.4
    ring = 5.0 if small else 2.4
    tx, ty = (c["top"][0] + c["c"][0]) / 2, (c["top"][1] + c["c"][1]) / 2
    rings = arc(46, 52, 50, 8, 82, "#FFFFFF", ring, 0.85)
    if not small:
        rings += arc(46, 52, 59, 12, 78, "#FFFFFF", ring, 0.45)
    return (f'<rect width="120" height="120" rx="28" fill="{NAVY}"/>' + rings
            + f'<polygon points="{pts(c["ul"], c["c"], c["bottom"], c["ll"])}" fill="{LIGHT_BLUE}" fill-opacity=".16" stroke="{LIGHT_BLUE}" stroke-width="{w}" stroke-linejoin="round"/>'
            + f'<polygon points="{pts(c["c"], c["ur"], c["lr"], c["bottom"])}" fill="{LIGHT_BLUE}" fill-opacity=".30" stroke="{LIGHT_BLUE}" stroke-width="{w}" stroke-linejoin="round"/>'
            + f'<polygon points="{pts(c["top"], c["ur"], c["c"], c["ul"])}" fill="{LIGHT_BLUE}" fill-opacity=".08" stroke="{LIGHT_BLUE}" stroke-width="{w}" stroke-linejoin="round"/>'
            + f'<ellipse cx="{tx:.2f}" cy="{ty:.2f}" rx="{10 if not small else 11}" ry="{5.8 if not small else 6.4}" fill="{AMBER_ICON}"/>')


def svg120(inner):
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 120 120" width="120" height="120"><title>pyCADsas</title>{inner}</svg>'


def logo(parts, width, dark):
    py, core, suf = (GREY_DARK, TOOL_DARK, GREY_DARK) if dark else (GREY, TOOL, GREY)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="-10 -10 {width:.0f} 220"><title>pyCADsas</title>'
            f'<g transform="scale(1.66667)">{menu_inner()}</g>'
            f'<path d="{parts["py"]}" fill="{py}"/><path d="{parts["core"]}" fill="{core}"/>'
            f'<path d="{parts["suf"]}" fill="{suf}"/></svg>')


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w", encoding="utf-8").write(text)


def ico(svg_path, ico_path, sizes=(16, 24, 32, 48, 64, 128, 256)):
    from playwright.sync_api import sync_playwright
    from PIL import Image
    import io
    svg = open(svg_path, encoding="utf-8").read()
    imgs = []
    with sync_playwright() as pw:
        br = pw.chromium.launch()
        pg = br.new_page()
        for n in sizes:
            pg.set_viewport_size({"width": n, "height": n})
            pg.set_content('<html><body style="margin:0;background:transparent">'
                           + svg.replace("<svg ", f'<svg style="width:{n}px;height:{n}px;display:block" ', 1) + "</body></html>")
            imgs.append(Image.open(io.BytesIO(pg.screenshot(omit_background=True))).convert("RGBA"))
        br.close()
    imgs[-1].save(ico_path, format="ICO", sizes=[(n, n) for n in sizes], append_images=imgs[:-1])


def main(res, out):
    parts, width = build_wordmark(res)
    write(f"{out}/menu-icons/pyCADsas/pyCADsas-menu.svg", svg120(menu_inner()))
    write(f"{out}/icons/pyCADsas/pyCADsas-icon.svg", svg120(tile_inner()))
    write(f"{out}/icons/pyCADsas/pyCADsas-icon-small.svg", svg120(tile_inner(small=True)))
    write(f"{out}/logos/pyCADsas/svg/pyCADsas-light.svg", logo(parts, width, False))
    write(f"{out}/logos/pyCADsas/svg/pyCADsas-dark.svg", logo(parts, width, True))
    ico(f"{out}/menu-icons/pyCADsas/pyCADsas-menu.svg", f"{out}/menu-icons/pyCADsas/pyCADsas-menu.ico")
    ico(f"{out}/icons/pyCADsas/pyCADsas-icon.svg", f"{out}/icons/pyCADsas/pyCADsas.ico")
    print("written to", out, " wordmark width", round(width))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
