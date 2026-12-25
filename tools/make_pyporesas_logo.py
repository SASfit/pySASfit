"""Logo files of pyPOREsas in the format of the pySASfit logo bundle.

    python make_pyporesas_logo.py <Space Grotesk 400 .woff/.ttf> <700 .woff/.ttf> <output folder> [<output folder> ...]

Writes  menu-icons/pyPOREsas/pyPOREsas-menu.{svg,ico}, icons/pyPOREsas/pyPOREsas-icon{,-small}.svg + pyPOREsas.ico,
logos/pyPOREsas/svg/pyPOREsas-{light,dark,mono-black,mono-white}.svg  (output folders: pysasfit/resources and
docs/pySASfit-logo-bundle).  Needs fontTools; the .ico files need playwright (Chromium) and Pillow.

Glyph: a white piece of solid with channels that reach its edge (open pores) and one enclosed gold pore (closed).
The wordmark is outlined from Space Grotesk (SIL Open Font License) exactly as the other logos: size 120, letter
spacing -0.023 em, baseline 142, core bold (checked: reproduces the outlines of pySCAtter, pySEBpolymers and pySASred).
"""
import os
import sys

NAME, PARTS = "pyPOREsas", ("py", "PORE", "sas")
TOOL, TOOL_DARK = "#7B2041", "#C08298"       # wine red: tile colour, core of the wordmark on dark backgrounds
GREY, GREY_DARK = "#5E7388", "#9FB6CC"
GOLD, AMBER, LIGHT_BLUE, NAVY = "#FFC857", "#FFB547", "#7FD3E8", "#0E2740"
SIZE, TRACK, BASE = 0.12, -23, 142.0

CHANNELS = ("M40 12 C41 32 54 34 52 52 C50 70 28 66 12 70", "M52 54 C62 64 60 80 76 84 C88 87 98 81 108 82",)
BLOCK = '<rect x="17" y="17" width="86" height="86" rx="15" {}/>'
CLOSED = (80, 44)


def wordmark(f400, f700, parts=PARTS, x0=None):
    """[d of py, core, suffix], right end; x0: left edge of the first outline (as in the other logos)."""
    from fontTools.pens.boundsPen import BoundsPen
    from fontTools.pens.svgPathPen import SVGPathPen
    from fontTools.pens.transformPen import TransformPen
    from fontTools.ttLib import TTFont

    fonts = [TTFont(f400), TTFont(f700), TTFont(f400)]
    k = 1000 / fonts[0]["head"].unitsPerEm * SIZE
    x, out, right = 0.0, [], 0.0
    start = None
    for font, text in zip(fonts, parts):
        gs, cmap, pen = font.getGlyphSet(), font.getBestCmap(), None
        pen = SVGPathPen(gs, ntos=lambda v: f"{v:.2f}".rstrip("0").rstrip("."))
        for ch in text:
            g = gs[cmap[ord(ch)]]
            bp = BoundsPen(gs)
            g.draw(bp)
            if start is None:
                start = (x0 or 0.0) - bp.bounds[0] * k
                x = start
            g.draw(TransformPen(pen, (k, 0, 0, -k, x, BASE)))
            right = x + bp.bounds[2] * k
            x += (g.width + TRACK * font["head"].unitsPerEm / 1000) * k
        out.append(pen.getCommands())
    return out, right


def glyph(tile, solid="#FFFFFF", pore=GOLD):
    ch = "".join(f'<path d="{d}" fill="none" stroke="{tile}" stroke-width="13" stroke-linecap="round" '
                 'stroke-linejoin="round"/>' for d in CHANNELS)
    return (BLOCK.format(f'fill="{solid}"') + ch
            + f'<circle cx="{CLOSED[0]}" cy="{CLOSED[1]}" r="13" fill="{pore}" stroke="{tile}" stroke-width="6"/>')


def menu_inner(tile=TOOL):
    return f'<rect width="120" height="120" rx="26" fill="{tile}"/>' + glyph(tile)


def tile_inner(small=False):
    """Navy tile: light-blue solid with outlined channels, amber closed pore."""
    w, c = (3.4, 13) if small else (2.4, 13)
    ch = "".join(f'<path d="{d}" fill="none" stroke="{LIGHT_BLUE}" stroke-width="{c + 2 * w}" stroke-linecap="round"/>'
                 for d in CHANNELS)
    ch += "".join(f'<path d="{d}" fill="none" stroke="{NAVY}" stroke-width="{c}" stroke-linecap="round"/>' for d in CHANNELS)
    clip = '<clipPath id="porBlock"><rect x="17" y="17" width="86" height="86" rx="15"/></clipPath>'
    return (f'<rect width="120" height="120" rx="28" fill="{NAVY}"/>{clip}'
            + BLOCK.format(f'fill="{LIGHT_BLUE}" fill-opacity=".30" stroke="{LIGHT_BLUE}" stroke-width="{w}"')
            + f'<g clip-path="url(#porBlock)">{ch}</g>'
            + f'<circle cx="{CLOSED[0]}" cy="{CLOSED[1]}" r="{12 if small else 11}" fill="{AMBER}"/>')


def svg120(inner):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 120 120" width="120" height="120">'
            f'<title>{NAME}</title>{inner}</svg>')


def logo(paths, width, variant):
    py, core, suf, inner = {
        "light": (GREY, TOOL, GREY, menu_inner()), "dark": (GREY_DARK, TOOL_DARK, GREY_DARK, menu_inner()),
        "mono-black": ("#000000",) * 3 + (None,), "mono-white": ("#FFFFFF",) * 3 + (None,)}[variant]
    if inner is None:                              # one colour: tile with the glyph cut out
        m = '<mask id="porMono"><rect width="120" height="120" fill="#fff"/>' + glyph("#fff", "#000", "#fff") + "</mask>"
        # channels and closed pore keep the tile colour, the solid is cut out
        inner = m + f'<rect width="120" height="120" rx="26" fill="{py}" mask="url(#porMono)"/>'
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="-10 -10 {width:.0f} 220"><title>{NAME}</title>'
            f'<g transform="scale(1.66667)">{inner}</g><path d="{paths[0]}" fill="{py}"/>'
            f'<path d="{paths[1]}" fill="{core}"/><path d="{paths[2]}" fill="{suf}"/></svg>')


def ico(svg, path, sizes=(16, 24, 32, 48, 64, 128, 256)):
    import io

    from PIL import Image
    from playwright.sync_api import sync_playwright

    imgs = []
    with sync_playwright() as pw:
        br = pw.chromium.launch(**({"executable_path": os.environ["CHROME"]} if os.environ.get("CHROME") else {}))
        pg = br.new_page()
        for n in sizes:
            pg.set_viewport_size({"width": n, "height": n})
            pg.set_content('<html><body style="margin:0;background:transparent">' + svg.replace(
                "<svg ", f'<svg style="width:{n}px;height:{n}px;display:block" ', 1) + "</body></html>")
            imgs.append(Image.open(io.BytesIO(pg.screenshot(omit_background=True))).convert("RGBA"))
        br.close()
    imgs[-1].save(path, format="ICO", sizes=[(n, n) for n in sizes], append_images=imgs[:-1])


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def main(f400, f700, *outs):
    paths, right = wordmark(f400, f700, x0=X0)
    width = right + MARGIN + 10
    for out in outs:
        write(f"{out}/menu-icons/{NAME}/{NAME}-menu.svg", svg120(menu_inner()))
        write(f"{out}/icons/{NAME}/{NAME}-icon.svg", svg120(tile_inner()))
        write(f"{out}/icons/{NAME}/{NAME}-icon-small.svg", svg120(tile_inner(True)))
        for v in ("light", "dark", "mono-black", "mono-white"):
            write(f"{out}/logos/{NAME}/svg/{NAME}-{v}.svg", logo(paths, width, v))
        ico(svg120(menu_inner()), f"{out}/menu-icons/{NAME}/{NAME}-menu.ico")
        ico(svg120(tile_inner()), f"{out}/icons/{NAME}/{NAME}.ico")


X0, MARGIN = 249.96, 20.0       # left edge of the wordmark and right margin, as in the pySCAtter logo


if __name__ == "__main__":
    main(*sys.argv[1:])
