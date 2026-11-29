# SPDX-License-Identifier: GPL-3.0-or-later
"""Read D. McCooey's "Visual Polyhedra" pages (https://dmccooey.com/polyhedra/, copyright D. McCooey, all rights
reserved) from a local folder and write the coordinate data used by :mod:`._mccooey` into a cache folder:
``mccooey_index.json`` (id, name, category of every solid) and ``mccooey_data.json.gz`` (constants, vertices and faces
in the notation of the pages). Nothing of the pages is part of this package; see ``_mccooey_fetch.py`` for the
download into the user's own cache.
"""
import collections
import gzip
import hashlib
import html
import json
import os
import re

import numpy as np

SKIP_CATEGORIES = {  # solids that are in the catalogue already (see _catalog.py), or one-sided
    "Platonic Solids", "Kepler-Poinsot Solids", "Archimedean Solids", "Catalan Solids", "Prisms & Antiprisms",
    "Dipyramids & Trapezohedra", "Johnson Solids",
}  # fmt: skip
MAX_VERTICES = 2000  # larger solids (the high order geodesic polyhedra) would take minutes per curve
KEEP_CHIRAL = ("LsnubCube", "RsnubCube", "LsnubDodecahedron", "RsnubDodecahedron", "LpentagonalIcositetrahedron",
               "RpentagonalIcositetrahedron", "LpentagonalHexecontahedron", "RpentagonalHexecontahedron")  # fmt: skip

_VIEW = re.compile(r'<!--((?:(?!-->).)*)-->\s*<DIV name="(?:viewer|miniViewer|miniConvex|convex)">(.*?)</DIV>(.{0,400})', re.S)
_G = lambda body, cls: (re.search(r"class=%s value=\"([^\"]*)\"" % cls, body, re.S) or [None, None])[1]  # noqa: E731


def _numeric(body):
    cons = [float(x) for x in re.split(r"[\s,]+", (_G(body, "Constants") or "").strip()) if x]
    V = []
    for tri in _G(body, "Vertices").split(","):
        ws = tri.split()
        if ws:
            V.append([(-1.0 if w.startswith("-") else 1.0) * (cons[int(w.lstrip("-")[1:])] if w.lstrip("-").startswith("C") else float(w.lstrip("-"))) for w in ws])
    F = [[int(x) for x in f.split("#")[0].split()] for f in _G(body, "Faces").split(",") if f.strip()]
    return np.array(V), F


def orient(F):
    """Consistently oriented faces (BFS over the shared edges), or None if the surface is not orientable / closed."""
    edge = {}
    for i, f in enumerate(F):
        for k in range(len(f)):
            a, b = f[k], f[(k + 1) % len(f)]
            edge.setdefault((min(a, b), max(a, b)), []).append((i, a))
    if any(len(v) != 2 for v in edge.values()):
        return None
    adj = collections.defaultdict(list)
    for (i, a), (j, c) in edge.values():
        adj[i].append((j, a == c))
        adj[j].append((i, a == c))
    flip = [None] * len(F)
    for s in range(len(F)):
        if flip[s] is not None:
            continue
        flip[s], stack = False, [s]
        while stack:
            i = stack.pop()
            for j, same in adj[i]:
                want = flip[i] ^ same
                if flip[j] is None:
                    flip[j] = want
                    stack.append(j)
                elif flip[j] != want:
                    return None
    return [f[::-1] if fl else f for f, fl in zip(F, flip)]


def slug(text):
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def _read_pages(src):
    pages = {}
    for fn in sorted(os.listdir(src)):
        path = os.path.join(src, fn)
        if fn.endswith(".html"):
            with open(path, encoding="utf-8", errors="replace") as fh:
                pages[fn[:-5]] = fh.read()
        elif fn.endswith(".html.gz"):
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                pages[fn[:-8]] = fh.read()
    return pages


def build(src, dst):
    """Read the pages in folder ``src`` (``*.html`` or ``*.html.gz``), write the index and data files into ``dst``;
    returns the number of solids written."""
    os.makedirs(dst, exist_ok=True)
    pages = _read_pages(src)
    title_of = {k: html.unescape(re.search(r"<TITLE>(.*?)</TITLE>", t, re.S).group(1).strip()) for k, t in pages.items() if "<TITLE>" in t}
    out, seen = [], {}
    for key, t in pages.items():
        hdr = re.search(r"<A href=[A-Za-z0-9_]+\.html><B>(.*?)</B></A>", t, re.S) or re.search(r"<TD width=\d+% align=center[^>]*><B>(.*?)</B></TD>", t, re.S)
        pagecat = html.unescape(hdr.group(1)) if hdr else None
        pagecat = re.sub(r"\s*\(Page \d+\)", "", pagecat or "")
        views = list(_VIEW.finditer(t))
        for m in views:
            body = m.group(2)
            if "class=Vertices" not in body:
                continue
            link = re.search(r"href=([A-Za-z0-9_]+)\.html", m.group(3))
            lk = link.group(1) if link else (key if len(views) == 1 else None)
            name = title_of.get(lk) if lk else None
            if not name:
                name = (m.group(1).strip().splitlines() or [""])[0].strip()
            V, F = _numeric(body)
            h = hashlib.md5(json.dumps([np.round(V, 9).tolist(), F]).encode()).hexdigest()
            rec = dict(key=lk or key, name=name, cat=pagecat, cons=[x for x in re.split(r"[\s,]+", _G(body, "Constants") or "") if x], V=_G(body, "Vertices"), F=_G(body, "Faces"), arr=(V, F))
            if h in seen:  # the same solid on several pages: prefer an entry that has a category of its own
                if not seen[h]["cat"] and pagecat:
                    seen[h].update(cat=pagecat)
                continue
            seen[h] = rec
            out.append(rec)
    keep, dropped = [], collections.Counter()
    for r in out:
        cat = r["cat"]
        if cat in SKIP_CATEGORIES and r["key"] not in KEEP_CHIRAL:
            dropped["catalogue"] += 1
            continue
        if not cat:  # individual pages without a category link: the self-dual families, a few others
            cat = r["cat"] = "Self-Dual Polyhedra" if "Self-Dual" in r["name"] else "Other Solids"
        V, F = r.pop("arr")
        if len(V) > MAX_VERTICES:
            dropped["too large"] += 1
            continue
        faces = orient(F)
        if faces is None:
            dropped["one-sided"] += 1
            continue
        # outward orientation: positive signed volume
        c = V.mean(0)
        vol = sum(np.dot(V[f[0]] - c, np.cross(V[f[k]] - c, V[f[k + 1]] - c)) for f in faces for k in range(1, len(f) - 1)) / 6
        if vol < 0:
            r["F"] = ",".join(" ".join(map(str, f[::-1])) for f in faces)
        else:
            r["F"] = ",".join(" ".join(map(str, f)) for f in faces)
        r["V"] = ",".join(" ".join(v.split()) for v in r["V"].replace("\n", " ").split(","))
        keep.append(r)
    used = set()
    for r in keep:
        base = slug(r["name"].replace("&amp;", "and")) or slug(r["key"])
        i, n = base, 2
        while i in used:
            i, n = f"{base}_{n}", n + 1
        used.add(i)
        r["id"] = i
    with gzip.open(os.path.join(dst, "mccooey_data.json.gz"), "wt", encoding="utf-8", compresslevel=9) as fh:
        json.dump({r["id"]: dict(C=r["cons"], V=r["V"], F=r["F"]) for r in keep}, fh, separators=(",", ":"))
    with open(os.path.join(dst, "mccooey_index.json"), "w", encoding="utf-8") as fh:
        json.dump([[r["id"], html.unescape(r["name"]), html.unescape(r["cat"])] for r in keep], fh, ensure_ascii=False)
    build.dropped = dict(dropped)
    return len(keep)
