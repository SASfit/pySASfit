# SPDX-License-Identifier: GPL-3.0-or-later
"""One-time download of D. McCooey's "Visual Polyhedra" pages into the user's own cache folder.

    python -m pysasfit.studio.polyhedra._mccooey_fetch                  # download (about 900 pages) and build
    python -m pysasfit.studio.polyhedra._mccooey_fetch --from-folder D  # build from a copy of the pages in folder D

The pages are (c) David I. McCooey, all rights reserved; they are neither part of nor distributed with this package.
The download is started by the user, honours the site's robots.txt, identifies itself, makes one request at a time with
a pause between requests, stays on dmccooey.com, and keeps each page once (compressed) in the cache folder
(:func:`pysasfit.studio.polyhedra._mccooey.cache_dir`), from which the solids are built. Restart the program to get
the solids in the function menu.
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import urllib.robotparser

from . import _mccooey
from ._mccooey_import import build

__all__ = ["download", "build_cache"]

BASE = "https://dmccooey.com/polyhedra/"
USER_AGENT = "pySASfit-polyhedra/1.0 (scientific software; one-time download into a local cache; on request of the user)"
_HREF = re.compile(r'href\s*=\s*["\']?([A-Za-z0-9_]+)\.html', re.I)


def _default_fetch(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:  # noqa: S310 -- https URL below BASE only
        return r.read()


def download(directory=None, fetch=None, delay=1.0, progress=None, max_pages=2000, base=BASE):
    """Download the index page and the pages linked from it (and from those) into ``directory/pages`` as ``*.html.gz``;
    pages already there are not fetched again. ``fetch(url) -> bytes`` can be replaced (tests); ``delay``: pause in
    seconds between requests; ``progress(done, known, name)`` is called after each page. Raises PermissionError if
    robots.txt forbids the pages. Returns the folder of the pages."""
    fetch = fetch or _default_fetch
    directory = directory or _mccooey.cache_dir()
    pages = os.path.join(directory, "pages")
    os.makedirs(pages, exist_ok=True)
    rp = urllib.robotparser.RobotFileParser()
    try:
        robots = fetch(urllib.parse.urljoin(base, "/robots.txt")).decode("utf-8", "replace")
        rp.parse(robots.splitlines())
    except (urllib.error.HTTPError, OSError, KeyError):
        rp.parse([])  # no robots.txt: nothing is forbidden
    if not rp.can_fetch(USER_AGENT, base + "index.html"):
        raise PermissionError("robots.txt of the site does not allow automatic access to the pages; nothing downloaded")
    queue, seen, done = ["index"], {"index"}, 0
    while queue and done < max_pages:
        name = queue.pop(0)
        path = os.path.join(pages, name + ".html.gz")
        if os.path.isfile(path):
            with gzip.open(path, "rb") as fh:
                data = fh.read()
        else:
            try:
                data = fetch(f"{base}{name}.html")
            except (urllib.error.URLError, OSError, KeyError):
                data = None  # a broken link on the site: skip
            if data is not None:
                with gzip.open(path, "wb", compresslevel=9) as fh:
                    fh.write(data)
            if delay:
                time.sleep(delay)
        done += 1
        if data is not None:
            text = data.decode("utf-8", "replace")
            for nxt in _HREF.findall(text):  # anchors only (not the prev/next buttons): index -> categories -> solids
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        if progress:
            progress(done, len(seen), name)
    return pages


def build_cache(src=None, directory=None):
    """Build the index and data files in the cache folder from the pages in ``src`` (default: the downloaded pages);
    returns the number of solids and re-reads :data:`pysasfit.studio.polyhedra._mccooey.INDEX`."""
    directory = directory or _mccooey.cache_dir()
    n = build(src or os.path.join(directory, "pages"), directory)
    _mccooey.reload(directory)
    return n


def mccooey(action="status", folder=None, directory=None, delay=1.0, out=print):
    """Short command for the McCooey solids (D. McCooey's Visual Polyhedra, (c) D. McCooey; fetched on request only).

    ``mccooey()`` / ``mccooey("status")`` tells what is there; ``mccooey("download")`` downloads the pages (about 15
    minutes) and builds the solids; ``mccooey("build", folder)`` builds them from html files in ``folder`` (e.g. a
    saved copy of the site). The solids are registered when the program starts: restart afterwards. Returns the
    number of solids available."""
    d = directory or _mccooey.cache_dir()
    action = (action or "status").lower()
    if action == "status":
        out(f"McCooey solids: {len(_mccooey.INDEX)} available; cache folder {d}")
        if not _mccooey.INDEX:
            out("  none yet: mccooey('download') fetches the pages (about 15 min) or mccooey('build', folder)")
    elif action in ("download", "build"):
        if action == "download":
            out(f"Downloading D. McCooey's pages (copyright D. McCooey) into {d} ...")
            last = [0.0]

            def prog(done, known, name):
                if time.time() - last[0] > 5 or done == known:
                    last[0] = time.time()
                    out(f"  {done}/{known} {name}")

            download(directory, delay=delay, progress=prog)
            n = build_cache(None, directory)
        else:
            n = build_cache(folder, directory)
        out(f"{n} solids built; restart the program to use them in the menus.")
    else:
        raise ValueError("action must be 'status', 'download' or 'build'")
    return len(_mccooey.INDEX)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--from-folder", help="build from the html files in this folder instead of downloading")
    ap.add_argument("--dir", help="cache folder (default: %s)" % _mccooey.cache_dir())
    ap.add_argument("--delay", type=float, default=1.0, help="seconds between requests (default 1.0)")
    a = ap.parse_args(argv)
    if a.from_folder is None:
        print("Downloading D. McCooey's Visual Polyhedra pages (copyright D. McCooey, all rights reserved) into",
              a.dir or _mccooey.cache_dir(), "- about 15 minutes at one page per second.")
        download(a.dir, delay=a.delay, progress=lambda d, k, n: print(f"\r{d}/{k} {n:40.40}", end="", flush=True))
        print()
    n = build_cache(a.from_folder, a.dir)
    print(n, "solids built; restart the program to use them.")


if __name__ == "__main__":
    main()
