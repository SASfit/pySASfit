"""The SasView model marketplace (https://marketplace.sasview.org): list its models and download them as SasView
plugin models, which pySASstudio then offers as ``ff_sv_plugin_<name>`` (:mod:`.sasmodels_bridge`).

The marketplace has no programming interface; this module reads its web pages:

* ``/models/?page=N`` (and ``/models/<category>/?page=N``): a table with the columns Name (link ``/models/<id>/``),
  Description, Category, Upload Date, Author, Score, Verified;
* ``/models/<id>/``: the model page, with links ``/uploads/<n>`` to the model's files (``.py``, ``.c``, data);
* ``/uploads/<n>``: a "View File" page that shows the file and has a Download button linking to the raw file
  (``/uploads/uploaded_models/<name>``). :func:`download` follows that link; until 2026-12-23 it saved the HTML page
  itself, which SasView and pySASstudio cannot load (:func:`repair_downloads` fixes such files).

::

    from pysasfit.studio import marketplace
    models = marketplace.list_models()                  # all pages
    files = marketplace.download(models[0].id)          # into paths.sasview_download_dir()

Contributed models are not checked by the SasView team unless they are marked as verified; the SasView developers
say they cannot fix contributed models. The download keeps the files as they are.
"""

from __future__ import annotations

import glob
import html
import os
import re
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from html.parser import HTMLParser

__all__ = ["BASE_URL", "CATEGORIES", "MarketModel", "code_from_view_page", "download", "is_html", "list_models",
           "model_files", "parse_list", "parse_model_page", "raw_file_url", "repair_downloads"]  # fmt: skip

BASE_URL = "https://marketplace.sasview.org"
CATEGORIES = ("cylinder", "dls", "ellipsoid", "lamellae", "other", "paracrystal", "parallelepiped",
              "shape-independent", "sphere", "structure-factor")  # fmt: skip
TIMEOUT = 30.0
_MODEL_LINK = re.compile(r"/models/(\d+)/?$")
_UPLOAD_LINK = re.compile(r"/uploads/(\d+)/?$")
# the Download button of a "View File" page: <a href="/uploads/uploaded_models/x.py" ...><span class="glyphicon
# glyphicon-download"></span> Download</a>
_DOWNLOAD_LINK = re.compile(r'<a\s[^>]*href="([^"]+)"[^>]*>\s*<span[^>]*glyphicon-download', re.IGNORECASE)
_CODE_BLOCK = re.compile(r"<pre>\s*<code[^>]*>(.*?)</code>\s*</pre>", re.DOTALL | re.IGNORECASE)


@dataclass
class MarketModel:
    """One entry of the marketplace list."""

    id: int
    name: str
    description: str = ""
    category: str = ""
    date: str = ""
    author: str = ""
    score: str = ""
    verified: bool = False

    @property
    def url(self):
        return f"{BASE_URL}/models/{self.id}/"


@dataclass
class _Cell:
    text: str = ""
    links: list = field(default_factory=list)
    children: int = 0  # elements inside the cell (an icon marks "verified")


class _Tables(HTMLParser):
    """Rows of all tables: each row a list of :class:`_Cell`; plus every link (href, text) of the page."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows, self.links = [], []
        self._row = self._cell = None
        self._a = None

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "tr":
            self._row = []
        elif tag in ("td", "th") and self._row is not None:
            self._cell = _Cell()
            self._row.append(self._cell)
        elif self._cell is not None:
            self._cell.children += 1
        if tag == "a":
            self._a = [a.get("href", ""), ""]
            if self._cell is not None:
                self._cell.links.append(a.get("href", ""))

    def handle_endtag(self, tag):
        if tag == "a" and self._a is not None:
            self.links.append((self._a[0], " ".join(self._a[1].split())))
            self._a = None
        elif tag in ("td", "th"):
            self._cell = None
        elif tag == "tr" and self._row is not None:
            self.rows.append(self._row)
            self._row = self._cell = None

    def handle_data(self, data):
        if self._cell is not None:
            self._cell.text += data
        if self._a is not None:
            self._a[1] += data


def _clean(text):
    return " ".join(text.split())


def parse_list(html):
    """``(models, pages)`` of one list page: the :class:`MarketModel` rows, and the page numbers linked from it
    (``?page=N``). Columns are found by their header (Name, Description, Category, Upload Date, Author, Score, Verified)."""
    p = _Tables()
    p.feed(html)
    header = None
    models = []
    for row in p.rows:
        texts = [_clean(c.text).lower() for c in row]
        if "name" in texts and ("category" in texts or "verified" in texts):
            header = texts
            continue
        mid = None
        for c in row:
            for href in c.links:
                m = _MODEL_LINK.search(urllib.parse.urlparse(href).path)
                if m:
                    mid = int(m.group(1))
                    break
            if mid is not None:
                break
        if mid is None:
            continue
        col = {name: i for i, name in enumerate(header or ["name", "description", "category", "upload date",
                                                           "author", "score", "verified"])}  # fmt: skip

        def cell(key, row=row, col=col):
            i = col.get(key)
            return row[i] if i is not None and i < len(row) else _Cell()

        ver = cell("verified")
        verified = bool(_clean(ver.text)) or ver.children > 0
        if _clean(ver.text).lower() in ("no", "false", "-", "none"):
            verified = False
        models.append(MarketModel(id=mid, name=_clean(cell("name").text), description=_clean(cell("description").text),
                                  category=_clean(cell("category").text), date=_clean(cell("upload date").text),
                                  author=_clean(cell("author").text), score=_clean(cell("score").text),
                                  verified=verified))  # fmt: skip
    pages = {int(m.group(1)) for href, _t in p.links for m in [re.search(r"[?&]page=(\d+)", href)] if m}
    return models, pages


def parse_model_page(html, base=BASE_URL):
    """``(files, verified, text)`` of a model page: ``files`` the ``(file name, absolute URL)`` of its uploads,
    ``verified`` whether it says "Verified by ...", ``text`` the page text (description) without markup."""
    p = _Tables()
    p.feed(html)
    files = []
    for href, text in p.links:
        if _UPLOAD_LINK.search(urllib.parse.urlparse(href).path):
            name = os.path.basename(text.strip()) or f"upload_{_UPLOAD_LINK.search(href).group(1)}"
            url = urllib.parse.urljoin(base + "/", href)
            if (name, url) not in files:
                files.append((name, url))

    class _Text(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.parts, self._skip = [], 0

        def handle_starttag(self, tag, attrs):
            if tag in ("script", "style", "nav", "header", "footer"):
                self._skip += 1
            elif tag in ("p", "br", "div", "h1", "h2", "h3", "h4", "li", "tr", "pre"):
                self.parts.append("\n")

        def handle_endtag(self, tag):
            if tag in ("script", "style", "nav", "header", "footer") and self._skip:
                self._skip -= 1

        def handle_data(self, data):
            if not self._skip:
                self.parts.append(data)

    t = _Text()
    t.feed(html)
    text = re.sub(r"\n\s*\n+", "\n\n", "".join(t.parts)).strip()
    verified = bool(re.search(r"\bverified by\b", text, re.I))
    return files, verified, text


def _get(url, opener=None, timeout=TIMEOUT):
    """The body of ``url`` (bytes). ``opener(url) -> bytes`` replaces the network access (tests)."""
    if opener is not None:
        return opener(url)
    req = urllib.request.Request(url, headers={"User-Agent": "pySASfit-studio (SasView plugin models)"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:  # noqa: S310 -- fixed https host
        return resp.read()


def list_models(category=None, max_pages=50, opener=None, progress=None):
    """All models of the marketplace (or of one ``category`` of :data:`CATEGORIES`), page by page.
    ``progress(page)`` is called before each page. Raises OSError (URLError) without network."""
    if category and category not in CATEGORIES:
        raise ValueError(f"unknown category '{category}' ({', '.join(CATEGORIES)})")
    base = f"{BASE_URL}/models/{category}/" if category else f"{BASE_URL}/models/"
    out, seen = [], set()
    for page in range(1, max_pages + 1):
        if progress is not None:
            progress(page)
        html = _get(base if page == 1 else f"{base}?page={page}", opener).decode("utf-8", "replace")
        models, pages = parse_list(html)
        new = [m for m in models if m.id not in seen]
        seen.update(m.id for m in new)
        out += new
        if page + 1 not in pages or not new:
            break
    return out


def model_files(model_id, opener=None):
    """``(files, verified, text)`` of the model page, see :func:`parse_model_page`."""
    html = _get(f"{BASE_URL}/models/{int(model_id)}/", opener).decode("utf-8", "replace")
    return parse_model_page(html)


def is_html(data):
    """True if ``data`` (bytes or str) is an HTML page rather than a source file."""
    head = data[:512] if isinstance(data, (bytes, bytearray)) else data[:512].encode("utf-8", "replace")
    head = head.lstrip().lower()
    return head.startswith((b"<!doctype html", b"<html"))


def raw_file_url(page, base=BASE_URL):
    """The URL of the raw file on a marketplace "View File" page (its Download button), or None."""
    m = _DOWNLOAD_LINK.search(page)
    return urllib.parse.urljoin(base + "/", html.unescape(m.group(1))) if m else None


def code_from_view_page(page):
    """The file text shown on a marketplace "View File" page (``<pre><code>``, HTML entities decoded), or None.
    Fallback only: the page may not show every character of the file as stored (e.g. escape sequences)."""
    m = _CODE_BLOCK.search(page)
    return html.unescape(m.group(1)) if m else None


def _fetch_source(url, opener=None):
    """The bytes of the source file behind ``url``: the raw file if ``url`` is a "View File" page."""
    data = _get(url, opener)
    if not is_html(data):
        return data
    page = data.decode("utf-8", "replace")
    raw = raw_file_url(page)
    if raw and raw != url:
        data = _get(raw, opener)
        if not is_html(data):
            return data
    code = code_from_view_page(page)
    if code is None:
        raise ValueError(f"{url}: the marketplace returned an HTML page instead of the file")
    return code.encode("utf-8")


def download(model_id, folder=None, opener=None, overwrite=False, kinds=(".py", ".c", ".h")):
    """Download the source files of a marketplace model into ``folder`` (default: the SasView plugin download folder
    :func:`pysasfit.studio.paths.sasview_download_dir`). Files that exist are kept unless ``overwrite`` (an existing
    file that is an HTML page from an earlier download is always replaced). Returns the paths written (existing ones
    included). Raises ValueError if the model has no ``.py`` file."""
    from . import paths

    files, _verified, _text = model_files(model_id, opener)
    files = [(n, u) for n, u in files if os.path.splitext(n)[1].lower() in kinds]
    if not any(n.lower().endswith(".py") for n, _u in files):
        raise ValueError(f"marketplace model {model_id} has no .py file to download")
    folder = folder or paths.sasview_download_dir(create=True)
    os.makedirs(folder, exist_ok=True)
    out = []
    for name, url in files:
        target = os.path.join(folder, os.path.basename(name))
        if overwrite or not os.path.exists(target) or _file_is_html(target):
            data = _fetch_source(url, opener)
            tmp = target + ".part"
            with open(tmp, "wb") as fh:
                fh.write(data)
            os.replace(tmp, target)
        out.append(target)
    return out


def _file_is_html(path):
    try:
        with open(path, "rb") as fh:
            return is_html(fh.read(512))
    except OSError:
        return False


def repair_downloads(folder=None, opener=None, online=True, kinds=(".py", ".c", ".h")):
    """Repair source files that an earlier download saved as marketplace "View File" pages (HTML): with ``online``
    the raw file is fetched through the page's Download link; otherwise, or if that fails, the text shown on the page
    is extracted. ``folder``: default the download folder. Returns ``[(path, how)]`` with how = "downloaded",
    "extracted" or "failed: <reason>"."""
    from . import paths

    folder = folder or paths.sasview_download_dir()
    out = []
    for fn in sorted(glob.glob(os.path.join(folder, "*"))):
        if os.path.splitext(fn)[1].lower() not in kinds or not _file_is_html(fn):
            continue
        with open(fn, encoding="utf-8", errors="replace") as fh:
            page = fh.read()
        data, how = None, ""
        raw = raw_file_url(page)
        if online and raw:
            try:
                got = _get(raw, opener)
                if not is_html(got):
                    data, how = got, "downloaded"
            except Exception as exc:  # noqa: BLE001 -- fall back to the text of the page
                how = f"download failed ({exc}); "
        if data is None:
            code = code_from_view_page(page)
            if code is None:
                out.append((fn, "failed: no file text on the page"))
                continue
            data, how = code.encode("utf-8"), how + "extracted"
        tmp = fn + ".part"
        with open(tmp, "wb") as fh:
            fh.write(data)
        os.replace(tmp, fn)
        out.append((fn, how))
    return out
