"""Proteins and nucleic acids from their sequence.

Two residue tables (``volumes=``):

mulch   (default since 2026-12-24) the conventions of MULCh (Whitten, Cai & Trewhella 2008, Contrast module
        v1.1.1): amino-acid volumes of Tsai, Taylor, Chothia & Gerstein (1999), nucleotide volumes of Nadassy
        et al. (2001) / Voss & Gerstein (2005); His neutral and Cys with S-H (otherwise the formulas of
        periodictable); every chain closed with H and OH of 19.46 Å³; a nucleic-acid chain of n nucleotides
        has n - 1 phosphates (5'-OH end, i.e. one PO3 and 30.74 Å³ less). The smaller volumes give lysozyme
        v̄ = 0.723 cm³/g instead of 0.758, closer to measured values, and reproduce MULCh's volumes, formulas
        and SLDs.
nist    the residues of :mod:`periodictable.fasta`, as in the NIST NCNR calculator and SasView:
        amino-acid volumes are the crystal volumes of Jacrot (1976) / Perkins (1988), nucleotide volumes from
        Buckin (1989) / Durchschlag & Zipper (1997). Asp and Glu ionised, Lys and Arg protonated, His
        protonated, Cys without its S-H (as in cystine). A chain is closed with H and OH (no extra volume).
        The default before 2026-12-24.

In the pySLDcalculator window the table of new sequences is chosen under Settings -> Preferences ->
pySLDcalculator, and per sequence in its editor.

Classes of labile hydrogen (:class:`pysasfit.sld.core.Exchange`):

backbone   one amide N-H per residue of a protein, except proline and the first residue (whose N-H
           belongs to the terminal amine); 10 % of them do not exchange by default
side       everything else: side chains, chain ends, all labile H of nucleic acids

Several chains are separated by ``/`` or by new lines; FASTA header lines (``>...``) and everything
after ``*`` are ignored.
"""
from __future__ import annotations

from dataclasses import dataclass

from .core import Material, _is_labile, _pt

__all__ = ["sequence", "residue_table", "clean_sequence", "KINDS", "VOLUME_TABLES", "DEFAULT_VOLUMES"]

KINDS = {"aa": "protein", "dna": "DNA", "rna": "RNA"}

#: residue tables: key -> description
VOLUME_TABLES = {
    "mulch": "MULCh (Tsai et al. 1999; nucleotides Voss & Gerstein 2005)",
    "nist": "NIST / periodictable (Jacrot 1976 crystal volumes)",
}
#: residue table of the library functions (the GUI follows the preference ``sld.bio.volumes``)
DEFAULT_VOLUMES = "mulch"

# MULCh, Table 2 (amino acids, Tsai et al. 1999): residue formula with the exchangeable H written H[1], volume (Å³)
_MULCH_AA = {
    "A": ("alanine", "C3H4H[1]NO", 89.27), "C": ("cysteine", "C3H3H[1]2NOS", 112.84),
    "D": ("aspartic acid", "C4H3H[1]NO3", 114.43), "E": ("glutamic acid", "C5H5H[1]NO3", 138.81),
    "F": ("phenylalanine", "C9H8H[1]NO", 190.84), "G": ("glycine", "C2H2H[1]NO", 63.76),
    "H": ("histidine", "C6H5H[1]2N3O", 157.46), "I": ("isoleucine", "C6H10H[1]NO", 163.01),
    "K": ("lysine", "C6H9H[1]4N2O", 165.08), "L": ("leucine", "C6H10H[1]NO", 163.09),
    "M": ("methionine", "C5H8H[1]NOS", 165.82), "N": ("asparagine", "C4H3H[1]3N2O2", 122.35),
    "P": ("proline", "C5H7NO", 121.29), "Q": ("glutamine", "C5H5H[1]3N2O2", 146.91),
    "R": ("arginine", "C6H7H[1]6N4O", 190.33), "S": ("serine", "C3H3H[1]2NO2", 93.50),
    "T": ("threonine", "C4H5H[1]2NO2", 119.61), "V": ("valine", "C5H8H[1]NO", 138.16),
    "W": ("tryptophan", "C11H8H[1]2N2O", 226.38), "Y": ("tyrosine", "C9H7H[1]2NO2", 194.63),
}
# MULCh, Table 3 (nucleotides = base + sugar-phosphate, Nadassy et al. 2001 / Voss & Gerstein 2005), Å³; the
# formulas are those of periodictable (identical to MULCh's base + backbone)
_MULCH_NA = {
    "dna": {"A": 133.9 + 168.1, "C": 115.6 + 168.1, "G": 146.6 + 168.1, "T": 133.6 + 168.1},
    "rna": {"A": 139.2 + 176.1, "C": 115.0 + 176.1, "G": 145.9 + 176.1, "U": 110.8 + 176.1},
}
_MULCH_END_VOLUME = 19.46      # H + OH closing every chain (MULCh)
_MULCH_PO3_VOLUME = 30.74      # the missing 5'-phosphate of a nucleic-acid chain (MULCh)
# ambiguous codes: averages of these residues
_AMBIGUOUS = {
    "aa": {"B": "DN", "Z": "EQ", "J": "IL", "X": "ACDEFGHIKLMNPQRSTVWY"},
    "dna": {"B": "CGT", "D": "AGT", "H": "ACT", "K": "GT", "M": "AC", "N": "ACGT", "R": "AG", "S": "CG",
            "V": "ACG", "W": "AT", "Y": "CT", "U": "T"},
    "rna": {"B": "CGU", "D": "AGU", "H": "ACU", "K": "GU", "M": "AC", "N": "ACGU", "R": "AG", "S": "CG",
            "V": "ACG", "W": "AU", "Y": "CU", "T": "U"},
}


@dataclass
class _Residue:
    name: str
    labile_formula: object          # periodictable formula, labile H as H[1]
    cell_volume: float


def _check(kind, volumes):
    if kind not in KINDS:
        raise ValueError(f"unknown sequence type {kind!r} (aa, dna, rna)")
    if volumes not in VOLUME_TABLES:
        raise ValueError(f"unknown residue table {volumes!r} ({', '.join(VOLUME_TABLES)})")


def _tables(kind, volumes="nist"):
    """{one-letter code: residue (name, labile_formula, cell_volume)} of a residue table."""
    _check(kind, volumes)
    pt = _pt()
    from periodictable import fasta
    base = {"aa": fasta.AMINO_ACID_CODES, "dna": fasta.DNA_CODES, "rna": fasta.RNA_CODES}[kind]
    if volumes == "nist":
        return base
    if kind == "aa":
        out = {c: _Residue(n, pt.formula(f), v) for c, (n, f, v) in _MULCH_AA.items()}
    else:
        out = {c: _Residue(base[c].name, base[c].labile_formula, v) for c, v in _MULCH_NA[kind].items()}
    for c, members in _AMBIGUOUS[kind].items():
        if c in base and all(m in out for m in members):
            w = 1.0 / len(members)
            atoms = {}
            for m in members:
                for a, n in out[m].labile_formula.atoms.items():
                    atoms[a] = atoms.get(a, 0.0) + n * w
            out[c] = _Residue(base[c].name, pt.formula(atoms), sum(out[m].cell_volume for m in members) * w)
    for c in ("-", "X"):                     # gap and masked position of nucleic acids
        if c in base and c not in out:
            out[c] = base[c]
    return out


def clean_sequence(text):
    """Chains of a sequence text: list of upper-case strings (FASTA headers, blanks, digits removed)."""
    chains = []
    cur = []
    for line in str(text).replace("/", "\n/\n").splitlines():
        line = line.strip()
        if line.startswith(">") or line == "/":
            if cur:
                chains.append("".join(cur))
                cur = []
            continue
        line = line.split("*", 1)[0]
        cur.append("".join(ch for ch in line if ch.isalpha() or ch == "-").upper())
    if cur and "".join(cur):
        chains.append("".join(cur))
    return [c for c in chains if c]


def sequence(text, kind="aa", name=None, deuteration=0.0, volume=None, volumes=DEFAULT_VOLUMES):
    """:class:`Material` of a protein ('aa'), DNA ('dna') or RNA ('rna') sequence (one or more chains).

    ``volume`` (Å^3) replaces the sum of the residue volumes, e.g. from a measured partial specific
    volume: V = v̄ M / N_A. ``volumes``: residue table, 'mulch' (MULCh: Tsai et al. 1999, the default) or
    'nist' (periodictable.fasta); see the module docstring.
    """
    codes = _tables(kind, volumes)
    pt = _pt()
    chains = clean_sequence(text)
    if not chains:
        raise ValueError("empty sequence")
    atoms = {}
    vol = 0.0
    backbone = 0
    for chain in chains:
        for i, c in enumerate(chain):
            try:
                res = codes[c]
            except KeyError:
                raise ValueError(f"unknown {KINDS[kind]} code '{c}'") from None
            for a, n in res.labile_formula.atoms.items():
                atoms[a] = atoms.get(a, 0.0) + n
            vol += res.cell_volume
            if kind == "aa" and i > 0 and c not in "P-" \
                    and any(_is_labile(a) for a in res.labile_formula.atoms):
                backbone += 1
        atoms[pt.H[1]] = atoms.get(pt.H[1], 0.0) + 2          # chain ends: H and OH
        atoms[pt.O] = atoms.get(pt.O, 0.0) + 1
        if volumes == "mulch":
            vol += _MULCH_END_VOLUME
            if kind != "aa" and atoms.get(pt.P, 0.0) >= 1:     # n - 1 phosphates: no 5'-phosphate
                atoms[pt.P] -= 1
                atoms[pt.O] -= 3
                vol -= _MULCH_PO3_VOLUME
    atoms = {a: n for a, n in atoms.items() if n}
    n_lab = sum(n for a, n in atoms.items() if _is_labile(a))
    if vol <= 0 and volume is None:
        raise ValueError("the sequence has no residue with a volume")
    label = name or f"{KINDS[kind]} ({sum(len(c) for c in chains)} residues)"
    return Material(label, atoms, float(volume if volume is not None else vol),
                    {"backbone": float(backbone), "side": float(n_lab - backbone)},
                    float(deuteration), "/".join(chains), kind)


def residue_table(kind="aa", probe=None, exchange=None, volumes=DEFAULT_VOLUMES):
    """Rows of the residue table ``volumes`` ('mulch' or 'nist'): dicts with code, name, formula, volume (Å^3),
    n_labile, the neutron SLD in H2O and in D2O (1e-6 Å^-2, residue inside a chain, all labile H exchanged)
    and the match point."""
    from .core import Exchange, Probe, match_point
    probe = probe or Probe()
    exchange = exchange or Exchange(backbone=1.0, side=1.0)
    out = []
    for code, res in sorted(_tables(kind, volumes).items()):
        if not res.cell_volume or code in "-X":
            continue
        atoms = {a: float(n) for a, n in res.labile_formula.atoms.items()}
        n_lab = sum(n for a, n in atoms.items() if _is_labile(a))
        m = Material(res.name, atoms, res.cell_volume, {"side": n_lab})
        out.append({"code": code, "name": res.name, "formula": str(res.labile_formula),
                    "volume": res.cell_volume, "n_labile": n_lab,
                    "sld_h2o": m.properties(probe, 0.0, exchange).n_sld,
                    "sld_d2o": m.properties(probe, 1.0, exchange).n_sld,
                    "match": match_point(m, probe, exchange)})
    return out
