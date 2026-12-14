#!/usr/bin/env python3
"""Molecular formulae: monoisotopic mass, average mass, and why the difference matters.

ChemDraw shows both an "Exact Mass" and a "Molecular Weight" next to every structure,
and people reach for whichever one they remember. They are not interchangeable:

    monoisotopic  the mass using each element's MOST ABUNDANT isotope only.
                  What a high-resolution instrument reports, because it resolves
                  the individual isotope peaks and the first one is this.
    average       the mass weighted over natural isotope abundances. What an
                  unresolved isotope envelope's centre of mass comes to, which is
                  closer to what a quadrupole shows for a large molecule.

They diverge with size: about 0.7 Da apart at 1000 Da, 1.4 at 2000, and 7 at 11 kDa.
So a tolerance that is generous for a small molecule is a systematic error for a
peptide, and which number to compare against depends on the instrument.

Given the formula both are exact, so the tool stops guessing. ChemDraw puts the
formula right beside the mass, which is why asking for it costs the user nothing.
"""
from __future__ import annotations

import re

# (monoisotopic, average) for the elements that turn up in medicinal chemistry.
# Values from the IUPAC 2021 atomic weights and the AME2020 mass evaluation.
ELEMENTS = {
    "H":  (1.0078250319, 1.00794),    "D":  (2.0141017778, 2.014102),
    "He": (4.002602, 4.002602),       "Li": (7.0160045, 6.941),
    "B":  (11.0093055, 10.811),       "C":  (12.0, 12.0107),
    "N":  (14.0030740052, 14.0067),   "O":  (15.9949146221, 15.9994),
    "F":  (18.00093773, 18.9984032),  "Na": (22.98976928, 22.98976928),
    "Mg": (23.9850419, 24.3050),      "Al": (26.98153863, 26.9815386),
    "Si": (27.9769265327, 28.0855),   "P":  (30.97376151, 30.973762),
    "S":  (31.97207069, 32.065),      "Cl": (34.96885271, 35.453),
    "K":  (38.9637069, 39.0983),      "Ca": (39.9625912, 40.078),
    "Fe": (55.9349421, 55.845),       "Co": (58.9332002, 58.933195),
    "Ni": (57.9353479, 58.6934),      "Cu": (62.9296011, 63.546),
    "Zn": (63.9291466, 65.38),        "Se": (79.9165218, 78.96),
    "Br": (78.9183376, 79.904),       "Ru": (101.9043493, 101.07),
    "Pd": (105.903486, 106.42),       "Ag": (106.905097, 107.8682),
    "I":  (126.904473, 126.90447),    "Pt": (194.9647911, 195.084),
    "Au": (196.9665687, 196.966569),
}

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
_GROUP = re.compile(r"\(([^()]*)\)(\d*)")


def parse(text):
    """Formula string to {element: count}. Handles one level of brackets and dots.

    Raises ValueError with a readable message, because this is typed by hand into a
    table cell and the usual mistake is a lower-case element symbol.
    """
    if not text or not str(text).strip():
        return {}
    s = str(text).strip().replace(" ", "")
    # hydrates and salts: "C8H10N4O2.H2O" or "C8H10N4O2·HCl"
    parts = re.split(r"[.·]", s)
    total = {}
    for part in parts:
        if not part:
            continue
        mult = 1
        m = re.match(r"^(\d+)(.*)$", part)      # a leading count applies to the whole part
        if m:
            mult, part = int(m.group(1)), m.group(2)
        # expand (CH2)4 style groups before counting atoms
        while True:
            g = _GROUP.search(part)
            if not g:
                break
            inner, n = g.group(1), int(g.group(2) or 1)
            expanded = "".join(
                f"{el}{(int(ct or 1) * n)}" for el, ct in _TOKEN.findall(inner) if el)
            part = part[:g.start()] + expanded + part[g.end():]
        if not part:
            continue
        seen = "".join(f"{el}{ct}" for el, ct in _TOKEN.findall(part))
        if seen != part:
            raise ValueError(f"could not read '{text}' as a formula - check for a "
                             f"lower-case element symbol (carbon is C, not c)")
        for el, ct in _TOKEN.findall(part):
            if not el:
                continue
            if el not in ELEMENTS:
                raise ValueError(f"unknown element '{el}' in '{text}'")
            total[el] = total.get(el, 0) + mult * int(ct or 1)
    if not total:
        raise ValueError(f"no atoms found in '{text}'")
    return total


def masses(text):
    """(monoisotopic, average) for a formula string."""
    atoms = parse(text)
    mono = sum(ELEMENTS[e][0] * n for e, n in atoms.items())
    avg = sum(ELEMENTS[e][1] * n for e, n in atoms.items())
    return float(mono), float(avg)


def pretty(text):
    """Normalised formula in Hill order, for display back to the user."""
    atoms = parse(text)
    out = []
    for e in ("C", "H"):
        if e in atoms:
            out.append(e + (str(atoms.pop(e)) if atoms.get(e, 0) != 1 else ""))
            atoms.pop(e, None)
    for e in sorted(atoms):
        out.append(e + (str(atoms[e]) if atoms[e] != 1 else ""))
    return "".join(out)


def check_against(text, stated_mw, tol_frac=0.005):
    """Does a typed MW agree with the typed formula?

    Returns (ok, message). A mistyped digit in a four-figure mass is invisible on its
    own; against the formula it is obvious. The comparison is to the AVERAGE mass,
    because that is what ChemDraw calls "Molecular Weight".
    """
    try:
        mono, avg = masses(text)
    except ValueError as e:
        return False, str(e)
    if stated_mw in (None, ""):
        return True, f"{pretty(text)}: monoisotopic {mono:.4f}, average {avg:.2f}"
    d = abs(float(stated_mw) - avg)
    if d <= max(0.5, tol_frac * avg):
        return True, (f"{pretty(text)}: average {avg:.2f}, monoisotopic {mono:.4f} "
                      f"- matches the MW given")
    return False, (f"{pretty(text)} comes to {avg:.2f} (average) or {mono:.4f} "
                   f"(monoisotopic), but {float(stated_mw):.2f} was entered - "
                   f"off by {d:.2f}. One of the two is wrong")
