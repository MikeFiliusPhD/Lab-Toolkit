#!/usr/bin/env python3
"""Read a molecular formula straight out of a ChemDraw .cdxml file.

Typing a formula into a table cell is one more chance to mistype it, and the
structure is already drawn - the formula is derivable from it. Dropping the .cdxml
next to the data means the tool knows the exact monoisotopic AND average mass with
nothing entered by hand, and can say which of the two the instrument should see.

The arithmetic is just valence bookkeeping: every <n> node is an atom (carbon unless
it says otherwise), every <b> is a bond with an order, and the hydrogens that
ChemDraw does not draw are whatever is left of each atom's normal valence. Atoms
that carry an explicit NumHydrogens - the labelled NH2, OH, SH - state it, and those
are believed over the calculation.
"""
from __future__ import annotations

from xml.etree import ElementTree as ET

# atomic number -> symbol, for the elements ChemDraw labels by number
Z_SYMBOL = {
    1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 14: "Si", 15: "P",
    16: "S", 17: "Cl", 19: "K", 26: "Fe", 34: "Se", 35: "Br", 53: "I", 78: "Pt",
}

# the valence an atom normally satisfies, used to work out undrawn hydrogens
VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "B": 3, "Si": 4,
           "F": 1, "Cl": 1, "Br": 1, "I": 1, "H": 1}


def read(path):
    """Return (formula_counts, note). Raises ValueError if the file is unusable."""
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as e:
        raise ValueError(f"could not read {path} as ChemDraw XML: {e}")

    atoms, order_sum, explicit_h = {}, {}, {}
    for frag in root.iter("fragment"):
        for n in frag.findall("n"):
            aid = n.get("id")
            z = n.get("Element")
            sym = Z_SYMBOL.get(int(z), None) if z else "C"
            if sym is None:
                raise ValueError(f"unsupported element (atomic number {z}) in {path}")
            atoms[aid] = sym
            order_sum[aid] = 0.0
            if n.get("NumHydrogens") is not None:
                explicit_h[aid] = int(n.get("NumHydrogens"))
        for b in frag.findall("b"):
            o = b.get("Order", "1")
            try:
                val = float(o)
            except ValueError:
                val = 1.0
            for end in (b.get("B"), b.get("E")):
                if end in order_sum:
                    order_sum[end] += val

    if not atoms:
        raise ValueError(f"no structure found in {path}")

    counts = {}
    hydrogens = 0
    for aid, sym in atoms.items():
        counts[sym] = counts.get(sym, 0) + 1
        if aid in explicit_h:
            hydrogens += explicit_h[aid]
            continue
        v = VALENCE.get(sym)
        if v is None:
            continue
        # aromatic bonds come through as 1.5 each, so a ring carbon reads 3.0 and
        # takes one hydrogen, which is right. Rounding keeps that honest.
        used = int(round(order_sum.get(aid, 0.0)))
        hydrogens += max(0, v - used)
    if hydrogens:
        counts["H"] = counts.get("H", 0) + hydrogens

    n_atoms = sum(counts.values())
    return counts, f"{n_atoms} atoms read from the drawing"


def formula(path):
    """Hill-order formula string from a .cdxml file."""
    counts, _ = read(path)
    out = []
    c = dict(counts)
    for e in ("C", "H"):
        if e in c:
            k = c.pop(e)
            out.append(e + (str(k) if k != 1 else ""))
    for e in sorted(c):
        out.append(e + (str(c[e]) if c[e] != 1 else ""))
    return "".join(out)
