"""One house figure style for the whole toolkit.

Nature's single-column figure is 89 mm; 7 pt sans is the smallest type their
guidelines allow at final size.  Every tab draws to these numbers so figures
from Compound, Dose-response, GPC and BLI sit together in one manuscript.

Why save() does not use bbox_inches="tight": that crops the canvas to its
content, so a figure asked for at 89 mm comes out at whatever the ink happened
to need.  Column width is the one thing a journal checks, so the size is fixed
and the margins are managed instead.
"""
import matplotlib

MM = 1 / 25.4
SINGLE, ONEHALF, DOUBLE = 89.0, 136.0, 183.0     # mm, Nature column widths
INK, MUTED = "#000000", "#4d4d4d"

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.labelcolor": INK, "text.color": INK,
    "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "figure.dpi": 100,
}


def plt(extra=None):
    """matplotlib.pyplot with the house style applied."""
    matplotlib.use("Agg")
    import matplotlib.pyplot as p
    p.rcParams.update(RC)
    if extra:
        p.rcParams.update(extra)
    return p


def size(width="single", height_mm=60.0):
    """figsize in inches for a named column width."""
    w = {"single": SINGLE, "onehalf": ONEHALF, "double": DOUBLE}.get(width, SINGLE)
    return (w * MM, height_mm * MM)


def save(fig, out_base, formats=("png", "pdf", "svg"), dpi=600):
    """Write the figure at exactly the size it was built at.

    No bbox_inches: see the module docstring.  PNG at 600 dpi is what most
    journals ask for; the vector copies carry live text (fonttype 42 / none).
    """
    import os
    import matplotlib.pyplot as p
    files = []
    for f in formats:
        path = f"{out_base}.{f}"
        fig.savefig(path, dpi=dpi if f == "png" else None, facecolor="white")
        files.append(os.path.basename(path))
    p.close(fig)
    return files
