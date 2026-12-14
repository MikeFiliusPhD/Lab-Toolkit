"""GPC trace plotting for the Lab Toolkit (standalone for now; becomes the GPC tab later).

Input, either of the two PSS WinGPC exports:
  * raw data:  3 columns  elution volume (mL) | RI | UV   (UV wavelength from the file name,
    P-238-B_230_nm_raw_data.TXT -> sample P-238-B, 230 nm). Flow 0.5 mL/min.
  * analysis:  header (method, calibration, internal standard, baseline + integration limits,
    Mn/Mw/Mz/D per detector) + RAW section (same 3 columns) + ELU slice table
    (volume, molar mass, RI, UV). Results are shown on the figure; Mn/Mw/D are also
    recomputed from the slice table as a check.

Usage
  Every file on its own (one figure per file, UV + RI panels):
    python gpc.py *.TXT
  Overlay chosen traces in one panel (any mix of samples / wavelengths / detectors):
    python gpc.py --overlay P-238-B_230*.TXT P-242-A_230*.TXT --channel uv
    python gpc.py --overlay P-238-B_230*.TXT P-238-B_280*.TXT --channel uv --normalize
  Internal standard (~29.5 mL): find it, correct volumes like PSS (V * 29.572 / V_IS),
  integrate main peak and IS per channel, and write figures/gpc_summary.csv:
    python gpc.py --is *.TXT
    python gpc.py --overlay --by-is --channel uv A_280*.TXT B_280*.TXT   # traces divided by IS area
  Deprotection (280 nm): polymer-peak area relative to the IS (IS = 1), after vs before:
    python gpc.py --deprotection BEFORE_280.TXT AFTER_280.TXT
Options: --xlim 15 32, --normalize (peak max = 1 in the window), --out DIR, --name NAME,
         --col2-name LABEL (default "RI")
Output: PDF + PNG per figure, plus a CSV of the plotted (baseline-subtracted) data.
"""
import argparse, re, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import logging; logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

STYLE = {"font.family": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
         "font.size": 7, "axes.linewidth": 0.6, "lines.linewidth": 0.8,
         "axes.spines.top": False, "axes.spines.right": False,
         "xtick.major.width": 0.6, "ytick.major.width": 0.6,
         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"}   # text stays editable text
SIZE = {"w_mm": None, "h_mm": None, "axes_mm": None}   # set from the CLI; None = defaults below
MARGIN_MM = {"left": 11.0, "right": 4.0, "bottom": 8.5, "top": 2.5}   # room for tick labels and axis titles


def FOOT_MM():
    return 6.0 if OPTS.get("footer") else 0.0


def _footer(fig, lines):
    """Provenance lines in the reserved bottom strip (only with --footer)."""
    if not OPTS.get("footer"):
        return
    h_mm = fig.get_figheight() * 25.4
    fig.text(0.01, 1.2 / h_mm, "\n".join(lines), fontsize="x-small", color="#7f8c8d", va="bottom")


def _figure(nrows, default_w_mm, default_h_mm):
    """Figure at its FINAL size. Either the whole panel (w_mm x h_mm) or a fixed plot box (axes_mm) with
    fixed margins around it, so panels from different figures line up when placed at 100 %."""
    if SIZE["axes_mm"]:
        aw, ah = SIZE["axes_mm"]
        w = aw + MARGIN_MM["left"] + MARGIN_MM["right"]
        h = nrows * ah + (nrows - 1) * 3.0 + MARGIN_MM["bottom"] + MARGIN_MM["top"] + FOOT_MM()
    else:
        w, h = SIZE["w_mm"] or default_w_mm, SIZE["h_mm"] or default_h_mm
    fig, axs = plt.subplots(nrows, 1, figsize=(w / 25.4, h / 25.4), sharex=True, squeeze=False)
    fig.subplots_adjust(left=MARGIN_MM["left"] / w, right=1 - MARGIN_MM["right"] / w,
                        bottom=(MARGIN_MM["bottom"] + FOOT_MM()) / h, top=1 - MARGIN_MM["top"] / h,
                        hspace=3.0 / ((h - MARGIN_MM["bottom"] - MARGIN_MM["top"] - FOOT_MM()) / nrows))
    return fig, axs[:, 0], (w, h)


LABELS = []
OPTS = {"legend": True, "footer": False}
PALETTE = ["#1a1a1a", "#c0392b", "#3b6ea8", "#e08e0b", "#2e8b57", "#8e44ad", "#7f8c8d", "#d35400"]
NAME_RE = re.compile(r"([A-Za-z]{1,4}-\d+-\d+(?:-[A-Za-z0-9]+)?)_(\d{3})_?nm", re.I)


class Run:
    def __init__(self, path):
        self.path = Path(path)
        text = self.path.read_text(encoding="latin-1")
        self.header, self.results, self.slices = {}, {}, None
        if "RAWstart" in text:
            d = self._read_analysis(text)
        else:
            d = np.loadtxt(self.path)
        if d.ndim != 2 or d.shape[1] < 3:
            raise ValueError(f"{self.path.name}: expected 3 columns, got {d.shape}")
        self.t = d[:, 0]
        self.raw = {"ri": d[:, 1], "uv": d[:, 2]}
        m = NAME_RE.search(self.path.name)
        self.sample = m.group(1) if m else self.path.stem
        self.wl = m.group(2) if m else "?"
        hs = self.header.get("Sample", "")
        self.name_warn = None
        if hs and self.sample not in hs:
            self.name_warn = f"header says sample '{hs}', file name says {self.sample}"
            if __name__ == "__main__":
                print(f"warning: {self.path.name}: {self.name_warn}")

    @staticmethod
    def _section(lines, start, stop, ncol):
        i, j = lines.index(start), lines.index(stop)
        rows = [l.split() for l in lines[i + 1:j]]
        return np.array([[float(v) for v in r[:ncol]] for r in rows
                         if len(r) >= ncol and re.match(r"-?[\d.]", r[0])])

    def _read_analysis(self, text):
        lines = [l.strip() for l in text.splitlines()]
        top = lines[:lines.index("Calibration Coefficients:")]
        for l in top:
            k, sep, v = l.partition(":")
            if not sep:
                continue
            k, parts = k.strip(), v.split()
            if k in ("Mn", "Mw", "Mz", "D", "Vp", "Mp"):
                self.results[k] = (float(parts[0]), float(parts[1]))   # (RI, UV)
            elif k in ("Baseline from", "Integration from"):
                nums = re.findall(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", v)
                self.header[k] = (float(nums[0]), float(nums[1]))      # mL
            elif k in ("Internal Standard Calibration", "Internal Standard Acquisition"):
                self.header[k] = float(parts[0])
            else:
                self.header[k] = v.strip()
        self.slices = self._section(lines, "ELUstart :", "ELUstop :", 6)
        return self._section(lines, "RAWstart :", "RAWstop :", 3)

    def find_is(self, ch, window, ref):
        """Apex of the internal-standard peak (largest peak in `window`, raw mL), refined by a
        parabola through the top 5 points."""
        t, y = self.t, self.raw[ch]
        m = (t >= window[0]) & (t <= window[1])
        yy = y[m] - np.median(y[m][:10])
        i = int(np.argmax(yy)); idx = np.where(m)[0][max(i - 2, 0): i + 3]
        a, b, _ = np.polyfit(t[idx], y[idx], 2)
        return -b / (2 * a)

    def set_is(self, window=(28.5, 31.0), ref=None, align=True, half=(0.7, 0.9), ch_ref="uv"):
        """Locate the internal standard, convert to corrected volume V*ref/V_IS (PSS convention),
        and integrate the IS peak in each channel (straight baseline across apex-half[0]..apex+half[1])."""
        ref = ref or self.header.get("Internal Standard Calibration") or 29.572
        self.is_ref = ref
        self.is_raw = {ch: self.find_is(ch, window, ref) for ch in ("uv", "ri")}
        self.k = ref / self.is_raw[ch_ref] if align else 1.0
        self.v = self.t * self.k
        win = (ref - half[0], ref + half[1])
        self.is_area = {ch: self.area(ch, win) for ch in ("uv", "ri")}
        self.is_height = {ch: self.height(ch, win) for ch in ("uv", "ri")}
        self.is_scale = self.is_area

    def height(self, ch, win):
        v = self.x; y = self.raw[ch]; m = (v >= win[0]) & (v <= win[1])
        vv, yy = v[m], y[m]; n = max(3, len(vv) // 40)
        base = np.interp(vv, [vv[:n].mean(), vv[-n:].mean()], [np.median(yy[:n]), np.median(yy[-n:])])
        return float(np.max(yy - base))

    def area(self, ch, win):
        """Area in corrected volume with a straight baseline between the window edges."""
        v = getattr(self, "v", self.t); y = self.raw[ch]
        m = (v >= win[0]) & (v <= win[1])
        vv, yy = v[m], y[m]
        n = max(3, len(vv) // 40)
        base = np.interp(vv, [vv[:n].mean(), vv[-n:].mean()], [np.median(yy[:n]), np.median(yy[-n:])])
        return np.trapezoid(yy - base, vv)

    def recompute(self):
        """Mn, Mw, D per detector from the software's own slices (V, M, height)."""
        if self.slices is None:
            return {}
        M = self.slices[:, 1]; out = {}
        for ch, j in (("ri", 2), ("uv", 4)):
            h = self.slices[:, j]
            mn, mw = h.sum() / (h / M).sum(), (h * M).sum() / h.sum()
            out[ch] = (mn, mw, mw / mn)
        return out

    def signal(self, ch, win=None):
        """Baseline-subtracted: a straight line through the first and last stretch (2 mL of the run,
        or 0.3 mL at each edge of the plotted window when one is given)."""
        y = self.raw[ch]; t = self.x
        if win:
            a = (t >= win[0]) & (t < win[0] + 0.3); b = (t > win[1] - 0.3) & (t <= win[1])
        else:
            a = (t < t[0] + 2); b = (t > t[-1] - 2)
        ta, ya, tb, yb = t[a].mean(), np.median(y[a]), t[b].mean(), np.median(y[b])
        return y - (ya + (yb - ya) * (t - ta) / (tb - ta))

    @property
    def x(self):
        return getattr(self, "v", self.t)

    def norm(self, ch, by_is, win=None):
        """Baseline-subtracted signal, divided by this run's IS area in the same channel if asked."""
        y = self.signal(ch, win)
        return y / self.is_scale[ch] if by_is else y

    def apex(self, ch="ri", rng=(16.0, 21.0)):
        """Polymer apex (corrected mL), smoothed. RI by default because at 280 nm the polymer can be UV-silent."""
        m = (self.x > rng[0]) & (self.x < rng[1])
        y = np.convolve(np.pad(self.signal(ch)[m], 4, mode="edge"), np.ones(9) / 9, "valid")
        return float(self.x[m][np.argmax(y)])

    def peak_window(self, default):
        return default or self.header.get("Integration from") or self.auto_window()

    def auto_window(self, search=(15.0, 26.0), frac=0.01):
        """Polymer peak window: largest peak between `search` (corrected mL), on whichever detector
        has the better signal/noise, widened until the smoothed signal drops below frac * max."""
        if getattr(self, "_auto", None):
            return self._auto
        v = self.x; m = (v >= search[0]) & (v <= search[1])
        best = None
        for ch in ("uv", "ri"):
            y = self.raw[ch][m]; vv = v[m]
            k = np.ones(9) / 9; ys = np.convolve(np.pad(y, 4, mode="edge"), k, mode="valid")
            base = np.interp(vv, [vv[:30].mean(), vv[-30:].mean()], [np.median(ys[:30]), np.median(ys[-30:])])
            h = ys - base; noise = np.std(np.diff(y)) + 1e-12
            snr = h.max() / noise
            if best is None or snr > best[0]:
                best = (snr, vv, h)
        _, vv, h = best
        i = int(np.argmax(h)); thr = frac * h[i]
        lo = i
        while lo > 0 and h[lo] > thr: lo -= 1
        hi = i
        while hi < len(h) - 1 and h[hi] > thr: hi += 1
        self._auto = (round(float(vv[lo]) - 0.1, 3), round(float(vv[hi]) + 0.1, 3))
        return self._auto

    def summary(self, peak_win):
        w = self.peak_window(peak_win)
        row = {"sample": self.sample, "uv_nm": self.wl, "file": self.path.name,
               "IS_V_measured_mL": round(self.is_raw["uv"], 3), "IS_V_ref_mL": self.is_ref,
               "volume_factor": round(self.k, 5), "peak_from_mL": w[0], "peak_to_mL": w[1]}
        for ch in ("uv", "ri"):
            a = self.area(ch, w)
            row[f"{ch}_peak_area"] = a
            row[f"{ch}_IS_area"] = self.is_area[ch]
            row[f"{ch}_peak_over_IS"] = a / self.is_area[ch]
        if self.results:
            row.update({"PSS_Mn_RI": self.results["Mn"][0], "PSS_Mw_RI": self.results["Mw"][0],
                        "PSS_D_RI": self.results["D"][0], "PSS_Mn_UV": self.results["Mn"][1],
                        "PSS_Mw_UV": self.results["Mw"][1], "PSS_D_UV": self.results["D"][1]})
        return row

    def label(self, ch, col2):
        return f"{self.sample}  {'UV ' + self.wl + ' nm' if ch == 'uv' else col2}"


class Calibration:
    """Conventional calibration log10(M) = poly(V). From a PSS WinGPC .cal file (standards + IS volume
    are read from the binary; the curve is refitted from the standards) or from a CSV with columns
    Vp_mL,Mp[,name] (+ optional line 'IS_mL,29.57')."""
    def __init__(self, path, order=None):
        self.path = Path(path); self.name = self.path.name
        raw = self.path.read_bytes()
        if raw[:2] == b"\xff\xfe" and raw[2:5] == b"CAL":
            self._read_pss(raw)
        else:
            self._read_csv(self.path.read_text(encoding="latin-1"))
        self.order = order or self.order
        self.coef = np.polyfit(self.V, np.log10(self.M), self.order)
        self.vmin, self.vmax = self.V.min(), self.V.max()

    def _read_pss(self, b):
        import struct
        idx = [m.start() for m in re.finditer(re.escape("PMMA ".encode("utf-16-le")), b)] or \
              [m.start() for m in re.finditer(re.compile(b"(?:[A-Za-z]\x00){2,}"), b[2000:])]
        rows = []
        for i in idx:
            v, m = struct.unpack_from("<dd", b, i - 52)
            nm = b[i:i + 80].decode("utf-16-le", "replace").split("\x00")[0]
            if 1 < v < 100 and 10 < m < 1e9:
                rows.append((v, m, nm))
        if len(rows) < 3:
            raise ValueError(f"{self.name}: could not read standards from the .cal file")
        self.V = np.array([r[0] for r in rows]); self.M = np.array([r[1] for r in rows])
        self.names = [r[2] for r in rows]
        self.stored = [struct.unpack_from("<d", b, o)[0] for o in (22, 30, 38, 46, 54, 62, 70, 78)]
        self.order = 7
        self.is_ref = struct.unpack_from("<d", b, 230)[0]
        if not 20 < self.is_ref < 40:
            self.is_ref = None

    def _read_csv(self, text):
        rows, self.is_ref = [], None
        for line in text.splitlines():
            p = [x.strip() for x in re.split(r"[,;\t]", line) if x.strip()]
            if len(p) >= 2 and p[0].upper().startswith("IS"):
                self.is_ref = float(p[1]); continue
            try:
                rows.append((float(p[0]), float(p[1]), p[2] if len(p) > 2 else ""))
            except (ValueError, IndexError):
                pass
        self.V = np.array([r[0] for r in rows]); self.M = np.array([r[1] for r in rows])
        self.names = [r[2] for r in rows]; self.stored = None
        self.order = min(7, len(rows) - 3)

    def logM(self, v):
        return np.polyval(self.coef, v)

    def residuals_pct(self):
        return 100 * (10 ** self.logM(self.V) / self.M - 1)

    def describe(self):
        r = self.residuals_pct()
        lines = [f"calibration {self.name}: {len(self.V)} standards, order {self.order}, "
                 f"{self.vmin:.2f}-{self.vmax:.2f} mL, IS ref {self.is_ref} mL, "
                 f"residuals rms {np.sqrt(np.mean(r**2)):.1f}% max {np.abs(r).max():.1f}%"]
        for v, m, n, d in zip(self.V, self.M, self.names, r):
            lines.append(f"   {v:8.4f} mL  Mp {m:>10,.0f}  {n:12s} {d:+6.1f}%")
        return "\n".join(lines)


def molar_masses(run, ch, win, cal, base=None):
    """Slice method on the IS-corrected trace: straight baseline across the window,
    Mn = sum(h)/sum(h/M), Mw = sum(hM)/sum(h), Mz = sum(hM^2)/sum(hM), Mp at the apex."""
    if cal.is_ref and hasattr(run, "is_raw"):
        v = run.t * cal.is_ref / run.is_raw["uv"]
    else:
        v = run.x
    y = run.raw[ch]; m = (v >= win[0]) & (v <= win[1])
    vv, yy = v[m], y[m]; n = max(3, len(vv) // 40)
    base = base or run.header.get("Baseline from")
    if base:   # straight line between the trace at the two baseline points (PSS convention)
        b0, b1 = np.interp(base, v, y)
        h = yy - np.interp(vv, base, [b0, b1])
    else:
        h = yy - np.interp(vv, [vv[:n].mean(), vv[-n:].mean()], [np.median(yy[:n]), np.median(yy[-n:])])
    h = np.clip(h, 0, None)
    M = 10 ** cal.logM(vv)
    mn, mw = h.sum() / (h / M).sum(), (h * M).sum() / h.sum()
    mz = (h * M * M).sum() / (h * M).sum()
    out = {"Mn": mn, "Mw": mw, "Mz": mz, "D": mw / mn, "Mp": M[np.argmax(h)], "Vp": vv[np.argmax(h)]}
    out["outside_cal"] = bool(win[0] < cal.vmin or win[1] > cal.vmax)
    return out


SHOW_FMT = {"D": lambda v: f"Đ {v:.2f}", "Mn": lambda v: f"Mn {v/1000:.1f} k", "Mw": lambda v: f"Mw {v/1000:.1f} k",
            "Mp": lambda v: f"Mp {v/1000:.1f} k", "Vp": lambda v: f"apex {v:.2f} mL",
            "peakIS": lambda v: f"peak/IS {v:.3f}"}
MIN_PEAK_IS = 0.02   # below this the polymer peak is too small for Mn/Mw/Đ to mean anything -> "n/a"


def shown(run, sep=", "):
    """The values ticked with --show, from run.vals (UV, our calibration, the user's window)."""
    v = getattr(run, "vals", {}); parts = []
    for k in OPTS.get("show", []):
        if k not in v: continue
        parts.append(SHOW_FMT[k](v[k]) if v[k] is not None else f"{k.replace('D', 'Đ')} n/a")
    return sep.join(parts)


def _window(t, xlim):
    return np.ones_like(t, bool) if not xlim else (t >= xlim[0]) & (t <= xlim[1])


def _save(fig, out, name, columns):
    out.mkdir(parents=True, exist_ok=True)
    if OPTS.get("ylim"):                       # same y range on every data panel
        for ax in fig.axes:
            if ax.get_ylabel() or ax.lines: ax.set_ylim(*OPTS["ylim"])
    for ext in ("pdf", "svg", "png"):
        fig.savefig(out / f"{name}.{ext}", dpi=600 if ext == "png" else None)   # exact size, never cropped
    plt.close(fig)
    with open(out / f"{name}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([h for h, _ in columns])
        n = max(len(c) for _, c in columns)
        for i in range(n):
            w.writerow([f"{c[i]:.6g}" if i < len(c) else "" for _, c in columns])
    print("wrote", out / f"{name}.pdf")


def plot_single(run, out, xlim, col2, by_is=False, peak_win=None, with_ri=False):
    with plt.rc_context(STYLE):
        chans = ("uv", "ri") if with_ri else ("uv",)
        fig, axs, _ = _figure(len(chans), 85, 90 if with_ri else 55)
        x = run.x
        cols = [("volume_mL", x[_window(x, xlim)])]
        for ax, ch, c in zip(axs, chans, ("#3b6ea8", "#1a1a1a")):
            m = _window(x, xlim); y = run.norm(ch, by_is, xlim)[m]
            ax.plot(x[m], y, color=c)
            ax.set_ylabel((f"UV {run.wl} nm" if ch == "uv" else col2) + (" (IS = 1)" if by_is else ""))
            if hasattr(run, "is_area"):
                ax.axvline(run.is_ref, color="#7f8c8d", lw=0.4, ls=":")
            cols.append((ch, y))
            if run.results or hasattr(run, "is_area"):
                lo, hi = run.peak_window(peak_win)
                ax.axvspan(lo, hi, color=c, alpha=0.08, lw=0)
            if ch == "uv" and shown(run):
                ax.text(0.98, 0.97, shown(run, "\n"), transform=ax.transAxes, ha="right", va="top",
                        fontsize="small")
        axs[0].text(0.02, 0.97, f"{run.sample}  ({run.wl} nm)", transform=axs[0].transAxes,
                    ha="left", va="top")   # inside the panel so the fixed top margin never clips it
        axs[-1].set_xlabel("Elution volume (mL)")
        if xlim: axs[-1].set_xlim(*xlim)
        foot = []
        if run.results:
            cal = Path(run.header.get("Calibration", "").replace("\\", "/")).name
            foot.append(f"PSS WinGPC, {cal}; shaded = integration window")
        if hasattr(run, "is_area"):
            foot.append(f"volume corrected on internal standard: x{run.k:.4f} "
                        f"(IS at {run.is_raw['uv']:.3f} mL -> {run.is_ref} mL, dotted line)")
        _footer(fig, foot)
        fig.align_ylabels(axs)
        _save(fig, out, f"{run.sample}_{run.wl}nm", cols)


def plot_overlay(runs, ch, out, xlim, normalize, name, col2, by_is=False):
    with plt.rc_context(STYLE):
        fig, (ax,), _ = _figure(1, 85, 55)
        cols = []
        for i, r in enumerate(runs):
            m = _window(r.x, xlim); y = r.norm(ch, by_is, xlim)[m]
            if normalize: y = y / np.max(y)
            lab = LABELS[i] if i < len(LABELS) else r.label(ch, col2)
            if ch == "uv" and shown(r): lab += " · " + shown(r)
            ax.plot(r.x[m], y, color=PALETTE[i % len(PALETTE)], label=lab)
            cols += [(f"{r.sample}_{r.wl}_volume_mL", r.x[m]), (f"{r.sample}_{r.wl}_{ch}", y)]
        ax.set_xlabel("Elution volume (mL)")
        ax.set_ylabel(("Normalized " if normalize else "") + ("UV absorbance" if ch == "uv" else col2)
                      + (" (IS = 1)" if by_is else ""))
        if xlim: ax.set_xlim(*xlim)
        if OPTS["legend"]:
            ax.legend(frameon=False, handlelength=1.2, borderaxespad=0.2)
        _save(fig, out, name or f"overlay_{ch}_" + "_".join(f"{r.sample}-{r.wl}" for r in runs), cols)


def plot_sample(runs, out, a):
    """One sample, one panel per wavelength (each injection), shared x axis.
    layout 'stack' (rows), 'grid' (ncols columns) or 'overlay' (all wavelengths in one panel)."""
    runs = sorted(runs, key=lambda r: int(r.wl) if str(r.wl).isdigit() else 999)
    sample = runs[0].sample
    xl = a.xlim
    with plt.rc_context(STYLE):
        if a.layout == "overlay":
            fig, axs, _ = _figure(1, 85, 55); axs = [axs[0]] * len(runs)
        elif a.layout == "grid":
            nc = a.ncols; nr = -(-len(runs) // nc)
            w = SIZE["w_mm"] or 85 * min(nc, 2) * 0.75; h = SIZE["h_mm"] or 40 * nr
            fig, grid = plt.subplots(nr, nc, figsize=(w / 25.4, h / 25.4), sharex=True, squeeze=False,
                                     constrained_layout=True)
            axs = list(grid.flat)
            for ax in axs[len(runs):]:
                ax.set_visible(False)
        else:
            fig, axs, _ = _figure(len(runs), 85, 30 * len(runs) + 12)
        cols = []
        for i, (r, ax) in enumerate(zip(runs, axs)):
            m = _window(r.x, xl); y = r.norm("uv", a.by_is, xl)[m]
            col = PALETTE[i % len(PALETTE)] if a.layout == "overlay" else "#3b6ea8"
            ax.plot(r.x[m], y, color=col, label=f"{r.wl} nm")
            if a.layout != "overlay":
                ax.text(0.98, 0.92, f"UV {r.wl} nm", transform=ax.transAxes, ha="right", va="top")
                ax.set_ylabel("IS = 1" if a.by_is else "UV")
            cols += [(f"{r.wl}nm_volume_mL", r.x[m]), (f"{r.wl}nm_uv", y)]
        if a.layout == "overlay":
            axs[0].set_ylabel("UV" + (" (IS = 1)" if a.by_is else ""))
            if OPTS["legend"]:
                axs[0].legend(frameon=False, handlelength=1.2)
        shown = [ax for ax in axs if ax.get_visible()]
        for ax in shown:
            if xl: ax.set_xlim(*xl)
        bottoms = shown[-a.ncols:] if a.layout == "grid" else shown[-1:]
        for ax in bottoms:
            ax.set_xlabel("Elution volume (mL)")
        if a.layout == "grid":
            shown[0].set_title(sample, loc="left", fontsize="medium")
        else:   # inside the first panel, so it never needs extra margin at a fixed size
            shown[0].text(0.02, 0.92, sample, transform=shown[0].transAxes, va="top", fontweight="bold")
        _save(fig, out, a.name or f"{sample}_sample_{a.layout}", cols)


def deprotection(before, after, out, a):
    """Area of the polymer peak relative to the IS in the same run (IS = 1), after vs before.
    remaining = (peak/IS)_after / (peak/IS)_before.  Also given per unit polymer (UV/RI), which
    corrects for a different amount of polymer in the two injections."""
    for r in (before, after):
        r.set_is(window=tuple(a.is_window), ref=a.is_ref)
        if a.is_scale == "height":
            r.is_scale = r.is_height
    win = a.peak or before.peak_window(None)
    res = {}
    for tag, r in (("before", before), ("after", after)):
        uv, ri = r.area("uv", win), r.area("ri", win)
        res[tag] = dict(uv_over_IS=uv / r.is_area["uv"], ri_over_IS=ri / r.is_area["ri"], uv_over_ri=uv / ri)
    rem_is = res["after"]["uv_over_IS"] / res["before"]["uv_over_IS"]
    rem_ri = res["after"]["uv_over_ri"] / res["before"]["uv_over_ri"]
    poly = res["after"]["ri_over_IS"] / res["before"]["ri_over_IS"]
    name = a.name or f"deprotection_{before.sample}_to_{after.sample}"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / f"{name}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "file", "uv_nm", "IS_V_measured_mL", "peak_from_mL", "peak_to_mL",
                    "UV_peak/IS", "RI_peak/IS", "UV/RI"])
        for tag, r in (("before", before), ("after", after)):
            w.writerow([tag, r.path.name, r.wl, round(r.is_raw["uv"], 3), win[0], win[1],
                        f"{res[tag]['uv_over_IS']:.5g}", f"{res[tag]['ri_over_IS']:.5g}", f"{res[tag]['uv_over_ri']:.5g}"])
        w.writerow([]); w.writerow(["UV remaining (IS-normalised)", f"{rem_is:.4f}"])
        w.writerow(["UV remaining (per polymer, UV/RI)", f"{rem_ri:.4f}"])
        w.writerow(["polymer recovered (RI peak/IS, after/before)", f"{poly:.4f}"])
    with plt.rc_context(STYLE):
        fig, (ax,), _ = _figure(1, 85, 60)
        xl = a.xlim or (win[0] - 1, win[1] + 1)
        for r, c, lab in ((before, "#1a1a1a", "before"), (after, "#c0392b", "after")):
            m = _window(r.x, xl)
            ax.plot(r.x[m], r.norm("uv", True, xl)[m], color=c, label=f"{lab}: {r.sample}")
        ax.axvspan(*win, color="#3b6ea8", alpha=0.08, lw=0)
        ax.set_xlim(*xl); ax.set_xlabel("Elution volume (mL)")
        ax.set_ylabel(f"UV {before.wl} nm (IS {a.is_scale} = 1)")
        ax.legend(frameon=False, fontsize=6, loc="upper right")
        txt = f"remaining {rem_is:.1%}\ndeprotected {1 - rem_is:.1%}"
        if a.ri:
            txt += f"\n({rem_ri:.1%} remaining per polymer, UV/RI)"
        ax.text(0.02, 0.95, txt, transform=ax.transAxes, va="top", fontsize="small")
        vb, va_ = before.apex(), after.apex()
        if abs(vb - va_) > 0.2:
            ax.text(0.02, 0.62, f"check: polymer apex {vb:.2f} vs {va_:.2f} mL", transform=ax.transAxes,
                    va="top", fontsize="small", color="#c0392b")
        _save(fig, out, name, [("note", [])])
    print(f"  {before.sample} -> {after.sample}: UV{before.wl} remaining {rem_is:.1%} (IS-normalised)"
          + (f", {rem_ri:.1%} per polymer (UV/RI); polymer recovered {poly:.1%}" if a.ri else ""))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="*")
    p.add_argument("--overlay", action="store_true", help="all given files in one panel")
    p.add_argument("--channel", choices=["uv", "ri"], default="uv")
    p.add_argument("--normalize", action="store_true")
    p.add_argument("--xlim", nargs=2, type=float)
    p.add_argument("--show", nargs="+", default=["D"], choices=list(SHOW_FMT) + ["none"],
                   help="values printed in the figure (UV, needs --cal): D Mn Mw Mp Vp peakIS, or none")
    p.add_argument("--ylim", nargs=2, type=float, help="y range, e.g. --ylim -0.05 1.2")
    p.add_argument("--out", default="figures")
    p.add_argument("--name")
    p.add_argument("--col2-name", default="RI")
    p.add_argument("--size", nargs=2, type=float, metavar=("W_MM", "H_MM"), help="final panel size in mm (default 85 x 55)")
    p.add_argument("--axes", nargs=2, type=float, metavar=("W_MM", "H_MM"),
                   help="fixed plot-box size in mm (margins added), so panels from different figures align")
    p.add_argument("--font-pt", type=float, default=7, help="font size in pt at final size (default 7)")
    p.add_argument("--line-pt", type=float, default=0.8, help="trace line width in pt (default 0.8)")
    p.add_argument("--no-legend", action="store_true")
    p.add_argument("--footer", action="store_true", help="provenance lines under the plot (lab-journal style)")
    p.add_argument("--labels", nargs="+", help="legend labels for the runs, in order")
    p.add_argument("--ri", action="store_true", help="also show/report the RI detector (default: UV only)")
    p.add_argument("--is", dest="use_is", action="store_true",
                   help="find the internal standard, correct volumes (V*ref/V_IS) and report peak/IS areas")
    p.add_argument("--by-is", action="store_true", help="divide every trace by its own IS area (implies --is)")
    p.add_argument("--cal", help="calibration: PSS .cal file or CSV (Vp_mL,Mp[,name]); adds Mn/Mw/D (implies --is)")
    p.add_argument("--cal-order", type=int, help="polynomial order of the calibration fit (default: as in the file, 7)")
    p.add_argument("--is-scale", choices=["area", "height"], default="area",
                   help="what 'IS = 1' means when plotting with --by-is (ratios in the table always use areas)")
    p.add_argument("--sample", action="store_true",
                   help="one sample, a panel per wavelength (give all its files)")
    p.add_argument("--layout", choices=["stack", "grid", "overlay"], default="stack")
    p.add_argument("--ncols", type=int, default=2, help="columns for --layout grid")
    p.add_argument("--deprotection", nargs=2, metavar=("BEFORE", "AFTER"),
                   help="before/after pair: 280-nm signal left in the polymer peak, IS-normalised")
    p.add_argument("--is-ref", type=float, help="reference IS volume, mL (default: from file, else 29.572)")
    p.add_argument("--is-window", nargs=2, type=float, default=[28.5, 31.0], help="where to look for the IS, mL")
    p.add_argument("--peak", nargs=2, type=float, help="main-peak window, corrected mL "
                   "(default: PSS integration window if the file has one, else 16.5-20.5)")
    a = p.parse_args()
    SIZE["w_mm"], SIZE["h_mm"] = (a.size or (None, None))
    SIZE["axes_mm"] = a.axes
    STYLE.update({"font.size": a.font_pt, "lines.linewidth": a.line_pt,
                  "axes.linewidth": max(0.4, a.line_pt * 0.6), "xtick.major.width": max(0.4, a.line_pt * 0.6),
                  "ytick.major.width": max(0.4, a.line_pt * 0.6), "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                  "legend.fontsize": a.font_pt * 0.9})
    LABELS[:] = a.labels or []
    OPTS["legend"] = not a.no_legend
    OPTS["footer"] = a.footer
    OPTS["ylim"] = a.ylim
    OPTS["show"] = [] if "none" in a.show else a.show
    if a.deprotection:
        a.files = list(a.deprotection)
    runs = [Run(f) for f in a.files]
    out = Path(a.out)
    if a.deprotection:
        deprotection(runs[0], runs[1], out, a)
        return
    if a.sample:
        if a.by_is:
            for r in runs:
                r.set_is(window=tuple(a.is_window), ref=a.is_ref)
                if a.is_scale == "height":
                    r.is_scale = r.is_height
        plot_sample(runs, out, a)
        return
    cal = Calibration(a.cal, a.cal_order) if a.cal else None
    if cal:
        print(cal.describe()); a.use_is = True
    if a.by_is: a.use_is = True
    if a.use_is:
        for r in runs:
            r.set_is(window=tuple(a.is_window), ref=a.is_ref)
            if a.is_scale == "height":
                r.is_scale = r.is_height
        rows = [r.summary(a.peak) for r in runs]
        for r, row in zip(runs, rows):
            r.vals = {"peakIS": row["uv_peak_over_IS"]}
        if cal:
            for r, row in zip(runs, rows):
                w = r.peak_window(a.peak)
                row["calibration"] = cal.name
                for ch in ("ri", "uv"):
                    mm = molar_masses(r, ch, w, cal)
                    for k in ("Mn", "Mw", "Mz", "D", "Mp", "Vp"):
                        row[f"{k}_{ch.upper()}"] = round(mm[k], 4 if k == "D" else 1)
                    if ch == "uv":
                        ok = row["uv_peak_over_IS"] >= MIN_PEAK_IS
                        r.vals.update({k: (mm[k] if ok else None) for k in ("D", "Mn", "Mw", "Mp")})
                        r.vals["Vp"] = mm["Vp"]
                row["window_mL"] = f"{w[0]:.2f}-{w[1]:.2f}"
                print(f"  {r.sample} {r.wl} nm ({w[0]:.2f}-{w[1]:.2f} mL): RI Mn {row['Mn_RI']:,.0f} Mw {row['Mw_RI']:,.0f} "
                      f"D {row['D_RI']:.3f} | UV Mn {row['Mn_UV']:,.0f} Mw {row['Mw_UV']:,.0f} D {row['D_UV']:.3f}")
        out.mkdir(parents=True, exist_ok=True)
        keys = list(dict.fromkeys(k for row in rows for k in row))
        sname = f"{a.name}_summary.csv" if a.name else "gpc_summary.csv"
        with open(out / sname, "w", newline="") as f:
            w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
        print("wrote", out / sname)
        for row in rows:
            print(f"  {row['sample']} {row['uv_nm']} nm: IS {row['IS_V_measured_mL']} mL (x{row['volume_factor']}), "
                  f"UV peak/IS {row['uv_peak_over_IS']:.3f}, RI peak/IS {row['ri_peak_over_IS']:.3f}")
    if a.overlay:
        plot_overlay(runs, a.channel, out, a.xlim, a.normalize, a.name, a.col2_name, a.by_is)
    else:
        for r in runs:
            plot_single(r, out, a.xlim, a.col2_name, a.by_is, a.peak, a.ri)
            if r.results:
                rc = r.recompute()
                for ch, k in (("ri", 0), ("uv", 1)):
                    print(f"  {r.sample} {ch.upper()}: software Mn {r.results['Mn'][k]:.4g} Mw {r.results['Mw'][k]:.4g} "
                          f"D {r.results['D'][k]:.3f} | recomputed from slices Mn {rc[ch][0]:.4g} "
                          f"Mw {rc[ch][1]:.4g} D {rc[ch][2]:.3f}")


# ============================================================== Lab Toolkit GPC tab (API)
# Everything the tab shows is computed here, so the browser only draws. Rules are written
# out in HOW_TEXT, which the tab shows in "How this tab works" and which goes with every export.

TAB_DEFAULTS = {"region": (15.0, 21.0), "noise": (21.5, 26.0), "is_window": (28.5, 31.0),
                "is_half": (0.7, 0.9), "edge": 0.3, "loq": 10.0, "min_peak_is": 0.02}

HOW_TEXT = [
    ("Volume correction",
     "The internal standard (IS, ~29.5 mL) has the same amount and elution volume in every "
     "injection. Its apex is found on the UV trace and each run's volume axis is multiplied by "
     "V_IS,ref / V_IS,measured, so the IS sits at the reference volume (from the calibration "
     "file, else the run's own header, else 29.572 mL). This is the same rule as WinGPC. The "
     "factor is listed per run."),
    ("Baseline subtraction",
     "A straight line is drawn through the median of the first and the last 0.3 mL inside the "
     "peak window and subtracted. Those two stretches are the darker bands at the window edges "
     "in the plot. If an edge sits on a peak, move the window. The IS gets its own baseline the "
     "same way, over IS apex -0.7 to +0.9 mL."),
    ("Normalisation",
     "None: the detector signal after baseline subtraction, in the export's units. "
     "IS = 1: each trace divided by the height of its own IS peak, so the IS is 1 in every run; "
     "this removes injection-to-injection differences, so heights of different runs can be "
     "compared. Max = 1: each trace divided by its own maximum inside the window; shape only, "
     "amounts are lost. Normalisation changes the plot only; the numbers in the tables are "
     "always computed from areas."),
    ("Analyses",
     "Đ = Mw/Mn by the slice method (Mn = Σh/Σ(h/M), Mw = Σ(hM)/Σh) over the window, with M from "
     "the selected calibration: PMMA-equivalent, apparent values. Relative amount = (peak area / "
     "IS area) of a run divided by the same for the ★ reference run. Apex = highest point of the "
     "peak (parabola through the top 5 points); shift = apex minus the ★ run's apex. Outside main "
     "peak = share of the positive area in the polymer region that lies outside the window. "
     "Sub-window = area in the second window as % of the peak area. S/N = peak height divided by "
     "the noise (point-to-point scatter / √2 in a flat stretch, 21.5–26 mL by default)."),
    ("When a number is not given",
     "Đ, Mn, Mw and Mp are shown as n/a when the peak is smaller than 2 % of the IS (peak area / "
     "IS area < 0.02), and as < LOQ when S/N < 10. Relative amount is shown as < LOQ when S/N < 10. "
     "The tool reports numbers and flags; it does not decide whether a run is good."),
]

AN_KEYS = ["D", "M", "rel", "apex", "out", "sub", "sn"]


def _bl(x, y, win, edge=0.3):
    """Signal minus a straight line through the medians of the first and last `edge` mL of win."""
    m = (x >= win[0]) & (x <= win[1])
    a = m & (x < win[0] + edge); b = m & (x > win[1] - edge)
    if a.sum() < 2 or b.sum() < 2 or win[1] - win[0] < 2.5 * edge:
        return y - np.median(y[m]) if m.any() else y.copy(), m
    ta, ya, tb, yb = x[a].mean(), np.median(y[a]), x[b].mean(), np.median(y[b])
    return y - (ya + (yb - ya) * (x - ta) / (tb - ta)), m


def _apex(x, y):
    i = int(np.argmax(y))
    if 2 <= i < len(y) - 2:
        a, b, _ = np.polyfit(x[i - 2:i + 3], y[i - 2:i + 3], 2)
        if a < 0:
            return float(-b / (2 * a))
    return float(x[i])


def load_run(path, ref=None, opts=None):
    """Read a run and correct its volume on the internal standard."""
    o = {**TAB_DEFAULTS, **(opts or {})}
    r = Run(path)
    r.set_is(window=tuple(o["is_window"]), ref=ref)
    x, y = r.v, r.raw["uv"]
    w = (r.is_ref - o["is_half"][0], r.is_ref + o["is_half"][1])
    ys, m = _bl(x, y, w, o["edge"])
    r.is_h = float(ys[m].max()) if m.any() else float("nan")
    r.is_a = float(np.trapezoid(ys[m], x[m])) if m.any() else float("nan")
    r.checks = []
    if r.name_warn:
        r.checks.append("Name: " + r.name_warn)
    if abs(r.is_raw["uv"] - r.is_ref) > 0.5:
        r.checks.append(f"IS: found at {r.is_raw['uv']:.2f} mL, more than 0.5 mL from {r.is_ref} mL")
    if not (r.is_h > 0):
        r.checks.append("IS: no internal-standard peak found")
    return r


def suggest_window(runs, region=(15.0, 21.0)):
    """A starting window only (the user's window always wins): around the largest peak in the
    polymer region, apex −0.8 to +1.5 mL, from the run with the strongest UV peak."""
    best = None
    for r in runs:
        x, y = r.v, r.raw["uv"]
        ys, m = _bl(x, y, region)
        if not m.any():
            continue
        yy = np.convolve(np.pad(ys[m], 4, mode="edge"), np.ones(9) / 9, "valid")
        h = yy.max() / (r.is_h or 1)
        if best is None or h > best[0]:
            best = (h, float(x[m][np.argmax(yy)]))
    if best is None:
        return [17.5, 19.8]
    return [round(best[1] - 0.8, 2), round(best[1] + 1.5, 2)]


def analyse_run(r, win, cal=None, opts=None, sub=None):
    """Every number the tab can show for one run (UV). Values are None when not meaningful;
    `why` says why."""
    o = {**TAB_DEFAULTS, **(opts or {})}
    x, y = r.v, r.raw["uv"]
    ys, m = _bl(x, y, win, o["edge"])
    v = {}; why = {}
    if m.sum() < 5:
        return {"values": {}, "why": {"all": "window holds no data"}, "checks": []}
    area = float(np.trapezoid(ys[m], x[m])); height = float(ys[m].max())
    dip = -float(ys[m].min()) / height if height > 0 else 0.0
    edge_on_peak = dip > 0.1
    v["apex"] = _apex(x[m], ys[m])
    v["peak_is"] = area / r.is_a if r.is_a else None
    q = (x >= o["noise"][0]) & (x <= o["noise"][1])
    noise = float(np.std(np.diff(y[q])) / np.sqrt(2)) if q.sum() > 10 else float("nan")
    v["sn"] = height / noise if noise > 0 else None
    low_sn = v["sn"] is not None and v["sn"] < o["loq"]
    # area outside the main window, within the polymer region
    reg = tuple(o["region"])
    yr, mr = _bl(x, y, reg, o["edge"])
    pos = np.clip(yr, 0, None)
    a_reg = float(np.trapezoid(pos[mr], x[mr])) if mr.any() else 0.0
    inw = mr & (x >= win[0]) & (x <= win[1])
    a_in = float(np.trapezoid(pos[inw], x[inw])) if inw.any() else 0.0
    v["out"] = (1 - a_in / a_reg) if a_reg > 0 else None
    if sub:
        ms = m & (x >= sub[0]) & (x <= sub[1]); pk = np.clip(ys, 0, None)
        a_pk = float(np.trapezoid(pk[m], x[m]))
        v["sub"] = float(np.trapezoid(pk[ms], x[ms])) / a_pk if ms.sum() > 2 and a_pk > 0 else None
    # Đ and friends
    if cal is not None:
        h = np.clip(ys[m], 0, None); M = 10 ** cal.logM(x[m])
        if h.sum() > 0:
            mn = h.sum() / (h / M).sum(); mw = (h * M).sum() / h.sum()
            v.update({"D": mw / mn, "Mn": mn, "Mw": mw, "Mp": float(10 ** cal.logM(v["apex"]))})
        if win[0] < cal.vmin or win[1] > cal.vmax:
            why["cal"] = f"window {win[0]:.2f}–{win[1]:.2f} mL reaches outside the calibrated range ({cal.vmin:.2f}–{cal.vmax:.2f} mL)"
        if v.get("peak_is") is not None and v["peak_is"] < o["min_peak_is"]:
            for k in ("D", "Mn", "Mw", "Mp"):
                v[k] = None
            why["D"] = "n/a · peak < 2 % of IS"
        elif low_sn:
            for k in ("D", "Mn", "Mw", "Mp"):
                v[k] = None
            why["D"] = "< LOQ"
    else:
        why["D"] = "no calibration"
    if low_sn:
        why["rel"] = "< LOQ"
    if edge_on_peak:
        for k in ("D", "Mn", "Mw", "Mp"):
            v[k] = None
        why["D"] = why["rel"] = "window edge on the peak"
    # a second peak in the polymer region, outside the window
    checks = []
    if mr.any() and noise > 0:
        from scipy.signal import find_peaks
        xs = x[mr]; yy = np.convolve(np.pad(yr[mr], 4, mode="edge"), np.ones(9) / 9, "valid")
        pk, pr = find_peaks(yy, prominence=max(10 * noise, 0.02 * height))
        for i in pk:
            if win[0] <= xs[i] <= win[1]:
                continue
            checks.append(f"Second peak: at {xs[i]:.2f} mL, {100 * yy[i] / height:.0f} % of the main peak's height")
    if edge_on_peak:
        checks.insert(0, f"Window: the baseline runs through the peak (the trace drops {100 * dip:.0f} % of the "
                         f"peak height below it). Put both window edges on flat baseline.")
    v["noise"] = noise
    return {"values": v, "why": why, "checks": checks}


def analyse(runs, settings, cal=None):
    """All runs: per-run values, relative values against the ★ run of the same wavelength,
    and checks across wavelengths of one sample."""
    o = {**TAB_DEFAULTS, **{k: settings[k] for k in TAB_DEFAULTS if settings.get(k) is not None}}
    win = tuple(settings["window"]); sub = settings.get("subwin")
    out = {}
    for f, r in runs.items():
        a = analyse_run(r, win, cal, o, sub)
        a["checks"] = r.checks + a["checks"]
        out[f] = a
    # reference per wavelength: the ★ run, else the first one
    refs = settings.get("ref") or {}
    by_wl = {}
    for f, r in runs.items():
        by_wl.setdefault(r.wl, []).append(f)
    for wl, files in by_wl.items():
        ref = refs.get(wl) if refs.get(wl) in files else files[0]
        rv = out[ref]["values"]
        for f in files:
            v = out[f]["values"]
            v["ref"] = ref
            pi, pr = v.get("peak_is"), rv.get("peak_is")
            v["rel"] = (pi / pr) if (pi is not None and pr) else None
            v["shift"] = (v["apex"] - rv["apex"]) if ("apex" in v and "apex" in rv) else None
    # same sample, different wavelength: the polymer should elute at the same place (RI apex,
    # because at 280 nm the polymer can be nearly UV-silent)
    by_s = {}
    for f, r in runs.items():
        by_s.setdefault(r.sample, []).append(f)
    for smp, files in by_s.items():
        if len(files) < 2:
            continue
        ap = {f: runs[f].apex("ri", tuple(o["region"])) for f in files}
        med = float(np.median(list(ap.values())))
        for f in files:
            if abs(ap[f] - med) > 0.2:
                others = ", ".join(f"{runs[g].wl} nm {ap[g]:.2f}" for g in files if g != f)
                out[f]["checks"].append(f"Apex: {ap[f]:.2f} mL (RI), but the same sample's other runs are at {others} mL. Wrong file?")
    return out


def trace(r, norm, win, xlim=None, npts=1500):
    """Baseline-subtracted UV trace for the viewer/figure, normalised as asked."""
    x, y = r.v, r.raw["uv"]
    ys, m = _bl(x, y, tuple(win))
    if norm == "is":
        ys = ys / r.is_h
    elif norm == "max":
        mx = ys[m].max() if m.any() else 1.0
        ys = ys / (mx or 1.0)
    if xlim:
        k = (x >= xlim[0]) & (x <= xlim[1]); x, ys = x[k], ys[k]
    step = max(1, len(x) // npts)
    return x[::step], ys[::step]


FMT = {
    "D": lambda v, r: f"Đ {v['D']:.2f}" if v.get("D") is not None else None,
    "M": lambda v, r: (f"Mn {v['Mn']/1e3:.1f} k" if v.get("Mn") is not None else None),
    "rel": lambda v, r: (f"{100*v['rel']:.1f} % of {r}" if v.get("rel") is not None else None),
    "apex": lambda v, r: (f"apex {v['apex']:.2f} mL" if v.get("apex") is not None else None),
    "shift": lambda v, r: (f"{v['shift']:+.2f} mL" if v.get("shift") is not None else None),
    "out": lambda v, r: (f"outside {100*v['out']:.1f} %" if v.get("out") is not None else None),
    "sub": lambda v, r: (f"sub-window {100*v['sub']:.1f} %" if v.get("sub") is not None else None),
    "sn": lambda v, r: (f"S/N {v['sn']:.0f}" if v.get("sn") is not None else None),
    "Mw": lambda v, r: (f"Mw {v['Mw']/1e3:.1f} k" if v.get("Mw") is not None else None),
    "Mp": lambda v, r: (f"Mp {v['Mp']/1e3:.1f} k" if v.get("Mp") is not None else None),
}


def cell_text(res, key, ref_label):
    v, why = res["values"], res["why"]
    if key in ("D", "M", "Mw", "Mp") and why.get("D"):
        return {"D": "Đ", "M": "Mn", "Mw": "Mw", "Mp": "Mp"}[key] + " " + why["D"]
    if key == "rel" and why.get("rel"):
        return "< LOQ"
    t = FMT[key](v, ref_label)
    return t


def _fit_margins(fig, pad_mm=0.8):
    """Keep the figure at its exact size, but move the plot box in until tick labels and axis
    titles fit (long tick labels such as 0.003 need more room than 1.5)."""
    if len(fig.axes) > 1:
        fig.align_ylabels([a for a in fig.axes if a.get_visible()])
    W, H = fig.get_size_inches() * 25.4
    for _ in range(3):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        bb = [a.get_tightbbox(r) for a in fig.axes if a.get_visible()]
        x0 = min(b.x0 for b in bb) / fig.dpi * 25.4; y0 = min(b.y0 for b in bb) / fig.dpi * 25.4
        x1 = max(b.x1 for b in bb) / fig.dpi * 25.4; y1 = max(b.y1 for b in bb) / fig.dpi * 25.4
        sp = fig.subplotpars
        l = sp.left + (pad_mm - x0) / W; b = sp.bottom + (pad_mm - y0) / H
        rt = sp.right - (x1 - (W - pad_mm)) / W if x1 > W - pad_mm else sp.right
        tp = sp.top - (y1 - (H - pad_mm)) / H if y1 > H - pad_mm else sp.top
        if abs(l - sp.left) < 1e-3 and abs(b - sp.bottom) < 1e-3 and rt == sp.right and tp == sp.top:
            break
        fig.subplots_adjust(left=l, bottom=b, right=rt, top=tp)


def make_figure(runs, res, settings, out, name="gpc"):
    """The figure as set in the tab: Overlay (runs at one wavelength) or Sample (one sample,
    panel per wavelength), exact size in mm, PDF/SVG/PNG + CSV of what is plotted."""
    st = dict(STYLE)
    font = float(settings.get("font_pt") or 7); line = float(settings.get("line_pt") or 0.8)
    st.update({"font.size": font, "lines.linewidth": line, "legend.fontsize": font * 0.9,
               "axes.linewidth": max(0.4, line * 0.6), "xtick.major.width": max(0.4, line * 0.6),
               "ytick.major.width": max(0.4, line * 0.6), "xtick.major.size": 2.5, "ytick.major.size": 2.5})
    w_mm, h_mm = (settings.get("size_mm") or [85, 55])
    norm = settings.get("norm", "is"); win = settings["window"]
    xlim = settings.get("xlim"); ylim = settings.get("ylim")
    labels = settings.get("labels") or {}; cells = settings.get("cells") or {}
    order = [f for f in settings.get("order") or runs.keys() if f in runs]
    ylab = {"is": "UV {wl} nm (IS = 1)", "max": "UV {wl} nm (max = 1)", "none": "UV {wl} nm"}[norm]

    def lab(f):
        r = runs[f]; t = labels.get(f) or r.sample
        ref = res[f]["values"].get("ref"); rl = labels.get(ref) or (runs[ref].sample if ref in runs else "")
        extra = [cell_text(res[f], k, rl) for k in cells.get(f, [])]
        extra = [e for e in extra if e]
        return t + (" · " + ", ".join(extra) if extra else "")

    cols = []
    with plt.rc_context(st):
        view = settings.get("view", "overlay"); layout = settings.get("layout", "stack")
        n = len(order)
        if view == "sample" and layout in ("stack", "grid") and n > 1:
            ncol = int(settings.get("ncols") or 2) if layout == "grid" else 1
            nrow = int(np.ceil(n / ncol))
            fig, axs = plt.subplots(nrow, ncol, figsize=(w_mm / 25.4, h_mm / 25.4), sharex=True, squeeze=False)
            panels = [(axs.flat[i], [f]) for i, f in enumerate(order)]
            for ax in list(axs.flat)[n:]:
                ax.set_visible(False)
        else:
            fig, ax = plt.subplots(figsize=(w_mm / 25.4, h_mm / 25.4))
            panels = [(ax, order)]
        L, R, B, T = 11.0, 4.0, 8.5, 2.5
        fig.subplots_adjust(left=L / w_mm, right=1 - R / w_mm, bottom=B / h_mm, top=1 - T / h_mm,
                            hspace=0.25, wspace=0.35)
        for pi_, (ax, files) in enumerate(panels):
            for i, f in enumerate(files):
                r = runs[f]
                x, y = trace(r, norm, win, xlim, npts=10 ** 9)
                c = (settings.get("colors") or {}).get(f) or PALETTE[order.index(f) % len(PALETTE)]
                one = len(panels) > 1
                if view == "sample":
                    ltxt = f"{r.wl} nm" + ((" · " + lab(f).split(" · ", 1)[1]) if " · " in lab(f) else "")
                else:
                    ltxt = lab(f)
                ax.plot(x, y, color=c, label=ltxt)
                cols += [(f"{r.sample}_{r.wl}nm_volume_mL", x), (f"{r.sample}_{r.wl}nm_{norm}", y)]
            if xlim: ax.set_xlim(*xlim)
            if ylim: ax.set_ylim(*ylim)
            if view == "sample" and len(panels) > 1:
                r = runs[files[0]]
                ax.set_ylabel(ylab.format(wl=r.wl))
                ax.text(0.98, 0.95, lab(files[0]).split(" · ", 1)[1] if " · " in lab(files[0]) else "",
                        transform=ax.transAxes, ha="right", va="top", fontsize="small")
                if pi_ == 0:
                    ax.text(0.02, 0.95, labels.get(files[0]) or r.sample, transform=ax.transAxes, ha="left", va="top")
            else:
                wls = sorted({runs[f].wl for f in files})
                ax.set_ylabel(ylab.format(wl="/".join(wls)) if view != "sample" else ylab.format(wl="").replace("UV  nm", "UV"))
                if settings.get("legend", True):
                    ax.legend(frameon=False, handlelength=1.2, borderaxespad=0.2)
                if view == "sample":
                    ax.text(0.02, 0.95, labels.get(files[0]) or runs[files[0]].sample, transform=ax.transAxes, ha="left", va="top")
        for ax in fig.axes:
            if ax.get_visible() and (ax.get_subplotspec() is None or ax.get_subplotspec().is_last_row()):
                ax.set_xlabel("Elution volume (mL)")
        _fit_margins(fig)
        out = Path(out); out.mkdir(parents=True, exist_ok=True)
        files = []
        for ext in ("pdf", "svg", "png"):
            fig.savefig(out / f"{name}.{ext}", dpi=600 if ext == "png" else None)
            files.append(f"{name}.{ext}")
        plt.close(fig)
    with open(out / f"{name}.csv", "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow([h for h, _ in cols])
        nmax = max(len(c) for _, c in cols)
        for i in range(nmax):
            wr.writerow([f"{c[i]:.5g}" if i < len(c) else "" for _, c in cols])
    files.append(f"{name}.csv")
    return files


def write_summary(runs, res, settings, cal, out, name="gpc"):
    """One row per run with every value, how it was made, and the explanation text."""
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    win = settings["window"]
    rows = []
    for f, r in runs.items():
        v, why = res[f]["values"], res[f]["why"]
        ref = v.get("ref")
        rows.append({"file": f, "sample": r.sample, "uv_nm": r.wl, "window_mL": f"{win[0]:.2f}-{win[1]:.2f}",
                     "calibration": cal.name if cal else "",
                     "IS_found_mL": round(r.is_raw["uv"], 3), "IS_ref_mL": r.is_ref, "volume_factor": round(r.k, 5),
                     "D": v.get("D"), "Mn": v.get("Mn"), "Mw": v.get("Mw"), "Mp": v.get("Mp"),
                     "D_note": why.get("D", ""), "apex_mL": v.get("apex"), "shift_vs_ref_mL": v.get("shift"),
                     "peak_area_over_IS_area": v.get("peak_is"),
                     "relative_amount_vs_ref": v.get("rel"), "reference_run": runs[ref].sample + " " + runs[ref].wl + " nm" if ref in runs else "",
                     "outside_main_peak": v.get("out"), "sub_window_fraction": v.get("sub"),
                     "S_N": v.get("sn"), "checks": " | ".join(res[f]["checks"])})
    with open(out / f"{name}_summary.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, list(rows[0])); wr.writeheader()
        for row in rows:
            wr.writerow({k: (f"{x:.5g}" if isinstance(x, float) else x) for k, x in row.items()})
    with open(out / f"{name}_how.txt", "w", encoding="utf-8") as fh:
        fh.write("GPC tab, Lab Toolkit: how these numbers were made\n\n")
        for t, body in HOW_TEXT:
            fh.write(f"{t}\n  {body}\n\n")
        fh.write("Settings\n")
        for k in ("view", "norm", "window", "subwin", "region", "noise", "xlim", "ylim", "size_mm", "font_pt", "line_pt"):
            fh.write(f"  {k}: {settings.get(k)}\n")
        if cal:
            fh.write("\n" + cal.describe() + "\n")
    return [f"{name}_summary.csv", f"{name}_how.txt"]


if __name__ == "__main__":
    main()
