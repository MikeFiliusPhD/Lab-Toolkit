# Lab Toolkit

LC-MS, BLI, GPC and 3D-structure analysis, with figures, straight from the instrument's files.
Runs on your own computer in the browser; your data never leaves it.

## 0. Installing and updating — start here

**New user? Follow [INSTALL.md](INSTALL.md)** (Windows and macOS, about 15 minutes the first time).
In short:

1. **Download:** green **Code** button on this page → **Download ZIP**. No GitHub account needed.
2. **Unpack** into a folder of its own, outside OneDrive/iCloud: `C:\Users\<you>\Lab-Toolkit` or `~/Lab-Toolkit`.
3. **Make it double-clickable, once:** Windows: *Unblock* the zip before unpacking (Properties).
   macOS: in Terminal, `xattr -dr com.apple.quarantine ~/Lab-Toolkit` and
   `chmod +x ~/Lab-Toolkit/start_tool.command` — **before** the first double-click, or macOS may move
   the start file to the Trash.
4. **Start:** double-click `3_start_tool.bat` (Windows) or `start_tool.command` (macOS). The first
   start installs the Python libraries it needs; then the browser opens. **Quit** is at the top right.
5. **Updates install themselves:** when a new version is out, a blue bar offers **Update now**.

Your working files (`_sessions/`) and anything of your own in the folder are never touched by an
update. Problems or wishes: tell Mike.

**Tools:** **Compound** — one sample, purity from UV and identity from MS, as a figure
for the SI. **XIC** — extracted ion chromatograms for a list of compounds, in one run or
across a series of runs, with the area of each. **Kinetics** — conversion over time under one or more conditions. **BLI** — Octet
biolayer interferometry: kinetics, single-concentration screens and competition (IC50),
read from the experiment folder. (PAMPA is parked; see below.)

## 1. Data in

| instrument | drop this | what comes out of it |
|---|---|---|
| Shimadzu LCMS-2020 | `run.lcd` | MS scans, UV channels (214, 254 nm …), sample name, method, run date |
| SCIEX X500R QTOF | `run.wiff` **and** `run.wiff.scan` | MS scans; one row per injection if the file holds several |
| anything else | `run.mzML` (+ `run_UV.csv` / LabSolutions `.txt`) | as before |

No ProteoWizard, no R, no conversion PC. The raw files are decoded by `raw_reader.py`
(numpy only) and checked on opening: each scan's intensities must add up to the TIC the
instrument stored, or the file is refused rather than read wrongly. Verified point for
point against msconvert and chromConverter on lab files (1.2 M Shimadzu peaks and 55 M
QTOF points identical; Compound results identical).

Not read directly (refused with a message — convert these with msconvert, then drop
the mzML): QTOF MS/MS, IDA and other multi-experiment methods, `.wiff2`-only
acquisitions, Shimadzu profile-mode or PDA data. The old converters are kept in
`fallback/` for exactly that.

BLI: drop the **Octet experiment folder** as the Octet saved it (one `.frd` per sensor,
plus the `.fmf` method), or a `.zip` of it. No export needed.

## 2. Install (any OS, Python ≥ 3.11)

```
pip install numpy scipy matplotlib
```

`lxml` is only needed for mzML input.

## 3. Run

In the browser (recommended):
```
python3 mstool_server.py          # opens http://localhost:8800
```

Command line, Compound figures:
```
python3 lcms_fig.py sampleS1_column2.lcd --mass 10751.40 --name sample S1
python3 lcms_fig.py Combined.wiff#2                     # 2nd injection in a .wiff
python3 lcms_fig.py path/to/folder                      # every .lcd / .wiff / .mzML in it
python3 lcms_fig.py config_example.toml                 # batch with a style "wishlist"
```

Command line, XIC:
```
python3 xic.py libL_F9.lcd --compound "Product=720.364" --compound "Impurity=C38H58N6O7"
python3 xic.py libL_column1.wiff --series --compound "Product=720.364" --compound "Impurity=682.4165"
```

Check the reader against your own msconvert output at any time:
```
python3 tests/check_reader.py run.lcd run.mzML [run_UV.csv]
```

## XIC

Switch at the top of the tab between **one run, a list of compounds** and **several
runs, a few compounds**. Compounds go in as exact (monoisotopic) mass or formula, typed
or pasted from Excel, up to 10. Every protonated charge state inside the scan range
that carries signal is summed, with the whole isotope envelope; Na⁺/K⁺/NH₄⁺ optional.
All traces share one intensity scale, small ones get a labelled zoom, and retention
time, area and S/N are printed in every panel. In a series, each compound's
integration window is set in the run where it is strongest and applied to all runs.
Output: figure (PNG/PDF), areas, per-ion areas, compounds × runs matrix, traces (CSV).
See `MANUAL.md` for what an area can and cannot be compared with.

## How the numbers are made

- **TIC peaks:** scipy peak finding (≥ 5 % of max by default). Spectra are summed over the FWHM, or over `rt_window` per sample if you set one.
- **Main species:** a charge-state score over a mass grid, weighted by how complete the charge ladder is. This avoids 2M and M/2 artefacts.
- **Found mass:** the centroid of the deconvoluted peak, i.e. average mass, so compare it with the calculated **average** mass. The per-charge-state envelope centroids are also reported (mean ± SD) in the summary.
- **Satellites:** peaks ≥ 5 % of the main peak within ±1000 Da (`mass_window`) are matched to a delta list (adducts, protecting groups, ± every residue). Sums of two observed shifts are also recognised (e.g. +tBu, +K/Q). Tolerance is 1 Da for profile (QTOF) data and 2.5 Da for centroid (single-quad) data. A label is a suggestion, not an assignment. Switch assignments off for papers with `label_assignments = false` (or `--no-assignments`); `label_satellites = false` leaves only the main mass.
- **Vendor quirks handled:** centroid (LCMS-2020) vs. profile (QTOF) data, several injections in one .wiff; for mzML input also Shimadzu time in seconds and "ms level 0" scans.

- **UV purity:** drift-following baseline (asymmetric least squares), peaks ≥ 0.5 % of the largest within
  2 min → end − 1 min (void and wash excluded; peaks cut off by those limits are ignored). Area % of the peak
  matching the MS peak. LabSolutions' own value for the same channel is reported next to it (8132: 98.83 % vs
  98.85 %). The UV→MS detector delay (~1.3 s on the LCMS-2020) is reported, not shifted.
- **Small molecules:** ions are matched to [M+H]⁺, [M+Na]⁺, [M+NH₄]⁺, [M+K]⁺, [M+2H]²⁺, [2M+H]⁺, [2M+Na]⁺,
  [M+H−H₂O]⁺. Isotope peaks are skipped. Give `mass_mono` to get Δ vs calculated.

- **Impurities (lab journal):** for each UV impurity ≥ 0.1 area % the MS scans under that peak are summed
  (shifted by the UV→MS delay), flanking background is subtracted, and only ions whose extracted-ion trace
  actually peaks at that retention time are kept (removes solvent ions and tailing of neighbouring peaks).
  Each ion is read as [M+H]⁺/[M+Na]⁺/[M+NH₄]⁺/[M+2H]²⁺ of an impurity and compared with the product:
  same mass → "isomer of M?", otherwise ±O, ±H₂O, ±CH₂, ±2H, ±CO₂, ±tBu/Boc/Fmoc/Trt/Bn, Cl/Br/I/F→H,
  +TFA/HCOOH/MeOH/MeCN … or a species you list under `known` (matched by name). Unexplained ions show Δ
  only when ≥ 10 %. These are suggestions to check, not assignments. Example 8132: impurity at 8.12 min
  (1.2 %) = m/z 527.15, same as the product → isomer, with a co-eluting +H₂O species (545.2).
  `show_impurities = false` / `--no-impurities` for papers.

## Kinetics  *(new in v1.23)*

The **Kinetics** tab follows a reaction over time, under one or more conditions, and
answers: *how far did it get, and how fast, under each condition?*

1. **Fill in the reaction** at the top: **A + B → P** or **A → P** (cyclisation,
   deprotection …), with the exact mass or formula of each species and the equivalents
   of each starting material. Side products are optional and are followed raw only.
2. **Drop all time points of all conditions at once** (.lcd, .wiff + .wiff.scan, .mzML).
   Time and condition are read from the names (`…_low_t60`, `…_high_t8h` → condition
   *low* / *high*, 60 / 480 min) and can be edited. A bare `t` number is minutes.
   The acquisition time is shown only for reference: quenched aliquots are often
   injected later.
3. **Follow the reaction.**

**How conversion is read.** From the ratio of a starting material to the product *within
each injection*: f = (P/r) / (P/r + X). A ratio does not care how much was injected,
and when X and P co-elute (as peptide conjugates usually do) ion suppression cancels
too. The starting material that co-elutes with the product is used by default; the
equivalents turn it into conversion of the **limiting** starting material (1.0 eq azide
against 1.1 eq peptide: azide converted = 1.1 × peptide converted). *r* — how much
brighter the product is than X — comes from mass balance across all runs (one slope,
its own start per condition), or type it from a calibration injection.

When only one species can be seen (a small reagent below the scan range, say), the tool
falls back to that species alone and says that this carries injection scatter.

**What comes out:** a summary figure (a: conversion of the limiting starting material,
one line per condition, light → dark in the order you set; b: the other starting
material left), a **checks** figure (c: mass balance by MS; d: on the Shimadzu, the UV
of the peak that holds starting material and product), one **raw** figure per condition
(XICs of every time point + area vs time, log axis by default), the numbers per run as
CSV, and a note of how everything was worked out.

A run whose peak sits just outside its window (it eluted late) is flagged, with a
one-click "leave it out". Left-out runs stay on the figures as open circles.

Not in this version: rate constants (first or second order), untargeted search for new
masses, reading the scheme from ChemDraw.

## PAMPA quantification  *(parked in v1.20 — open with `?all=1`)*

The **PAMPA** tab is a separate job from figure making: it takes a folder of mzML
wells and reports each acceptor as a percentage of the control.

**Naming.** A role is read from the end of the filename as a letter plus a replicate
number — `C1` control, `A1` acceptor, `D1` donor, `B1` blank:

```
PAMPA3_S1_C1.mzML      control / reference  (the 100 % anchor)
PAMPA3_S1_A1.mzML      acceptor, replicate 1
PAMPA3_S1_D1.mzML      donor     (optional, gives a mass balance)
PAMPA3_S1_B1.mzML      blank     (optional, subtracted from everything)
```

The digit is required. A bare `_D` is ambiguous — donor, or duplicate? — so it is
left unassigned rather than guessed at, and you set it in the table. Everything is
editable there regardless of how the files are named; the rule only saves typing.

**What it measures.** You give the neutral mass and tick the adducts to sum. The
analyte peak is found *and sized* in the control using the same peak finder the
figures use — fitted baseline, edges walked out to the neighbouring valleys — and
that same window is then integrated in every well. Anchoring to the control is what
makes the replicates comparable: a well with almost no compound must not be allowed
to find its own noise maximum.

**You get a figure too**: every well's extracted ion chromatogram on one axis with
the integrated window shaded, and the bar chart below it. That is how you check the
window is on the peak and that the acceptors have real signal rather than noise. The TIC area is reported in
a parallel column because some labs integrate that instead.

**They are not the same measurement.** The TIC includes everything that eluted. When
the analyte is a small part of the chromatogram, the TIC mostly tracks matrix and
gradient — and it will look *more* reproducible than the real measurement while being
wrong, because matrix is nearly identical in every well. The tool flags it when the
two disagree by more than a factor of two. On the test set they gave 4 % and 44 %.

**Papp** (optional) needs donor and acceptor volumes, membrane area and incubation
time, and uses the standard equation with the equilibrium correction:

```
Papp = -ln(1 - C_A/C_eq) · V_D·V_A / ((V_D + V_A)·A·t)      C_eq = C_D0·V_D/(V_D + V_A)
```

It returns nothing, with a warning, when the acceptor is at or past equilibrium —
at that point the experiment cannot tell you a rate.

Results come back as a table, a bar chart and `pampa_results.csv`. The first run
reads every file in full (about 30 s per 350 MB QTOF file); results are cached, so
changing roles, the window or the Papp numbers afterwards is instant.

## Known limits

- Monoisotopic mass isn't determined yet. The QTOF data is isotope-resolved, so an averagine fit is possible for v2.
- Impurity analysis is for small molecules; for peptides the satellites in the deconvoluted spectrum
  already cover co-eluting species (per-impurity deconvolution is a possible next step).
- No UV for SCIEX data (the X500R has no UV detector).
- PAMPA still expects mzML files; it moves onto the raw reader and the XIC engine when it is
  un-parked.
- Labels are placed automatically and dropped if there's no room (noted in the log and kept in the summary). Fine-tune in Illustrator or Inkscape if needed; PDF and SVG text stays editable.
