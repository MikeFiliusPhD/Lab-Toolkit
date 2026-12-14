# Trying out Lab Toolkit — a short guide

Thanks for testing. This runs entirely on your own machine; nothing is uploaded
anywhere. It takes about five minutes to get going.

If something is confusing, that is the bug — tell Mike rather than working around it.

---

## 1. Install

Follow **[INSTALL.md](INSTALL.md)** (about 15 minutes the first time): download from GitHub,
unpack into its own folder, make the start file double-clickable, double-click it. Your browser
opens at `http://localhost:8800`. Leave the text window open while you work; **Quit** (top right)
stops the tool. New versions announce themselves in a blue bar: click **Update now**.

---

## 2. What you need

Just the files from the instrument — no converting:

```
Shimadzu   MySample.lcd                          MS and UV in one file
SCIEX      MySample.wiff + MySample.wiff.scan    both, always together
```

A `.wiff` on its own contains no spectra; the `.wiff.scan` has to come along. A `.wiff`
that holds several injections turns into one row per injection.

If a file is refused ("does not reproduce the stored TIC"), it was acquired in a mode
the built-in reader has not been checked on (MS/MS, IDA …). Tell Mike and send the file;
in the meantime an `.mzML` made with msconvert still works.

---

## 3. Compound: making figures

Open **Compound** and drop your files on the page. Each sample becomes a row.

- **Exact mass** and/or **MW** — optional. ChemDraw's *Exact Mass* (monoisotopic) and *Molecular
  Weight* (average); a **Formula** fills both. Leave them blank and you still get purity and a
  spectrum; fill one in and the tool compares found with calculated.
- **Integrate** — the retention-time window for this sample only; blank uses the automatic choice.

Press **Make figures**. Results appear as a table (RT, purity, mass found, notes) — click a row
to see its figure.

If the automatic peak is not the one you mean (it only works reliably for very pure
compounds), use **Select peak by hand**. The automatic window shows as band 1 on the TIC (or a
UV trace). Edit it on the plot: drag an edge to widen or narrow a band, drag the band to move
it, **×** above it removes it, and dragging across empty space adds a new band. Exact times can
be typed in the boxes under the plot. Press **Redo this sample**, then **Lock and next →**. A
locked sample is kept as it is and is not redone by Make figures. **Back to automatic** undoes
the hand-picking.

Several bands make one report per sample: **A** is the chromatogram overview, **B** is band 1,
**C** band 2, and so on, each with its spectrum and mass panel. On the preview, **✕** at the
top right of a spectrum or mass panel leaves it out and the other fills that row; **+ mass** or
**+ spectrum** puts it back. The results table has one row per sample, with the extra peaks
listed in it.

**Main-figure panel** (button next to the preview): the TIC or UV with the deconvoluted mass
as an inset or beside it, for a paper. Set width and height in mm, font and line in pt; download
PDF, SVG or PNG (600 dpi) at exactly that size.

### The sidebar, briefly

**On the figure** switches panels on and off: the UV trace (and at which wavelength), the
chromatogram (TIC), the method/instrument line, deconvolution, labels on other m/z peaks above a
threshold, and *Lab journal: Δ to the main mass* (on for your notebook, off for a paper).
**Advanced layout** has page size, margins, fonts and colours. Your settings are remembered in
your browser; **Reset settings** puts them back.

---

## 4. Things worth telling us

- Anything you expected to be able to do and couldn't find
- Any number that looks wrong — especially a purity you can check against
  LabSolutions, since that comparison is the best test we have
- Any sample that fails, with the file if you can share it
- Wording that made you guess

## 5. The XIC tab

For extracted ion chromatograms. First choose, at the top, what you are asking:

- **One run, a list of compounds** — which of my compounds are in this injection,
  where do they elute, and how big is each?
- **Several runs, a few compounds** — how do my compounds change across fractions,
  time points or conditions?

Then drop the run(s), and on the right enter the compounds: a name and the **exact
(monoisotopic) mass**, or a formula. Up to 10. You can paste two columns straight from
Excel. Press the blue button.

You get a figure with every trace on one scale (small ones get a labelled zoom), a
table of retention time, area and S/N, and CSVs to download.

Worth knowing while testing:

- **Areas compare one compound across runs.** Two different compounds' areas are not
  amounts — how well each ionises matters as much as how much is there. If that
  surprises you on your data, tell us.
- A compound below S/N 10 is **n.d.**, not a small number. If something you know is
  there comes back n.d., check the mass first (exact, not average), then tell us.
- In a series, the runs are ordered by the number in their name (F5 before F10);
  use the arrows if that is wrong.

## 6. The other tabs

**Kinetics** — fill in the reaction, drop all time points of all conditions together, check the
times and conditions, follow the reaction. **BLI** — drop the Octet experiment folder.
**GPC** — drop the WinGPC exports with the calibration. **Structure** — a 3D viewer for PDB,
AlphaFold, Boltz or BindCraft structures, with figure looks, binder–target contacts and PNG
export. XIC, GPC and Structure have a **How this tab works** panel at the top.

---

## Troubleshooting

**"Port 8800 is already in use"** — it's already running; open
`http://localhost:8800/`, or stop the other copy with **Quit** in its page.

**Page looks stale** — reload with Cmd+Shift+R / Ctrl+F5. See also the troubleshooting table in
INSTALL.md.

**A file is refused** — see section 2. Send it to Mike.

**A figure looks wrong** — the Terminal window prints what it detected for every
sample. That line usually explains it, and it's the most useful thing to send us.
