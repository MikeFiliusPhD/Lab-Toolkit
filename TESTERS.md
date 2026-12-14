# Trying out Lab Toolkit — a short guide

Thanks for testing. This runs entirely on your own machine; nothing is uploaded
anywhere. It takes about five minutes to get going.

If something is confusing, that is the bug — tell Mike rather than working around it.

---

## 1. Install

Put the whole folder somewhere, e.g. `~/Documents/Lab_Toolkit`. In Terminal (Mac) or
Command Prompt (Windows):

```
cd ~/Documents/Lab_Toolkit
python3 mstool_server.py
```

(Windows: `python mstool_server.py`.)

Your browser opens at `http://localhost:8800`. Leave that window open while you work;
Ctrl+C stops it. The first run may install a few Python libraries, which takes a minute.

**Mac**: don't double-click `start_tool.command` unless you have run
`xattr -dr com.apple.quarantine ~/Documents/Lab_Toolkit` first — recent macOS moves
unsigned downloaded scripts to the Trash rather than just blocking them.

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

- **Mass (Da)** — optional. Leave it blank and you still get purity and a spectrum.
  Fill it in and the tool checks found against calculated.
- **Mode** — leave on auto. It picks peptide (deconvolute the charge envelope) over
  2500 Da and small molecule (label adducts) below.
- **Peak (min)** — which chromatographic peak the figure is about. Auto takes the
  largest by area; the dropdown lists the others with their areas if auto picked wrong.

Press **Make figures**. Results appear as a table — click any row to see its figure,
click a heading to sort. Anything that needs a look is listed first.

### The sidebar, briefly

**Main peak chosen from** is the one that matters. It decides *where* the main peak
is, not what gets analysed — both traces are always used, UV for purity and MS for
identity. Auto uses UV when the sample has it.

**Lab journal detail** on gives you adduct assignments, satellite labels and impurity
spectra. Off gives you a clean figure for a paper.

**Advanced layout settings** has page size, margins, fonts and colours. Defaults are
A4 portrait, 20 mm margins.

Your settings are remembered in your browser. There's a reset button at the bottom of
Advanced.

---

## 4. Things worth telling us

- Anything you expected to be able to do and couldn't find
- Any number that looks wrong — especially a purity you can check against
  LabSolutions, since that comparison is the best test we have
- Any sample that fails, with the file if you can share it
- Wording that made you guess

### One known judgement call

Purity is counted **by peak height** by default, which reproduces what LabSolutions
reports. Switching to **area** in UV settings counts broad, short peaks that height
misses — on our test compound that is the difference between 98.8 % and 95.4 %. Area
is arguably the more honest number; height is what your records already say. If you
have a compound where the two differ a lot, we'd like to know.

---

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

Kinetics is new in v1.23 (see the MANUAL): fill in the reaction, drop all time points of all
conditions together, check the times and conditions, follow the reaction. PAMPA is still hidden.

---

## Troubleshooting

**"Port 8800 is already in use"** — it's already running; open
`http://localhost:8800/` or close the other Terminal window.

**Page looks stale after an update** — reload with Cmd+Shift+R / Ctrl+F5.

**A file is refused** — see section 2. Send it to Mike.

**A figure looks wrong** — the Terminal window prints what it detected for every
sample. That line usually explains it, and it's the most useful thing to send us.
