# Lab Toolkit — what everything means

`TESTERS.md` covers installing and running. This covers **what the numbers mean, where
they come from, and when not to trust them**. Read it once; come back to the warnings
section when something looks odd.

Six tools are on the start page: **Compound** (one sample, purity and identity),
**XIC** (extracted ion chromatograms for a list of compounds, in one run or across a
series), **Kinetics** (conversion over time, one or more conditions), **BLI** (Octet
binding kinetics and competition), **GPC** (WinGPC runs normalised to the internal standard)
and **Structure** (3D structures with Mol*). XIC, GPC and Structure also have a **How this tab
works** panel that lists what the tab does to your data, in order.

## Where the data comes from

The tool reads the instrument's own files: a Shimadzu **`.lcd`** (MS *and* UV in one
file) or a SCIEX **`.wiff` with its `.wiff.scan`**. No ProteoWizard, no R, no
conversion PC. A `.wiff` holding several injections shows up as one row per injection.

Every file is checked as it is opened: the intensities read from each scan must add
up to the total ion current the instrument stored for that scan. A file that fails is
refused with a message, never read wrongly — convert that one with msconvert and drop
the `.mzML` in instead, which still works exactly as before. Checked against msconvert
and the old R route on files from the lab: identical spectra, identical UV, identical
Compound results.

---

# Compound

## The figure, panel by panel

**A — UV trace.** The UV chromatogram, read from the `.lcd` (or from a LabSolutions
export / `_UV.csv` next to an mzML). The filled peak is
the one the tool calls your product; the percentage is its share of the integrated
area. Other peaks above the threshold are labelled with their retention time and share.

**B — TIC.** Total ion current. The shaded band is **the scans averaged
to make panel C**, taken across the peak's half-height. It deliberately covers less
than the whole peak: averaging a long tail into the spectrum mixes in whatever else is
eluting. The caption on the panel says how many seconds were averaged. You can also
shade the peak foot to foot (Options → *Shade the whole peak behind it*), off by
default because the foot is measured at 1 % of peak height and on a tailing peak that
runs well past where the peak looks finished.

**C — mass spectrum** over that window, with the identified ion labelled on its peak
and the neutral mass in the corner.

**D — impurity spectrum**, if an impurity is large enough to be worth one.

## Purity

UV area of the main peak ÷ total integrated UV area, as a percentage. Three things
change it, and all three are visible on the figure:

**The integration window.** Shown in the caption (`2.00–14.00 min`). Anything outside
it is not in the numerator or the denominator.

**The peak threshold.** Peaks below it are not counted as impurities. Options → *Ignore
peaks below*.

**Which wavelength.** One wavelength owns the purity number. Others can be overlaid for
context but are never integrated — a purity averaged over wavelengths means nothing.

> **Purity is a lower bound when the peak is saturated.** If the detector runs out of
> linear range the main peak's area is clipped while the impurities' are not, so the
> real purity is *higher* than reported. The tool says so on the figure. The only fix
> is to inject less. It detects this by comparing the peak's width at 99 % of its apex
> against the width its own FWHM implies — compression shows up long before the trace
> flattens into a visibly straight line.

## Background — and the between-peaks number

A chromatogram sits on a rising background: at 214 nm the formic acid and acetonitrile
absorb strongly, so the trace climbs through the gradient whether or not anything is
eluting. That background is in the denominator of every purity number, so how it is
removed matters as much as where you integrate.

Options -> UV settings -> **Background**:

| | what it does |
|---|---|
| estimate it from the trace *(default)* | ALS - follows the drift, guessing where the baseline would be |
| measure it from a blank run | subtract a blank you nominate |
| flat (median) | a constant |
| none | the raw trace, so you can see what the correction is doing |

Choose **blank** and a file picker appears listing everything in the session, with
anything named `blank` offered first. A blank `.lcd` works, and so does a loose
`_UV.csv`. Whichever file you pick stops being integrated as a sample.

**Between-peaks %** is how this gets judged. It is how far above zero the trace sits
*between* the peaks, as a share of the tallest one. On a clean trace it is under 1 %.
High means the correction left a pedestal: peaks found on that pedestal are not real,
and the purity is sitting on a denominator that is partly background.

> **A blank is not automatically better than an estimate.** On `libL_sample` against
> a blank run 20 h later, the blank gave 2.6 % at 254 nm where the estimate gave
> 21.9 % - and 10.5 % at 214 nm where the estimate gave 8.1 %. Same two files,
> opposite verdicts. **Run both and keep whichever gives the lower number.** The tool
> will not choose for you, because on this evidence it would be wrong about half the
> time.
>
> A blank at the start of each sequence - same day, same solvents, same column state -
> is what removes the question.

Two things the tool now does for you. A blank is **aligned to the sample** before it is
subtracted: the detector autozeroes at each injection, so two runs sit at different
offsets even when tracing the same background, and subtracting one raw adds that
offset to everything. And the blank's **wavelength is matched to the sample's**, rather
than taking whichever channel the blank happened to list first.

The number is on the figure and in `summary.csv` as `uv_between_peaks_pct`, next to
`uv_baseline_mode` and `uv_snr`.

**It cannot tell a bad baseline from real unresolved material.** A broad hump of
genuinely co-eluting stuff raises the trace between peaks exactly as a failed
correction does. Cross-check against the TIC: on library L at 214 nm the TIC rises 1.7x
across the gradient while the UV rises 28x, which says that hump is mostly solvent.

## The integration window

Default **2 min to end − 1**. The first two minutes are injection solvent on these
methods, and the last minute is the wash.

**It is never moved for you.** Whatever the box says is what was integrated.

**Per sample.** The *Integrate* column in the file table overrides the Options default
for that row only. Blank inherits, and shows the inherited window as grey placeholder
text. Type `0-14` for a window, or a single number for just a start. This matters
because one window is rarely right for a whole plate — a polar compound coming off at
0.97 min needs `0-14` while everything beside it needs the front excluded. Each sample
keeps its own window in one render and in one `summary.csv`.

**The solvent-front check.** If you gave a mass, the tool looks for your compound in
the first two minutes. If a meaningful amount is there it says so on the figure —
*"85 % of the compound is before 2 min — widen the window?"* — and leaves the window
alone. Retention time cannot tell an unretained compound from injection solvent; only
the compound's own mass can. With no mass given there is no check and the default
stands.

## Masses

**Type the MW from ChemDraw.** That is the *average* mass; the instrument measures
*monoisotopic*. They differ by about 0.0007 × mass — 0.4 Da at 540, 1.2 Da at 1700 —
and more when there is chlorine, bromine or sulfur about (SMMcK-4-27, C24H28Cl2N4O4S,
is 1.35 Da apart). The tool treats what you type as a **starting point**, finds the
real mass in the spectrum near it, and tells you how far it moved. A genuinely wrong
mass still finds nothing rather than being quietly fixed.

**A formula is better than a number** — it gives both masses exactly. Type it in the
Formula column, or drop the ChemDraw `.cdxml` in with your data and it is read
automatically, matching on filename.

## Charge states, and why a mass could come back halved

A 1+ and a 2+ ion of one compound sit at exactly the same two m/z as `[M+H]+` and
`[2M+H]+` of a compound with **half** that mass. The peak positions are identical; no
amount of staring at them separates the two readings. The same trap runs through the
other adducts - `[M+H]+` with `[M+Na]+` is indistinguishable from `[2M+H]+` with
`[2M+Na]+` of half the mass.

What separates them is the **isotope spacing**: a singly charged envelope steps in
whole daltons, a doubly charged one in halves. The tool reads that first. Where the
instrument has merged the half-dalton steps and the spectrum genuinely cannot say, it
takes the reading that needs no dimer - one fewer exotic species to invoke.

So if a reported mass looks like exactly half of what you expect, look at panel C for
whether the isotope peaks under the base ion are one dalton apart or a half.

## Deconvolution

Only runs when **more than one charge state is actually present**. One charge state
carries no information about charge, so a deconvoluted mass from it would be an
assumption dressed as a measurement. When it refuses, the reason says *"only the 1+ ion
is present"*, never "small molecule" — the distinction matters, because a small
molecule with several charge states can be deconvoluted and a peptide with one cannot.

---

# XIC

Extracted ion chromatograms for a list of compounds. Two questions, chosen with the
switch at the top of the tab:

| | **One run, a list of compounds** | **Several runs, a few compounds** |
|---|---|---|
| question | which of these are in this injection, where, how big? | how does each compound change across fractions / time points / conditions? |
| figure | one row per compound, plus a bar of its area | one row per compound, every run overlaid light → dark, plus a bar per run |
| window | each compound finds its own peak | set once per compound, in the run where it is strongest, then integrated in every run |

## Compounds

Name plus **exact (monoisotopic) mass** — ChemDraw's "Exact Mass" — or a **molecular
formula**, from which the tool works out the mass. Up to 10. Paste a two-column list
straight from Excel; a header row is recognised and skipped.

## Which ions are summed

Every protonated charge state, [M+H]⁺, [M+2H]²⁺, [M+3H]³⁺ …, that falls inside the
run's scan range **and actually carries the compound's signal** at its retention
time (at least 1 % of its strongest charge state). A 720 Da compound on a 200–1000
scan therefore does not add the noise at m/z 241 (its 3+) to its area. Na⁺, K⁺ and
NH₄⁺ adducts are optional ticks. Every ion used is listed, with its own area, in
`*_ions.csv`.

The **whole isotope envelope** is summed, not only the monoisotopic peak — a 5.9 kDa
peptide has under 5 % of its signal there. On the QTOF that is a ±0.01 m/z window on
each isotope; on the LCMS-2020 one ±0.35 window over the envelope, because a
unit-resolution quad finds nothing at ±0.02.

## Detected or not

A compound counts as found when its peak is at least 10 × the noise around it
(Settings → *Detected if S/N ≥*). Below that it is reported as **n.d.**, its bar is
empty and no zoom is drawn — a magnified trace of noise looks exactly like a small
peak. A compound none of whose ions fall inside the scan range says so instead.

### How S/N is worked out (no blank needed)

Signal and noise both come from the compound's own XIC trace in the same run:

- **Signal** is the peak height: the apex (lightly smoothed, Gaussian σ = 1 scan) minus a
  straight baseline drawn from the peak's start to its end.
- **Noise** is the scan-to-scan scatter of the trace *outside* the peak. A smoothed copy
  (σ = 3 scans) is subtracted, so what is left is only the jitter. Its spread is taken as
  the median absolute deviation × 1.4826 (the robust equivalent of one standard
  deviation, not thrown off by a few spikes) and multiplied by 4, which is about the
  peak-to-peak height of the noise band. If 0.5 × the plain standard deviation of the
  jitter is larger, that is used instead.
- **S/N** = signal ÷ noise; below the threshold (default 10) the compound is Not found.

Other compounds' peaks in the same trace are smooth and are removed with the smoothed
copy, so a crowded trace (common on the LCMS-2020 with its ±0.35 Da window) does not count
as noisy. A blank run is not needed: the noise of an XIC is the instrument's own scatter,
present in every run. Vendor software (LabSolutions, SCIEX OS) measures noise in a region
you pick by hand, so its S/N can differ from ours by a factor of about 2.

The Kinetics tab uses a more cautious noise for its "detected" check: the range between the
5th and 95th percentile of the trace outside the peak, so there any other peak in the trace
counts as noise. That keeps its numbers identical to earlier versions.

## Reading the figure

All traces share **one intensity scale**, so the eye can compare them. A trace too
small to see at that scale gets a dashed, lighter copy marked with its factor
(*×20 zoom*); in a series one factor is used for a compound in every run, so the
dashed traces still compare. Retention time, area and S/N are printed in each panel.
In the series figure the bar charts each have their own scale; the numbers on the
bars carry the comparison.

## What an area is, and is not

The same compound across runs: that is what the series mode is for, and it holds on
either instrument. Two **different** compounds in one run: only with care. The area
reflects how well each one ionises as much as how much of it there is — on the library L
fractions an impurity was 27 % of the XIC area on the LCMS-2020 but 11 % on the QTOF,
and 7 % by UV. Neither MS number is an amount. Where UV is available it is the better
basis for "how much of each".

Two compounds whose isotope envelopes overlap at the same charge state are flagged:
each XIC then contains part of the other.

---

# Kinetics

## The reaction scheme

Fill it in before anything else: **A + B → P** or **A → P**, an exact mass or formula
for each species, and the **equivalents** of each starting material. The one with the
fewest equivalents is the **limiting** one; conversion is always reported for it. After
a run each box says what the MS saw: *seen*, *not detected*, or *outside the scan range*.

## Runs, conditions, times

Every run gets a **condition** and a **time** (minutes), read from its name and editable.
Conditions are coloured in one hue from light to dark, in the order shown above the run
list (‹ › to change it) — low / mid / high are recognised and put in that order.
Untick **Use** to leave a run out of the fit and the lines; it stays on the figures as an
open circle.

## How conversion is worked out

Within each injection: **f = (P / r) / (P / r + X)**, X a starting material, P the
product. A ratio inside one injection is independent of the injected volume; when X and P
co-elute it is also independent of ion suppression, because both see the same matrix at
the same moment. **Ratio with: automatic** picks the starting material that co-elutes
with the product, else the limiting one. f is the fraction of X converted; for the
limiting starting material it is f × eq(X) / eq(limiting).

**r** is how much brighter P is than X in the MS. Empty = from mass balance: X falls by
P / r as P rises, fitted with one slope for all conditions and a separate start for each
(conditions may start from different amounts). That **assumes nothing else is made**;
the checks figure shows how well it holds (the scatter is printed). A calibration
injection — a known mix of X and P — gives r without that assumption: type it in.

Conversion is fairly insensitive to r when r is near 1, but a single odd run can pull
the fit: on kinetics series K, one run with a late-eluting azide moved r from 0.73 to 0.92.

## The figures

- **Summary** — a: conversion of the limiting starting material per condition; b: the
  other starting material left, as % of the first time point (a condition without a
  first time point is compared with the mean of the others there — it says so).
- **Checks** — c: X area against P area. Points on their condition's dashed line = no
  loss beyond the product. A condition on a parallel line = a different MS response in
  that matrix (more ligand, more copper …), which the ratio method tolerates. Points
  bending away = material going somewhere else. d (Shimadzu): UV of the peak that holds
  X and P, integrated in one fixed window; it changes smoothly as P forms when the
  product absorbs differently (a pSar conjugate absorbs ~1.3× its peptide at 214 nm).
- **Raw · condition** — the XIC of every species at every time point, plus its area vs
  time. The log axis shows two or three orders of magnitude at once. A straight line
  there means first order only for A → P or with one partner in large (~10×) excess; at
  1.1–2 eq the reaction is second order and curves even when it is clean.

## When only one species is visible

Only a starting material → conversion = 1 − area / area at the first time point. Only the
product → % of its highest point. Both carry the injection-to-injection scatter (often
5–10 %) and cannot be compared between conditions with different additives.

## Same mass, or almost

If A and P have the same mass (isomerisation), the MS cannot tell them apart; if their
isotope envelopes overlap (disulfide, −2 Da, at a high charge on the LCMS-2020) each XIC
holds part of the other. Both are flagged before anything is reported.

---

# BLI

Octet experiment folders, read directly. One folder = one experiment; several can be loaded
at once. The mode (top right) decides what step 3 does.

## Roles

| role | what it is | what it is used for |
|---|---|---|
| Sample | ligand on the tip, analyte in the well | fitted |
| Reference tip | tip without ligand in the same analyte wells | subtracts sticking to the bare tip and bulk shifts; blind to drift of the loaded tip |
| Buffer-only (loaded) | loaded tip in buffer | measures drift and well-change jumps of the loaded tip; when present, drift is not fitted |
| Known non-binder | loaded tip with something that does not bind, same buffer | drift, jumps and buffer effects of the sample itself |
| Exclude | — | not used, not plotted; listed in the method note |

Competition: *protein alone* (100 %), *protein + inhibitor*, *inhibitor-only reference* (same
concentration, subtracted from its matching well), *buffer* (0 %). Inhibitor name and
concentration are read from names like `WDR5+B1S_20uM`.

## Processing (step 2)

Changes the data only. **Zero point:** last 5 s of the baseline before association, or the
first association point (as the Octet software does). **Step correction:** the dissociation
is shifted to start where the association ended. **Reference:** only the choices your roles
allow. **Drift (model-free):** an exponential settling curve fitted to the last 40 s of the
baseline and extrapolated — needs a baseline long enough to see it level off.

The data-quality table: baseline slope at the end of the baseline, the step into the
association well, the largest jump in the first minute of dissociation, the signal at the end
of association, and signal / artefact. A jump of the same size on every tip, whatever the
concentration, is a buffer mismatch between wells, not binding.

The sensitivity strip fits a quick global 1:1 under each reference and drift choice. It shows
how much the choices move KD; it is a check, not the result.

## Fit (step 3, kinetics)

**Global 1:1:** kon and koff shared by all concentrations; Rmax shared (justified when the
loading is equal — the hint says) or per sensor (as the Octet software); optional linear drift
shared by all tips. **Stepwise:** koff from each dissociation alone, kobs from each association
alone, kon = (kobs − koff)/C per curve and from the slope of kobs vs concentration.

If 1:1 holds, both agree, kon does not depend on concentration and the kobs line meets the
y-axis at koff. The flags say which of these fail. Residuals larger than 3× the noise mean
the model misses something. On the log-dissociation panel a 1:1 dissociation is a straight
line; a bend means more than one phase.

Fit windows: a dissociation start above 0 leaves out the jump right after the well change;
the left-out part is shaded grey. Curves with too little signal to fit an association rate
are shown as open circles and not used for kon.

## Screen (step 3)

Each tip is fitted on its own at its one concentration. koff and the response are the robust
ranking values; with one concentration kon and KD are only estimates. "No binding" = below
5 % of the best binder in the screen (at least 0.05 nm).

## Inhibition (step 3, competition)

Readout per well: mean over the last N s of association, the value at a fixed time, or the
initial rate (2–20 s), which follows the free protein and does not need equilibrium. Binding =
(readout − buffer) / (protein alone − buffer). Replicates (same inhibitor and concentration,
several folders) become mean ± SD. With 3 or 4 concentrations the curve has top 100 %,
bottom 0 % and Hill 1 fixed; free from 6. Ki uses the exact competition model (protein
bound by inhibitor is taken into account), so it holds when protein and inhibitor
concentrations are similar.

## Figures (step 4)

One panel or split; split with the dissociation normalised to its start on a log axis. Fit
lines follow the selected model. Colours: a preset, then any concentration can be changed;
the choice is remembered in this browser. Excluded sensors are not drawn unless ticked.

# Warnings, and what to do about them

| What it says | What it means |
|---|---|
| `peak saturated — purity is a lower bound` | Main peak clipped by the detector. Inject less; the real purity is higher. |
| `the background was not removed cleanly` | Between-peaks % is above 5. Try the other Background setting and keep the lower number. |
| `the blank did not match this run` | You are already on a blank and it did not help. Switch back to the estimate and compare. |
| `blank ... has no N nm channel` | The blank was exported at different wavelengths. The estimate was used rather than subtracting the wrong channel. |
| `UV S/N is only N:1` | Too little signal for the baseline to be a small part of the area. |
| `85 % of the compound is before 2 min — widen the window?` | Your compound is in the solvent front. Set the window to `0`, or reinject in weaker solvent. |
| `the tallest peak is outside the window and is not counted` | Something big is being excluded. Check it isn't yours. |
| `X % of the UV area is outside the window` | Only shown when a mass was given — without one the tool can't judge whether it matters. |
| `UV main peak and MS peak are N s apart` | The UV file may not belong to this mzML. Check the pairing. |
| `... do not reproduce the stored TIC` (file refused) | The built-in reader does not know this file's layout (MS/MS, IDA, a software update). Convert it with msconvert and use the mzML. |
| `... needs its .wiff.scan` | The spectra of a `.wiff` live in the `.wiff.scan`. Upload both. |
| XIC: `not detected` | Below the S/N threshold at the mass given. Check the mass (exact, not average) and the scan range. |
| XIC: `none of its ions fall inside the scan range` | e.g. a 266 Da compound on a 300–1500 scan. |
| XIC: `isotope envelopes overlap` | Two compounds within a few Da: each XIC includes part of the other. |
| `the mass given matched no ion; using … from the spectrum` | You typed an average mass; this is the monoisotopic one found near it. Normal. |
| Kinetics: `… peaks at N min, outside its window` | That run's peak eluted early or late, so its area is too low. Leave the run out (one click). |
| Kinetics: `… does not co-elute with the product` | The ratio still corrects for injected volume, not for ion suppression that differs. |
| Kinetics: `conversion … above 100 %` | The equivalents or r are off. Check both. |
| Kinetics: `Too little conversion to fit r` | r = 1 was used; give r from a calibration injection. |

---

# What the tool will not do

Worth knowing, because each is a deliberate refusal rather than a missing feature.

- **Move your integration window.** It warns instead.
- **Choose your background correction.** It reports between-peaks % for both so you can.
- **Deconvolute from one charge state.**
- **Name a winner when comparing conditions.**
- **Interpolate a time point nobody measured.**
- **Rank two species it cannot tell apart by mass.**
- **Average purity across wavelengths.**

---

# Where the numbers go

**XIC** writes, per analysis: the figure (PNG and PDF), `*_areas.csv` (one row per
compound per run: RT, window, area, height, S/N, detected), `*_ions.csv` (the area of
every ion that went in), `*_matrix.csv` (compounds × runs, for a series) and
`*_traces.csv` (the chromatograms, for replotting).

**Compound:** every run writes `summary.csv` covering all samples — a ready-made SI table. Per sample
you also get a JSON summary and a CSV of each panel, for Excel or GraphPad. The CSVs are
the plotted data, so a figure you redraw elsewhere matches the one here.

`uv_purity_is_lower_bound`, `uv_integration_range_min`, `uv_baseline_mode`,
`uv_between_peaks_pct` and `uv_snr` are all columns in `summary.csv`, so a saturated
peak, an unusual window or a background that did not come off cleanly is visible in the
table and not only on the figure.

---

# Structure

A 3D viewer for protein structures (Mol*). It draws and measures; it does not predict,
dock or score anything. The panel **How this tab works** at the top of the tab lists every
step in order; this section is about reading the numbers.

## Numbering

Chain IDs and residue numbers are the **author** ones: the same as in the legacy `.pdb`
file, in PyMOL and in the paper. An mmCIF file also carries the PDB's own *label*
numbering (counted from 1 along the deposited sequence, with a separate chain letter for
every ligand and for the water); other programs sometimes show that one, so the same
residue can appear under another number there. For AlphaFold, Boltz and BindCraft models
both numberings are the same. `A:10-20` includes both ends. Insertion codes (52A) cannot be
typed yet.

## Interface

A residue counts as a contact when **any** of its atoms is within the distance you set
(default 5 Å) of **any** atom on the other side. That is closeness, not a bond: a
contact list is not a list of hydrogen bonds or salt bridges. Contacts are only counted
between what you marked Binder and what you marked Target, so check the
Target / Binder / Ignore form when a structure has more than two chains, a staple, a
linker or glycans. The first guess (largest chain = target) is only a guess.
Hydrogens count if the file has them (some relaxed design models do; crystal structures
and AlphaFold models usually do not), which can give a few more contacts at the same
distance.

## Superposition

The fit uses only the Cα atoms of the one chain you pick in each structure, and the RMSD
is over the pairs that were matched — not over the whole structure, and not over the
binder when you fitted on the target. *Sequence alignment* needs the two chains to be
(nearly) the same protein; for a design against a different sequence use *TM-align*,
whose TM-score (0–1, 1 = identical fold) says more than the RMSD when the two are not the
same length. A structure fitted onto itself gives 0.00 Å.

## pLDDT

*pLDDT (B-factor)* reads the B-factor column, where AlphaFold, Boltz and similar tools
store their per-residue confidence, and colours it in the AlphaFold DB bins. On a
crystal structure that column holds real B-factors, so the colours there mean nothing;
use *B-factor* instead. Values of 1 or less are taken as a 0–1 scale and multiplied by 100.

## Figures

The PNG is rendered again at the width you set, so it is sharp at any size; the height
follows the shape of the view. A session `.json` keeps the camera and every setting but
not the structures: load the same files (same names), then *Open session…*.
If you publish a figure made here, cite Mol*: D. Sehnal et al., *Nucleic Acids Research*
49, W431–W437 (2021), doi:10.1093/nar/gkab314.
