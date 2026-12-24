# v1.60 — BLI: the model follows what you built, not what fits best

**Declare the construct, not the equation.** The BLI Model options are now
"What did you measure?" — monovalent, bivalent, multivalent, or not sure — plus
a separate *Correct for mass transport* checkbox. Mass transport is a property of
the experiment (loading, analyte size, shaking), not of the construct, so it
applies on top of whichever stoichiometry you declare rather than competing with it.

**Three new models.** Bivalent analyte (1:2), bivalent + mass transport,
heterogeneous ligand, and 1:1 + mass transport join the 1:1 Langmuir fit. The
transport models are fitted as a dimensionless transport number, so "no transport
limitation" sits inside the fitted range and the model collapses cleanly onto 1:1
instead of diverging.

**A model check, not a model chooser.** All models are fitted and ranked by AICc,
but the tool reports the one your construct implies and never silently swaps it.
When the declared model does not hold, the panel gives the likely causes and the
experiment that would settle each one — and says plainly when the data cannot
distinguish them. A loading density series is detected automatically from the
loading already recorded in the .frd files.

**AICc on thinned data.** Octet samples at 5 Hz, but neighbouring points are not
independent; feeding that straight into AICc inflates every margin. Curves are
thinned before comparison, which keeps the ranking honest and the ODE models fast.

**Figures match the rest of the toolkit.** A shared house style (89 mm single
column, 7 pt, 0.6 pt rules, black axes, 600 dpi) now backs the BLI model figures,
and figures are saved at exactly the width requested — previously `bbox_inches`
cropped the canvas to its content, so the column width you picked was not the
width you got.

# v1.59 — Structure: a dropped file was being loaded twice

**Structure**
- **Fix: dropping a .pdb or .cif on the 3D view loaded it twice.** Mol* installs its own
  drag-and-drop on the viewport inside our panel, so the file went through Mol*'s loader as well
  as ours. Mol*'s copy is not in the Parts list, so it could not be switched off: the structure
  looked as if it were drawn twice, and hiding a chain only dimmed one of the two. Dropping on a
  tile from the home screen, or choosing a file, were never affected — which is why it looked
  like the file was at fault. The drop is now caught before Mol* ever sees it.
- **Loading one file twice on purpose put two copies exactly on top of each other, with nothing
  on screen saying so.** The Parts list then showed every chain twice under two identical headings, and
  switching a chain's cartoon off only changed one copy — so the cartoon looked as if it would
  not turn off. A warning now appears above the loaded structures naming the file and how many
  copies are loaded, with **Remove the extra copies** beside it.
- When more than one structure is loaded, the Parts headings say which copy each group belongs
  to: *(copy 1 of 2)*.

# v1.58 — Dose-response: no more IC50 for a compound that does nothing

Found while checking the tab against awkward data rather than good data. All of these are in
Dose-response; nothing else changed.

- **A flat, inactive compound used to come back with an IC50 and R² = 1.0000.** A 4PL will fit
  anything: on a flat line it returns top = bottom and an IC50 at the edge of the range, and the
  R² formula reduces to 1 - 0/0, which was being reported as a perfect fit. That is the most
  confident-looking output the tab can produce, for a compound with no activity — and an
  inactive compound is a normal result in a screen. The number is now refused, with the reason
  shown instead: the signal is the same at every concentration, or a dose-response curve does
  not describe this data (R² below 0.5), or the change across the range is no bigger than the
  scatter.
- **R² is no longer reported as 1.0000 when the signal never varies.** It is undefined there.
- **A rising curve is now called an EC50, not an IC50**, in the figure and in the table. The
  direction is measured by evaluating the fitted curve at both ends, because a rising curve can
  come out as top < bottom with a positive Hill slope, so the Hill sign alone misses it. An
  agonist or binding readout was being labelled IC50.
- **A negative concentration was being treated as a no-compound control** and fed into
  "% of control". Only an exact 0 is a control now; negative rows are ignored and listed.
- **The CSV now carries the unit on every row.** A grid figure can mix a nM panel and a µM
  panel, and every row was written under the first panel's unit. The fit block also says
  whether each number is an IC50 or an EC50.

Checked against Mike's own TR-FRET data: unchanged at 2.18 nM.

# v1.57 — a stray control in Compound options

**Compound**
- **Fix:** unticking *Label other m/z peaks in the spectrum* hid the threshold slider but left a
  stranded line reading "label every ion above" with nothing under it. Two blocks in the options
  panel shared the same id, so the hide only ever reached the first one; the second was leftover
  markup from an older layout. Nothing it did affected a figure or a number.

**Housekeeping (no effect on what the tool produces)**
- `run_tests.sh` now runs the checks the repo actually ships. It used to run them in a mode that
  hid the tool's own folder from Python, so every check failed on an import before testing
  anything, and it also listed a browser suite that was never part of the repo.
- The charge-degeneracy check moved to `tests/` and now fails the run on anything unexpected; it
  used to print WRONG while the runner reported ok.

# v1.56 — Dose-response: decimal fix and replicate columns

**Dose-response**
- **Fix, and an important one: a value like `4.125` was read as `4125`.** The decimal-comma
  handling treated a dot followed by exactly three digits as a thousands separator
  (`1.234,5` → 1234.5), and a dilution step of 4.125 fits that shape exactly. A dot is now a
  thousands separator only when the same cell also holds a comma; otherwise it stays a decimal
  point. Any curve with a 3-decimal concentration should be made again.
- **Columns with no headings are now averaged as replicates**, instead of becoming one series
  each. Nobody measures two compounds and labels neither.
- New **Columns** setting per dataset: *Auto* (go by the headings), *Replicates of one sample*,
  or *Separate samples* — so it is never left to a guess.
- **The paste is now shown as a grid under the box**, one heading per column saying how it was
  read: which column is the concentration, and which values are replicates of what. Tab stops in
  the paste box can line up misleadingly; the grid shows what the tool actually took. With no
  headings of your own the columns are called Conc, Data 1, Data 2…
- **A grid of plots**, as well as the overlay. Press two or more datasets to combine, then choose
  *One plot (overlay)* or *A grid of plots*: each dataset becomes its own lettered panel (a, b,
  c…) in one figure. Panels keep their own unit and y label, so a nM curve and a µM bar chart
  can sit in one figure honestly — which the overlay cannot do.
- **The preview no longer swallows the page.** It is capped so the settings keep a usable width,
  the settings column is wider, and a **100 % (true size)** button shows the figure at the size
  it will print.

# v1.55 — new tab: Dose-response

**Dose-response (new)**
- **Concentration curves and IC50s from any plate assay** — TR-FRET, FP, absorbance, % viability.
  Nothing in the fitting cares what the signal is.
- **Paste straight out of Excel.** Concentration in the first column, then one column per
  replicate. Repeat a column heading to mark replicates of the same sample, so one paste can
  carry two compounds side by side. Decimal commas are read correctly. A row at concentration 0
  is kept as the no-compound control and used for "% of control", never fitted.
- **Five or more concentrations get a curve and an IC50; fewer get bars.** An IC50 from three
  points is a guess dressed up as a number. You can force either.
- The fit is a four-parameter logistic on log10(IC50), so the 95% interval comes out asymmetric
  in nM, which is right for a value read off a log axis. Top, bottom or Hill can be fixed.
- **Every replicate is also fitted on its own.** That spread is usually wider than the interval
  of one pooled curve and is the honest error bar on an IC50; both are shown, and the tab says so
  when they disagree by more than 2x.
- **Combine datasets** to draw them on the same axes, with the ratio of the IC50s and whether
  their intervals overlap. Different units are flagged rather than silently plotted together.
- The curve is drawn only across the concentrations you measured, and the axis stops just past
  your outermost point instead of running on to the next decade.
- Nature sizes as in Compound (89 mm, 7 pt, 0.6 pt rules), exported as PDF, SVG, PNG and a CSV
  holding every point and every fit.
- **It remembers everything between sessions, data included** — the numbers are pasted, not
  uploaded, so closing the tool loses nothing.

**Under the hood**
- The BLI tab's competition IC50 and this tab now share one 4PL, so the two cannot drift apart.

# v1.54 — Compound remembers your choices between sessions

**Compound**
- **Your choices are kept when you close the tool.** Sample names, typed masses, formulas, RT
  windows, hand-picked windows, locks, x ranges and label thresholds are remembered per file
  name and come back when you add the same file again. Nothing is re-processed and nothing is
  sent anywhere: the raw data is far too big to keep (a .lcd is 12-15 MB), so only the choices
  are stored, in this browser.
- A line at the top of the tab says what is remembered and which files are not loaded yet, with
  **Forget them** to clear it. Clearing the table does not forget anything.
- **Fix:** a rescan (adding one more file to a set already in the table) silently dropped the
  label thresholds dragged on the preview in v1.52, and the per-window panel settings. Both are
  now carried over with everything else.

# v1.53 — Show as exported moved

**Compound**
- *Show as exported* now sits in the bar with *Select peak by hand* and *Make main figure*.

# v1.52 — label threshold dragged on the preview

**Compound**
- **A label threshold per panel, on the preview itself.** Hover a spectrum: a dashed line and a
  handle on the y axis show which peaks get their m/z. Drag the handle and let go: that sample is
  redrawn, and every peak above the line is labelled (% of the tallest peak, 0.5–100 %). Each
  hand-picked window has its own value; the Options setting stays the default for everything else.
  Double-click the handle to go back to it. Arrow keys step it.
- Works on the deconvoluted panel of a protein too (the satellite masses).
- If *Label other m/z peaks* is switched off in Options, the handle says **off**; dragging it
  switches labels on for that sample only. (A remembered "off" in Options was why other ions
  could disappear from a figure without any sign on the figure.)
- **Show as exported** (in the bar with *Select peak by hand* and *Make main figure*) hides every editing control (handles, ✕), so you
  see the figure exactly as it is saved.
- The threshold now compares the peak's height **as drawn** with the tallest peak, so the line and
  the labels always agree. Ions down to 0.5 % are kept for labelling (they were cut at 5 %, so a
  lower threshold showed nothing new); which ions are assigned, and M, are unchanged.

# v1.51 — small molecules seen only as [M+Na]⁺

**Compound**
- **With a mass typed in, sodium, potassium and dimer ions are recognised**: [M+Na]⁺, [M+K]⁺,
  [2M+H]⁺, [2M+Na]⁺ and [M+H+Na]²⁺, besides [M+H]⁺, [M+2H]²⁺, [M+3H]³⁺. A compound that only
  flies as its sodium adduct is now found and labelled (an NHS ester of exact mass 340.11:
  [M+Na]⁺ 363.0 and [2M+Na]⁺ 703.1; it used to read the fragment at 226.0 as [M+H]⁺ of
  225.01 Da). Without a typed mass only the protonated ions are searched, as before: then
  [M+H]⁺ with [M+Na]⁺ cannot be told from [2M+H]⁺ with [2M+Na]⁺ of half the mass.
- **A typed MW is used for small molecules too** (it was only used for proteins): the ions are
  matched with a wider window (± 0.6, since the MW can sit 0.3–0.4 above the exact mass) and M is
  then taken from the matched ion. The exact mass or a formula is still better.
- In a hand-picked window, the typed compound found as a small molecule now wins over an
  unrelated charge series (the same file read "728.5 Da from 2+, 3+").

# v1.50 — other ions labelled in hand-picked small-molecule peaks

**Compound**
- In a hand-picked window read as a small molecule, the other ions are now labelled too (grey,
  m/z only), as in the one-window report: e.g. 467.0 next to [M+H]⁺ 484.1. The threshold is the
  existing setting *Label other m/z peaks in the spectrum — above 5 % of the base peak* (Figure
  settings, 1–25 %).
- With a typed mass that is not in the window, the row now says *no ion of the entered mass
  (700.12 Da) in this window* instead of *no charge series found*.

# v1.49 — small molecules in hand-picked peaks; UV ratio of picked peaks

**Compound**
- **Small molecules are now assigned in hand-picked windows too.** With two or more windows a
  window was only searched for a charge series, so a small molecule said *no charge series found*
  (one window used the small-molecule reading and worked). Now a window without a series is read
  the same way as a single window: its ions are labelled ([M+H]⁺ 466.1 …), M is shown top right,
  and the spectrum takes the whole row. A typed exact mass is used for window 1. The main figure
  works for these samples too. A window with only 1+ ions is read the same way (it used to be
  treated as a protein with one charge state); two or more charge states still mean deconvolution.
- **UV area of each picked peak.** With two or more hand-picked windows the table and the report
  now show how much UV each window holds: *Purity %* is window B's share of all UV peaks (it used
  to show the purity of the peak the tool would have picked itself), with C, D … under it, and the
  sample's row gives the ratio of the picked windows together, e.g. **B : C = 56 : 44 (UV 214)**.
  The report's UV trace shows each band's share and the ratio in the corner. The areas are the UV
  inside each window as drawn (moved by the UV→MS delay), at the wavelength used for the sample.
  Without UV there is no ratio: TIC areas say little about amounts.
- **Fixed: a chance pair of small ions read as a 2+/3+ series** (170.1 and 255.1 "were" 507.8 Da
  while 214 and 514 were the real ions). A two-ion series at low charge must now include one of
  the spectrum's main ions (≥ 25 % of the base peak).

# v1.48 — Structure: a group is its own object

**Structure**
- **A group made from a selection now leaves its chain** (*Take these residues out of the chain* is
  ticked by default). The chain and the group no longer draw the same residues, so each can be
  styled on its own: e.g. chain as surface, residues 45–99 only as cartoon. The tick box is now
  called **Own object**; untick it to draw the group on top of the chain instead (overlay).
  Removing a group (✕) always gives its residues back to the chain. Groups typed as residues
  (handle positions) stay on top.

# v1.47 — Structure: groups match the look

**Structure**
- **A group made from a selection takes the current look**: the look's representations (Glass:
  cartoon + surface), its lighting, material and surface opacity (Glass: 35 %), and the next unused
  colour of its palette. Clicking a look again restyles these groups too. (Groups typed as residues
  still start as sticks with labels, for a handle position.)
- **Same finish for all parts** (button under the looks): every part and group gets the current
  look's lighting, material, surface kind and opacity; colours and Cartoon/Surface/Sticks choices
  stay as you set them.
- Switching a surface on in a see-through look (Glass) gives it that look's opacity.
- **A click in the sequence no longer zooms in** (a second Mol* focus behaviour did that).
- **The selection is easier to see**: a stronger green with an edge. It is left out of *Save PNG*.

# v1.46 — Structure: clearing the selection works

**Structure**
- **Fixed: something always looked selected.** After *Make group*, *Clear selection* or a click on
  empty space the selection was emptied, but its green marking stayed on the structure and in the
  sequence. Now the green goes with it.
- **Right click clears the selection** (in the 3D view and in the sequence). It used to select the
  residue under the mouse. Right-drag still moves the structure.

# v1.45 — groups by clicking in Structure; "How this tab works" for Compound

**Structure**
- **Click to select, then make a group.** A click selects the whole residue, Shift + click adds or
  removes one, and selecting in the sequence works too. A green box in *Parts* shows what is
  selected (e.g. *A:82, A:170*), with a name field, **Make group**, **Zoom to selection** and
  **Clear selection**. Each group is its own part with Cartoon / Surface / Sticks / Spheres /
  Labels and a colour; make as many as you like. Typing residues still works.
- **Take these residues out of the chain** (tick box on a group): the chain stops drawing those
  residues, so e.g. the chain stays cartoon while the epitope is only surface. Untick to give them
  back. Kept in saved sessions.
- **Clicking no longer zooms in.** Mol* used to jump to a clicked residue, add sticks and dashed
  contacts around it and narrow the camera depth, so after zooming out most of the protein was
  cut off. Now a click only selects, nothing in the distance is ever hidden, and **Reset view**
  brings back the whole structure.

**Compound**
- **How this tab works**, at the top of the tab: opens as a page over the whole window with the
  twelve steps done to every sample, in order — reading the file, UV and TIC background, the
  integration window, purity and when it is called unreliable, how the peak and the spectrum are
  chosen, protein or small molecule, the charge-state rules, mass and satellites, impurities,
  picking by hand and the main figure. Close it with ✕, Esc or a click beside it.

# v1.44 — main figure: m/z spectrum instead of the deconvolution

**Compound**
- **Mass panel: Deconvoluted or m/z spectrum.** For a protein or peptide the main figure can now
  show the charge envelope itself instead of the deconvoluted mass: each ion marked with its charge
  in red (+16, +12 …; the tallest first, none overlapping), the mass found in bold top right with
  *calc.* under it. Useful when the deconvolution is not what you want to show. Small molecules
  are an m/z spectrum already, so the choice only appears for deconvoluted samples. It resets to
  *Deconvoluted* when you move to another sample.
- A typed mass range now always gets three round ticks (e.g. 1000 · 1250 · 1500).

# v1.43 — main figure for small molecules

**Compound**
- **Main figure of a small molecule** (no deconvolution): the inset is the m/z spectrum around
  the [M+H]⁺ ion, with the same three round ticks. On the LCMS-2020 the ions are drawn as sticks
  (they were joined into a zigzag line); QTOF data stays a profile. The found m/z is bold
  (1 decimal on the LCMS-2020, 4 on the QTOF), and under it, small and grey, which ion it is and
  the calc. m/z: *[M+H]⁺, calc. 501.2*. With calc. switched off the ion name stays.

# v1.42 — one action bar above the figure; updates show up sooner

**Compound**
- **All actions in one bar right above the figure:** ✋ *Select peak by hand* and 📄 *Make main
  figure* (blue, left), what is going on with this sample (middle), the report's own files
  (*Report: PNG · PDF*) and *Lock and next →* / *Unlock* (right). Each tool opens under the bar;
  one at a time, and pressing its button again closes it (an open tool's button turns white).

**Updates**
- The tool now asks GitHub again after 5 minutes instead of 30, and clicking **✓ latest version**
  checks right away. Hovering over it shows when it really last checked.

# v1.41 — main figure: typed ranges, round mass ticks, easier to find

**Compound**
- **The button is now 📄 Make main figure**, blue, at the right of the Preview line.
- **Time axis: Whole run or From – to** (type the minutes). *Zoom on peak* is gone.
- **Mass axis: three round numbers, the middle one next to the peak** (10816 Da: 10000, 11000,
  12000 at ± 15 %; 10600, 10800, 11000 when tight). The axis is centred on the middle tick and
  still shows at least ± 15 % around the peak. New: **From – to** to type the mass range yourself;
  it starts from what is shown and is not carried over to the next sample.

# v1.40 — main-figure panel for papers; typing in the sample table

**Compound**
- **Main-figure panel.** Button *Main-figure panel* next to a sample's preview: a small figure for
  a paper with the chromatogram (**TIC** by default, or **UV**) and the mass as an **inset** or
  **side by side**. The inset goes on the side of the run away from the peak. Time axis: whole run
  (default) or zoom on the peak. Mass axis: found mass **± 15 %** (default, shows nothing is cut
  off) or tight. Found mass in bold on the peak, *calc.* small and grey under it (switchable).
  Size in **mm**, font and line in **pt**, remembered; the default is Nature style: 89 × 55 mm
  (one column), 7 pt text, 0.75 pt lines. Exported at exactly that size: PDF and SVG
  with editable text, PNG at 600 dpi; also in the zip. For small molecules the inset is the m/z
  spectrum around [M+H]+. Checked against Nature's figure specification: under the size boxes it
  says whether text (5–7 pt), lines (0.25–1 pt), width (89 / 183 mm) and height (≤ 170 mm) are
  within Nature's limits; the smaller labels never go under 5 pt or 0.25 pt.
- **Fixed: typing in the sample table lost focus and characters.** The formula check redrew the
  table 0.4 s after each keystroke. The box you type in now keeps focus and every character, and
  the formula no longer overwrites the MW or exact mass while you are typing in it.

# Before 1.40

Lab Toolkit grew from the Pomplun LCMS Analyzer. By 1.40 it had six tabs: **Compound** (LC-MS
figures and purity, with peak picking by hand on the bands and one report per sample, paper-style
ion labels), **XIC**, **Kinetics**, **BLI** (Octet), **GPC** and **Structure** (Mol*-based viewer).
It updates itself from GitHub, has a Quit button, and comes with an installation guide (INSTALL.md).
The full history of changes is in the git commits.
