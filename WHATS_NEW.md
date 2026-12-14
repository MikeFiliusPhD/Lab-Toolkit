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

# v1.39 — wide windows on the LCMS-2020 read correctly

**Compound**
- **Fixed: a wide hand-picked window lost most charge states.** On a long window (e.g. 4.16–4.46
  min) the noise on a quadrupole fills the m/z axis so densely that the peak finder merged tens of
  m/z into one fake "peak". The real ions then fell under the cut-off: a 10.8 kDa protein was read
  from 15+ to 17+ only, and a tail window found no series at all. Peaks are now never wider than
  0.8 m/z. The same windows now read 6+ to 18+ and 11+ to 17+ (10816.6 Da both).
- **Fixed: a dimer reading on noisy tails.** 2M at every even charge (21634 Da from 12+, 14+ …)
  is now read as M at half the charge when most of its charges are even.
- New test in `tests/check_ladder.py`: a protein inside dense quad noise.

# v1.38 — pick peaks on the plot; one report per sample

**Compound**
- **Peak picking is done on the bands themselves.** *Select peak by hand* shows the automatic
  window as band 1. Drag an edge to widen or narrow it, drag the band to move it, **×** above a
  band removes it, drag across empty space to add another. Exact start and end times can be typed
  under the plot. *Add another peak* is gone; you no longer need it.
- **One report per sample.** With several bands the figure is lettered **A** (overview), then
  **B** for band 1, **C** for band 2, and so on. Long reports continue on a second page (PNG `_p2`,
  one multi-page PDF). The preview counter, arrows and the results table count samples, not peaks;
  the extra peaks are listed inside the sample's row.
- **Leave out a panel per row.** On the preview, **✕** at the top right of a spectrum or a mass
  panel drops it and the other fills the row. **+ mass** / **+ spectrum** brings it back.
- **Fixed: fake heavy masses in noisy windows** (from the 1.37 change). Only a run of
  neighbouring charge states counts as a series (one missing state allowed), and a high-charge
  series needs enough states. A tail window that read as 54 kDa now says *no charge series*;
  the 10.8 kDa protein reads as before. Random-noise cases added to `tests/check_ladder.py`.

# v1.37 — paper-style ion labels; protein charge states without a mass

**Compound**
- **Ion labels** (sidebar, *On the figure*): *m/z + [M+zH]z+ (lab journal)* as before, or
  *bold m/z + red +z (paper)*: the m/z in bold with the charge as a bold red **+17** under it.
  **Paper is now the default**; the lab-journal labels are one click away.
  Used in the single-peak and the multi-peak figure; remembered like the other settings.
- **Fixed: wrong mass for proteins when peaks were selected by hand without a mass.** With
  several peaks selected and no Exact mass/MW entered, a 10.8 kDa protein came back as 1352 Da
  (its 16+ ion read as 2+, paired by chance with its 8+). The charge reading now takes the
  interpretation that explains the most peaks (lowest charge among equals) and considers charges
  up to ~80 kDa instead of stopping at 12+. Small peptides read as before (checked: 2+/3+,
  1+/2+ not a dimer, 3+–8+ conjugate; `tests/check_ladder.py`). With a mass entered, or with
  one peak (automatic), nothing changes.

# v1.36 — "latest version" next to the version number

- Next to the version at the top: **✓ latest version** when GitHub has nothing newer,
  **update available** when it has (click it to show the update bar again after *Later*), or
  **couldn't check for updates** when offline. Hover over it for when it was checked.
- PAMPA (parked) is no longer described in README, TESTERS or MANUAL.

# v1.35 — installation guide

Only documentation changed; the tool itself works exactly as in 1.34.

- **INSTALL.md**: a step-by-step installation protocol for Windows and macOS — Python, download
  from GitHub, unpack, make the start file double-clickable (Windows: *Unblock* the zip;
  macOS: two Terminal lines before the first double-click), first start, updates, going back to the
  previous version, and a troubleshooting table.
- README, README_MAC, README_WINDOWS and TESTERS now point to it, describe the current Compound
  controls and the newer tabs, and mention Quit and the update bar.
- Runs on Python 3.9 or newer (checked), so the Python that comes with Apple's developer tools is enough.

# v1.34 — updates itself from GitHub

The tool now lives at **github.com/MikeFiliusPhD/Lab-Toolkit**. Download it there once
(green **Code** button → **Download ZIP**); after that it keeps itself up to date.

- **Update bar.** When the tool starts it asks GitHub whether there is a newer version. If so,
  a blue bar says which, with **What's new** and **Update now**. Update downloads it, saves the
  files it replaces in `_previous_version/` (with a note on how to go back), puts the new ones in
  place and restarts on its own; the page reloads when the new version answers. **Later** hides
  the bar until the next version.
- Nothing is sent to GitHub: the tool only reads the version number and, when you click Update,
  downloads the code. No internet: no bar, and everything works as before.
- Your `_sessions/` and any files of your own in the folder are never touched; nothing is deleted.
- Only on the computer running the tool; a shared tool shows colleagues the bar without the
  button. A copy that is a git clone is told to use Pull in GitHub Desktop instead.
- The version is now kept in one file, `VERSION`.

# v1.33 — Quit button, one browser window

Unzip into a **new** folder (or over the old one). **Stop the old version first** (Ctrl+C in its
Terminal window, or `lsof -ti :8800 | xargs kill` in a new Terminal), then double-click the start
file. Nothing changed in any tab.

- **Quit** (top right) stops the tool from the page; the start window then says it has stopped.
  It only appears in a browser on the computer running the tool: when the tool is shared on the
  network, a colleague's laptop cannot stop it (the server refuses).
- **One browser window on start.** The start file and the server both opened the browser, so you
  got two. Now only the server does, once it is ready (Mac `start_tool.command` and Windows
  `3_start_tool.bat`).

# v1.32 — Structure tab (3D viewer)

Unzip into a **new** folder (or over the old one), restart the server, reload with
**Cmd+Shift+R** / **Ctrl+F5**. Nothing changed in Compound, XIC, Kinetics, BLI or GPC.
The zip now has a `structure/` folder (the viewer); keep it next to `mstool_server.py`.

## New: Structure
A browser 3D viewer for protein structures, built on Mol* (the viewer of RCSB PDB and PDBe).
No PyMOL licence or install needed; structure files stay in your browser.

- **Load** by PDB ID (from RCSB), by UniProt ID (AlphaFold DB model), or drop .pdb / .cif /
  .bcif files: AlphaFold, Boltz, BoltzGen, BindCraft, crystal structures. Several at once.
  Downloads by ID go through this tool's server, so they also work where the browser alone
  would be blocked; they need internet.
- **Looks** for the whole picture: *Flat outlined* (default), *Manuscript (PyMOL)* — protein
  surface, peptide cartoon, black outline, no shadows, as in the BindCraft paper — *Glass*,
  *Clean*, *Illustrative*, *Dark slide*. Background, outline thickness, soft shadows, depth fog.
- **Parts**: every chain gets a card with Cartoon / Surface / Sticks / Spheres / Labels in any
  mix (e.g. target as surface, binder as cartoon), colour (solid, by element, hydrophobicity,
  pLDDT, B-factor, rainbow, secondary structure) and a *Finish* (flat or lit, matte to gloss,
  crisp or blobby surface, opacity). Eye to hide a chain; eye and × per structure.
- **Groups**: type `B:23` or `A:10-20, A:25` (author numbering) for a handle position or epitope;
  it becomes its own part, as sticks with labels.
- **Interface**: first you say which chains (and ligands, staples, glycans) are Target, Binder or
  Ignore. Then residues within 5 Å (slider) of the other side show as sticks, with a residue
  list to copy. Contacts inside one side (a dimer target) are never shown.
- **Measure** distances by clicking two atoms (the view holds still while you pick).
- **Superpose** design onto crystal structure on one chain each: sequence alignment, or TM-align
  for different sequences; reports RMSD (and TM-score).
- **Export** a PNG at any width, background as shown / white / transparent. **Save session**
  writes the camera, look and every setting to a .json; *Open session…* restores it once the
  same files are loaded.
- **How this tab works** (top) explains each step and ends with the Mol* citation to use when
  you publish a figure made here.

Mouse: left-drag rotates, right-drag (or Ctrl + drag) moves, scroll zooms, Shift + scroll clips,
click centres on a residue. Mol* is MIT-licensed; see `structure/LICENSE-molstar.txt`.

# v1.31 — GPC tab

Unzip into a **new** folder (or over the old one), restart the server, reload with
**Cmd+Shift+R** / **Ctrl+F5**. Nothing changed in Compound, XIC, Kinetics or BLI.

## New: GPC
For the PSS WinGPC exports (raw or analysis .TXT; sample and wavelength from the file name).

- **Drop the runs and the calibration together.** A PSS `.cal` is read directly (best sent as a
  `.zip`; a plain upload of a .cal has been corrupted once). A CSV with `Vp_mL,Mp` (plus an
  optional `IS_mL,29.57` line) also works. Every run is analysed with the one calibration you
  pick; the card shows the standards and how well the curve fits them.
- **Internal standard.** Every run's volume axis is corrected on the IS (~29.5 mL) like WinGPC,
  and **IS = 1** divides each trace by its own IS peak, so runs can be compared.
  Also: None, Max = 1 (shape only).
- **Two views.** *Overlay*: the ticked runs at one wavelength. *Sample*: one sample, a panel per
  wavelength (stacked, grid) or all in one.
- **Peak window by hand.** Drag on the plot for a new window, drag an edge to move it, drag the
  band to shift it, or type the numbers. A suggested window is filled in at the start; yours
  always wins. The darker bands at the edges are the stretches the baseline is drawn through.
  Optional second window ("sub-window") for a shoulder or tail.
- **x and y range** typed as numbers; *Fit to data* resets both.
- **Analyses per wavelength**, switched on or off (remembered): Đ, Mn / Mw / Mp, relative amount
  vs the ★ reference run, apex and shift vs ★, area outside the main peak, sub-window fraction,
  S/N. Defaults: 230 nm Đ + apex; 280 nm relative amount + apex + S/N.
  Relative amount at 280 nm is the deprotection number: (peak area / IS area) of a run divided by
  the same for the ★ run (e.g. 238-B is 6.2 % of 222-B).
- **Click a cell to put it on the figure** (it goes into that run's legend entry); click a column
  title for the whole column. Labels in the legend are editable in the table.
- **No number when it would mean nothing.** Đ is "n/a" when the peak is under 2 % of the IS,
  "< LOQ" when S/N < 10, and "window edge on the peak" when the baseline runs through the peak.
- **Checks per run** (hover "check"): header sample name differs from the file name; IS not found
  or more than 0.5 mL off; the same sample elutes > 0.2 mL apart at two wavelengths (wrong file?);
  a second peak outside the window; window edge on the peak.
- **How this tab works**: folded panel at the top with every rule above, in order. The same text
  goes into the export (`*_how.txt`).
- **Make figure** at exactly the size you type (mm), font and line width in pt; PDF and SVG with
  editable text, PNG 600 dpi, CSV of the plotted traces, a summary CSV with every value per run.

`gpc.py` also still works on its own from the command line (`python3 gpc.py --help`).

# v1.30 — Show the traces, fewer guesses (XIC redesign, Compound clean-up)

## XIC tab
- **Less interpretation.** The tool extracts the masses you give it and reports RT, area,
  S/N and mass error. Earlier guesses (water loss, "which peak is the compound", same-mass
  notes) are gone.
- **Charge states are your choice.** "Ions summed": [M+H]+ only (default) or choose the
  charge states (1+ to 8+). Only those are extracted, so for a peptide seen as 2+/3+ you
  tick those. When a chosen ion of a compound is outside the run's scan range, the sidebar
  and the result say so ("[M+H]+ at m/z 2144.07 outside the scan range (400-2000)").
  The ticked charge states are summed into one area; the ones used are on the file line. (Before: every charge state carrying signal was summed automatically.)
- **Polarity.** Positive / negative switch ([M-H]-, [M-zH]z-, formate and Cl adducts).
  Picked automatically when the run name contains "neg"; the m/z window widens to
  ±0.025 Da on the QTOF in negative mode (no calibration there), ±0.01 Da in positive.
- **Mass error per compound.** ppm on the QTOF, Da on the LCMS-2020 (centroid of the
  scans around the apex). On the LCMS-2020 only [M+H]+ gives a usable mass: the m/z of a
  2+/3+ ion reads high because its isotopes (0.5 / 0.33 apart) merge into one hump; without
  [M+H]+ the cell says "no [M+H]+". The run's common offset (median of ≥ 3 found compounds)
  is shown at the top and taken into account.
- **QC column.** Pass / Check / Not found, with a plain reason:
  - Not found: S/N < 10, or the apex is more than 5 ppm (QTOF) / 0.15 Da (LCMS, [M+H]+
    only) away from the run's offset, or there is no signal at the monoisotopic m/z, or
    the chosen ions are outside the scan range.
  - Check: another peak at the same mass is at least 30 % as large.
- **Ions in the area** lists ions that carry at least 5 % of the area; the rest is shown as
  one figure ("other ions 3 %", hover to see which). The area still includes them.
- **Other peaks at this mass** are listed for every compound (orange when ≥ 30 %).
- **Is this a reaction mixture?** Optional related species (uncyclised +18.011,
  disulfide reduced +2.016, oxidised +15.995, or your own Δ mass). They are extracted
  separately and shown next to the parent, never added to its area.
- Folded "How this works" box at the top of the tab.
- **Several runs (series):** same settings and checks as one run. Above the table a file line
  with the charge states used and the pass/check/not-found counts; a ● marks cells to look at
  (another peak at this mass, or not found), and hovering a cell shows RT, S/N, mass error and
  the reason. The reaction-mixture box is for single runs only and is hidden in series mode.
- **Several runs: each run finds its own peak.** Before, a compound's window was taken from
  its strongest run and integrated unchanged in every run; when the retention time drifted the
  peak fell outside it. In kinetics series K the azide at t60 eluted at 7.92 min instead of 7.67 and was
  reported n.d.; now it is 3.3e4, between t0 (7.5e4) and t120 (1.8e4). Each run looks within
  ±0.3 min (Settings → "Several runs: peak may shift ±") of the strongest run's apex and
  integrates from its own start to its own end. The hover shows each run's own RT. Kinetics
  keeps its fixed windows (identical results to v1.29).

### LCMS-2020: peak location adopted from the LCD-XIC-Extractor
A labmate's extractor ([M+H]+ only, centroid m/z at the apex, 0.15 Da limit) matched manual
work well. On unit-resolution data the peak is located on the lowest charge state you chose
([M+H]+ by default); the area comes from all chosen ions. On seriesX run 1.lcd this fixes compound 6,
which had been placed on a junk [M+2H]2+ peak at 1.08 min. Wrong peaks that the old version
reported silently (06-26, 06-41, 06-56, 06-31) now come out as Not found, because their
measured m/z is 0.16-0.34 Da off the run's offset.

## Compound tab: names and guesses removed
- **Satellites and impurities are reported as a mass difference (Δ) to your compound**,
  without a name. Gone: the built-in list (+Na, +K, +tBu, +Trt, +Pbf, +Fmoc, +TFA,
  amino-acid residues …), combinations of two shifts ("+Lys/Gln, +tBu"), and the impurity
  explanations ("isomer of M?", "M−Trt", "M+H2O", "M+Ac" …). The table column "Likely" is
  now "MS" (UV table) / "Name" (only names you supplied).
- **Only the compound's own charge states are labelled** ([M+H]+, [M+2H]2+, [M+3H]3+).
  No more [M+Na]+, [M+K]+, [M+NH4]+, dimers or water loss. Side effect on peptide A without a
  mass: the tool now finds 2073.0 Da (2+ and 3+), where it used to report 1382.2.
- **The mass you enter is used as entered.** It is no longer swapped for a nearby mass from
  the spectrum with the note "a typed ChemDraw MW is the average mass". If no ion of that
  mass is there, the log says so.
- **Solvent-front note** is now only the fact: "x % of the compound's mass signal is before
  2 min, outside the integration window". The window itself never moves (2 min default;
  type 0 to include the front).
- Note under the sample table: the tool works best with the exact mass from ChemDraw
  (or the formula) for every sample.
- Unchanged: masses and purities on the test set (peptide A, conjugate B, kinetics series K, seriesX run 1,
  library L); UV channel choice; UV/TIC switch in the peak picker.

## Unchanged
Kinetics gives identical results to v1.29 (checked on kinetics series K). BLI and PAMPA unchanged.

# v1.29 — LCMS-2020 files with very strong peaks; spikes in XIC

## Fixed: some .lcd files would not open
Scans with a very intense signal (TIC around 10^7) are stored by the LCMS-2020 with 4-byte
intensities, a record type the reader had not met before ("record type 1 is not one the
reader knows"). These are now read; the top bit of such a point is a flag the instrument sets
on the strongest peak (most likely detector saturation) and is not part of the intensity.
Checked: all 6000 scans of seriesX run 1.lcd reproduce the stored TIC exactly.

## Fixed: XIC took single-scan spikes for peaks
Electronic spikes of 1-3 scans with empty neighbours are removed from every ion trace before
peak picking. On seriesX run 1 (LCMS-2020) a 2-scan spike at m/z 289.6 had been reported as
compound 6 [M+2H]2+. Real LC peaks are 10-30 scans wide on both instruments, so they are untouched.

## Known limitation (LCMS-2020, mixtures)
With unit resolution (+-0.35 Da) another species of the same nominal mass can be stronger
than the compound, and the XIC then reports that peak. On seriesX run 1, 7 of 10 compounds were
placed on the wrong peak this way. Check the "also at" times, or restrict the retention-time
range; a per-compound expected retention time is planned.

# v1.28 — BLI: fitted Rmax against what the loading allows

## Theoretical Rmax (Fit step, optional)
Enter the analyte MW, the MW of what is loaded on the tip (e.g. Her2) and the binding sites
per ligand (default 1). The tool then works out per tip:
Rmax possible = loading (nm) × analyte MW / ligand MW × sites,
and shows the fitted Rmax as % of it ("Usable") in a Surface capacity table under the
results. Below 100 % is normal and tells you how much of the loaded surface binds
(inactive or blocked ligand, crowding by large constructs, partly inactive analyte,
bridging). Above 120 % is flagged: Rmax extrapolated beyond the data, wrong masses, or
non-specific binding. Screen mode gets a "Rmax usable" column. CSV: rmax_fit_nm,
rmax_theor_nm, pct_surface_usable; the method note states the range. The masses are
remembered between sessions.

# v1.27 — BLI: lifetimes next to the rates, and how the rates are calculated

## τ and t½ in every BLI table
Next to each koff: τ_off = 1/koff and t½ = ln2/koff, as times (s / min / h). Per curve also
τ_obs = 1/kobs for the association. Same numbers, written as times: the fit is unchanged.
Global τ carries the same ± % as koff. In the CSV: tau_off_s, t_half_off_s, tau_obs_s,
global_tau_off_s, global_t_half_off_s (screen CSV: tau_off_s, t_half_off_s). The method note
gives τ and t½ after the global koff.

## "How the rates are calculated" (under the results tables)
A walkthrough filled in with the numbers from your own fit: dissociation → koff (= 1/τ_off),
association → kobs (= 1/τ_obs = kon·C + koff) per concentration, kon as the slope of kobs vs
concentration with the intercept checked against koff, KD = koff/kon, and what the global
fit adds. It also says when a single τ stops meaning much (avidity, rebinding).

## Fixed
Rates whose first digit rounded up showed as "10.0e-4"; now "1.0e-3".

# v1.26 — Compound: several peaks in one figure, two masses, a shorter sidebar

## Several peaks chosen by hand → one figure
UV and TIC with every chosen peak shaded and numbered, then one row per peak: its mass
spectrum (m/z, ion below) and its mass panel. Each peak gets its charge states read from the
spectrum (simplest reading first; your expected mass claims its ions in peak 1; two ions at
4+ or higher need a third before they count). Two or more charge states → deconvolution;
one charge state → the same peak on a mass axis, labelled "from [M+H]⁺ only". No charge
series → it says so instead of guessing. conjugate B mid t0: peak 1 4509.33 (3+ to 8+, MW
4509.05), peak 2 (polymer handle) 810.70 from 1+ and 2+.

## Exact mass and MW, both
The sample table has two columns: **Exact mass** (ChemDraw "Exact Mass") and **MW**
(ChemDraw "Molecular Weight"); a formula fills both. The tool compares with the one the
instrument shows (QTOF resolved isotopes → exact mass; LCMS-2020 and deconvoluted envelopes
→ MW) and prints which: "Calc. (MW): …". The old single box was read as exact mass below
2500 Da and MW above — gone. Only one given: the other is estimated (peptide rule) and
marked "est.".

## Figure
- Deconvolution box: Calc. and Found only, no Δ.
- m/z axis starts a little before the scan range, so a peak at the edge (406 on a 400–2000
  scan) is not squashed against the axis.
- Time axis of UV and TIC: the whole run, or — tick **Use this zoom in the figure** in the
  selection viewer — the range you zoomed to there. Saved with the sample.
- **Lab journal: Δ to the main mass on deconvoluted peaks** (off = masses only, for papers).

## Sidebar
Gone from view: main peak chosen from, UV background / count by / ignore below / integrate,
other wavelengths, shade the whole peak, the tables of deconvoluted masses and UV peaks,
assignments in the tables, hide table rows, label adducts above, mass window. They run at
their defaults; old saved values no longer switch them back on. Kept: UV trace (with its
wavelength), TIC, method line, deconvolution, label other m/z peaks above x %, lab-journal Δ.

# v1.25 — Compound: choose the peak by hand, lock, next

Unzip into a **new** folder, restart, reload with **Cmd+Shift+R** / **Ctrl+F5**.

## Choosing the peak by hand
Under the preview: **Select peak by hand** shows the TIC (and each UV channel) of that
sample. Drag across the peak you want; **Add another peak** for an impurity (it gets its
own figure); **Redo this sample** redoes only that sample. Scroll to zoom. A selection on
the UV is moved by the UV→MS delay. **Back to automatic** drops the hand-picked peaks.

## Lock and next
**Lock and next →** freezes a sample: Make figures no longer redoes it, its figure and its
row in summary.csv stay exactly as they were, and the preview moves to the next sample.
Unlock to change it again. Redoing one sample no longer wipes the other samples' figures.

## The automatic choice, fixed on peptide A (2 kDa peptide on the LCMS-2020)
- **Peptide or small molecule is decided by the spectrum, not by 2500 Da.** With a mass
  given, a charge series reaching 3+ is treated as a peptide; 1+ and 2+ now count (the
  floor used to be 3+). peptide A was "small molecule, M = 1037.8"; now 2072.95 (2+, 3+).
- **UV wavelength "auto" really is automatic**: the channel whose background comes off
  cleanest, 214 nm on a tie. It used to mean 254 nm, where peptide A barely absorbs.
- With a typed exact mass, the average mass used for the charge search is worked out
  from it (low-resolution quads measure close to the average mass).

## Figure
- Mass spectrum labels: the m/z and the ion below it ("1037.4 / [M+2H]²⁺"), in black.
- Deconvoluted panel: masses only; the suggestions ("+O (ox.)") stay in table E.
- UV panel: only the main peak is labelled and shaded (others still counted in the purity).

Not yet: integrating UV peaks by hand (the purity still uses the automatic background),
saving the whole list to a project file, mass-guided automatic peak choice.

# v1.24.1 — BLI: concentrations in µM read correctly

- The Octet stores each concentration with its own unit (`MolarConcUnits`). v1.24 assumed nM,
  so a plate set up in µM (e.g. *plate X*, 21 / 7 / 2.33 / 0.77 µM) came in 1000× too low.
  Units are now read from the file (pM, nM, µM, mM).
- A tip whose loading went *down* (a glitch, as on D12 in plate X) is now recognised as a bare
  reference tip instead of a sample.

# v1.24 — BLI, and a new name: Lab Toolkit

The tool now reaches beyond LC-MS, so it is called **Lab Toolkit** for now (a name contest
will follow). Files, start scripts and settings are unchanged; only the name on screen.
Unzip into a **new** folder (or over the old one), restart, reload with **Cmd+Shift+R** /
**Ctrl+F5**.

## BLI (new)

Biolayer interferometry from the Sartorius **Octet**, read straight from the experiment
folder (`.frd` per sensor) — no export from the Octet software.

- **Drop one or more experiment folders** (or a `.zip` of them). Each folder stays its own
  experiment; sensors, steps, wells, sample names and concentrations come from the files.
  Missing concentrations are typed in the sensor table (`2.5 uM` works).
- **Three modes:** *Kinetics* (concentration series), *Screen* (one concentration, something
  different on each tip) and *Competition* (protein + inhibitor, no dissociation).
- **Roles** per sensor, guessed and editable: sample, reference tip, buffer-only loaded tip,
  known non-binder, exclude (competition: protein alone, protein + inhibitor, inhibitor-only
  reference, buffer). Explained under the raw plot.
- **Processing without fitting** (step 2): zero point, dissociation aligned to the end of
  association, reference subtraction (only the options your roles allow), model-free drift
  from the baseline. A data-quality table per sensor, and a sensitivity strip: KD from a
  quick 1:1 fit under each reference / drift choice, with unmeasured controls shown as such.
- **Fit** (step 3, kinetics): global 1:1 (kon, koff shared; Rmax shared or per sensor;
  optional shared linear drift) **and** a stepwise fit next to it (koff from each
  dissociation alone, kobs from each association, kon from kobs vs concentration). Flags say
  which part is consistent and which is not. Fit windows; a dissociation start above 0 is
  shaded grey. Plots as measured and with drift removed, residuals against a noise band,
  log-dissociation and kobs-vs-concentration diagnostics.
- **Screen:** per-sensor 1:1 fit, ranking by koff and response; "no binding" judged against
  the best binder in the screen; KD only as an estimate.
- **Competition:** readout at the end of association, at a fixed time, or the initial rate;
  inhibitor-only reference subtracted per concentration; % of protein alone; bar plot and/or
  IC50 curve (top / bottom / Hill fixed below 5 concentrations); replicates and other
  inhibitors pooled from several folders; optional Ki with an exact depletion model.
- **Figures** (step 4): one panel or split (dissociation optionally normalised on a log
  axis), fits in every panel, journal column widths, colour presets (Blues, Okabe-Ito,
  Viridis, Greys) plus a colour per concentration — remembered per browser. Excluded
  sensors are not plotted unless asked. PNG + PDF + SVG, CSV, and a method note that lists
  every processing choice, exclusions and missing controls.
- Checked against the Octet software on the B1S concentration curve: same settings give
  KD 40.5 nM, kon 1.28e4, koff 5.2e-4 (Octet: 40 nM, 1.29e4, 5.1e-4).

Not yet (v2): comparing rates across constructs / days, two-phase and bivalent models.

## Also

- The empty progress bar in the header no longer shows when nothing is running.

# v1.23 — Kinetics is back, rebuilt

Unzip into a **new** folder (or over the old one), restart, reload with
**Cmd+Shift+R** / **Ctrl+F5**.

## Kinetics (new)

Follows a reaction over time under one or more conditions, straight from the raw files.

- **The reaction first:** A + B → P or A → P, exact mass or formula per species, and the
  equivalents of each starting material. Optional side products, followed raw.
- **All time points of all conditions in one drop.** Time and condition are read from the
  names (`…_low_t60`, `…_High_t8h`, `…_t2.5h`) and can be edited; low / mid / high are put in
  that order. The acquisition time is shown for reference only.
- **Conversion from a ratio inside each injection** — starting material against product —
  so it does not depend on the injected volume, and, when the two co-elute, not on ion
  suppression either. Reported for the **limiting** starting material via the equivalents.
- **r** (product vs starting material response) from mass balance across all runs, or typed
  in from a calibration injection.
- **Figures:** summary (conversion per condition; the other starting material left),
  checks (mass balance by MS; UV of the shared peak on the Shimadzu), and one raw figure per
  condition with the XICs and area vs time on a log axis. CSV of every number and a note of
  how it was worked out.
- A run whose peak eluted outside its window is flagged, with one click to leave it out.
  Left-out runs stay on the figures as open circles.
- Checked on kinetics series K (CuAAC, low / mid / high THPTA, 17 runs): conversion of the azide at
  8 h ≈ 2 % / 58 % / 88 %; leaving out the late-eluting high 60 min run brings the fit
  scatter from ±15 % to ±7 %.

The old Kinetics tab (mzML only, endpoint/quantitative modes) is gone.

## XIC

- **The two modes keep their own runs, compounds and result.** Files dropped under "several
  runs" no longer turn up under "one run", and switching back shows that mode's own work.

# v1.22 — XIC result fits a laptop screen

- **XIC, one run with a list of compounds: the figure is more compact.** Up to 4
  compounds look as before. From 6 compounds on, the rows get lower and each panel's
  text sits on one line, so 10 compounds give a near-square figure instead of a tall
  strip (about 40 % shorter). The intensity scale's power of ten moves into one axis
  label on the left. If a long name leaves no room, the grey ion list is shortened to
  the mass; the name, retention time, area and S/N always stay.
- **XIC result: figure first, numbers underneath.** The figure is fitted to the window
  height so it is all on screen; click it for full size. The table follows below it.
- Long compound names beside the area bars are cut off instead of running into the traces.

# v1.21 — fixes after testing v1.20

- **Deconvoluted panel for small molecules and short peptides.** When M shows up as
  both [M+H]⁺ and [M+2H]²⁺ (a 1–2 kDa peptide), ticking **Deconvolution** now adds
  a zero-charge panel under the m/z panel. It is left out when only one charge state
  is found, because it would then repeat the m/z panel shifted by one proton.
- **Lab journal detail no longer loses your peak labels.** "Label the other peaks"
  (m/z of the remaining ions; satellite masses for peptides) moved out of the lab-journal
  group to **On the figure**. Before, ticking lab journal on and off again switched it
  off. Lab journal now only controls the assignment names and the impurity row.
- **A typed average MW is no longer reported as Δ = 0.** If the typed mass matches no
  ion, the box shows the typed and found masses and their difference. The calc/found
  ppm box still needs the monoisotopic mass (or a formula).

- **Compound, small-molecule mode on QTOF data: ions were not assigned.** The summed QTOF
  spectrum is a continuous trace with points 0.003 m/z apart, and the step that turns it
  into peaks joined everything closer than 0.005 m/z — so the whole spectrum became one
  "peak", nothing could be labelled, and M was wrong or just the typed mass echoed back.
  Peaks are now picked as local maxima. peptideD_fr5 gives [M+2H]²⁺ 717.869,
  [M+H]⁺ 1434.731, M 1433.723; library L on the QTOF gives 720.364 (was 625.56). Shimadzu
  (centroid) data and peptide deconvolution are unchanged. This was already in v1.19.

# v1.20 — raw files read directly, and the XIC tab

Unzip into a **new** folder (or over the old one), restart, reload with
**Cmd+Shift+R** / **Ctrl+F5**.

Fixed: An `.mzML` whose first scan is empty crashed on reading. msconvert writes such a scan as zero bytes, and the decompressor refused it. This was already in v1.19.


## No more converting

Drop the instrument's own files: a Shimadzu **`.lcd`**, or a SCIEX **`.wiff` with its
`.wiff.scan`**. ProteoWizard, R and the conversion PC are no longer part of a normal run,
so the tool now works the same on a Mac, a locked-down university laptop or at home.

- A `.lcd` carries the UV as well — no `_UV.csv` to keep next to it.
- A `.wiff` with several injections shows up as one row per injection. Removing one
  hides that injection and keeps the others.
- Every file is checked as it is opened: each scan's intensities must add up to the
  TIC the instrument stored. A file that fails is refused with a message, not read
  wrongly. Convert that one with msconvert and use the `.mzML` — that still works, and
  if msconvert is installed on the machine running the tool it is used automatically.

Checked on lab files against msconvert and the old R route: 1.2 million Shimadzu peaks
and 55 million QTOF points identical, UV identical, and the Compound result for
sample S1 and sample S2 identical. The one difference: a UV→MS delay that sits exactly on
a rounding boundary (−1.450 s) now prints as −1.4 instead of −1.5, because the old CSV
stored times to six decimals. To check your own files:
`python3 tests/check_reader.py run.lcd run.mzML run_UV.csv`.

`convert_uv.R` and `1_convert_folder.bat` moved to `fallback/`.

## New: the XIC tab

Extracted ion chromatograms for a list of compounds, with two modes chosen at the top:
**one run, a list of compounds** and **several runs, a few compounds**. Compounds by
exact mass or formula, up to 10, pasteable from Excel. Charge states found
automatically, whole isotope envelope summed, adducts optional. One intensity scale
for all traces with labelled zooms, numbers printed in every panel, and CSVs of areas,
per-ion areas, the compounds × runs matrix and the traces.

The area bars on the right can be switched off (**On the figure → Area bars**). The
traces then use the full width; the areas stay in every panel and in the table.

The m/z window follows the instrument: ±0.01 (or 20 ppm) on the QTOF, ±0.35 on the
LCMS-2020. A QTOF file converted with peak picking is still read with the narrow
window. Before this fix, two library members 0.04 Da apart got the same peak.

## Parked

**Kinetics** and **PAMPA** are hidden while they are rebuilt on the XIC engine. They
still work, with mzML files, if you add `?all=1` to the address.

---

# v1.19 — background subtraction, and a charge-assignment bug

Unzip over `MS_Tool`, restart, reload with **Cmd+Shift+R** / **Ctrl+F5**.

---

## Background: estimate it, or measure it

UV settings has a new **Background** control.

| | what it does |
|---|---|
| estimate it from the trace *(default)* | ALS, as before |
| measure it from a blank run | subtract a blank you nominate |
| flat (median) | a constant |
| none | the raw trace, so you can see what the correction is doing |

Choosing **blank** reveals a file picker listing everything in the session, with
anything named `blank` offered first. A loose `_UV.csv` counts — a blank needs no
mzML. Whichever file you pick stops being integrated as a sample, so the report
doesn't gain a row of noise percentages for a vial of solvent.

### Read the between-peaks number, not the purity

Every figure now reports **between-peaks %**: how far above zero the trace sits
*between* the peaks, as a share of the tallest one. On a clean trace it is under 1 %.
It is in `summary.csv` as `uv_between_peaks_pct`, alongside `uv_baseline_mode` and
`uv_snr`.

This exists because **a blank is not automatically better than an estimate**. On
`libL_sample` against a blank run 20 h later:

| | estimate | blank |
|---|---|---|
| 254 nm | 21.9 % | **2.6 %** |
| 214 nm | **8.1 %** | 10.5 % |

Same two files, opposite verdicts. So run both and keep whichever gives the lower
number. The tool will not pick for you, because on this evidence it would be wrong
about half the time.

A blank at the start of each sequence — same day, same solvents, same column state —
is what removes the question.

### Two bugs behind that

**A blank subtracted raw was worse than no blank at all.** The detector autozeroes at
each injection, so two runs sit at whatever the lamp read at their own t=0. The library L
blank sat 70 mV below the sample at 214 nm and 46 mV below at 254 nm while tracing the
*same* gradient. Subtracted as-is it *added* 70 mV everywhere and took the
between-peaks number from 8 % to 49 %. The blank is now aligned to the sample before
subtraction. The shape transfers between runs; the offset does not.

**Chasing the blank with ALS made it catastrophic.** That was the old default. The
blank carries its own injection transient, and importing it leaves a step that a stiff
ALS spline cannot follow — it rang, and 254 nm went to 113 %. Now off by default.

Also: the blank's wavelength is now resolved *after* the sample's. With `uv_channel`
on auto it used to take whichever channel the blank listed first, so a sample on
254 nm could have 214 nm subtracted from it.

## A compound could come back as half its mass

**A 1+/2+ pair is arithmetically identical to `[M+H]+` and `[2M+H]+` of a species at
half the mass.** Both readings put ions at exactly the same two m/z, so nothing in the
peak positions separates them — and the search was taking the dimer reading whenever
the 2+ was the taller of the two. A compound of mass M came back as M/2 with its
genuine `[M+H]+` labelled as a dimer. That is the "the 1+ is not annotated" report.

The fix reads the **isotope spacing**, which does separate them: a singly charged
envelope steps in whole daltons, a doubly charged one in halves. Where a unit
resolution quadrupole has merged those half-dalton steps and the spectrum genuinely
cannot say, the reading that needs no dimer wins — it invokes one fewer exotic species.

Worth recording what *didn't* work. A first attempt weighed how readily a molecule of
that size doubly charges (routine for a peptide, rare at 300 Da). It looks reasonable
and it is wrong, because the same degeneracy runs through the other adducts too:
`[M+H]+` with `[M+Na]+` is indistinguishable from `[2M+H]+` with `[2M+Na]+` of half
the mass. It turned **SMMcK-4-27** (538 Da) and **SMMcK-217** (496 Da) into dimers of
half themselves. The regression corpus caught it.

Two new test files ship with the tool: `charge_degeneracy.py` (17 synthetic cases —
charge series, genuine dimers, unresolved isotopes) and `corpus_charge.py` (the four
real files with known answers).

## The tool no longer fills your disk

Upload folders were expired on a timer, but only ones the running server still had in
memory — so every restart orphaned whatever was already on disk, permanently. Testing
this tool accumulated 17 GB that way. A lab machine taking 350 MB QTOF runs would do
the same within weeks, silently, until something else failed for want of space.
Folders older than 12 h are now swept at startup, and the console says how much came
back.

## Known limits

- A ~420 Da molecule carrying 2+ *with its isotope envelope unresolved* still reads as
  a 210 Da monomer–dimer pair. That is the right call on the evidence, and m/z 211 is
  below the 400–2000 scan range of the Saltproof method anyway.
- The between-peaks number cannot tell a bad baseline from genuine unresolved
  material. On library L at 214 nm the TIC rises only 1.7× across the gradient while UV
  rises 28×, which says that hump is mostly solvent absorbance — but the metric alone
  could not have told you that.
