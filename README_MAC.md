# Lab Toolkit — running it on a Mac

This runs the same tool as the lab pc, but **on your own machine**, in your browser,
at `http://localhost:8800`. Nothing is sent anywhere.

## What it can do here

Everything. Since v1.20 the tool reads the raw `.lcd` and `.wiff` + `.wiff.scan` files
itself, so a Mac no longer needs the Windows conversion PC, ProteoWizard or R.

## 1. Install, start, update

Follow **[INSTALL.md](INSTALL.md)**: download from GitHub, unpack to `~/Lab-Toolkit`, make
`start_tool.command` double-clickable (the `xattr` + `chmod` lines, **before** the first
double-click — current macOS otherwise offers to move the downloaded script to the Trash), then
double-click it. Updates install themselves from the blue bar at the top of the page.

If you prefer Terminal over double-clicking, this always works too:

```
cd ~/Lab-Toolkit
python3 mstool_server.py
```

Leave that window open while you work; stop with **Quit** in the page or Ctrl+C in Terminal.

## 2. Python

Python 3.9 or newer. If `python3 --version` says "command not found", run
`xcode-select --install` (or install from <https://www.python.org/downloads/macos/>). Anaconda
works as is. The start file installs numpy, scipy, matplotlib and lxml the first time.

## 3. Get your data across

Copy the raw files off the instrument PC as they are:

```
Shimadzu   <sample>.lcd
SCIEX      <sample>.wiff  and  <sample>.wiff.scan     (always both)
```

Drop them on the page, set the masses, press **Make figures** (Compound) or open the
**XIC** tab.

## 4. If something goes wrong

**"Port 8800 is already in use"** — it's already running. Open
`http://localhost:8800/`, or stop the other copy (**Quit** in its page, Ctrl+C in its Terminal
window, or `lsof -ti :8800 | xargs kill`).

**pip fails** — try in Terminal:
```
python3 -m pip install --user numpy scipy matplotlib lxml
```

**The page looks stale** — reload with Cmd+Shift+R. (After **Update now** the page reloads by itself.)

**macOS moved start_tool.command to the Trash** — drag it back into `~/Lab-Toolkit`, run the
`xattr` and `chmod` lines from INSTALL.md step 12, then double-click again. Or use the Terminal
route; it never triggers this.

**A file is refused** — it was acquired in a mode the reader has not been checked on
(MS/MS, IDA …). Send it to Mike; meanwhile an `.mzML` from msconvert still works.

**Figures look wrong** — the console window in Terminal prints what it detected for
every sample (retention time, purity, charge states, mass). That line is usually
enough to see what it did.

## Command line, if you prefer

The browser is optional. For a whole folder:

```
python3 lcms_fig.py /path/to/folder
```

or, with calculated masses and styling, copy `config_example.toml`, edit it and:

```
python3 lcms_fig.py myconfig.toml
```
