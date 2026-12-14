# Lab Toolkit — running it on a Mac

This runs the same tool as the lab pc, but **on your own machine**, in your browser,
at `http://localhost:8800`. Nothing is sent anywhere.

## What it can do here

Everything. Since v1.20 the tool reads the raw `.lcd` and `.wiff` + `.wiff.scan` files
itself, so a Mac no longer needs the Windows conversion PC, ProteoWizard or R.

## 1. One-time setup

Unzip the whole folder somewhere, e.g. `~/Documents/Lab_Toolkit`. It should contain:

```
mstool_server.py
ui.html
lcms_fig.py
raw_reader.py            (reads .lcd and .wiff - required)
xic.py                   (the XIC tab)
formula.py, charge.py, resolution.py, cdxml.py, kinetics.py, pampa.py
start_tool.command
config_example.toml      (optional, for the command-line route)
```

## 2. Run it

**Open Terminal** (Spotlight → type "Terminal") and run:

```
cd ~/Documents/Lab_Toolkit
python3 mstool_server.py
```

It checks for Python, installs the libraries it needs the first time, opens
your browser and starts the tool. Leave the Terminal window open while you work.
Press Ctrl+C there to stop it.

That is the whole thing. Two lines, and you can press ↑ in Terminal next time to
get them back.

### Why not just double-click start_tool.command?

You can, but macOS fights you first. Current versions of macOS do not merely block
unsigned downloaded scripts — they offer to **move the file to the Trash**, and the
old right-click → Open trick no longer works. If that has already happened, the file
is in your Trash; drag it back, or unzip the download again.

To make the double-click work, run this **before** opening the file:

```
xattr -dr com.apple.quarantine ~/Documents/Lab_Toolkit
chmod +x ~/Documents/Lab_Toolkit/start_tool.command
```

The first line strips the "downloaded from the internet" flag from everything in the
folder. The second restores the executable bit, which unzipping drops. After that the
double-click works and keeps working.

Order matters: once macOS has shown you the "could not be verified" dialog, it has
already decided. Clear the flag first.

If Python 3 is missing it will tell you. Either:

```
xcode-select --install
```

or install from <https://www.python.org/downloads/macos/>.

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
`http://localhost:8800/`, or close the other Terminal window.

**pip fails** — try in Terminal:
```
python3 -m pip install --user numpy scipy matplotlib lxml
```

**The page looks stale after an update** — reload with Cmd+Shift+R.

**macOS moved start_tool.command to the Trash** — see section 2. Use the Terminal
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
