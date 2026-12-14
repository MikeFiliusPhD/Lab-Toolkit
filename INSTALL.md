# Installing Lab Toolkit on Windows and macOS

**Lab Toolkit** analyses LC-MS (Shimadzu `.lcd`, SCIEX `.wiff`), BLI (Octet), GPC and 3D-structure
data and makes figures from them. It runs on your own computer and is used in the web browser;
your data never leave the computer. This protocol takes you from nothing to a running tool that
keeps itself up to date.

---

## Overview

| Stage | Steps | What happens | Time |
|---|---|---|---|
| A. Python | 1–4 | Check for Python 3, install it if needed | 0–10 min |
| B. Get the tool | 5–9 | Download it from GitHub, unpack it into its own folder | 3 min |
| C. Make it double-clickable | 10–14 | Allow the start file to run (once per computer) | 2 min |
| D. First start | 15–19 | Start, let it install its libraries, check it works | 3–5 min |
| E. Updates | 20–23 | Automatic from then on, whenever you are online | 1 min per update |

Do stage C **before** you double-click anything (both systems block files from the internet the first
time, and macOS may move the start file to the Trash if you double-click it first).

---

## Materials

**Computer**
- Windows 10 or 11, or macOS 12 (Monterey) or newer, Intel or Apple silicon.
- 2 GB free disk space (about 300 MB for Python and its libraries, the rest for working files).
- A current Chrome, Edge, Firefox or Safari. The Structure tab needs WebGL, which all of these have.
- Internet for installation and updates. Day-to-day use works offline (except loading a structure
  by PDB or UniProt ID).
- No administrator rights are needed on either system.

**Software**
- Python 3.9 or newer (3.12 recommended). Installed in stage A if missing.
- Python libraries numpy, scipy, matplotlib, lxml. Installed automatically at the first start (stage D).
- Nothing else: no ProteoWizard, R or conversion PC.

**The download**
- https://github.com/MikeFiliusPhD/Lab-Toolkit — no GitHub account needed.

---

## Procedure

### A. Python (0–10 min)

**1.** Check whether Python 3 is already there.
- *Windows:* press **Win + R**, type `cmd`, press Enter. In the black window type `py --version`
  and press Enter.
- *macOS:* open **Terminal** (Spotlight, ⌘ + Space, type "Terminal"). Type `python3 --version`
  and press Enter.

If it prints **Python 3.9** or higher, go to step 5.

**2.** *Windows only.* Download the installer from https://www.python.org/downloads/windows/
(the yellow "Download Python 3.x" button) and run it.

> **CRITICAL STEP** On the first screen tick **"Add python.exe to PATH"** before clicking
> **Install Now**. Without it the start file cannot find Python.
>
> On a university-managed PC without administrator rights, also untick **"Use admin privileges
> when installing py.exe"**. Python is then installed for you only, which is all the tool needs.

**3.** *Windows only.* Do **not** use the "Python" app from the Microsoft Store. It looks installed
but cannot run the tool. If `py --version` opened the Store, uninstall that app (Settings → Apps) and
do step 2.

**4.** *macOS only.* If step 1 said `command not found`, or macOS offered to install the
**command line developer tools**, click **Install** in that dialog and wait for it to finish (5–10 min).
This includes Python 3. Then repeat step 1.
(Alternatively install Python from https://www.python.org/downloads/macos/. If you already use
Anaconda, that works as is.)

### B. Get the tool (3 min)

**5.** Open https://github.com/MikeFiliusPhD/Lab-Toolkit in your browser.

**6.** Click the green **Code** button, then **Download ZIP**. You get `Lab-Toolkit-main.zip`
(about 2.5 MB). Safari may unpack it by itself into a folder `Lab-Toolkit-main`; that is fine.

**7.** *Windows only.* Before unpacking: right-click the downloaded `Lab-Toolkit-main.zip` →
**Properties** → at the bottom of the General tab, tick **Unblock** → **OK**.

> **CRITICAL STEP** Doing this on the zip, *before* unpacking, unblocks every file in it at once.
> If you skip it, Windows asks for permission every time you start the tool (see Troubleshooting).
> If there is no Unblock box, the file is not blocked and you can continue.

**8.** Unpack it and give it a permanent place of its own:
- *Windows:* right-click the zip → **Extract All…** → as the destination type
  `C:\Users\<your name>\Lab-Toolkit` → **Extract**. If that creates a folder inside a folder
  (`Lab-Toolkit\Lab-Toolkit-main\…`), move the contents up one level, so that
  `C:\Users\<your name>\Lab-Toolkit\3_start_tool.bat` exists.
- *macOS:* double-click the zip (if Safari has not already unpacked it), then drag the folder
  `Lab-Toolkit-main` to your **home folder** (in Finder: Go → Home, ⇧⌘H) and rename it
  `Lab-Toolkit`, so that `~/Lab-Toolkit/start_tool.command` exists.

> **CRITICAL STEP** Do not put the folder inside OneDrive, iCloud Drive, Dropbox or a shared
> network drive (at Leiden, Windows "Documents" and "Desktop" are often inside OneDrive). The tool
> writes its working files into this folder and replaces its own files when it updates; a sync
> service working on the same files at the same time can corrupt them.

**9.** Check the folder contains, among others, `mstool_server.py`, `ui.html`, `updater.py`,
`VERSION`, `3_start_tool.bat`, `start_tool.command` and a folder `structure`.

### C. Make it double-clickable (2 min, once per computer)

**10.** *Windows:* nothing more to do if you unblocked the zip in step 7. The start file is
`3_start_tool.bat`.

**11.** *Windows, optional:* right-click `3_start_tool.bat` → **Show more options** (Windows 11) →
**Send to → Desktop (create shortcut)**. Rename the shortcut on the Desktop to "Lab Toolkit".
You can also drag that shortcut onto the Start menu or the taskbar.

**12.** *macOS:* open **Terminal** and paste these two lines, then press Enter:

```
xattr -dr com.apple.quarantine ~/Lab-Toolkit
chmod +x ~/Lab-Toolkit/start_tool.command
```

The first line removes the "downloaded from the internet" mark from every file in the folder; the
second makes the start file executable (unpacking can drop this). Nothing is printed if it worked.

> **CRITICAL STEP** Run step 12 **before** you double-click `start_tool.command` for the first
> time. Once macOS has shown its "cannot be verified" dialog it may already have moved the file to
> the Trash. If that happened: drag it back from the Trash into `~/Lab-Toolkit`, then do step 12.

**13.** *macOS, optional:* drag `start_tool.command` onto the right-hand side of the **Dock**
(next to the Trash) to start the tool from there, or ⌥⌘-drag it to the Desktop to make an alias.

**14.** *Both:* you never need to make an update double-clickable again. The updater keeps the
start file's permissions, and files it downloads are not marked as "from the internet".

### D. First start (3–5 min)

**15.** Double-click the start file (`3_start_tool.bat` on Windows, `start_tool.command` on macOS).
A text window opens (black on Windows, Terminal on macOS).

**16.** The first time, it installs the Python libraries it needs and prints a lot of text. This
takes 1–3 minutes and only happens once.
- *Windows:* the firewall may ask whether Python may use networks. Click **Allow** for
  **Private networks** if colleagues should be able to reach the tool on your PC, otherwise
  **Cancel**; on your own computer it works either way.
- *macOS:* it may ask whether "python3" may accept incoming network connections. **Deny** is fine
  for use on your own Mac; **Allow** only if colleagues should reach the tool on it.

**17.** Your browser opens at `http://localhost:8800` with the **Lab Toolkit** start page: tiles for
Compound, XIC, Kinetics, BLI, GPC and Structure, and the version (e.g. `server 1.35 …`) at the top.

> **CRITICAL STEP** Leave the text window open while you work: it *is* the tool. Closing it stops the
> tool. You can minimise it.

**18.** Check it works: click **Structure**, type `3MZW` in the PDB ID box and click **Load**
(needs internet). A protein appears within a few seconds. Or drop one of your own `.lcd` or
`.wiff` + `.wiff.scan` files on the **Compound** tile.

**19.** To stop: click **Quit** (top right of the page) and confirm, or press **Ctrl + C** in the
text window. Start it again any time with the same double-click (step 15).

### E. Updates (automatic)

**20.** Every time the tool starts while you are online, it asks GitHub whether there is a newer
version. Nothing about you or your data is sent; it only reads the version number.

**21.** If there is one, a blue bar appears at the top of the page:
*"Lab Toolkit 1.xx is available (you have 1.yy)"*, with **What's new**, **Later** and **Update now**.

**22.** Click **Update now**. The tool downloads the new version, keeps the files it replaces in the
folder `_previous_version`, installs the new ones and restarts itself; the page reloads after a few
seconds with the new version number at the top. **Later** hides the bar until the next version.
Offline, no bar appears and the tool works as before.

> **CRITICAL STEP** Your working files (folder `_sessions`) and any files of your own in the folder
> are never changed or deleted by an update. Figures you exported are wherever you saved them.

**23.** To go back to the previous version: stop the tool, copy everything inside
`_previous_version` (except its `README.txt`) over the tool's folder, and start it again.

---

## Timing

| Stage | First time | Afterwards |
|---|---|---|
| A. Python | 0–10 min (only if missing) | — |
| B. Get the tool | 3 min | — |
| C. Make it double-clickable | 2 min | — |
| D. First start | 3–5 min (library install) | 5 s per start |
| E. Updates | — | 5–10 s per update, one click |

---

## Troubleshooting

| Step | Problem | Likely reason | Solution |
|---|---|---|---|
| 1 | `py` / `python3` "is not recognized" or "command not found" | Python not installed, or not on PATH | Windows: step 2, with "Add python.exe to PATH" ticked (re-run the installer → Modify if Python is already there). macOS: step 4 |
| 1 | `py --version` opens the Microsoft Store | Store stub, not real Python | Step 3 |
| 1 | Python 3.8 or older | Old installation | Install a current one (step 2 or 4) |
| 8 | Folder inside a folder after unpacking | Extract All adds a level | Move the contents up so the start file sits directly in `Lab-Toolkit` |
| 15 | Windows: "Windows protected your PC" (SmartScreen) | Zip was not unblocked | Click **More info → Run anyway** once, or unblock the zip and unpack it again (step 7) |
| 15 | Windows: "Open File – Security Warning" every start | Files still marked as downloaded | Unblock (step 7) and unpack again, or right-click `3_start_tool.bat` → Properties → Unblock |
| 15 | macOS: "cannot be verified" / "Apple could not verify…" / file moved to the Trash | Step 12 was skipped | Drag the file back from the Trash into `~/Lab-Toolkit`, run step 12, double-click again |
| 15 | macOS: "you do not have permission" or the file opens in a text editor | Start file not executable | Run the `chmod` line of step 12 |
| 15 | Window opens and closes at once | An error before the tool started | Windows: open `cmd`, `cd %USERPROFILE%\Lab-Toolkit`, run `3_start_tool.bat` and read the message. macOS: the Terminal window keeps the message; read it |
| 16 | "Could not install them" (the libraries) | No internet, or pip blocked | Check the internet connection; then in the text window run `py -m pip install --user numpy scipy matplotlib lxml` (Windows) or `python3 -m pip install --user numpy scipy matplotlib lxml` (macOS) and send the output to Mike if it fails |
| 16 | "Port 8800 is already in use" | The tool is already running (another window) | Open `http://localhost:8800/`, or stop the other copy: **Quit** in its page, or Ctrl + C in its window. macOS, if the window is gone: in Terminal `lsof -ti :8800 \| xargs kill` |
| 17 | Browser does not open | Default browser not set, or opened behind other windows | Open `http://localhost:8800/` yourself |
| 17 | Page says the tool "is no longer running" | The text window was closed | Start it again (step 15) |
| 17 | Red "(page is 1.xx)" next to the version | The page and the running tool are different versions | Stop every running copy, start again, reload with Ctrl + F5 (Windows) / ⌘ + ⇧ + R (macOS) |
| 18 | Structure tab stays blank | Browser without WebGL (very old, or hardware acceleration off) | Use a current Chrome, Edge, Firefox or Safari; turn hardware acceleration on in the browser settings |
| 18 | "Could not reach RCSB PDB" | No internet | Load a file you have instead, or try again online |
| 22 | No update bar although a new version exists | Offline, checked less than 30 min ago, or **Later** was clicked for that version | Restart the tool while online; the bar returns with the next version |
| 22 | "The update did not go through" | Download interrupted, or a file in the folder is open/locked (Windows) | Nothing was changed; close other programs using the folder and click **Update now** again |
| 22 | Update says "this copy is a git clone" | The folder was made with GitHub Desktop / git | Update with **Pull origin** in GitHub Desktop, then restart the tool |

Anything not listed: send Mike a screenshot of the text window. It prints what the tool was doing
and why it stopped, and that is almost always enough to tell what went wrong.

---

## Anticipated results

- One folder (`~/Lab-Toolkit` on macOS, `C:\Users\<you>\Lab-Toolkit` on Windows) that holds the whole
  tool. Over time it also contains `_sessions` (working files of the analyses you run, cleaned up
  automatically) and, after the first update, `_previous_version`.
- A double-clickable start file, optionally on the Desktop, Dock, Start menu or taskbar.
- On every start: a text window, and the tool in your browser at `http://localhost:8800` within
  about 5 seconds.
- Updates appear as a blue bar while you are online and install with one click.
- **Uninstalling:** stop the tool and delete the folder. Python and its libraries can stay, or be
  removed like any other program.

---

## Running it for several people on one PC (optional)

One computer can serve the tool to colleagues on the same network; they then only need a browser.
This needs a firewall rule for TCP port 8800 and, at most universities, IT's approval. See
`README_WINDOWS.md`, section 5. Only the computer running the tool can update or quit it.
