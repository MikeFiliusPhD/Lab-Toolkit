# Lab Toolkit — running it on Windows

Since v1.20 the tool reads the raw `.lcd` and `.wiff` + `.wiff.scan` files itself, so
Windows and Mac do exactly the same thing and no PC has to be the "conversion station".
ProteoWizard and R are only needed for the rare file the built-in reader refuses
(section 4).

---

## 1. Install Python

Most PCs don't have it. Get it from <https://www.python.org/downloads/windows/>.

**During the installer, tick "Add python.exe to PATH" on the first screen.** If you
miss it, nothing below works and you have to run the installer again.

Do *not* install the "Python" from the Microsoft Store — it's a stub that looks
installed and then refuses to run scripts. If you already did, uninstall it.

Check it worked. Press `Win+R`, type `cmd`, Enter, then:

```
py --version
```

You should see `Python 3.12` or similar. If you get "not recognized", PATH wasn't set.

## 2. Install the tool

Unzip the whole folder somewhere you can find it, e.g. `C:\Lab_Toolkit`. It should hold:

```
mstool_server.py
ui.html
lcms_fig.py
raw_reader.py            (reads .lcd and .wiff - required)
xic.py                   (the XIC tab)
formula.py, charge.py, resolution.py, cdxml.py, kinetics.py, pampa.py
2_make_figures.bat
3_start_tool.bat
fallback\               (msconvert / R route, only for refused files)
```

## 3. Run it

Double-click **3_start_tool.bat**.

Windows SmartScreen may say "Windows protected your PC" the first time —
**More info → Run anyway**. It's a text file; you can open it in Notepad and read it.

Or from `cmd`:

```
cd C:\Lab_Toolkit
py mstool_server.py
```

Your browser opens at `http://localhost:8800`. Leave the black window open while you
work; Ctrl+C stops it. The first run installs a few Python libraries, which takes a
minute and prints a lot of text. That's normal.

---

## 4. Data, and the fallback

Copy the raw files off the instrument PC as they are and drop them on the page:

```
Shimadzu   <sample>.lcd                       MS and UV in one file
SCIEX      <sample>.wiff + <sample>.wiff.scan (always both)
```

**If a file is refused** ("does not reproduce the stored TIC"), it was acquired in a
mode the reader has not been checked on (MS/MS, IDA …). Only then is ProteoWizard
needed: install it from <https://proteowizard.sourceforge.io/download.html>, run
`fallback\1_convert_folder.bat` on the folder and drop the `.mzML` in instead. If
msconvert is installed on the PC running the tool, the tool does this by itself. Please
send such a file to Mike as well, so the reader can learn it.

---

## 5. Running it for the whole lab

Everyone can now run the tool on their own laptop. Running it on one PC for the lab
is still possible:

Running the *server* here for the whole lab to use over the network needs a firewall
rule for inbound TCP 8800 and, at most universities, ICT's blessing. If you do that,
start it with a password:

```
py mstool_server.py --token somethingsecret
```

and share `http://<this-pc-ip>:8800/?token=somethingsecret`. Without a token anyone
who can reach the machine can use it.

---

## 6. If something goes wrong

**"py is not recognized"** — Python isn't on PATH. Re-run the installer and tick
"Add python.exe to PATH".

**"No module named numpy"** — the library install didn't finish. In `cmd`:
```
py -m pip install numpy scipy matplotlib lxml
```

**"Port 8800 is already in use"** — it's already running. Open
`http://localhost:8800/`, or close the other black window. To find a stray one:
```
netstat -ano | findstr :8800
```

**A file is refused** — see section 4.

**The page looks stale after an update** — reload with Ctrl+F5.

**Uploads or figures feel slow** — the black window prints a timing line for every
file: how fast it was received and how long it took to read. Send us that; it says
immediately whether the hold-up is the transfer or the processing.

**A figure looks wrong** — that same window prints what was detected for every sample
(retention time, purity, charge states, mass). That line is usually enough to explain
it, and it's the most useful thing to send us.
