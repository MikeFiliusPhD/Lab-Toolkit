# Lab Toolkit — running it on Windows

Since v1.20 the tool reads the raw `.lcd` and `.wiff` + `.wiff.scan` files itself, so
Windows and Mac do exactly the same thing and no PC has to be the "conversion station".
ProteoWizard and R are only needed for the rare file the built-in reader refuses
(section 4).

---

## 1–3. Install, start, update

Follow **[INSTALL.md](INSTALL.md)**: install Python (tick **"Add python.exe to PATH"**; not the
Microsoft Store version), download the ZIP from GitHub, **Unblock** it (right-click → Properties)
*before* unpacking, unpack to `C:\Users\<you>\Lab-Toolkit` (not inside OneDrive), and double-click
`3_start_tool.bat`. Updates install themselves from the blue bar at the top of the page.

From `cmd`, this always works too:

```
cd %USERPROFILE%\Lab-Toolkit
py mstool_server.py
```

Leave the black window open while you work; stop with **Quit** in the page or Ctrl+C in the window.
The first run installs a few Python libraries, which takes a minute and prints a lot of text.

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
`http://localhost:8800/`, or stop the other copy (**Quit** in its page, or close its black
window). To find a stray one:
```
netstat -ano | findstr :8800
```

**A file is refused** — see section 4.

**The page looks stale** — reload with Ctrl+F5. (After **Update now** the page reloads by itself.)

**Uploads or figures feel slow** — the black window prints a timing line for every
file: how fast it was received and how long it took to read. Send us that; it says
immediately whether the hold-up is the transfer or the processing.

**A figure looks wrong** — that same window prints what was detected for every sample
(retention time, purity, charge states, mass). That line is usually enough to explain
it, and it's the most useful thing to send us.
