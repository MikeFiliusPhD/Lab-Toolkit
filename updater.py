"""updater.py - keep Lab Toolkit up to date from its GitHub repository.

The repository is public, so no login is needed. Two steps, both started from the page:

  check()  reads the VERSION file on GitHub and says whether it is newer than this copy,
           with the top section of WHATS_NEW.md as the "what's new" text.
  apply()  downloads the repository as a zip, checks it is a complete Lab Toolkit, saves
           every file it is about to change in _previous_version/, then puts the new files
           in place. It never deletes anything, never touches _sessions/ or your own files,
           and if anything goes wrong before the swap nothing has been changed.

No internet, or GitHub unreachable: check() simply reports that, and the tool runs as is.
For tests the source can be pointed elsewhere with LAB_TOOLKIT_UPDATE_BASE (a URL or folder
holding VERSION and WHATS_NEW.md) and LAB_TOOLKIT_UPDATE_ZIP (a URL or path of the zip).
"""
import io
import json
import os
import re
import shutil
import tempfile
import urllib.request
import zipfile

REPO = "MikeFiliusPhD/Lab-Toolkit"
BRANCH = "main"
RAW_BASE = "https://raw.githubusercontent.com/%s/%s" % (REPO, BRANCH)
ZIP_URL = "https://github.com/%s/archive/refs/heads/%s.zip" % (REPO, BRANCH)
PAGE_URL = "https://github.com/%s" % REPO

BACKUP_DIR = "_previous_version"
# Never written to or read from the download: working files, backups, git, your own figures.
SKIP_TOP = {"_sessions", BACKUP_DIR, ".git", ".github", "figures", "__pycache__"}
# What a download must contain before it is allowed anywhere near this folder.
REQUIRED = ("VERSION", "mstool_server.py", "ui.html", "updater.py")


def parse_version(text):
    """'1.34 (2026-12-14)' -> (1, 34). Anything unreadable -> ()."""
    m = re.match(r"\s*v?(\d+(?:\.\d+)*)", text or "")
    return tuple(int(x) for x in m.group(1).split(".")) if m else ()


def _base():
    return os.environ.get("LAB_TOOLKIT_UPDATE_BASE", RAW_BASE).rstrip("/")


def _read(src, timeout):
    """Bytes from a URL or a local path."""
    if re.match(r"https?://", src):
        req = urllib.request.Request(src, headers={"User-Agent": "LabToolkit-updater",
                                                   "Cache-Control": "no-cache"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read()
    with open(src, "rb") as f:
        return f.read()


def whats_new_top(md):
    """The first '# ...' section of WHATS_NEW.md: what the newest version changed."""
    lines, started = [], False
    for line in md.splitlines():
        if line.startswith("# "):
            if started:
                break
            started = True
        if started:
            lines.append(line)
    return "\n".join(lines).strip()[:4000]


def check(current, timeout=6):
    """{'ok', 'current', 'latest', 'newer', 'notes', 'page'} - never raises."""
    out = {"ok": False, "current": current, "latest": None, "newer": False, "notes": "",
           "page": PAGE_URL}
    try:
        latest = _read(_base() + "/VERSION", timeout).decode("utf-8", "replace").strip()
    except Exception as e:
        out["error"] = "could not reach GitHub (%s)" % e.__class__.__name__
        return out
    out.update(ok=True, latest=latest,
               newer=bool(parse_version(latest)) and parse_version(latest) > parse_version(current))
    if out["newer"]:
        try:
            out["notes"] = whats_new_top(_read(_base() + "/WHATS_NEW.md", timeout).decode("utf-8", "replace"))
        except Exception:
            pass
    return out


def _files_in(root):
    """Relative paths of every file under root, skipping the folders in SKIP_TOP."""
    for dirpath, dirnames, filenames in os.walk(root):
        rel_dir = os.path.relpath(dirpath, root)
        if rel_dir == ".":
            dirnames[:] = [d for d in dirnames if d not in SKIP_TOP]
        dirnames[:] = [d for d in dirnames if d != "__pycache__"]
        for fn in filenames:
            if fn.endswith(".pyc") or fn == ".DS_Store":
                continue
            yield os.path.normpath(os.path.join(rel_dir, fn))


def _same(a, b):
    if not os.path.exists(b) or os.path.getsize(a) != os.path.getsize(b):
        return False
    with open(a, "rb") as fa, open(b, "rb") as fb:
        return fa.read() == fb.read()


def apply(here, current, timeout=120, log=print):
    """Download and install the newest version into `here`. Returns the new version string.

    Raises with a plain message on any problem; until the swap starts nothing is changed."""
    src = os.environ.get("LAB_TOOLKIT_UPDATE_ZIP", ZIP_URL)
    log("  Downloading %s ..." % src)
    data = _read(src, timeout)
    with tempfile.TemporaryDirectory(prefix="labtoolkit_update_") as tmp:
        try:
            zf = zipfile.ZipFile(io.BytesIO(data))
            zf.extractall(tmp)
        except zipfile.BadZipFile:
            raise RuntimeError("the download is not a zip file")
        # extractall drops Unix permissions; put them back, or start_tool.command can no
        # longer be double-clicked on a Mac after an update.
        for info in zf.infolist():
            mode = (info.external_attr >> 16) & 0o777
            if mode and not info.is_dir():
                try:
                    os.chmod(os.path.join(tmp, info.filename), mode)
                except OSError:
                    pass
        tops = [d for d in os.listdir(tmp) if not d.startswith(".")]
        new_root = os.path.join(tmp, tops[0]) if len(tops) == 1 and os.path.isdir(os.path.join(tmp, tops[0])) else tmp
        missing = [f for f in REQUIRED if not os.path.exists(os.path.join(new_root, f))]
        if missing:
            raise RuntimeError("the download is incomplete (missing %s)" % ", ".join(missing))
        new_version = open(os.path.join(new_root, "VERSION"), encoding="utf-8").read().strip()
        if not parse_version(new_version) or parse_version(new_version) <= parse_version(current):
            raise RuntimeError("GitHub has %s, which is not newer than %s" % (new_version, current))

        changed = [rel for rel in _files_in(new_root)
                   if not _same(os.path.join(new_root, rel), os.path.join(here, rel))]
        log("  %d file(s) change." % len(changed))

        # Keep what is about to be replaced, so the previous version can be put back by hand.
        backup = os.path.join(here, BACKUP_DIR)
        if os.path.isdir(backup):
            shutil.rmtree(backup)
        os.makedirs(backup)
        with open(os.path.join(backup, "README.txt"), "w", encoding="utf-8") as f:
            f.write("Files as they were in Lab Toolkit %s, before updating to %s.\n"
                    "To go back: stop the tool, copy everything in this folder (except this file)\n"
                    "over the tool's folder, and start it again.\n" % (current, new_version))
        for rel in changed:
            old = os.path.join(here, rel)
            if os.path.exists(old):
                os.makedirs(os.path.dirname(os.path.join(backup, rel)), exist_ok=True)
                shutil.copy2(old, os.path.join(backup, rel))

        # Swap: write each file next to its target, then rename over it (never half-written).
        for rel in changed:
            dst = os.path.join(here, rel)
            os.makedirs(os.path.dirname(dst) or here, exist_ok=True)
            tmp_dst = dst + ".updating"
            was_exec = os.path.exists(dst) and os.access(dst, os.X_OK)
            shutil.copy2(os.path.join(new_root, rel), tmp_dst)
            if was_exec or rel.endswith((".command", ".sh")):
                os.chmod(tmp_dst, os.stat(tmp_dst).st_mode | 0o111)
            os.replace(tmp_dst, dst)
        with open(os.path.join(backup, "changed.json"), "w", encoding="utf-8") as f:
            json.dump({"from": current, "to": new_version, "files": changed}, f, indent=1)
    log("  Updated to %s." % new_version)
    return new_version
