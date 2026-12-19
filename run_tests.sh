#!/usr/bin/env bash
# Run the checks that ship with the tool.
#
# These are the ones a clone can actually run: they need only Python and the files in this
# folder. The browser suite that used to be listed here was never part of the repo, so the
# runner spent its time reporting failures for tests that do not exist.
#
# Two of the old checks read a corpus of real lab runs from a fixed path. That data is not
# public and never will be, so those scripts were removed rather than left to fail. If you
# have a corpus, point CORPUS at it and add your own script under tests/.
set -u
cd "$(dirname "$0")"
OUT=${OUT:-/tmp/labtk_tests.txt}
: > "$OUT"

fails=0
run() {  # run <label> <command...>
  printf '%-26s' "$1"
  shift
  if "$@" >> "$OUT" 2>&1; then
    echo "ok"
  else
    echo "FAILED"; fails=$((fails + 1))
  fi
}

# Plain python3, not "python3 -I": isolated mode drops this folder from sys.path, so every
# check here died on "No module named lcms_fig" before it ran a single assertion.
for f in tests/check_ladder.py tests/charge_degeneracy.py; do
  [ -f "$f" ] && run "$(basename "$f")" python3 "$f"
done

# tests/check_reader.py is not in that list on purpose: it compares the reader against
# msconvert output for a raw file YOU give it, so it has nothing to run against here.
#   python3 tests/check_reader.py run.lcd run.mzML [run_UV.csv]

# The server has to at least start and serve the page; a syntax error in ui.html or a broken
# import in any tab module shows up here rather than in front of a user.
run "server starts" python3 - <<'PY'
import subprocess, sys, time, urllib.request, shutil, tempfile
d = tempfile.mkdtemp()
p = subprocess.Popen([sys.executable, "mstool_server.py", "--port", "8873", "--no-browser",
                      "--host", "127.0.0.1", "--token", "", "--work", d],
                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
try:
    for _ in range(60):
        try:
            if b"<html" in urllib.request.urlopen("http://127.0.0.1:8873/", timeout=2).read(4000).lower():
                print("page served"); break
        except Exception:
            time.sleep(0.5)
    else:
        print(p.communicate(timeout=5)[0].decode()[-2000:]); sys.exit(1)
finally:
    p.terminate(); shutil.rmtree(d, ignore_errors=True)
PY

echo
echo "full output: $OUT"
if [ "$fails" -gt 0 ]; then echo "$fails check(s) failed"; exit 1; fi
echo "everything passed"
