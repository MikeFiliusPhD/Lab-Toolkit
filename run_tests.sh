#!/usr/bin/env bash
# Run every test: the Python checks against the real corpus, then the browser suite.
#
# The browser tests each hardcode their own port, and there are thirteen of them. Run
# them against one server and twelve fail with ERR_CONNECTION_REFUSED - which looks
# exactly like thirteen broken features until you read the stack trace. That cost a
# full suite run twice, so the ports are now discovered from the test files rather
# than remembered.
set -u
cd "$(dirname "$0")"
HERE=$(pwd)
OUT=${OUT:-/tmp/lcms_suite.txt}
: > "$OUT"

ports=$(grep -hoE "process\.env\.PORT *\|\| *'?[0-9]+'?" ./*.js | grep -oE "[0-9]{4}" | sort -un)
echo "starting servers on: $(echo "$ports" | tr '\n' ' ')"
pkill -f "mstool_server.py --port 88" 2>/dev/null
sleep 1
for p in $ports; do
  python3 "$HERE/mstool_server.py" --port "$p" --token "" --no-browser \
    > "/tmp/lcms_srv_$p.log" 2>&1 &
done

# Wait for them rather than sleeping a guessed number of seconds.
for p in $ports; do
  for _ in $(seq 60); do
    curl -sf -o /dev/null "http://localhost:$p/" && break
    sleep 0.5
  done
done

fails=0
run() {  # run <label> <command...>
  printf '=== %s ===\n' "$1" | tee -a "$OUT"
  shift
  if "$@" >> "$OUT" 2>&1; then
    echo "    ok"
  else
    echo "    FAILED"; fails=$((fails + 1))
  fi
}

for f in corpus_charge.py corpus_uv.py charge_degeneracy.py; do
  [ -f "$f" ] && run "$f" python3 -I "$f"
done
# Two tests need a server set up specially rather than one of the pool above, and
# neither declares a default port - run them from a plain loop and they die on
# "localhost:undefined", which reads as a broken feature. They are set up here.
SPECIAL="vertest.js servergone_test.js"

for f in ./*.js; do
  n=$(basename "$f")
  [ "$n" = "testutil.js" ] && continue
  case " $SPECIAL " in *" $n "*) continue ;; esac
  run "$n" timeout 900 node "$f"
done

# vertest: the CURRENT ui.html served by an OLD server, to prove the page says so.
if [ -f vertest.js ]; then
  OLD=$(mktemp -d)
  cp ./*.py ./*.html "$OLD"/ 2>/dev/null
  sed -i'' -e 's/^VERSION = .*/VERSION = "2000-01-01.0"/' "$OLD/mstool_server.py"
  python3 "$OLD/mstool_server.py" --port 8911 --token "" --no-browser \
    > /tmp/lcms_srv_old.log 2>&1 &
  for _ in $(seq 60); do curl -sf -o /dev/null http://localhost:8911/ && break; sleep 0.5; done
  PORT=8911 run vertest.js timeout 900 node vertest.js
  pkill -f "$OLD/mstool_server.py" 2>/dev/null
  rm -rf "$OLD"
fi

# servergone: its own server, on its own port, which the test kills on purpose.
if [ -f servergone_test.js ]; then
  PID=/tmp/lcms_gone.pid
  python3 "$HERE/mstool_server.py" --port 8912 --token "" --no-browser \
    > /tmp/lcms_srv_gone.log 2>&1 &
  echo $! > "$PID"
  for _ in $(seq 60); do curl -sf -o /dev/null http://localhost:8912/ && break; sleep 0.5; done
  PORT=8912 PIDFILE="$PID" run servergone_test.js timeout 900 node servergone_test.js
  kill "$(cat "$PID")" 2>/dev/null; rm -f "$PID"
fi

pkill -f "mstool_server.py --port 88" 2>/dev/null
echo
echo "full output: $OUT"
if [ "$fails" -gt 0 ]; then echo "$fails suite(s) failed"; exit 1; fi
echo "everything passed"
