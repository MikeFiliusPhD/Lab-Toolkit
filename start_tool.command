#!/bin/bash
# start_tool.command - run Lab Toolkit on a Mac.
# Double-click this file in Finder. The first time, macOS may refuse: then
# right-click it and choose Open, and confirm.
#
# This runs the tool locally at http://localhost:8800. It reads raw .lcd and
# .wiff + .wiff.scan files directly - no ProteoWizard, no R, no conversion pc.

cd "$(dirname "$0")" || exit 1

echo
echo "  ===================================================="
echo "   Lab Toolkit - local"
echo "  ===================================================="
echo

PY="$(command -v python3)"
if [ -z "$PY" ]; then
  echo "  Python 3 is not installed."
  echo
  echo "  Either run:   xcode-select --install"
  echo "  or install from https://www.python.org/downloads/macos/"
  echo
  read -r -p "  Press Return to close. "
  exit 1
fi
echo "  Python: $PY"

if ! "$PY" -c "import numpy, scipy, matplotlib, lxml" >/dev/null 2>&1; then
  echo
  echo "  Installing the libraries it needs (one time, a few minutes)..."
  echo
  "$PY" -m pip install --user numpy scipy matplotlib lxml || \
  "$PY" -m pip install --break-system-packages numpy scipy matplotlib lxml
  echo
  if ! "$PY" -c "import numpy, scipy, matplotlib, lxml" >/dev/null 2>&1; then
    echo "  Could not install them. Try this in Terminal and send me what it says:"
    echo "      python3 -m pip install --user numpy scipy matplotlib lxml"
    echo
    read -r -p "  Press Return to close. "
    exit 1
  fi
fi

if lsof -nP -iTCP:8800 -sTCP:LISTEN >/dev/null 2>&1; then
  echo
  echo "  Port 8800 is already in use - the tool is probably already running."
  echo "  Open http://localhost:8800/ , or close the other window first."
  echo
  read -r -p "  Press Return to close. "
  exit 1
fi

# The server opens the browser itself once it is listening (one window, not two).
echo
echo "  Starting. Your browser will open in a moment."
echo "  Leave this window open while you work. Stop it with Quit in the page, or Ctrl+C here."
echo
"$PY" mstool_server.py --port 8800

echo
read -r -p "  Press Return to close this window. "
