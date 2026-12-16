#!/bin/sh
# Bundle the Structure tab (Mol* 5.13.1) into one file for Lab Toolkit.
# Run from a folder with molstar 5.13.1 + esbuild in node_modules and this file as src/app_tk.js;
# output: structure/lab-structure.js
npx esbuild src/app_tk.js --bundle --minify --format=iife --log-level=warning \
  --loader:.jpg=dataurl --loader:.png=dataurl --external:path --external:fs --external:crypto \
  --outfile="${1:-/tmp/ls_test.js}"
