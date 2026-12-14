# Structure tab — source and build

`app_tk.js` is the Structure tab's own code (Mol* plus the control panel). It is bundled with
the Mol* library into `../lab-structure.js`. Users never need any of this; the built files in
`structure/` are all the Toolkit needs. Only rebuild after changing `app_tk.js` or to update Mol*.

```bash
cd structure/src
npm install            # molstar 5.13.1 + esbuild (see package.json)
npm run build          # writes ../lab-structure.js
cp node_modules/molstar/build/viewer/molstar.css ..        # only after a Mol* update
cp node_modules/molstar/LICENSE ../LICENSE-molstar.txt     # only after a Mol* update
```

Element ids in `ui.html` for this tab all start with `sv-`; the tab's code only listens inside
`#pane-str`. `ui.html` loads the bundle the first time the tab is opened (`sopen()`), so the
other tabs start as before. Remote structures are fetched by the server (`/api/structure_fetch`).
