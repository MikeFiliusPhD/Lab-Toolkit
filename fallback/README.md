# fallback/ — the old conversion route

Not needed for normal use: since v1.20 the tool reads `.lcd` and `.wiff` + `.wiff.scan`
directly.

Kept for files the built-in reader refuses (MS/MS, IDA, other multi-experiment QTOF
methods, `.wiff2`-only acquisitions, Shimadzu profile-mode or PDA data):

- `1_convert_folder.bat` — msconvert every raw file in a folder to `.mzML` (Windows,
  needs ProteoWizard)
- `convert_uv.R` — Shimadzu UV to `_UV.csv` via chromConverter (needs R)

Drop the resulting `.mzML` (and `_UV.csv`) in the tool as before.
