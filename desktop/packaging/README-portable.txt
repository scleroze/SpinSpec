SpinSpec Desktop 1.0 RC1 — portable Windows x64 test build

1. Extract the entire ZIP to a writable folder, for example
   C:\Users\YOURNAME\SpinSpecDesktop. Do not run the EXE within the ZIP.
2. Run SpinSpecDesktop.exe. Keep all DLLs, executables and Qt subfolders
   together. No installation of MSYS2, Qt, Python or Gnuplot is needed.
3. Create a writable results folder (e.g. in Documents), then select
   Settings > Calculation output directory... and choose that folder.
4. Choose a small example from the model library. Confirm that the
   calculation and plot finish; change FWHM and select a local
   frequency window. Export an SVG/PNG. Then try larger models.
5. To remove the program, delete the unpacked program folder.
   Results and personal models are stored separately; Windows user
   settings are retained by QSettings.

This is an unsigned release candidate, not the final public release.
Respect your organization's device/application policies. Do not bypass
a workplace security restriction.
Model-specific memory and disk requirements are shown by the GUI.
Spectral strengths are relative operator strengths, not calibrated FIDs.

GPL-3.0: see LICENSE.txt. Exact source revision and package versions
are recorded in BUILD-INFO.txt. Third-party notices are included where
provided in the installed MSYS2 packages. Final public distribution
will require a corresponding-source and licensing review.

Project: https://github.com/scleroze/SpinSpec
Web calculator: https://nmrspec.org
