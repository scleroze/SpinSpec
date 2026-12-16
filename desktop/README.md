# SpinSpec Desktop 1.0.0

SpinSpec Desktop 1.0.0 — portable Windows x64

1. Extract the entire ZIP to a writable folder. Do not run the EXE within
   the ZIP, and keep all executables, DLLs and Qt plugin subfolders together.
2. Run SpinSpecDesktop.exe. No MSYS2, Qt, Python or Gnuplot installation is
   needed. The package is unsigned; follow your institution's software policy.
3. Create a writable results directory, then choose Settings > Calculation
   output directory... and select it.
4. Open a small built-in model (e.g. H-P two spins at zero field).
   The full quantum calculation produces discrete transitions. Selecting a
   frequency window or changing FWHM reuses them without diagonalization.
5. Larger calculations require increasing RAM, disk space and time.
   For a 16-spin model allow sufficient disk space; the GUI estimates a
   conservative budget before launch. Cancel stops the active operation.
6. Open Save image... to export SVG or PNG. The SET file contains the spin
   parameters; keep the version, isotope mode and observation group choices
   alongside simulation results for reproducibility.

Physics and limitations:
- Exact isotropic scalar J-coupled spin-1/2 Hamiltonian, up to 16 nuclei;
  signed gamma-weighted transverse observation operator.
- Strengths are relative squared matrix elements, not a prediction of the
  calibrated experimental FID (preparation, populations, relaxation and
  receiver response are not modeled).
- Frequency windows are not group operator components. Enable Calculate
  group components to compute the separate operators and signed interference.
- Natural abundance supports one variable 13C OR 29Si position; 15N remains
  fully enriched, 14N and other spin > 1/2 nuclei are not supported.
  Deuterium is neglected. Natural mixtures and group operators cannot be
  calculated together. Some library models are illustrative/reduced.
- The full 16-spin TEP ordinary calculation was verified with the RC1
  package on two Windows PCs. Large grouped models need separate validation.

License and corresponding source:
SpinSpec is GPL-3.0-or-later (LICENSE.txt); no warranty. Free copying,
modification and redistribution are permitted under the applicable licenses.
Third-party components retain their own licenses; see third-party-licenses,
RUNTIME-LICENSES.txt and RUNTIME-SOURCES.tsv in the release build.
Complete matching project and dependency sources are provided next to the
binary at https://github.com/scleroze/SpinSpec/releases/tag/desktop-v1.0.0
BUILD-INFO.txt records the exact revision and package versions.

Please cite SpinSpec Desktop 1.0.0, Pavel Kupriyanov (2026), and the release URL
in scientific publications. See CITATION.cff at the release tag.
Project: https://nmrspec.org
