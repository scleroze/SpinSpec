# SpinSpec Desktop 1.0.0

The first standalone Windows x64 release of SpinSpec Desktop, a free,
open-source nuclear magnetic resonance spectrum simulator. This release
is separate from the existing web calculator (SpinSpec 1.2.0).

## Features

- Exact Hamiltonian block diagonalization for up to 16 coupled spin-½ nuclei
  with isotropic scalar J coupling, Zeeman terms and chemical shifts.
- Zero-, Earth's-field and high-field spectra; signed gamma-weighted
  transverse operator strengths and optional group components plus signed interference.
- Cached transitions; rapidly change frequency windows and Lorentzian FWHM
  without diagonalizing again.
- One variable ¹³C **or** ²⁹Si site at natural abundance; all other listed
  nuclei fixed. ¹⁵N remains enriched; spin-1 ¹⁴N and higher spins unsupported.
  Group component calculations and natural-abundance mixtures are separate modes.
- Built-in model library, .set import/export, interactive zoom/pan, SVG/PNG export.
- Portable Windows x64 package with numerical dependencies and Qt; no
  development tools required on the target PC.

## Download and run

Download **SpinSpecDesktop-1.0.0-win64.zip**, extract the entire archive,
run `SpinSpecDesktop.exe` and set **Settings → Calculation output directory...**
to a writable results directory. Start with a two-spin example.
The package is unsigned; follow your workplace security policies.

## Validation and scientific scope

The RC1 code completed the ordinary 16-spin triethyl phosphate model
(0.05 mT, 0.5 Hz FWHM) on two Windows computers. On an AMD Athlon 3000G
(2 cores / 4 threads, 32 GB DDR4), the quantum calculation took 1485.749 s;
on the development PC an earlier build took 641.624 s. Both reported the
same total strength to displayed precision (124223.088348078), and SSP
validation passed. Workstation timings are indicative, not guaranteed.
Local rendering on the Athlon took 0.494 s for the proton window and 0.601 s
for the phosphorus window. The release build additionally runs numerical
group/isotope integration tests and a portable startup test in Windows CI.

The strengths are relative squared matrix elements, not calibrated FID
amplitudes. Preparation, populations, relaxation, pulse sequences, receiver
response, natural nitrogen and nuclei with spin greater than ½ are outside
this version. The 16-spin grouped-operator case has not been separately
benchmarked. Some example models are illustrative or reduced.

## License, source and citation

SpinSpec is GPL-3.0-or-later. Third-party runtime components remain under
their respective licenses. The binary includes the notices, exact build
revision and runtime source manifest. The
**SpinSpecDesktop-1.0.0-corresponding-sources.tar** asset includes the tagged
project source, exact MSYS2 runtime package source archives and build recipes.
Use **SHA256SUMS.txt** to verify the downloaded assets.

Suggested citation: Kupriyanov, P. (2026). *SpinSpec Desktop: Quantum
simulation of NMR spectra* (Version 1.0.0) [Computer software].
https://github.com/scleroze/SpinSpec/releases/tag/desktop-v1.0.0

Web calculator: https://nmrspec.org
