# fluorcal: fluorimeter emission correction from secondary standards

`fluorcal` builds the wavelength-dependent **emission correction function** of a
fluorimeter (310–844 nm) from spectra of the six secondary emission standards of

> J. A. Gardecki and M. Maroncelli, "Set of Secondary Emission Standards for Calibration of
> the Spectral Responsivity in Emission Spectroscopy", *Appl. Spectrosc.* **52**, 1179–1189
> (1998), [doi:10.1366/0003702981945192](https://doi.org/10.1366/0003702981945192).

(tryptophan, α-NPO, TPB, coumarin 153, DCM and LDS 751), and applies it to your own
spectra. It can be used through a desktop GUI, the command line, or Python.

`fluorcal` is strict about its input. It requires:

* **all six standards** (a contiguous subset only with an explicit opt-in), and
* **a solvent blank for every fluorescence spectrum, recorded the same way**: the same
  wavelength grid, and the same acquisition settings, which you must record for both
  (instrument files rarely contain them). The standards must share the
  response-defining settings (emission bandpass, detector, polarisers, uncorrected
  signal channel); and
* **absorption spectra of every standard solution and of its pure solvent**, from which
  `fluorcal` reads the absorbance at the excitation wavelength (target 0.04 ± 0.01) and
  checks for self-absorption.

It also checks for detector saturation, coverage of the overlaps and the agreement of
neighbouring standards.

## Documentation

1. **[docs/MEASUREMENT_PROTOCOL.md](docs/MEASUREMENT_PROTOCOL.md)**: what to buy, how to
   prepare the solutions and how to record the spectra and blanks (with a log sheet).
2. **[docs/USER_GUIDE.md](docs/USER_GUIDE.md)**: how to run the software, how to read its
   report and figures, and how to use the correction function correctly.

Both are also shown in the GUI's *Help* tab.

## Installation

Requires Python ≥ 3.10. Use a virtual environment.

**With pip / venv**

```bash
git clone https://github.com/JBeckwith/Fluorimeter_Calibration.git
cd Fluorimeter_Calibration
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -e .                     # or: pip install -r requirements.txt
```

**With conda**

```bash
conda env create -f environment.yml
conda activate fluorcal
```

Check the installation:

```bash
pytest -q            # needs `pip install -e ".[dev]"` or requirements.txt
```

## Try it first

`fluorcal demo` writes a complete **simulated** calibration (all 24 spectra and a
manifest), so you can try the GUI or the command line before measuring anything:

```bash
fluorcal demo demo/
```

Never use the simulated files to correct real data.

## Using the GUI

Start it with `fluorcal-gui` (or `python run_gui.py` from the repository).

**Tab 1, "Build correction function"**

1. Fill in the **standards table**, one row per standard:
   * λex, excitation bandpass, integration time and number of scans (these may differ
     between standards; each applies to the standard *and* its blank);
   * the **four files**: fluorescence of the solution and of the solvent blank, and
     absorption of the solution and of the solvent. Click a file button to choose a
     file, or drag one onto it; right-click clears it.

   Or click **Load manifest…** to fill everything in from a saved manifest (try
   `demo/calibration.yaml`).
2. Enter the **settings shared by every standard and blank**: emission bandpass,
   signal channel (uncorrected), units, polarisers. They are required: most
   instruments don't store them in the exported files, so copy them from your log sheet.
3. Fill in the **Run** box (instrument, operator, date, notes).
4. **Advanced** (collapsed) holds the file columns and the build options. The defaults
   suit most two-column exports.
5. Click **Check data** to read every file and run all the checks, then fix any red
   errors in the *Report*.
6. Click **Build correction function**. Confirm that every blank was measured exactly
   like its solution, with the instrument's own emission correction off. Then look at
   the *Raw spectra* and *Correction function* figures and read the warnings.
7. Click **Save results…** to write `correction_function.csv`, `calibration_report.json`,
   `calibration.yaml` and the figures.

**Tab 2, "Correct a spectrum"**

1. Choose a `correction_function.csv`; it loads straight away. One you have just built
   is loaded automatically.
2. Choose the sample's fluorescence spectrum and its solvent blank. Absorption spectra
   are optional here; if you give them, `fluorcal` also checks the absorbance and the
   self-absorption.
3. Set the excitation wavelength, and check the settings. They start from the
   calibration's, and are compared with it.
4. Click **Correct spectrum**, then **Save corrected spectrum…**. The CSV contains the
   spectrum per unit wavelength and per unit wavenumber.

The *Help* tab shows the measurement protocol and the user guide.

## Using the command line

```bash
fluorcal standards                   # the six standards: solvent, λex, range, CAS
fluorcal template calibration.yaml   # a commented manifest to fill in
```

**Build a correction function.** Edit `calibration.yaml`: the four files of each
standard, and the settings in `common_settings` (per-standard values go under that
standard's `settings`). Then:

```bash
fluorcal build calibration.yaml -o results/
```

This prints the report and writes `results/correction_function.csv`,
`calibration_report.json`, `raw_spectra.png` and `correction_function.png`. It stops,
with a list of the errors, if anything required is missing or inconsistent. Options:
`--empirical-noise` (for non-photon-counting detectors) and `--partial` (a contiguous
subset of the standards; the result covers only their range).

**Correct a spectrum.**

```bash
fluorcal apply --cf results/correction_function.csv \
    --sample dye.csv --blank solvent.csv --excitation 420 \
    --settings calibration.yaml --setting n_scans=4 \
    --abs-sample dye_abs.csv --abs-blank solvent_abs.csv
```

* `--settings` says how the sample and blank were recorded. Give it a YAML file of
  settings, or the calibration manifest (its `common_settings` are used).
  `--setting KEY=VALUE` overrides single entries. The settings are required.
* `--abs-sample` / `--abs-blank` are optional, but must be given together.
* `--crop` drops points outside the correction function's range (310–844 nm);
  without it, they are an error. `fluorcal` never extrapolates.
* The output is `dye_corrected.csv` and a `.png` (change it with `-o`).

Every command has `-h` for help, e.g. `fluorcal apply -h`.

## Using it from Python

```python
import fluorcal
cal = fluorcal.load_manifest("calibration.yaml")
cf = fluorcal.build_correction_function(cal.measurements, instrument=cal.instrument)
print(cf.report.format()); print(cf.summary())
cf.save("correction_function.csv")
```

See the [user guide](docs/USER_GUIDE.md) for correcting spectra from Python.

The corrected (technical) spectrum is `(sample − blank) × CF(λ)`.

## Spectral representation

The corrected spectrum is in **photons per unit wavelength**, *I(λ)*. To interpret it
(band shapes, maxima, Stokes shifts, mirror symmetry with absorption), change the
representation as Angulo, Grampp & Rosspeintner (2006) recommend:

* **wavenumber:** *I(ν̃) = I(λ)·λ²*. A 1 nm step covers *10⁷/λ²* cm⁻¹: 111 cm⁻¹ at
  300 nm, 28 cm⁻¹ at 600 nm. So photons per nm become photons per cm⁻¹ by
  multiplying by λ² (up to a constant). `fluorcal` gives this in its output (`wavenumber()`, the `per_cm-1`
  column).
* **transition-dipole-moment representation:** emission *I(ν̃)/ν̃³* (so *I(λ)·λ⁵*
  overall), absorption *ε(ν̃)/ν̃*. These factors divide out the ν̃³ (spontaneous emission)
  and ν̃ (absorption) dependence of the radiation field, leaving *|M|²* times the line
  shape. Only in this representation do absorption and emission bands have their
  intrinsic shape and position. `fluorcal` computes it: `to_tdm()` (emission),
  `absorption_to_tdm()`, `CorrectedSpectrum.tdm()`, and the `tdm` column of the
  corrected CSV.

![DCM standard spectrum in three representations](docs/figures/spectral_representation.png)

For DCM the emission maximum moves by 345 cm⁻¹ between the three representations. See
section 8 of the [measurement protocol](docs/MEASUREMENT_PROTOCOL.md) for the derivation.

> G. Angulo, G. Grampp and A. Rosspeintner, "Recalling the appropriate representation of
> electronic spectra", *Spectrochim. Acta A Mol. Biomol. Spectrosc.* **65**, 727–731 (2006),
> [doi:10.1016/j.saa.2006.01.007](https://doi.org/10.1016/j.saa.2006.01.007).

## Repository layout

```
src/fluorcal/
    standards.py     Table II/III of the paper (data/gardecki_maroncelli_1998_table3.csv)
    spectrum.py      Spectrum, AcquisitionSettings, Absorption, Measurement (sample + mandatory blank)
    io.py            reading instrument exports; writing results
    validation.py    all checks (errors / warnings / info)
    correction.py    the splicing algorithm (Eqs. 4, 7-11) and applying a CF
    manifest.py      YAML manifests
    plotting.py      diagnostic figures
    synthetic.py     simulated instrument for tests and the demo
    cli.py           `fluorcal` command
    gui/             PyQt6 desktop application
docs/                measurement protocol and user guide
tests/               pytest suite
```

## Data provenance

`src/fluorcal/data/gardecki_maroncelli_1998_table3.csv` holds the standard emission
spectra (Table III of the paper, 2 nm steps, photons/nm, normalised). If you use this software, please cite the paper above.

## License and citation

`fluorcal` is released under the [MIT License](LICENSE): you may use, modify and
redistribute it for any purpose, provided the copyright and license notice are kept.

The standard emission spectra bundled with `fluorcal` (Table III) come from:

> J. A. Gardecki and M. Maroncelli, "Set of Secondary Emission Standards for Calibration of
> the Spectral Responsivity in Emission Spectroscopy", *Appl. Spectrosc.* **52**, 1179–1189
> (1998), [doi:10.1366/0003702981945192](https://doi.org/10.1366/0003702981945192).

Please cite this paper whenever you publish spectra corrected with `fluorcal`.
