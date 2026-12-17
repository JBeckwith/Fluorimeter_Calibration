# fluorcal: fluorimeter emission correction from secondary standards

`fluorcal` builds the wavelength-dependent **emission correction function** of a
fluorimeter (310–844 nm) from spectra of the six secondary emission standards of

> J. A. Gardecki and M. Maroncelli, "Set of Secondary Emission Standards for Calibration of
> the Spectral Responsivity in Emission Spectroscopy", *Appl. Spectrosc.* **52**, 1179–1189
> (1998).

(tryptophan, α-NPO, TPB, coumarin 153, DCM and LDS 751), and applies it to your own
spectra. It can be used through a desktop GUI, the command line, or Python.

`fluorcal` is strict about its input. It requires:

* **all six standards** (a contiguous subset only with an explicit opt-in), and
* **a solvent blank for every fluorescence spectrum, recorded the same way**: same
  wavelength grid and the same recorded acquisition settings. The standards must share
  the response-defining settings (emission bandpass, detector, polarisers, uncorrected
  signal channel). It also checks absorbance, saturation, the position and strength of
  the solvent Raman band, coverage of the overlaps, and the agreement of neighbouring
  standards.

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
git clone <this repository> fluorcal && cd fluorcal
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

## Quick start

```bash
fluorcal-gui                       # start the GUI (or: python run_gui.py)

fluorcal standards                 # the six standards, solvents, λex, ranges
fluorcal template calibration.yaml # a commented manifest to fill in
fluorcal build calibration.yaml -o results/
fluorcal apply --cf results/correction_function.csv \
    --sample dye.csv --blank solvent.csv --excitation 420

fluorcal demo demo/                # SIMULATED data to try everything on
```

```python
import fluorcal
cal = fluorcal.load_manifest("calibration.yaml")
cf = fluorcal.build_correction_function(cal.measurements, instrument=cal.instrument)
print(cf.summary()); cf.save("correction_function.csv")
```

The corrected (technical) spectrum is `(sample − blank) × CF(λ)`.

## Repository layout

```
src/fluorcal/
    standards.py     Table II/III of the paper (data/gardecki_maroncelli_1998_table3.csv)
    spectrum.py      Spectrum, AcquisitionSettings, Measurement (sample + mandatory blank)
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
spectra (Table III of the paper, 2 nm steps, photons/nm, normalised). It was taken from
the published table, and two independent text extractions were cross-checked (all 501
values agree). If you use this software, please cite the paper above.

## License and citation

`fluorcal` is released under the [MIT License](LICENSE): you may use, modify and
redistribute it for any purpose, provided the copyright and license notice are kept.

The standard emission spectra bundled with `fluorcal` (Table III) come from:

> J. A. Gardecki and M. Maroncelli, "Set of Secondary Emission Standards for Calibration of
> the Spectral Responsivity in Emission Spectroscopy", *Appl. Spectrosc.* **52**, 1179–1189
> (1998).

Please cite this paper whenever you publish spectra corrected with `fluorcal`.
