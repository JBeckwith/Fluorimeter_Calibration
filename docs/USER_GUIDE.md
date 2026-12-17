# User guide: building, checking and using a correction function

This guide assumes you have recorded the six standards and their blanks as in
[MEASUREMENT_PROTOCOL.md](MEASUREMENT_PROTOCOL.md). For installation see the
[README](../README.md).

There are three ways to use `fluorcal`, and all of them run the same code:

| | Best for |
|---|---|
| **GUI**: `fluorcal-gui` (or `python run_gui.py`) | most users; interactive checking |
| **Command line**: `fluorcal build calibration.yaml` | repeatable, scripted runs |
| **Python**: `import fluorcal` | notebooks, custom analysis |

To try it before you have real data:

```bash
fluorcal demo my_demo            # writes SIMULATED spectra + my_demo/calibration.yaml
fluorcal build my_demo/calibration.yaml
```

The demo data come from a simulated instrument with a known response. Use them to
learn the software, **never to correct real spectra**.

---

## 1. Building the correction function in the GUI

Tab **"1. Build correction function"**:

1. **Run information**: instrument (with serial number), operator, date. These are
   saved with the result.
2. **Acquisition settings**: the settings shared by every standard *and* every blank:
   bandpasses, integration time, scans, units, signal channel (uncorrected!),
   polarisers, detector voltage, temperature. If they differed between standards, use
   a manifest instead (section 3), which can hold per-standard settings.
3. **File columns**: which columns of your exported files hold the wavelength and
   the intensity (0 = first column). For most two-column exports this is 0 and 1.
4. **Standards table**, one row per standard:
   * λex: pre-filled from the paper; change it if you used something else;
   * OD at λex: the absorbance you measured (optional, but it is checked);
   * Sample file and Blank (solvent) file: **both are required**;
   * **"Blank recorded with identical settings"**: tick this only if it is true.
     The software will not proceed until all six are ticked.
5. **Check data** reads every file, runs all the checks and plots the raw data,
   without building anything. Fix any red errors.
6. **Build correction function**, then **Save results…**, which writes:
   * `correction_function.csv`: the result (see section 5);
   * `calibration_report.json`: every number, check and file name, for your records;
   * `calibration.yaml`: the manifest, so the run can be repeated exactly;
   * `raw_spectra.png`, `correction_function.png`: the diagnostic figures.

You can also **Save manifest…** and **Load manifest…** at any point.

Tab **"2. Correct a spectrum"** applies a correction function (just built, or loaded
from a `correction_function.csv`) to any spectrum. You again need **the sample and its
solvent blank**, and must confirm they were recorded identically. Tick *Drop points
outside the correction function's range* if your scan extends beyond 310–844 nm;
`fluorcal` never extrapolates.

---

## 2. Interpreting the result

### 2.1 The report: errors, warnings, information

* **ERROR** (red): nothing is built until you fix it. Typical errors:
  * a standard or a blank is missing;
  * a blank's wavelength axis differs from its sample's (different range or step);
  * a setting recorded for the sample differs from, or is missing for, the blank;
  * the instrument's own emission correction was on;
  * the scan doesn't reach far enough into the overlap with the neighbouring standard;
  * the blank-subtracted signal is ≤ 0 somewhere in the standard's range;
  * the signal channel or polarisers differ between standards.
* **WARNING** (orange): a correction function is built, but read every warning
  before you trust it. For example: OD too high; a standard excited > 10 nm away from
  the recommended wavelength; the Raman band of a blank in the wrong place (blank
  excited at a different wavelength?) or with a different strength from the sample's
  (different slits or integration time?); high background; possible detector
  saturation; emission bandpass or detector voltage differing between standards;
  **poor agreement in an overlap** (below).
* **INFO** (grey): for your information only.

### 2.2 The figures

**Raw spectra** (`raw_spectra.png`)
* Top: every sample (solid) and blank (dashed) on a log scale. Each blank should
  show only a flat dark level and a narrow solvent Raman band. A blank with a broad
  hump has a contaminated cuvette or solvent.
* Bottom: the blank-subtracted spectra (lines) against the standard spectra (dots).
  They differ *because of your instrument's response*, which is what is being measured.
  On a typical PMT instrument the measured red edges fall below the standard (low red
  sensitivity), e.g. LDS 751 peaks at a shorter wavelength than its standard. A
  completely different shape means the wrong file, compound or solvent.

**Correction function** (`correction_function.png`)
* Top: the spliced CF (black line, grey band = ±2σ) and each standard's contribution
  βᵢ·CFᵢ (dots). All dots should lie on one smooth curve. Sharp features that repeat
  across standards are real instrument features (e.g. grating polarisation anomalies
  near 440 and 660 nm in the paper). A feature seen by only one standard points to a
  problem with that standard.
* Middle: the **residuals** βᵢ·CFᵢ / CF − 1, in %. Outside the overlaps only one
  standard contributes and the residual is exactly 0. **Inside the overlaps they should
  scatter around 0 within about ±3 %, with no trend.** That is the key quality
  indicator.
* Bottom: the statistical (noise) uncertainty of the CF. It rises at the ends, mostly
  beyond ~750 nm where PMT sensitivity falls.

### 2.3 The overlap numbers

For each pair of neighbouring standards the summary prints, for example:

```
coumarin153 -> DCM: alpha = 1.174 +/- 0.00038 over 556-678 nm; ratio varies by up to 1.0%
(trend +0.0% per 100 nm), reduced chi^2 = 0.9
```

* **alpha** is the scale factor linking the two pieces (Eq. 7 of the paper). Its value
  carries no information by itself: it depends on concentrations, lamp intensity,
  quantum yields and slits.
* **ratio varies by up to …** and **trend …** describe how well the two standards
  agree on the *shape* of the response where both are defined. Up to about 2–3 % is
  good; above 5 % triggers a warning. A clear **trend** means one of the two spectra is
  distorted. The usual causes, roughly in order of likelihood:
  1. the wrong blank, or a blank recorded differently (it adds or removes a sloping background);
  2. OD too high (the inner filter / self-absorption eats the blue edge);
  3. the wrong excitation wavelength, or an impure or degraded standard;
  4. detector non-linearity (peak too intense);
  5. wavelength-calibration error (shifts every feature).
* **reduced χ²** ≈ 1 means the scatter in the overlap is just what photon noise
  predicts. ≫ 1 means systematic disagreement, or that your intensity units aren't
  really counts (try the `empirical` noise model).

### 2.4 How accurate is it?

The `uncertainty` column is **statistical only** (photon noise propagated through the
splice). The dominant error is usually systematic: the paper estimates the standard
spectra and method to be accurate to **better than 10 % over the whole range, and much
better (a few %) over the central part of a typical spectrum**. Errors are largest at
the extreme ends (< 330 nm and > 750 nm). An independent check with quinine sulfate
(protocol, section 6) is the best way to establish the accuracy on *your* instrument.

---

## 3. The manifest (command line and Python)

A manifest is a YAML file describing one calibration. Create a commented template
with:

```bash
fluorcal template calibration.yaml
```

Its structure:

```yaml
instrument: "Horiba FluoroMax-4, R928P, serial 1234"
loader: {wavelength_column: 0, intensity_column: 1, delimiter: auto}
common_settings:              # applied to every sample AND blank
  emission_slit_nm: 2.0
  excitation_slit_nm: 2.0
  integration_time_s: 0.5
  n_scans: 2
  intensity_units: cps
  signal_mode: "S1/R1"
  instrument_emission_correction: "off"
  excitation_polariser: none
  emission_polariser: none
standards:
  tryptophan:
    absorbance_at_excitation: 0.041
    settings: {excitation_nm: 265}        # applies to sample AND blank
    sample: {file: data/trp.csv, settings: {n_scans: 4}}
    blank:  {file: data/water_265.csv, settings: {n_scans: 4}}
  # ... all six ...
options:
  noise_model: poisson      # or empirical
  normalise: min            # CF = 1 at the most sensitive wavelength
  smooth_window_nm: null
  max_linear_signal: 2.0e6
```

Settings are merged in the order `common_settings` → the standard's `settings` → the
file's own `settings`. After merging, the sample and the blank must agree exactly,
and a setting given for only one of them is an error. File paths are relative to the
manifest.

```bash
fluorcal build calibration.yaml -o results/
fluorcal apply --cf results/correction_function.csv \
               --sample my_dye.csv --blank my_solvent.csv --excitation 420 \
               --setting emission_slit_nm=2 --setting signal_mode=S1/R1
```

`fluorcal build --partial` accepts a *contiguous* subset of standards (e.g. TPB, C153,
DCM). The result then covers only their range. Use it only if you never record
outside that range.

### Python

```python
import fluorcal

cal = fluorcal.load_manifest("calibration.yaml")
cf = fluorcal.build_correction_function(cal.measurements, instrument=cal.instrument)
print(cf.report.format())
print(cf.summary())
cf.save("correction_function.csv")

# Correct a spectrum: the blank is mandatory, and its settings are compared.
s = fluorcal.AcquisitionSettings({"excitation_nm": 420, "emission_slit_nm": 2})
m = fluorcal.Measurement(
    sample=fluorcal.read_spectrum("my_dye.csv"),
    blank=fluorcal.read_spectrum("my_solvent.csv"),
    sample_settings=s, blank_settings=fluorcal.AcquisitionSettings(dict(s.values)),
)
res = fluorcal.apply_correction(m, fluorcal.CorrectionFunction.load("correction_function.csv"))
nu, i_nu = res.wavenumber()        # spectrum per unit wavenumber
res.save("my_dye_corrected.csv")
```

---

## 4. Input files

Any text export works: CSV, tab- or space-separated, with any number of header or
footer lines (non-numeric lines are skipped). Choose the columns with
`wavelength_column` / `intensity_column` (0-based). This handles Cary Eclipse files
with several column pairs. Files in wavenumber can be read with
`read_spectrum(path, wavelength_unit="cm-1")`, which also applies the λ² Jacobian.
Wavelengths may be ascending or descending.

**Intensity units and the noise model.** The paper weights each point by photon-counting
(Poisson) statistics. For these weights to be right across standards measured with
different integration times, `fluorcal` needs to convert intensities into counts:

* `intensity_units: cps` plus `integration_time_s` (and `n_scans`): counts = I × t × n;
* `intensity_units: counts`: used directly;
* anything else: the values are treated as counts, which is fine if all standards
  used the same integration time.

If your signal is not photon counting (e.g. an analogue detector or a ratio with
arbitrary scaling), choose `noise_model: empirical`, which estimates the noise from
the point-to-point scatter of the data. The two models give nearly identical
correction functions for good data; the choice matters only in the weighting of
overlaps.

---

## 5. Using the correction function

`correction_function.csv` contains:

| column | meaning |
|---|---|
| `wavelength_nm` | emission wavelength |
| `correction_factor` | CF(λ), normalised to 1 at its minimum (the most sensitive wavelength) unless chosen otherwise |
| `uncertainty` | 1σ statistical uncertainty of CF |
| `n_standards` | how many standards contribute at that wavelength (1 or 2) |

Comment lines (`#`) at the top record the instrument, date and response-defining
settings.

The technical spectrum is `(sample − blank) × CF`, on the sample's own wavelength
points. `fluorcal apply` and the GUI interpolate CF (log-linearly) onto those points.
The output CSV holds the uncorrected and corrected spectrum, its uncertainty, the
normalised spectrum and the **wavenumber representation**
(`I(ν̃) = I(λ)·λ²`, normalised), which is what you need for e.g. band-shape analysis or
Strickler–Berg calculations.

**Rules for valid use**

1. Same emission bandpass, detector and voltage, grating, polarisers and signal
   channel as the calibration. `fluorcal` warns when it can see a difference.
2. Raw, uncorrected signal (instrument correction off).
3. Always subtract a matching solvent blank first (enforced).
4. Only within 310–844 nm (enforced; no extrapolation).
5. The correction is for **emission** spectra. For quantum yields you additionally need
   the absorbance, refractive-index and (if relevant) inner-filter corrections; the
   correction function makes the *integrated* corrected spectra comparable.

---

## 6. What the code does (for the curious)

For each standard *i* (Eq. 4 of the paper): CFᵢ(λ) = Fᵢ(λ) / Jᵢ(λ), where Fᵢ is the
tabulated standard spectrum (Table III, interpolated with a shape-preserving PCHIP
spline) and Jᵢ is your blank-subtracted spectrum. Only the Table III range (above
10 % of the peak) is used.

Adjacent standards are linked by αⱼ, the inverse-variance-weighted mean of
CFⱼ₋₁/CFⱼ over their overlap (Eqs. 7–8). The cumulative factors βᵢ = Π αₖ (Eq. 9)
put every piece on a common scale. The final CF is the inverse-variance-weighted mean
of the βᵢ·CFᵢ at each wavelength (Eqs. 10–11).

Variances follow photon statistics. Unlike the paper, they include the blank's
noise (var = sample + blank counts), and the α uncertainties are inflated by √χ²ᵣ when
the overlap scatter exceeds the noise. All CFᵢ are placed on a common grid (the finest
measured step), so standards may be recorded with different steps.

Tests (`pytest`) build correction functions from simulated instruments with a known
response and check that it is recovered to better than 2 % over 310–780 nm. They
also check that each "insist" rule really does stop the calculation.
