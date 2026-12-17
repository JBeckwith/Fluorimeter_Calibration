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

Tab **"1. Build correction function"**. The buttons are along the top; fill in the
form from the top down:

1. **Standards table**, one row per standard:
   * λex (pre-filled from the paper; change it if you used something else), excitation
     bandpass, integration time and number of scans. These may differ between
     standards; each applies to the standard *and* its blank;
   * **four files, all required**: the fluorescence of the solution and of the
     solvent blank, and the absorption of the solution and of the solvent. Click a
     file button to choose a file, or drag one onto it from your file manager;
     right-click to clear it. Hover to see the full path. `fluorcal` subtracts the
     solvent's absorption itself and reads off the absorbance at λex.
2. **Settings shared by every standard and blank**, because they define the instrument
   response: emission bandpass, signal channel (uncorrected!), units, polarisers, and
   optionally detector voltage and temperature.
   These are **required**: most instruments don't store them in the exported files,
   so copy them from your log sheet.
3. **Run**: instrument (with serial number), operator, date and notes, saved with
   the result.
4. **Advanced** (click to expand; usually left alone):
   * file columns: which columns of your exported files hold the wavelength and the
     intensity (fluorescence) or absorbance (absorption); 0 = first column. For most
     two-column exports this is 0 and 1;
   * build options: noise model, normalisation, smoothing, detector linear limit.
5. **Check data** reads every file, runs all the checks and plots the raw data,
   without building anything. Fix any red errors.
6. **Build correction function**. You are asked to confirm that every blank was
   measured in exactly the same way as its solution, and that the instrument's own
   emission correction was off. `fluorcal` cannot see this from the files, so answer
   *No* if you are not sure, and re-measure. Then
   **Save results…**, which writes:
   * `correction_function.csv`: the result (see section 5);
   * `calibration_report.json`: every number, check and file name, for your records;
   * `calibration.yaml`: the manifest, so the run can be repeated exactly;
   * `raw_spectra.png`, `correction_function.png`: the diagnostic figures.

You can also **Save manifest…** and **Load manifest…** at any point.

Tab **"2. Correct a spectrum"** applies a correction function (just built, or chosen
as a `correction_function.csv`, which loads it straight away) to any spectrum. You again need **the sample and its
solvent blank**, and the settings they were recorded with. These start from the
calibration's settings; change any that differ, because they are compared with the
calibration. You must again confirm that the blank was recorded like the sample.
Absorption spectra (solution and solvent) are optional here: if you give them,
`fluorcal` checks the absorbance and the self-absorption of your sample. Tick *Drop points
outside the correction function's range* if your scan extends beyond 310–844 nm;
`fluorcal` never extrapolates.

---

## 2. Interpreting the result

### 2.1 The report: errors, warnings, information

* **ERROR** (red): nothing is built until you fix it. Typical errors:
  * a standard, a blank or a standard's absorption spectra are missing;
  * a blank's wavelength axis differs from its sample's (different range or step);
  * a required setting is not recorded, or a setting differs between the sample and the blank;
  * the absorption spectra don't reach the excitation wavelength, or give an
    absorbance ≤ 0 there (swapped files?);
  * the instrument's own emission correction was on;
  * the scan doesn't reach far enough into the overlap with the neighbouring standard;
  * the blank-subtracted signal is ≤ 0 somewhere in the standard's range;
  * the signal channel or polarisers differ between standards.
* **WARNING** (orange): a correction function is built, but read every warning
  before you trust it. For example: absorbance at λex above 0.05; self-absorption
  (the solution absorbs where it emits, i.e. where its fluorescence is ≥ 5 % of its
  peak, enough to lose more than ≈ 2 % of the emission); absorption spectra that stop
  before the end of the emission range; a standard
  excited > 10 nm away from the recommended wavelength; high background; possible detector
  saturation; emission bandpass or detector voltage differing between standards;
  **poor agreement in an overlap** (below).
* **INFO** (grey): for your information only.

### 2.2 The figures

**Raw spectra** (`raw_spectra.png`)
* Top: every sample (solid) and blank (dashed) on a log scale. Each blank should
  show only a flat dark level and a narrow solvent Raman band. A blank with a broad
  hump has a contaminated cuvette or solvent.
* Middle: the blank-subtracted spectra (lines) against the standard spectra (dots).
  They differ *because of your instrument's response*, which is what is being measured.
* Bottom: the solvent-subtracted absorption spectra. The dot on each is the absorbance
  at its excitation wavelength, which should sit in the grey 0.04 ± 0.01 band. Each
  curve should be close to zero across that standard's emission range.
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
absorption_loader: {wavelength_column: 0, intensity_column: 1}   # for the UV-Vis files
common_settings:              # applied to every sample AND blank; all required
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
    settings: {excitation_nm: 265}        # applies to sample AND blank
    sample: {file: data/trp.csv, settings: {n_scans: 4}}
    blank:  {file: data/water_265.csv, settings: {n_scans: 4}}
    absorption:                           # required: solution AND solvent
      sample: data/trp_abs.csv
      blank:  data/water_abs.csv
  # ... all six ...
options:
  noise_model: poisson      # or empirical
  normalise: min            # CF = 1 at the most sensitive wavelength
  smooth_window_nm: null
  max_linear_signal: 2.0e6
```

Settings are merged in the order `common_settings` → the standard's `settings` → the
file's own `settings`. After merging, every required setting (excitation wavelength,
both bandpasses, integration time, number of scans, intensity units, signal channel,
both polarisers) must be present for the sample and for the
blank, and they must agree exactly; a setting given for only one of them is an error.
File paths are relative to the manifest.

```bash
fluorcal build calibration.yaml -o results/
fluorcal apply --cf results/correction_function.csv \
               --sample my_dye.csv --blank my_solvent.csv --excitation 420 \
               --settings my_settings.yaml --setting n_scans=4 \
               --abs-sample my_dye_abs.csv --abs-blank my_solvent_abs.csv   # optional
```

`--settings` takes a YAML file of settings: either a plain mapping like
`common_settings` above, or a calibration manifest, whose `common_settings` are then
used. `--setting KEY=VALUE` overrides single entries. All the required settings must
be given; `fluorcal` refuses to correct a spectrum whose recording is not stated.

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

# Correct a spectrum: the blank is mandatory, and the settings must be recorded.
settings = {**cal.raw["common_settings"], "excitation_nm": 420}
m = fluorcal.read_measurement("my_dye.csv", "my_solvent.csv", settings,
                              abs_sample="my_dye_abs.csv", abs_blank="my_solvent_abs.csv")  # optional
res = fluorcal.apply_correction(m, fluorcal.CorrectionFunction.load("correction_function.csv"))
nu, i_nu = res.wavenumber()        # spectrum per unit wavenumber
nu, i_tdm = res.tdm()              # transition-dipole-moment representation, I(ν̃)/ν̃³
res.save("my_dye_corrected.csv")
```

---

## 4. Input files

Any text export works: CSV, tab- or space-separated, with any number of header or
footer lines (non-numeric lines are skipped). Choose the columns with
`wavelength_column` / `intensity_column` (0-based). This handles Cary Eclipse files
with several column pairs. Files in wavenumber can be read with
`read_spectrum(path, wavelength_unit="cm-1")`, which also converts the intensities from per cm⁻¹ to per nm (divides by λ²).
Wavelengths may be ascending or descending.

**Absorption files** are read the same way (`absorption_loader` in the manifest, the
"Absorption files" columns in the GUI). The values must be absorbance (optical
density) for the cuvette used for the fluorescence. The solution and its solvent must
share a wavelength grid, so record them with the same settings. Their grid need not
match the fluorescence grid.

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
| `n_standards` | how many standards contribute at that wavelength (1 to 3: e.g. TPB, coumarin 153 and DCM all cover 556–570 nm) |

Comment lines (`#`) at the top record the instrument, date and response-defining
settings.

The technical spectrum is `(sample − blank) × CF`, on the sample's own wavelength
points. `fluorcal apply` and the GUI interpolate CF (log-linearly) onto those points.
The output CSV holds the uncorrected and corrected spectrum, its uncertainty, the
normalised spectrum and the **wavenumber representation**
(`I(ν̃) = I(λ)·λ²`, normalised), which is what you need for e.g. band-shape analysis or
Strickler–Berg calculations, and the **transition-dipole-moment representation**
(`I(ν̃)/ν̃³`, normalised; column `technical_spectrum_tdm_normalised`), which is what
band shapes and peak positions should be compared in. For absorption use
`fluorcal.absorption_to_tdm(wavelength, epsilon)` (`ε(ν̃)/ν̃`). Why: see section 8 of
the measurement protocol (Angulo, Grampp & Rosspeintner, 2006).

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
