# Measurement protocol: recording the six emission standards

This protocol tells you what to measure, and how, so that `fluorcal` can build your
fluorimeter's emission correction function. It follows Gardecki & Maroncelli,
*Appl. Spectrosc.* **52**, 1179 (1998), [doi:10.1366/0003702981945192](https://doi.org/10.1366/0003702981945192) ("the paper").

> **The two rules `fluorcal` enforces**
>
> 1. **Every standard is measured**: all six, in one session, with the same
>    instrument configuration.
> 2. **Every fluorescence spectrum has its own solvent blank, measured the same
>    way**: the pure solvent, in the same cuvette, with *identical* excitation
>    wavelength, slits, integration time, number of scans, detector voltage,
>    polarisers, scan range and wavelength step.
> 3. **Every standard solution has an absorption spectrum, and so does its pure
>    solvent**, recorded in the same cuvette with the same spectrophotometer settings.
>    These files are supplied to `fluorcal` together with the fluorescence spectra.
> 4. **The settings are written down** for every spectrum (log sheet, section 5) and
>    entered in `fluorcal`. Most instruments do not store them in the exported file.
>
> If a blank or an absorption spectrum is missing, a blank covers a different wavelength
> range, or the recorded settings are missing or differ, `fluorcal` will refuse to build
> the correction function.

---

## 0. What a correction function is (and what it is not)

The spectrum your instrument records, *J(λ)*, is the true emission distorted by the
wavelength-dependent sensitivity of the emission monochromator, optics and
detector, *R(λ)*. The correction function is *CF(λ) ∝ 1/R(λ)*:

```
technical (corrected) spectrum  =  (sample − blank)  ×  CF(λ)
```

To find it, you record spectra of compounds whose true emission is known (the
"standards"), divide the known spectrum by the measured one, and splice the six
pieces together over 310–844 nm.

A correction function is valid **only for the configuration it was measured with**:
the same emission bandpass, grating, detector (and its voltage), polarisers and
signal channel. It corrects **emission** spectra only. It does not correct
excitation spectra, and on its own it is not enough for quantum yields.

---

## 1. Materials

| Standard | Solvent | λex (nm) | Table III range (nm) | Peak (nm) | CAS | Notes |
|---|---|---|---|---|---|---|
| L-Tryptophan | water (18 MΩ·cm) | 265 | 310–428 | 350 | 54-12-6 | weak; average ≥ 4 scans |
| α-NPO | methanol | 315 | 364–486 | 398 | 846-63-9 | slight shoulders on the peak |
| TPB (1,1,4,4-tetraphenyl-1,3-butadiene) | cyclohexane | 340 | 390–570 | 452 | 1450-63-1 | keep OD ≤ 0.05: concentration-dependent above 0.1 |
| Coumarin 153 (= Coumarin 540A) | methanol | 400 | 486–678 | 536–538 | 53518-18-6 | |
| DCM | methanol | 460 | 556–736 | 630 | 51325-91-8 | |
| LDS 751 (Exciton) | methanol | 550 | 646–844 | 730 | – (proprietary) | weak in the red on PMTs; average ≥ 4 scans |

You will also need:

* the highest-purity compounds available (the paper used ≥ 99 %, as received);
* HPLC- or spectroscopic-grade methanol and cyclohexane, and ultrapure water;
* a **UV-grade quartz 10 mm fluorescence cuvette** (tryptophan is excited at 265 nm and
  emits down to 310 nm). One is enough: for each standard, record the solvent blank and
  then the standard solution **in the same cuvette** (section 4), cleaning it thoroughly
  before moving on to the next standard;
* a UV-Vis spectrophotometer, to set the concentrations and to record the absorption
  spectra (solution and solvent) that `fluorcal` requires.

`fluorcal standards` prints this table.

---

## 2. Prepare the solutions (same day as the measurement)

1. Make a concentrated stock of each standard in its solvent (≈10⁻⁴–10⁻³ M).
2. Dilute until the **absorbance at λex is 0.04 ± 0.01** (1 cm path). Above 0.05 the
   inner-filter effect and self-absorption start to distort the spectrum.
3. **Record an absorption spectrum of every standard solution *and* of its pure solvent**
   (the absorption blank). These are a required input: you give both files to
   `fluorcal`, alongside the fluorescence spectra (four files per standard).
   * Use the same cuvette for both: the solvent first, then the solution. Use
     identical spectrophotometer settings (bandwidth, step, scan speed, baseline).
   * Scan **250–860 nm**, or at least from 10 nm below λex to 10 nm beyond the end of
     the standard's Table III range (the recommended ranges are in section 4).
   * Export each as text/CSV: a wavelength column and an absorbance column.
   * Do not subtract them yourself; `fluorcal` does it. It then reads the absorbance at
     λex (it must be 0.04 ± 0.01) and checks that the solution does not absorb within
     its own emission range (self-absorption). The files also document the concentration.
4. Prepare the solutions **immediately before use**. Work at 23 ± 2 °C.
5. These dyes are strongly fluorescent and their spectra overlap. Cross-contamination
   biases the splice, so use clean glassware and pipette tips for each dye.

---

## 3. Set up the fluorimeter

1. **Warm up** the lamp (≥ 30 min) and the detector (cooled PMTs: until the dark count
   is stable).
2. **Check the wavelength calibration**, e.g. with the water Raman band (397 nm for
   350 nm excitation) or a lamp line. Errors in wavelength become errors in intensity.
3. **Switch off every built-in emission correction.** Record the raw signal:
   * Horiba (FluoroMax / Fluorolog): use `S1` or `S1/R1`, **not** `S1c` or `S1c/R1c`.
   * Agilent Cary Eclipse: untick *Corrected spectra* / emission correction.
   * Edinburgh (FS5 / FLS): untick *Emission correction*.
   * Others: see the manual. The emission side must be uncorrected.
   A reference-detector (S/R) ratio is fine and recommended: it removes lamp drift.
4. **Choose the configuration you will use for your real samples, and keep it.**
   This means the emission bandpass, grating, detector and its voltage/gain,
   polarisers (none, or magic angle) and signal channel. The correction function
   only applies to spectra recorded with this configuration. The paper used 2 nm
   bandpass on both monochromators, right-angle geometry, no polarisers and S/R mode.
5. Excitation bandpass, integration time and number of scans may differ *between*
   standards, because they only change the overall scale (the excitation wavelength
   differs anyway). Within one standard, the blank must use exactly the sample's values.

---

## 4. Record the spectra

For **each** of the six standards:

| Step | What | Why |
|---|---|---|
| 1 | Fill the clean cuvette with **pure solvent**. Record the **blank**: emission scan at the standard's λex, over the scan range below. | Raman, scatter, dark counts and solvent impurities, which are subtracted. Recording it first means the blank can't be contaminated by dye. |
| 2 | Empty, rinse with the standard solution, fill with the standard solution. | |
| 3 | Record the **sample** with **exactly the same settings** (λex, both slits, integration time, number of scans, detector voltage, polarisers, range, step). Don't touch anything in between. | So that `sample − blank` removes everything except the dye's fluorescence. |
| 4 | Export both as text/CSV (wavelength column + intensity column). | |
| 5 | Note the settings on the log sheet (below). | You must enter them in `fluorcal`, which compares the sample's and the blank's. The instrument's export files usually don't contain them. |
| 6 | Make sure you have the absorption spectra of this solution and of its solvent (section 2, step 3). | `fluorcal` will not build without them. |

**Recommended scan ranges** (emission; step 1 nm, never more than 2 nm):

| Standard | λex | Emission scan (nm) | Absorption scan, at least (nm) | Solvent Raman band in the blank (nm) |
|---|---|---|---|---|
| Tryptophan | 265 | 280–470 | 255–440 | ≈ 291 (water, 3400 cm⁻¹) |
| α-NPO | 315 | 330–540 | 305–500 | ≈ 346 |
| TPB | 340 | 360–620 | 330–580 | ≈ 377 |
| Coumarin 153 | 400 | 440–720 | 390–690 | ≈ 452 |
| DCM | 460 | 510–790 | 450–750 | ≈ 530 |
| LDS 751 | 550 | 590–860 | 540–855 | ≈ 655 |

At the very least, each scan must cover the standard's Table III range: `fluorcal`
needs the overlaps with the neighbouring standards to splice them. Don't scan
beyond ≈ 2 × λex − 20 nm, where second-order diffracted excitation light appears.
The solvent's Raman band appears in both the blank and the sample, and is removed when
the blank is subtracted. Its position is a quick way to check, by eye, that the stated
excitation wavelength is right.

**Signal level.** Keep the peak signal within the linear range of the detector (the
paper: < 2 × 10⁶ cps for a photon-counting R928). If a standard is too bright, lower
the excitation bandpass or dilute it (stay at OD ≈ 0.03–0.05). **Never change the
emission bandpass to adjust the signal.** If a standard is weak (tryptophan, LDS
751), average more scans, and record its blank with the same number of scans.

---

## 5. Log sheet

Copy this table into your lab book, or fill in the manifest (`fluorcal template`)
straight away.

| | Trp | α-NPO | TPB | C153 | DCM | LDS 751 |
|---|---|---|---|---|---|---|
| Fluorescence file: solution | | | | | | |
| Fluorescence file: solvent blank | | | | | | |
| Absorption file: solution | | | | | | |
| Absorption file: solvent | | | | | | |
| λex (nm) | 265 | 315 | 340 | 400 | 460 | 550 |
| Excitation bandpass (nm) | | | | | | |
| Emission bandpass (nm) | (same for all) | | | | | |
| Integration time (s) | | | | | | |
| Number of scans | | | | | | |
| Detector voltage (V) | (same for all) | | | | | |
| Signal channel | (same for all, uncorrected) | | | | | |
| Polarisers ex / em | (same for all) | | | | | |
| Scan range / step | | | | | | |
| Intensity units (cps / counts) | | | | | | |
| Instrument emission correction | off | off | off | off | off | off |
| Blanks recorded with identical settings? ✔ | | | | | | |

Also record the instrument, its serial number, the date, the operator, the
temperature and any lamp or detector changes since the last calibration.

---

## 6. Optional but recommended: an independent check

After building the correction function, measure a compound that was **not** used to
build it, correct its spectrum, and compare it with a published reference. The classic
choice is **quinine sulfate** in dilute perchloric acid. Its certified emission
spectrum is supplied with NIST SRM 936a; follow the solvent and excitation conditions
on the certificate. The paper found agreement within a few % above 10 % of the peak.
Measure its blank the same way, of course.

---

## 7. When to recalibrate

* After changing the lamp, detector, grating, emission optics or polarisers.
* For any new emission bandpass or signal channel you intend to use.
* Routinely every 6–12 months. In between, a quick check (e.g. coumarin 153 alone,
  corrected with the existing correction function and compared with its standard
  spectrum) tells you whether the response has drifted.

---

## 8. Spectral representation: wavelength, wavenumber, transition dipole moment

The corrected spectrum from `fluorcal` is a **photon spectrum per unit wavelength**,
*I(λ)* (photons per nm, like the standard spectra in Table III). That is what the
correction makes right, but it is not the form in which to interpret a spectrum.
Band shapes, peak positions, Stokes shifts and comparisons between absorption and
emission belong on an energy scale, and in the representation that removes the
frequency factors of the radiation field (Angulo, Grampp & Rosspeintner, 2006):

**1. Wavelength → wavenumber: multiply by λ².** *I(λ)* counts the photons that fall
in each 1 nm step. Equal steps in wavelength are not equal steps in energy, though: with
*ν̃ = 10⁷/λ* (λ in nm, ν̃ in cm⁻¹), 1 nm spans *10⁷/λ²* cm⁻¹. That is 111 cm⁻¹ at
300 nm, but only 28 cm⁻¹ at 600 nm. To get photons per cm⁻¹, divide the photons in
each nm by the number of cm⁻¹ that nm covers, i.e. multiply by *λ²/10⁷*:

```
I(ν̃) = I(λ) · λ² / 10⁷        ∝  I(λ) · λ²   (equivalently I(λ) / ν̃²)
```

The total number of photons in the band stays the same. Just re-plotting *I(λ)*
against *10⁷/λ* without this factor under-weights the red side
of the band and moves its maximum to higher energy. `fluorcal` applies the factor in
`to_wavenumber()`, `CorrectedSpectrum.wavenumber()` and the
`technical_spectrum_per_cm-1_normalised` output column. If a spectrum is in energy
(power) per unit wavelength instead of photons, convert it to photons first by
multiplying by λ; the output of `fluorcal` is already in photons.

**2. Wavenumber → transition-dipole-moment (TDM) representation: divide emission by
ν̃³ and absorption by ν̃.** The photon emission rate at ν̃ is proportional to
*ν̃³ |M|²* (the Einstein *A* coefficient), and the molar absorption coefficient is
proportional to *ν̃ |M|²*. Here *M* is the transition dipole moment and the remaining
factor is the Franck–Condon-weighted line shape. Refractive-index factors are left out
because they are constant for a given solvent. So

```
emission:    I(ν̃) / ν̃³   ∝  |M|² × line shape     (I(ν̃) in photons per cm⁻¹)
absorption:  ε(ν̃) / ν̃    ∝  |M|² × line shape
```

*Why:* only these quantities reflect the molecule alone. They are what should be
mirror images of each other, what should cross at the 0–0 energy, and what band-shape
fits (Gaussian, vibronic progressions), Stokes shifts, solvatochromic shifts and
reorganisation energies, and comparisons with theory should use. ε is a value at each
wavelength, not an amount per nm, so absorption needs no λ² factor: ε(ν̃) is just ε(λ)
at ν̃ = 10⁷/λ, divided by ν̃. For an emission spectrum in energy (not photon) units the
TDM factor is ν̃⁻⁴.

`fluorcal` computes both: `to_tdm(wavelength, intensity)` for emission (photons per
nm in, `I(ν̃)/ν̃³` out), `absorption_to_tdm(wavelength, epsilon)` for absorption, and
`CorrectedSpectrum.tdm()`. The corrected-spectrum CSV has a
`technical_spectrum_tdm_normalised` column.

| from | to | multiply by |
|---|---|---|
| emission *I(λ)*, photons per nm | *I(ν̃)*, photons per cm⁻¹ | λ²  (∝ ν̃⁻²) |
| emission *I(ν̃)*, photons per cm⁻¹ | TDM representation | ν̃⁻³ |
| emission *I(λ)*, photons per nm | TDM representation (both steps) | λ²/ν̃³  ∝ λ⁵ |
| absorption ε(ν̃) | TDM representation | ν̃⁻¹ |
| emission, energy per nm | photons per nm | λ |

The differences are not cosmetic. For DCM in methanol the emission maximum is at
15 873 cm⁻¹ if *I(λ)* is just re-plotted, at 15 773 cm⁻¹ per unit wavenumber, and at
15 528 cm⁻¹ in the TDM representation. That is a 345 cm⁻¹ spread, comparable to many
of the solvatochromic shifts one sets out to measure.

![The DCM standard spectrum in three representations](figures/spectral_representation.png)

*DCM in methanol (Table III of the paper), normalised, against wavenumber. Made by
`docs/figures/make_spectral_representation.py`.*

> G. Angulo, G. Grampp and A. Rosspeintner, "Recalling the appropriate representation of
> electronic spectra", *Spectrochim. Acta A Mol. Biomol. Spectrosc.* **65**, 727–731 (2006),
> [doi:10.1016/j.saa.2006.01.007](https://doi.org/10.1016/j.saa.2006.01.007).

Next: [USER_GUIDE.md](USER_GUIDE.md) explains how to load these spectra into `fluorcal`
and how to judge the result.
