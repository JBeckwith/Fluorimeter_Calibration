"""fluorcal – fluorimeter emission correction from secondary emission standards.

Builds the wavelength-dependent emission correction function of a fluorimeter from
spectra of the six secondary standards of Gardecki & Maroncelli (Appl. Spectrosc.
52, 1179, 1998) – tryptophan, α-NPO, TPB, coumarin 153, DCM and LDS 751 – each
measured together with its solvent blank and its absorption spectra (solution and
solvent), and applies it to other spectra.

Quick start::

    import fluorcal
    cal = fluorcal.load_manifest("my_calibration.yaml")
    cf = fluorcal.build_correction_function(cal.measurements, instrument=cal.instrument)
    print(cf.summary())
    cf.save("correction_function.csv")
"""

__version__ = "0.1.0"

from .standards import STANDARD_ORDER, all_standards, get_standard  # noqa: E402
from .spectrum import (  # noqa: E402
    Absorption,
    AcquisitionSettings,
    GridMismatchError,
    Measurement,
    MissingAbsorptionError,
    MissingBlankError,
    Spectrum,
)
from .io import read_measurement, read_spectrum  # noqa: E402
from .validation import CalibrationError, Severity, ValidationReport  # noqa: E402
from .correction import (  # noqa: E402
    CorrectedSpectrum,
    CorrectionFunction,
    apply_correction,
    absorption_to_tdm,
    build_correction_function,
    to_tdm,
    to_wavenumber,
)
from .manifest import Calibration, load_manifest, save_manifest, write_template  # noqa: E402

__all__ = [
    "__version__",
    "STANDARD_ORDER", "all_standards", "get_standard",
    "Absorption", "AcquisitionSettings", "GridMismatchError", "Measurement",
    "MissingAbsorptionError", "MissingBlankError", "Spectrum",
    "read_spectrum", "read_measurement",
    "CalibrationError", "Severity", "ValidationReport",
    "CorrectedSpectrum", "CorrectionFunction", "apply_correction", "build_correction_function",
    "to_wavenumber", "to_tdm", "absorption_to_tdm",
    "Calibration", "load_manifest", "save_manifest", "write_template",
]
