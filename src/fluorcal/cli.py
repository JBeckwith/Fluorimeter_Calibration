"""Command-line interface: ``fluorcal <command> ...``  (run ``fluorcal -h``)."""

from __future__ import annotations

import argparse
import inspect
import json
import sys
from pathlib import Path

from .spectrum import REQUIRED_SETTINGS


def _cmd_standards(args) -> int:
    from .standards import all_standards

    print(f"{'standard':<12} {'solvent':<12} {'λex/nm':>7} {'Table III range/nm':>19} {'peak/nm':>8}  CAS")
    for s in all_standards():
        lo, hi = s.useful_range_nm
        print(f"{s.key:<12} {s.solvent:<12} {s.excitation_nm:>7g} {f'{lo:g}-{hi:g}':>19} {s.peak_nm:>8g}  {s.cas}")
    print("\nPrepare each at OD 0.04 +/- 0.01 at λex (1 cm). For EVERY standard record four spectra:\n"
          "fluorescence of the solution and of the pure solvent (same settings), and absorption\n"
          "of the solution and of the pure solvent (same cuvette).")
    return 0


def _cmd_template(args) -> int:
    from .manifest import write_template

    out = Path(args.output)
    if out.exists() and not args.force:
        print(f"{out} exists; use --force to overwrite", file=sys.stderr)
        return 1
    write_template(out)
    print(f"Wrote manifest template to {out}. Edit the file names and settings, then run:\n"
          f"  fluorcal build {out}")
    return 0


def _cmd_demo(args) -> int:
    from .synthetic import make_synthetic_dataset

    m = make_synthetic_dataset(args.output, seed=args.seed)
    print(f"Wrote SIMULATED calibration data and manifest to {m}\nTry:\n  fluorcal build {m} -o {Path(args.output) / 'results'}")
    return 0


def _cmd_build(args) -> int:
    import matplotlib
    matplotlib.use("Agg")
    from .correction import build_correction_function
    from .manifest import load_manifest
    from .plotting import plot_correction, plot_raw
    from .validation import CalibrationError

    cal = load_manifest(args.manifest)
    opts = dict(cal.options)
    if args.empirical_noise:
        opts["noise_model"] = "empirical"
    if args.partial:
        opts["require_all"] = False
    allowed = set(inspect.signature(build_correction_function).parameters) - {"measurements", "instrument"}
    unknown = set(opts) - allowed
    if unknown:
        print(f"Unknown option(s) in manifest: {', '.join(sorted(unknown))}", file=sys.stderr)
        return 2
    out = Path(args.output or Path(args.manifest).with_name("fluorcal_output"))
    out.mkdir(parents=True, exist_ok=True)
    try:
        cf = build_correction_function(cal.measurements, instrument=cal.instrument, **opts)
    except CalibrationError as exc:
        print(exc.report.format(), file=sys.stderr)
        print("\nCorrection function NOT built: fix the errors above.", file=sys.stderr)
        return 1
    print(cf.report.format())
    print()
    print(cf.summary())
    cf.save(out / "correction_function.csv")
    rep = cf.report_dict()
    rep["manifest"] = str(Path(args.manifest).resolve())
    rep["operator"], rep["date"], rep["notes"] = cal.operator, cal.date, cal.notes
    (out / "calibration_report.json").write_text(json.dumps(rep, indent=2, default=str))
    plot_raw(cal.measurements).savefig(out / "raw_spectra.png", dpi=150)
    plot_correction(cf).savefig(out / "correction_function.png", dpi=150)
    print(f"\nSaved correction_function.csv, calibration_report.json and figures to {out}")
    return 0


def _cmd_apply(args) -> int:
    import matplotlib
    matplotlib.use("Agg")
    from .correction import CorrectionFunction, apply_correction
    from .io import read_spectrum
    from .plotting import plot_corrected
    from .spectrum import Absorption, Measurement
    from .validation import CalibrationError

    if bool(args.abs_sample) != bool(args.abs_blank):
        print("fluorcal: error: give both --abs-sample and --abs-blank (the solvent's absorption "
              "spectrum), or neither", file=sys.stderr)
        return 2
    cf = CorrectionFunction.load(args.cf)
    load = dict(wavelength_column=args.wavelength_column, intensity_column=args.intensity_column)
    settings = {}
    if args.settings:
        import yaml
        doc = yaml.safe_load(Path(args.settings).read_text()) or {}
        settings.update(doc.get("common_settings", doc) if isinstance(doc, dict) else {})
    settings["excitation_nm"] = args.excitation
    for kv in args.setting or []:
        if "=" not in kv:
            raise ValueError(f"--setting expects KEY=VALUE, got {kv!r}")
        k, v = kv.split("=", 1)
        settings[k.strip()] = v.strip()
    absorption = None
    if args.abs_sample:
        absorption = Absorption(read_spectrum(args.abs_sample), read_spectrum(args.abs_blank))
    m = Measurement.recorded_identically(read_spectrum(args.sample, **load), read_spectrum(args.blank, **load),
                                         settings, absorption=absorption, name=Path(args.sample).stem)
    try:
        res = apply_correction(m, cf, crop=args.crop)
    except CalibrationError as exc:
        print(exc.report.format(), file=sys.stderr)
        return 1
    print(res.report.format())
    out = Path(args.output or Path(args.sample).with_name(Path(args.sample).stem + "_corrected.csv"))
    res.save(out)
    plot_corrected(res).savefig(out.with_suffix(".png"), dpi=150)
    print(f"Saved {out} and {out.with_suffix('.png')}")
    return 0


def _cmd_gui(args) -> int:
    from .gui.app import run

    return run()


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="fluorcal", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("standards", help="list the six standards (Table II)")
    s.set_defaults(func=_cmd_standards)

    s = sub.add_parser("template", help="write a commented calibration manifest to fill in")
    s.add_argument("output", nargs="?", default="calibration.yaml")
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=_cmd_template)

    s = sub.add_parser("demo", help="write a SIMULATED dataset to try the software on")
    s.add_argument("output", nargs="?", default="fluorcal_demo")
    s.add_argument("--seed", type=int, default=1)
    s.set_defaults(func=_cmd_demo)

    s = sub.add_parser("build", help="build a correction function from a manifest")
    s.add_argument("manifest")
    s.add_argument("-o", "--output", help="output folder (default: fluorcal_output next to the manifest)")
    s.add_argument("--empirical-noise", action="store_true", help="estimate noise from the data instead of Poisson")
    s.add_argument("--partial", action="store_true",
                   help="allow a contiguous subset of the standards (result covers only their range)")
    s.set_defaults(func=_cmd_build)

    s = sub.add_parser("apply", help="correct a spectrum (sample + blank) with a correction function")
    s.add_argument("--cf", required=True, help="correction_function.csv")
    s.add_argument("--sample", required=True)
    s.add_argument("--blank", required=True, help="solvent blank recorded with identical settings")
    s.add_argument("--excitation", type=float, required=True, help="excitation wavelength (nm)")
    s.add_argument("--settings", metavar="FILE.yaml",
                   help="how the sample and blank were recorded: a YAML mapping of settings, or a "
                        "manifest whose common_settings apply (all of: " + ", ".join(
                            k for k in REQUIRED_SETTINGS if k != "excitation_nm") + ")")
    s.add_argument("--setting", action="append", metavar="KEY=VALUE",
                   help="acquisition setting shared by sample and blank, e.g. emission_slit_nm=2 "
                        "(repeatable; overrides --settings)")
    s.add_argument("--wavelength-column", type=int, default=0)
    s.add_argument("--intensity-column", type=int, default=1)
    s.add_argument("--abs-sample", help="optional: absorption spectrum of the solution (checks A(λex) "
                   "and self-absorption)")
    s.add_argument("--abs-blank", help="absorption spectrum of the pure solvent (required with --abs-sample)")
    s.add_argument("--crop", action="store_true", help="drop points outside the correction function's range")
    s.add_argument("-o", "--output")
    s.set_defaults(func=_cmd_apply)

    s = sub.add_parser("gui", help="start the graphical interface")
    s.set_defaults(func=_cmd_gui)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return int(args.func(args) or 0)
    except (FileNotFoundError, ValueError, KeyError) as exc:  # user-facing problems: no traceback
        print(f"fluorcal: error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
