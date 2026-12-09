"""Ar/CF4 kinetic (fitted) model on Garfield hLevels files: secondary yields and spectra.

  python run.py predict FILE.root [...]   one ROOT per file (photons per avalanche electron)
  python run.py predict                   every series in data/ArCF4/secondary/
  python run.py figures                   400-800 nm yield vs CF4 % and 200-800 nm spectra mosaics
  python run.py all                       predict + figures

ROOT outputs (output/predictions/ArCF4/secondary/<series>/<file>.root) use the same layout as
ScintillationCascade, which reads them for its cascade-vs-kinetic comparation.
Parameters: fitted values + ocw_optimum (visible, UV) and IR x2, as in the reference repository.
"""

import argparse
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from kinetic import rootio
from kinetic.figures import plot_scintillation, plot_spectra
from kinetic.model import SERIES_RE, KineticModel, evaluate, file_populations, load_series, spectrum
from kinetic.paths import DATA, FIGURES, PREDICTIONS

SECONDARY = DATA / "ArCF4" / "secondary"


def output_path(path, output):
    """data/ArCF4/secondary/<series>/<file>.root -> <output>/ArCF4/secondary/<series>/<file>.root."""
    path = Path(path).resolve()
    if path.is_relative_to(SECONDARY.resolve()):
        return Path(output) / "ArCF4" / "secondary" / path.relative_to(SECONDARY.resolve())
    return Path(output) / "ArCF4" / "custom" / path.name


def run_predict(args):
    model = KineticModel()
    paths = []
    for item in map(Path, args.inputs or [SECONDARY]):
        paths += sorted(item.rglob("*.root")) if item.is_dir() else [item]
    summaries = {}
    for path in paths:
        try:
            row = file_populations(path)
        except Exception as error:  # one bad file must not stop a batch
            warnings.warn(f"Skipping {path}: {error}", stacklevel=2)
            continue
        yields = model.predict(row)
        target = output_path(path, args.output)
        rootio.write(row, yields, target)
        summaries.setdefault(target.parent, []).append(
            {"file": row["file"], "CF4_pct": row["CF4_pct"], "pressure_bar": row["pressure_bar"],
             "gap_mm": row["gap_mm"], "n_electrons": row["ne"] * row["npe"],
             **{name: sum(yields[c] for c in members) for name, _, _, _, members in rootio.kinetic.WINDOWS},
             **{name: yields[name] for name, _ in rootio.kinetic.CHANNELS}})
        print(f"{row['file']}: UV {yields['UV']:.4g}  VIS+IR {yields['total']:.4g}  IR {yields['IR']:.4g} "
              f"photons/electron -> {target}")
    for folder, rows in summaries.items():
        pd.DataFrame(rows).sort_values("CF4_pct").to_csv(folder / "summary.csv", index=False)
    print(f"{sum(map(len, summaries.values()))}/{len(paths)} files -> {Path(args.output).resolve()}")


def run_figures(args):
    model = KineticModel()
    series = load_series(SECONDARY)
    points, curves = [], []
    for (detector, label), group in series.groupby(["detector", "pressure_label"]):
        meta = dict(detector=detector, pressure_label=label, pressure_bar=group.pressure_bar.iloc[0])
        for _, row in group.iterrows():
            points.append({**meta, "file": row.file, "CF4_pct": row.CF4_pct, **evaluate(model, group, row.f)})
        grid = 10 ** np.linspace(np.log10(group.f.min()), np.log10(group.f.max()), args.points)
        for f in grid:
            curves.append({**meta, "CF4_pct": 100 * f, **evaluate(model, group, f)})
    points, curves = pd.DataFrame(points), pd.DataFrame(curves)

    def spectrum_at(rows, cf4, grid):
        group = series[(series.detector == rows.detector.iloc[0])
                       & (series.pressure_label == rows.pressure_label.iloc[0])]
        simulated = bool(np.isclose(group.CF4_pct, cf4).any())
        return spectrum(evaluate(model, group, cf4 / 100), grid), simulated

    notes = ("Kinetic model (fitted, ocw_optimum)\n"
             "CF$_3$* visible: G(630, σ=40 nm)\n"
             "UV [200,400): CF$_3$* 260, CF$_4^+$* 235/290/364,\n   Ar 3rd continuum\n"
             "Ar IR 696/727/750/763/772: G(σ=2.5 nm)")
    for detector in sorted(series.detector.unique()):
        folder = Path(args.figures) / "ArCF4" / detector
        folder.mkdir(parents=True, exist_ok=True)
        points[points.detector == detector].to_csv(folder / f"yields_points_{detector}.csv", index=False)
        curves[curves.detector == detector].to_csv(folder / f"yields_curves_{detector}.csv", index=False)
        plot_scintillation(points, curves, detector, "kinetic model",
                           folder / f"scintillation_400-800nm_{detector}.pdf",
                           cf3_title="CF$_3$* visible (630 nm band)",
                           direct_label="only direct e$^-$-impact CF$_3$*\n(CF$_4$ NEUTRAL DISS ≥ 12.9 eV)",
                           curve_label="PCHIP populations/n$_e$\n+ kinetic model")
        plot_spectra(points, spectrum_at, detector, "kinetic model",
                     folder / f"spectra_200-800nm_{detector}.pdf", notes=notes,
                     interpolated_label="interpolated populations\n+ kinetic model (no file)")
        print(f"figures -> {folder}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    predict = commands.add_parser("predict", help="one ROOT prediction per Garfield file")
    predict.add_argument("inputs", nargs="*", help="Garfield .root files or directories (default data/ArCF4/secondary)")
    predict.add_argument("--output", default=PREDICTIONS)
    predict.set_defaults(func=run_predict)
    figures = commands.add_parser("figures", help="yield vs CF4 % and spectra mosaics")
    figures.add_argument("--figures", default=FIGURES)
    figures.add_argument("--points", type=int, default=200, help="concentration grid of the smooth curves")
    figures.set_defaults(func=run_figures)
    everything = commands.add_parser("all", help="predict + figures")
    everything.add_argument("--output", default=PREDICTIONS)
    everything.add_argument("--figures", default=FIGURES)
    everything.add_argument("--points", type=int, default=200)
    everything.set_defaults(func=lambda args: (setattr(args, "inputs", []), run_predict(args), run_figures(args)))
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
