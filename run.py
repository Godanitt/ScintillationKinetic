"""Kinetic (fitted) scintillation models of rare-gas mixtures on Garfield hLevels files.

  python run.py predict FILE.root [...]          one ROOT per file (photons per avalanche electron)
  python run.py predict                          every file of data/<mixture>/secondary/
  python run.py figures                          window yields vs concentration and spectra
  python run.py all                              predict + figures
  python run.py models                           available models (models/<mixture>/<version>)
  python run.py all --model all                  every model

Options: --model ArCF4/v1 (default; also ArN2/v1, ArCO2/v1, HeCF4/v1 or "all") and --output DIR.
ROOT outputs (output/predictions/<model>/secondary/<series>/<file>.root) have the same layout as
ScintillationCascade, which reads them for its cascade-vs-kinetic comparation.
"""

import argparse
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from kinetic import available_models, interpolate, load_model, predict, rootio
from kinetic.figures import plot_spectra, plot_yields
from kinetic.model import DEFAULT
from kinetic.paths import DATA, PREDICTIONS


def mixture_dir(model):
    return DATA / model.name.split("/")[0]


def output_dir(model, output=None):
    return Path(output) / model.name if output else PREDICTIONS / model.name


def output_path(model, source, output=None):
    """data/<mixture>/<sub>/<file>.root -> <output>/<model>/<sub>/<file>.root; else custom/."""
    source, base = Path(source).resolve(), mixture_dir(model).resolve()
    relative = source.relative_to(base) if source.is_relative_to(base) else Path("custom") / source.name
    return output_dir(model, output) / relative


def predict_all(model, paths, output=None, verbose=True):
    """Predict every file (skipping, with a warning, the ones that fail) and write ROOT + summary.csv."""
    rows, predictions = {}, []
    for path in paths:
        try:
            prediction = predict(path, model)
        except Exception as error:  # one bad file must not stop a batch
            warnings.warn(f"{model.name}: skipping {Path(path).name}: {error}", stacklevel=2)
            continue
        target = output_path(model, path, output)
        rootio.write(prediction, target)
        rows.setdefault(target.parent, []).append(prediction.summary())
        predictions.append(prediction)
        if verbose:
            windows = "  ".join(f"{k} {v:.4g}" for k, v in prediction.windows().set_index("name")["yield"].items())
            print(f"{prediction.name}: {windows}  photons/electron -> {target}")
    for folder, table in rows.items():
        pd.DataFrame(table).sort_values(["additive_pct", "file"]).to_csv(folder / "summary.csv", index=False)
    return predictions


def collect(inputs):
    paths = []
    for item in map(Path, inputs):
        paths += sorted(item.rglob("*.root")) if item.is_dir() else [item]
    return paths


def run_predict(args):
    for model in models_of(args):
        paths = collect(args.inputs or [mixture_dir(model) / "secondary"])
        predictions = predict_all(model, paths, args.output)
        print(f"{model.name}: {len(predictions)}/{len(paths)} files -> {output_dir(model, args.output)}")


def series_label(series):
    return series.split("_", 1)[1].replace("mbar", " mbar").replace("bar", " bar").replace("m bar", "mbar") \
        .replace("kVcm", " kV/cm") if "_" in series else series


def run_figures(args):
    for model in models_of(args):
        root = mixture_dir(model) / "secondary"
        detectors = {}
        for folder in sorted(p for p in root.iterdir() if p.is_dir()):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                series = predict_all(model, sorted(folder.glob("*.root")), args.output, verbose=False)
            if series:
                detectors.setdefault(folder.name.split("_")[0], {})[folder.name] = series
        if not detectors:
            print(f"{model.name}: no prediction could be made (see `run.py predict --model {model.name}`); no figures")
            continue
        panels = model.figures.get("panels", list(model.windows))
        for detector, by_series in detectors.items():
            points, curves = [], []
            for name, series in by_series.items():
                x = np.array([p.additive_pct for p in series])
                points += [{"series": name, "file": p.name, "x": p.additive_pct, **_windows(p)} for p in series]
                if len(np.unique(x)) == len(x) >= 2 and (x > 0).any():
                    low = x[x > 0].min()
                    grid = np.minimum(10 ** np.linspace(np.log10(low), np.log10(x.max()), args.points), x.max())
                    curves += [{"series": name, "x": g, **_windows(interpolate(series, g))} for g in grid]
            points = pd.DataFrame(points)
            curves = pd.DataFrame(curves, columns=["series", "x", *points.columns[3:]])
            folder = output_dir(model, args.output) / "figures" / detector
            folder.mkdir(parents=True, exist_ok=True)
            points.to_csv(folder / f"yields_points_{detector}.csv", index=False)
            curves.to_csv(folder / f"yields_curves_{detector}.csv", index=False)
            labels = {name: series_label(name) for name in by_series}
            title = f"{detector.upper()} — {model.name} kinetic model"
            plot_yields(points, curves, panels, labels, folder / f"yields_{detector}.pdf", title=title,
                        gas=model.mixture["additive"])

            def spectrum_at(name, x, grid):
                series = by_series[name]
                exact = [p for p in series if np.isclose(p.additive_pct, x)]
                if exact:
                    return exact[0].density(grid), True
                nodes = [p.additive_pct for p in series]
                if len(set(nodes)) == len(nodes) >= 2 and min(nodes) <= x <= max(nodes):
                    return interpolate(series, x).density(grid), False
                return None

            concentrations = sorted({round(p.additive_pct, 6) for s in by_series.values() for p in s})
            for low, high in model.figures.get("spectra_nm", [[100, 800]]):
                plot_spectra(concentrations, labels, spectrum_at, folder / f"spectra_{low}-{high}nm_{detector}.pdf",
                             title=title, gas=model.mixture["additive"], base=model.mixture["base"],
                             wavelength_range=(low, high), notes=_shape_notes(model))
            print(f"{model.name}: figures -> {folder}")


def _shape_notes(model):
    """One line per channel shape that is drawn, for the legend panel."""
    lines = []
    for spec in model.channels.values():
        centres = "/".join(f"{c:g}" for c, _, _ in spec.get("peaks", []))
        if centres and centres not in [line.split(":")[0] for line in lines]:
            lines.append(f"{centres}: σ={spec['peaks'][0][1]:g} nm")
    return "\n".join(lines[:12])


def _windows(prediction):
    return prediction.windows().set_index("name")["yield"].to_dict()


def run_models(args):
    for name in available_models():
        description = " ".join(load_model(name).description.split())
        print(f"{name:10s} {description[:120]}{'...' if len(description) > 120 else ''}")


def models_of(args):
    names = available_models() if args.model == "all" else [args.model]
    return [load_model(name) for name in names]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--model", default=DEFAULT, help=f"models/<mixture>/<version> or 'all' (default {DEFAULT})")
    common.add_argument("--output", help="output folder (default output/predictions)")
    commands = parser.add_subparsers(dest="command", required=True)
    predict_parser = commands.add_parser("predict", parents=[common], help="one ROOT prediction per Garfield file")
    predict_parser.add_argument("inputs", nargs="*", help="Garfield .root files or directories (default data/<mixture>/secondary)")
    predict_parser.set_defaults(func=run_predict)
    figures = commands.add_parser("figures", parents=[common], help="window yields vs concentration and spectra")
    figures.add_argument("--points", type=int, default=120, help="concentration grid of the smooth curves")
    figures.set_defaults(func=run_figures)
    everything = commands.add_parser("all", parents=[common], help="predict + figures")
    everything.add_argument("--points", type=int, default=120)
    everything.set_defaults(func=lambda args: (setattr(args, "inputs", []), run_predict(args), run_figures(args)))
    commands.add_parser("models", help="list models").set_defaults(func=run_models)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
