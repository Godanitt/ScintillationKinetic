"""Ar/CF4 kinetic (fitted, effective) model of ScintillationModel_RareGasMixtures, on Garfield files.

Reproduces src/scintillation/models/ar_cf4.py and ar_cf4_ir.py of that repository, with no
isobutane (CF3* survival = 1), its fitted parameters (data/parameters/ArCF4/) and the
"ocw_optimum" recipes of its config/ocw.csv. Units: K in ns^-1 bar^-1, tau in ns, n = pressure in bar.

Populations follow its config/population_groups.csv (ArCF4 rules): substring match with collapsed
spaces, half-open energy intervals. Normalisation "pre_ne": populations / ne (mean electrons per
primary), PCHIP in the CF4 fraction f between files of a series, and Y = raw * 15 / (Nnorm * npe).
Since ne * npe = neTotal, Y is photons per avalanche electron, the unit of the cascade outputs.
At a simulated concentration the interpolation returns the file itself, so a single file can be
predicted on its own.
"""

from pathlib import Path
import re

import numpy as np
import pandas as pd
import uproot

from .garfield import read_hlevels
from .paths import PARAMETERS

ENERGY_X_RAY_CF4 = 15.0
TAU_3RD, THIRD_CONTINUUM = 5.02, 0.4866
IR_LINES = {"696": 696.0, "727": 727.0, "750": 750.0, "763": 763.0, "772": 772.0}

# (output, token, gas, low, high) — config/population_groups.csv, mixture ArCF4
POPULATION_RULES = [
    ("CF4", "ION CF3 +", "CF4", 15.0, 100.0),
    ("CF3", "NEUTRAL DISS", "CF4", 12.9, 100.0),
    ("Ar_dbleStar", "EXC", "Ar", 12.0, 100.0),
    ("Ar_3rd", "CHARGE STATE =", "Ar", 40.0, 100.0),
    ("Ar_696", "EXC", "Ar", 13.32, 23.32),
    ("Ar_727", "EXC", "Ar", 13.32, 23.32),
    ("Ar_750", "EXC", "Ar", 13.47, 23.47),
    ("Ar_763", "EXC", "Ar", 13.17, 23.17),
    ("Ar_772", "EXC", "Ar", 13.32, 23.32),
]
POPULATIONS = [rule[0] for rule in POPULATION_RULES]

# config/ocw.csv, optimum column: parameter -> (factor, add); clipped to [0, 1]
OCW_VISIBLE = {"P_CF3_vis_dir": (0.8, 0), "P_Ar_dbleStar": (1.5, 0), "P_CF4_dir": (0.5, 0), "P_CF3_uv_dir": (1.0, 0.25)}
OCW_UV = {"P_CF3_vis_dir": (0.8, 0), "P_Ar_dbleStar": (1.5, 0), "P_CF4_dir": (0.11, 0), "P_CF3_uv_dir": (1.0, 0.25)}
OCW_IR_FACTOR = 2.0

# Spectral shapes (guide §5): (centre nm, sigma nm, weight)
SHAPES = {
    "VIS": [(630.0, 40.0, 1.0)],
    "CF3_UV": [(260.0, 25.0, 1.0)],
    "CF4_plus": [(235.0, 17.0, 0.55), (290.0, 17.0, 0.75), (364.0, 50.0, 0.35)],
    "Ar_3rd": [(c, 30.0, 1.0) for c in (176.0, 188.0, 199.0, 212.0, 225.0, 245.0)],
}
SERIES_RE = re.compile(r"^(?P<detector>[a-z]+)_(?P<pressure>\d+(?:\.\d+)?(?:mbar|bar))$")
# Output channels (name, label) and windows (name, label, min, max, channels) of the ROOT files;
# window names are the same as in ScintillationCascade, so both outputs compare directly.
CHANNELS = [
    ("VIS_direct", "CF3* visible (630 nm), direct e- impact CF3"),
    ("VIS_ar", "CF3* visible (630 nm), from Ar** transfer"),
    ("CF3_UV", "CF3* UV (260 nm)"),
    ("CF4_plus", "CF4+* (235/290/364 nm)"),
    ("Ar_3rd", "Ar third continuum"),
    *((f"IR_{line}", f"Ar {line} nm line") for line in IR_LINES),
]
WINDOWS = [
    ("UV_200-400nm", "UV 200-400 nm", 200.0, 400.0, ["CF3_UV", "CF4_plus", "Ar_3rd"]),
    ("VIS_400-800nm", "Visible 400-800 nm (CF3* + Ar IR lines)", 400.0, 800.0,
     ["VIS_direct", "VIS_ar", *(f"IR_{line}" for line in IR_LINES)]),
    ("IR_lines", "Ar lines at 696/727/750/763/772 nm", np.nan, np.nan, [f"IR_{line}" for line in IR_LINES]),
]


def _collapse(text):
    return re.sub(r"\s+", " ", str(text)).strip().lower()


def load_parameters(name, mixture="ArCF4"):
    table = pd.read_csv(PARAMETERS / mixture / f"{name}.csv")
    return dict(zip(table.name, table.value.astype(float)))


def apply_ocw(params, recipe):
    out = dict(params)
    for key, (factor, add) in recipe.items():
        out[key] = float(np.clip(out[key] * factor + add, 0.0, 1.0))
    return out


def file_populations(path):
    """Raw populations (counts) with the ArCF4 rules, plus ne, npe and conditions."""
    levels = read_hlevels(path)
    names = levels.state_name.map(_collapse)
    out = {}
    for name, token, gas, low, high in POPULATION_RULES:
        mask = (levels.gas.eq(gas) & names.str.contains(_collapse(token), regex=False)
                & levels.energy_eV.ge(low) & levels.energy_eV.lt(high))
        out[name] = float(levels.loc[mask, "n_events"].sum())
    with uproot.open(path) as root:
        ne = root["dataPerPrimaryElectron"]["nElectrons"].array(library="np")
    meta = levels.attrs["metadata"]
    fractions = {gas: frac / 100 for gas, frac in meta["components"]}
    # Garfield stores ``pressure`` in Torr; newer files also give ``pressureBar``.
    pressure = float(meta["pressureBar"]) if "pressureBar" in meta else float(meta["pressure"]) * 1.01325 / 760
    out.update(file=Path(path).name, source=str(path), f=fractions.get("CF4", 0.0), ne=float(ne.mean()),
               npe=float(len(ne)), pressure_bar=pressure, gap_mm=float(meta["gap_mm"]),
               temperature_K=float(meta.get("temp", np.nan)))
    out["CF4_pct"] = 100 * out["f"]
    return out


def load_series(root):
    """One row per ROOT file of every ``<detector>_<pressure>`` folder in ``root``."""
    rows = []
    for folder in sorted(Path(root).iterdir()):
        match = SERIES_RE.match(folder.name)
        if not folder.is_dir() or not match:
            continue
        for path in sorted(folder.glob("*.root")):
            row = file_populations(path)
            row.update(detector=match["detector"], pressure_label=match["pressure"])
            rows.append(row)
    return pd.DataFrame(rows)


class KineticModel:
    name = "ArCF4 kinetic (fitted, ocw_optimum)"

    def __init__(self):
        self.primary = load_parameters("ArCF4_primary")
        self.nnorm = self.primary["Nnorm"]
        self.vis = apply_ocw(self.primary, OCW_VISIBLE)
        self.uv = apply_ocw(self.primary, OCW_UV)
        ir = load_parameters("ArCF4_IR_primary")
        self.ir = {line: dict(P=OCW_IR_FACTOR * ir[f"PAr_star_{key}"], tau=ir[f"tau_CF4_{key}"],
                              K_Ar=ir[f"K_Ar_Q_Ar_{key}"], K_CF4=ir[f"K_Ar_Q_CF4_{key}"])
                   for line, key in (("696", "696"), ("727", "727"), ("750", "750"),
                                     ("763", "764"), ("772", "772"))}

    @staticmethod
    def _visible(x, pops, f, n):
        transfer = x["K_Ar_dbleStar_Q_CF4"] * n * f / (
            x["K_Ar_dbleStar_Q_CF4"] * n * f + x["K_Ar_dbleStar_Q_Ar"] * n * (1 - f) + 1 / 30)
        direct = x["Nnorm"] * x["P_CF3_vis_dir"] * pops["CF3"] / ENERGY_X_RAY_CF4
        from_ar = x["Nnorm"] * transfer * x["P_Ar_dbleStar"] * pops["Ar_dbleStar"] / ENERGY_X_RAY_CF4
        return direct, from_ar

    def components(self, pops, f, n, npe):
        """Yields (photons per avalanche electron) for populations already divided by ne."""
        scale = ENERGY_X_RAY_CF4 / (self.nnorm * npe)
        vis_direct, vis_ar = self._visible(self.vis, pops, f, n)
        x = self.uv
        uv_direct, uv_ar = self._visible(x, pops, f, n)
        cf3_uv = x["P_CF3_uv_dir"] * (uv_direct + uv_ar)
        formation = f * n / (f * n + x["inv_tau_dis_K_relax"]) if f * n + x["inv_tau_dis_K_relax"] else 0.0
        survival = 1 / (1 + x["tau_uv_K_CF4_Q_CF4"] * n * f)
        d3 = 1 / TAU_3RD + f * n * x["K_Ar3rd_Q_CF4"]
        cf4_plus = x["Nnorm"] * formation * survival * (
            x["P_CF4_dir"] * pops["CF4"] + (f * n * x["K_Ar3rd_Q_CF4"] / d3) * pops["Ar_3rd"] * x["P_Ar3rd"]
        ) / ENERGY_X_RAY_CF4
        ar3rd = x["Nnorm"] * THIRD_CONTINUUM * ((1 / TAU_3RD) / d3) * pops["Ar_3rd"] / ENERGY_X_RAY_CF4
        out = {"VIS_direct": vis_direct * scale, "VIS_ar": vis_ar * scale,
               "CF3_UV": cf3_uv * scale, "CF4_plus": cf4_plus * scale, "Ar_3rd": ar3rd * scale}
        for line, p in self.ir.items():
            rate = 1 / p["tau"]
            frac = p["P"] * rate / (rate + n * f * p["K_CF4"] + n * (1 - f) * p["K_Ar"])
            out[f"IR_{line}"] = frac * pops[f"Ar_{line}"] / ENERGY_X_RAY_CF4 * scale
        return out

    def yields(self, pops, f, n, npe):
        c = self.components(pops, f, n, npe)
        vis = c["VIS_direct"] + c["VIS_ar"]
        ir = sum(c[f"IR_{line}"] for line in IR_LINES)
        return {**c, "VIS": vis, "IR": ir, "UV": c["CF3_UV"] + c["CF4_plus"] + c["Ar_3rd"],
                # same columns as the cascade figures (400-800 nm)
                "total": vis + ir, "CF3": vis, "CF3_direct": c["VIS_direct"], "Ar": ir}

    def predict(self, row):
        """Yields of one file (a ``file_populations`` row) at its own concentration."""
        pops = {name: row[name] / row["ne"] for name in POPULATIONS}
        return self.yields(pops, float(row["f"]), float(row["pressure_bar"]), float(row["npe"]))


def pchip(x, y, x_new):
    """Monotone piecewise-cubic Hermite interpolation (Fritsch-Carlson), no extrapolation."""
    x, y, x_new = (np.asarray(a, dtype=float) for a in (x, y, x_new))
    if len(x) < 2 or (np.diff(x) <= 0).any():
        raise ValueError("pchip needs >= 2 strictly increasing nodes")
    if x_new.min() < x[0] - 1e-12 or x_new.max() > x[-1] + 1e-12:
        raise ValueError("pchip does not extrapolate")
    h, delta = np.diff(x), np.diff(y) / np.diff(x)
    d = np.zeros_like(y)
    if len(x) == 2:
        d[:] = delta[0]
    else:
        for k in range(1, len(x) - 1):
            if delta[k - 1] * delta[k] > 0:
                w1, w2 = 2 * h[k] + h[k - 1], h[k] + 2 * h[k - 1]
                d[k] = (w1 + w2) / (w1 / delta[k - 1] + w2 / delta[k])
        for k, (a, b, ha, hb) in ((0, (delta[0], delta[1], h[0], h[1])),
                                  (-1, (delta[-1], delta[-2], h[-1], h[-2]))):
            end = ((2 * ha + hb) * a - ha * b) / (ha + hb)
            if np.sign(end) != np.sign(a):
                end = 0.0
            elif np.sign(a) != np.sign(b) and abs(end) > abs(3 * a):
                end = 3 * a
            d[k] = end
    i = np.clip(np.searchsorted(x, x_new, side="right") - 1, 0, len(x) - 2)
    t = (x_new - x[i]) / h[i]
    h00, h10 = (1 + 2 * t) * (1 - t) ** 2, t * (1 - t) ** 2
    h01, h11 = t ** 2 * (3 - 2 * t), t ** 2 * (t - 1)
    return h00 * y[i] + h10 * h[i] * d[i] + h01 * y[i + 1] + h11 * h[i] * d[i + 1]


def interpolate(series, f_targets):
    """pre_ne: populations / ne, PCHIP in f (fraction, linear) between files of one series."""
    series = series.sort_values("f")
    targets = np.atleast_1d(np.asarray(f_targets, dtype=float))
    per_ne = {name: pchip(series.f, series[name] / series["ne"], targets) for name in POPULATIONS}
    npe = pchip(series.f, series.npe, targets)
    return [({name: max(per_ne[name][i], 0.0) for name in POPULATIONS}, npe[i]) for i in range(len(targets))]


def evaluate(model, series, f):
    pops, npe = interpolate(series, f)[0]
    return model.yields(pops, float(f), float(series.pressure_bar.iloc[0]), npe)


def _window_shape(grid, peaks, low, high):
    shape = sum(w * np.exp(-0.5 * ((grid - c) / s) ** 2) / (s * np.sqrt(2 * np.pi)) for c, s, w in peaks)
    inside = (grid >= low) & ((grid < high) if high < 800 else (grid <= high))
    shape = np.where(inside, shape, 0.0)
    area = np.trapezoid(shape, grid)
    return shape / area if area > 0 else shape


def spectrum(yields, grid):
    """S(lambda) in photons per electron per nm: UV components in [200,400), VIS and IR in [400,800]."""
    curve = np.zeros_like(grid)
    for key in ("CF3_UV", "CF4_plus", "Ar_3rd"):
        curve += yields[key] * _window_shape(grid, SHAPES[key], 200.0, 400.0)
    curve += yields["VIS"] * _window_shape(grid, SHAPES["VIS"], 400.0, 800.0)
    for line, centre in IR_LINES.items():
        curve += yields[f"IR_{line}"] * _window_shape(grid, [(centre, 2.5, 1.0)], 400.0, 800.0)
    return curve
