"""Kinetic models = folders ``models/<mixture>/<version>/`` with a ``model.toml``.

model.toml declares the population rules (hLevels -> populations), the physics blocks
(``[components.*]``, see kinetic/components.py) with their parameter files, the output
``[channels]`` (label + spectral shape), the ``[windows]`` and the figure settings.

Pipeline for one Garfield file (``predict``): populations per avalanche electron
P = counts / n_electrons, evaluated at the file's composition and pressure. Between files of a
series (``interpolate``) the reference "pre_ne" recipe is used: populations / ne and npe are
PCHIP-interpolated in the additive fraction, then P = (populations / ne) / npe.
"""

from dataclasses import dataclass, field, replace
from functools import lru_cache
import math
from pathlib import Path
import re
import tomllib

import numpy as np
import pandas as pd
import uproot

from . import components
from .garfield import read_hlevels
from .paths import MODELS

DEFAULT = "ArCF4/v1"
_erf = np.frompyfunc(math.erf, 1, 1)


def available_models():
    return sorted(path.parent.relative_to(MODELS).as_posix() for path in MODELS.glob("*/*/model.toml"))


@lru_cache(maxsize=None)
def load_model(name=DEFAULT):
    return name if isinstance(name, Model) else Model(name)


def _collapse(text):
    return re.sub(r"\s+", " ", str(text)).strip().lower()


class Model:
    def __init__(self, name=DEFAULT):
        folder = Path(name) if Path(name).is_dir() else MODELS / name
        if not (folder / "model.toml").exists():
            raise FileNotFoundError(f"No model.toml in {folder}; available models: {available_models()}")
        self.folder = folder.resolve()
        self.config = tomllib.loads((folder / "model.toml").read_text())
        self.name = self.config.get("name", folder.name)
        self.description = self.config.get("description", "").strip()
        self.mixture = self.config["mixture"]
        self.rules = self.config["populations"]
        self.channels = self.config["channels"]
        self.windows = self.config.get("windows", {})
        self.figures = self.config.get("figures", {})
        self.blocks = []
        names = {rule["name"] for rule in self.rules}
        for block_name, settings in self.config["components"].items():
            kind = settings["type"]
            if kind not in components.REGISTRY:
                raise ValueError(f"{self.name}: unknown component type {kind!r} ({sorted(components.REGISTRY)})")
            settings = {"additive": self.mixture.get("additive"), **settings}
            if "nnorm_reference" in settings:
                settings["nnorm_reference"] = self._value(settings["nnorm_reference"])
            function = components.REGISTRY[kind]
            required = function.required + components.REQUIRED_EXTRA.get(kind, lambda s: ())(settings)
            missing = set(required) - names
            if missing:
                raise ValueError(f"{self.name}: component {block_name!r} needs populations {sorted(missing)}")
            self.blocks.append((block_name, function, settings, components.LOADERS[kind](settings, self.folder)))
        for name, window in self.windows.items():
            if "channels" not in window and not {"min_nm", "max_nm"} <= set(window):
                raise ValueError(f"{self.name}: window {name!r} needs channels or min_nm/max_nm")
            unknown = set(window.get("channels", [])) - set(self.channels)
            if unknown:
                raise ValueError(f"{self.name}: window {name!r} uses unknown channels {sorted(unknown)}")

    def __repr__(self):
        return f"Model({self.name!r})"

    def _value(self, spec):
        """A number, or {file, name} of a fitted parameter table relative to the model folder."""
        if isinstance(spec, (int, float)):
            return float(spec)
        return components.read_fit(self.folder / spec["file"])[spec["name"]]

    def populations(self, levels):
        """{population: counts} from an hLevels table; rules are independent (levels may repeat)."""
        names = levels.state_name.map(_collapse)
        out = {}
        for rule in self.rules:
            mask = (levels.gas.eq(rule["gas"]) & names.str.contains(_collapse(rule["contains"]), regex=False)
                    & levels.energy_eV.ge(rule.get("min_eV", -np.inf)) & levels.energy_eV.lt(rule.get("max_eV", np.inf)))
            out[rule["name"]] = float(levels.loc[mask, "n_events"].sum())
        return out

    def evaluate(self, P, gases, n):
        """Photons per avalanche electron of every channel (P: populations per avalanche electron)."""
        out = {}
        for block_name, function, settings, params in self.blocks:
            for channel, value in function(P, gases, n, settings, params).items():
                if channel not in self.channels:
                    raise ValueError(f"{self.name}: component {block_name!r} gives undeclared channel {channel!r}")
                out[channel] = out.get(channel, 0.0) + float(value)
        return {channel: out.get(channel, 0.0) for channel in self.channels}


def read_file(path, model):
    """Populations (counts) and conditions of one Garfield file."""
    levels = read_hlevels(path)
    meta = levels.attrs["metadata"]
    with uproot.open(path) as root:
        tree = root["dataPerPrimaryElectron"]
        electrons = tree["nElectrons" if "nElectrons" in tree.keys() else "ne"].array(library="np")
    gases = {gas: fraction / 100 for gas, fraction in meta["components"]}
    # Garfield stores ``pressure`` in Torr; newer writers give ``pressureBar`` / ``pressure_bar`` (bar).
    if "pressureBar" in meta or "pressure_bar" in meta:
        pressure = float(meta.get("pressureBar", meta.get("pressure_bar")))
    else:
        pressure = float(meta["pressure"]) * 1.01325 / 760
    temperature = float(meta.get("temp", meta.get("temperature_K", np.nan)))
    conditions = {"gases": gases, "pressure_bar": pressure, "temperature_K": temperature,
                  "gap_mm": float(meta.get("gap_mm", np.nan)), "n_primaries": float(len(electrons)),
                  "n_electrons": float(electrons.sum())}
    return model.populations(levels), conditions


@dataclass
class Prediction:
    model: Model
    source: str
    conditions: dict
    populations: dict          # raw counts (interpolated: per ne)
    yields: dict               # photons per avalanche electron per channel
    interpolated: bool = False
    extra: dict = field(default_factory=dict)

    @property
    def name(self):
        return Path(self.source).name

    @property
    def additive_pct(self):
        return 100 * self.conditions["gases"].get(self.model.mixture.get("additive"), 0.0)

    def channels(self):
        return pd.DataFrame([{"name": name, "label": spec.get("label", name), "yield": self.yields[name]}
                             for name, spec in self.model.channels.items()])

    def windows(self):
        """Channel lists are summed; [min_nm, max_nm] windows integrate every channel's shape."""
        rows = []
        for name, spec in self.model.windows.items():
            if "channels" in spec:
                value = sum(self.yields[c] for c in spec["channels"])
            else:
                value = self.spectrum([spec["min_nm"], spec["max_nm"]])[0]
            rows.append({"name": name, "label": spec.get("label", name), "min_nm": spec.get("min_nm", np.nan),
                         "max_nm": spec.get("max_nm", np.nan), "yield": value})
        return pd.DataFrame(rows)

    def _profiles(self):
        for name, spec in self.model.channels.items():
            if self.yields[name] and "peaks" in spec:
                low, high = spec.get("clip_nm", (-np.inf, np.inf))
                peaks = np.asarray(spec["peaks"], dtype=float)
                weights = peaks[:, 2] / peaks[:, 2].sum()
                yield name, peaks[:, 0], peaks[:, 1], weights, low, high

    def spectrum(self, edges):
        """Photons per avalanche electron per bin (exact integral of the clipped Gaussians)."""
        edges = np.asarray(edges, dtype=float)
        total = np.zeros(len(edges) - 1)
        for name, centres, sigmas, weights, low, high in self._profiles():
            clipped = np.clip(edges, low, high)
            cdf = lambda x: 0.5 * (1 + _erf((x[None, :] - centres[:, None]) / (np.sqrt(2) * sigmas[:, None])).astype(float))  # noqa: E731
            inside = (weights * (cdf(np.array([high]))[:, 0] - cdf(np.array([low]))[:, 0]))
            per_bin = (weights[:, None] * np.diff(cdf(clipped), axis=1)).sum(axis=0)
            total += self.yields[name] * per_bin / inside.sum()
        return total

    def density(self, grid):
        """dN/dlambda (photons nm^-1 per avalanche electron) at the points of ``grid``."""
        grid = np.asarray(grid, dtype=float)
        total = np.zeros_like(grid)
        for name, centres, sigmas, weights, low, high in self._profiles():
            cdf = lambda x: 0.5 * (1 + _erf((x - centres) / (np.sqrt(2) * sigmas)).astype(float))  # noqa: E731
            inside = (weights * (cdf(high) - cdf(low))).sum()
            profile = (weights[:, None] * np.exp(-0.5 * ((grid[None, :] - centres[:, None]) / sigmas[:, None]) ** 2)
                       / (sigmas[:, None] * np.sqrt(2 * np.pi))).sum(axis=0)
            total += self.yields[name] * np.where((grid >= low) & (grid <= high), profile, 0.0) / inside
        return total

    def summary(self):
        c = self.conditions
        row = {"file": self.name, "model": self.model.name, "additive_pct": self.additive_pct,
               "pressure_bar": c["pressure_bar"], "gap_mm": c.get("gap_mm", np.nan)}
        for key in ("n_primaries", "n_electrons"):
            if key in c:
                row[key] = c[key]
        row.update(self.windows().set_index("name")["yield"].to_dict())
        row.update(self.yields)
        row["total"] = sum(self.yields.values())
        return row


def predict(path, model=DEFAULT):
    model = load_model(model)
    counts, conditions = read_file(path, model)
    P = {name: value / conditions["n_electrons"] for name, value in counts.items()}
    yields = model.evaluate(P, conditions["gases"], conditions["pressure_bar"])
    return Prediction(model, str(path), conditions, counts, yields)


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


def interpolate(series, additive_pct):
    """Prediction at a concentration between the files of one series (same detector/pressure)."""
    series = sorted(series, key=lambda p: p.additive_pct)
    first = series[0]
    model = first.model
    base, additive = model.mixture["base"], model.mixture["additive"]
    f_nodes = np.array([p.additive_pct for p in series]) / 100
    f = float(additive_pct) / 100
    ne = [p.conditions["n_electrons"] / p.conditions["n_primaries"] for p in series]
    npe = pchip(f_nodes, [p.conditions["n_primaries"] for p in series], [f])[0]
    per_ne = {name: max(pchip(f_nodes, [p.populations[name] / m for p, m in zip(series, ne)], [f])[0], 0.0)
              for name in first.populations}
    gases = {additive: 1.0} if np.isclose(f, 1.0) else {base: 1 - f, additive: f}
    P = {name: value / npe for name, value in per_ne.items()}
    conditions = {**{k: first.conditions[k] for k in ("pressure_bar", "temperature_K", "gap_mm")}, "gases": gases}
    return replace(first, source=f"interpolated_{additive_pct:g}pct", conditions=conditions, populations=per_ne,
                   yields=model.evaluate(P, gases, first.conditions["pressure_bar"]), interpolated=True)
