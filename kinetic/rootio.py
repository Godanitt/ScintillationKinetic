"""Prediction ROOT files, same layout as ScintillationCascade (cascade/rootio.py).

  hSpectrum    TH1D  photons per avalanche electron per 1 nm bin, 100-1200 nm
  hChannels    TH1D  one labelled bin per channel: photons per avalanche electron
  channels     TTree name, label, yield
  windows      TTree name, label, min_nm, max_nm, yield  (VUV_100-200nm, UV_200-400nm, VIS_400-800nm, IR_lines)
  lines        TTree spectral shape of each channel: channel, centre_nm, sigma_nm, weight, clip
  populations  TTree state = population name, count (hLevels sum), per_unit (per avalanche electron)
  meta         TTree one entry: model, source, kind, unit, conditions, normalisation
  README       TObjString  this description
"""

from pathlib import Path

import numpy as np
import pandas as pd
import uproot
from uproot.writing import identify

SPECTRUM_EDGES = np.arange(100.0, 1201.0, 1.0)
README = __doc__


def _histogram(name, title, values, edges, labels=None, xtitle="", ytitle=""):
    values = np.asarray(values, dtype=float)
    data = np.concatenate([[0.0], values, [0.0]])
    centres = 0.5 * (edges[1:] + edges[:-1])
    kwargs = {}
    if labels is not None:
        strings = []
        for bin_number, label in enumerate(labels, start=1):
            string = identify.to_TObjString(label)
            string._bases[0]._members["@fUniqueID"] = bin_number  # ROOT finds a bin label by its unique ID
            strings.append(string)
        kwargs["fLabels"] = identify.to_THashList(strings)
    xaxis = identify.to_TAxis("xaxis", xtitle, len(values), float(edges[0]), float(edges[-1]),
                              fXbins=np.asarray(edges, dtype=float), **kwargs)
    yaxis = identify.to_TAxis("yaxis", ytitle, 1, 0.0, 1.0)
    return identify.to_TH1x(name, title, data, fEntries=float(len(values)), fTsumw=values.sum(),
                            fTsumw2=(values ** 2).sum(), fTsumwx=(values * centres).sum(),
                            fTsumwx2=(values * centres ** 2).sum(), fSumw2=data ** 2,
                            fXaxis=xaxis, fYaxis=yaxis)


def _put_tree(root, name, frame):
    """Classic TTree (not RNTuple): numeric columns as float64/int64, the rest as strings."""
    data, types = {}, {}
    for column in frame.columns:
        values = frame[column]
        if pd.api.types.is_bool_dtype(values) or pd.api.types.is_integer_dtype(values):
            data[column], types[column] = values.to_numpy(dtype=np.int64), "int64"
        elif pd.api.types.is_numeric_dtype(values):
            data[column], types[column] = values.to_numpy(dtype=np.float64), "float64"
        else:
            data[column], types[column] = values.fillna("").astype(str).to_list(), "string"
    root.mktree(name, types)
    root[name].extend(data)


def write_tables(path, *, spectrum, channels, windows, lines, populations, meta, edges=SPECTRUM_EDGES):
    """Low-level writer shared by every model: plain arrays and DataFrames."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    unit = meta.get("unit", "")
    with uproot.recreate(path) as root:
        root["hSpectrum"] = _histogram("hSpectrum", f"{meta.get('model', '')} spectrum, {meta.get('source', '')}",
                                       spectrum, edges, xtitle="Wavelength (nm)", ytitle=f"{unit} / nm")
        root["hChannels"] = _histogram("hChannels", f"Yield per channel ({unit})", channels["yield"],
                                       np.arange(len(channels) + 1.0), labels=list(channels.name), ytitle=unit)
        _put_tree(root, "channels", channels)
        _put_tree(root, "windows", windows)
        _put_tree(root, "lines", lines)
        _put_tree(root, "populations", populations)
        _put_tree(root, "meta", pd.DataFrame([meta]))
        root["README"] = README


def write(prediction, path, edges=SPECTRUM_EDGES):
    """One kinetic Prediction in the common layout."""
    c = prediction.conditions
    lines = pd.DataFrame([{"channel": name, "centre_nm": centre, "sigma_nm": sigma, "weight": weight,
                           "clip_min_nm": spec.get("clip_nm", [np.nan, np.nan])[0],
                           "clip_max_nm": spec.get("clip_nm", [np.nan, np.nan])[1]}
                          for name, spec in prediction.model.channels.items()
                          for centre, sigma, weight in spec.get("peaks", [])])
    populations = pd.DataFrame([{"origin": "hLevels", "state": name, "count": value,
                                 "per_unit": value / c["n_electrons"]} for name, value in prediction.populations.items()])
    meta = {"model": prediction.model.name, "source": str(prediction.source), "kind": "secondary",
            "unit": "photons/electron", "norm": c["n_electrons"], "additive_pct": prediction.additive_pct,
            "gases": " ".join(f"{gas}:{fraction:g}" for gas, fraction in c["gases"].items()),
            **{key: float(c[key]) for key in ("pressure_bar", "temperature_K", "gap_mm", "n_primaries", "n_electrons")}}
    write_tables(path, spectrum=prediction.spectrum(edges), channels=prediction.channels(),
                 windows=prediction.windows(), lines=lines, populations=populations, meta=meta, edges=edges)


def read(path):
    """``{"spectrum": (values, edges), "meta": dict, "channels"/"windows"/"lines"/"populations": DataFrame}``."""
    with uproot.open(path) as root:
        histogram = root["hSpectrum"]
        out = {"spectrum": (histogram.values(), histogram.axis().edges())}
        for name in ("channels", "windows", "lines", "populations"):
            if name in root:
                out[name] = pd.DataFrame(root[name].arrays(library="np"))
        out["meta"] = pd.DataFrame(root["meta"].arrays(library="np")).iloc[0].to_dict()
    return out
