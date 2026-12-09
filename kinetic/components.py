"""Physics blocks of the kinetic models (ScintillationModel_RareGasMixtures equations).

Every block receives ``P`` = populations per avalanche electron (hLevels counts / n_electrons),
the gas mole fractions, ``n`` = pressure in bar (the fits' density convention) and its
configuration from model.toml, and returns ``{channel: photons per avalanche electron}``.

Secondary normalisation of the reference repository: ``raw * E_X / (Nnorm_ref * npe)`` with
populations divided by ne before the model, where ``raw`` already contains ``1/E_X``. The E_X
factors cancel, leaving ``Y = raw' / Nnorm_ref`` with ``raw'`` evaluated on ``P``: fitted
blocks are divided by the reference normalisation ``nnorm_reference``; the second continuum is
absolute (no fitted normalisation).
"""

import numpy as np
import pandas as pd

LOSCHMIDT_M3 = 2.6868e25
NS = 1e-9
HC_EV_NM = 1239.8419843320026
TAU_3RD, THIRD_CONTINUUM = 5.02, 0.4866  # Ar third continuum (ArCF4 UV fit)
REGISTRY = {}


def component(name, required=(), optional=()):
    def register(function):
        function.required, function.optional = tuple(required), tuple(optional)
        REGISTRY[name] = function
        return function
    return register


def read_fit(path):
    """Fitted parameter table (name, value, ...) -> {name: value}."""
    table = pd.read_csv(path)
    return dict(zip(table.name, table.value.astype(float)))


def apply_ocw(params, recipe):
    """OCW recipe {parameter: [factor, add]}: value * factor + add, clipped to [0, 1]."""
    out = dict(params)
    for key, (factor, add) in recipe.items():
        out[key] = float(np.clip(out[key] * factor + add, 0.0, 1.0))
    return out


def _additive(gases, config):
    return gases.get(config["additive"], 0.0)


# --------------------------------------------------------------------------- Ar/CF4 UV + VIS
@component("arcf4_visible_uv", required=("CF4", "CF3", "Ar_dbleStar", "Ar_3rd"))
def arcf4_visible_uv(P, gases, n, config, params):
    """CF3* visible (direct, from Ar**), CF3* UV, CF4+* UV, Ar third continuum, CF4+ D->X VUV."""
    f = _additive(gases, config)
    nnorm_ref = config["nnorm_reference"]

    def visible(x):
        transfer = x["K_Ar_dbleStar_Q_CF4"] * n * f / (
            x["K_Ar_dbleStar_Q_CF4"] * n * f + x["K_Ar_dbleStar_Q_Ar"] * n * (1 - f) + 1 / 30)
        direct = x["Nnorm"] * x["P_CF3_vis_dir"] * P["CF3"]
        from_ar = x["Nnorm"] * transfer * x["P_Ar_dbleStar"] * P["Ar_dbleStar"]
        return direct, from_ar

    vis, uv = params["visible"], params["uv"]
    vis_direct, vis_ar = visible(vis)
    uv_direct, uv_ar = visible(uv)
    cf3_uv = uv["P_CF3_uv_dir"] * (uv_direct + uv_ar)
    formation = f * n / (f * n + uv["inv_tau_dis_K_relax"]) if f * n + uv["inv_tau_dis_K_relax"] else 0.0
    survival = 1 / (1 + uv["tau_uv_K_CF4_Q_CF4"] * n * f)
    d3 = 1 / TAU_3RD + f * n * uv["K_Ar3rd_Q_CF4"]
    cf4_plus = uv["Nnorm"] * formation * survival * (
        uv["P_CF4_dir"] * P["CF4"] + (f * n * uv["K_Ar3rd_Q_CF4"] / d3) * P["Ar_3rd"] * uv["P_Ar3rd"])
    ar3rd = uv["Nnorm"] * THIRD_CONTINUUM * ((1 / TAU_3RD) / d3) * P["Ar_3rd"]
    out = {"VIS_direct": vis_direct, "VIS_ar": vis_ar, "CF3_UV": cf3_uv, "CF4_plus": cf4_plus, "Ar_3rd": ar3rd}
    if "d_to_x_branching" in config:
        out["CF4_D_to_X"] = config["d_to_x_branching"] * cf4_plus
    return {key: value / nnorm_ref for key, value in out.items()}


def load_arcf4_visible_uv(config, folder):
    fit = read_fit(folder / config["parameters"])
    return {"visible": apply_ocw(fit, config.get("ocw_visible", {})), "uv": apply_ocw(fit, config.get("ocw_uv", {}))}


# --------------------------------------------------------------------------- Ar IR lines
@component("ar_ir_lines")
def ar_ir_lines(P, gases, n, config, params):
    """Y_line = factor P_line PAr* (1/tau) / (1/tau + n f K_add + n (1-f) K_Ar) / Nnorm_ref."""
    f = _additive(gases, config)
    out = {}
    for line, p in params.items():
        rate = 1 / p["tau"]
        fraction = config.get("factor", 1.0) * p["P"] * rate / (rate + n * f * p["K_add"] + n * (1 - f) * p["K_Ar"])
        out[f"IR_{line}"] = fraction * P[p["population"]] / config["nnorm_reference"]
    return out


def load_ar_ir_lines(config, folder):
    fit = read_fit(folder / config["parameters"])
    quencher = config["additive"]
    lines = {}
    for line, key in config["lines"].items():  # output line -> suffix of the fitted parameters
        lines[line] = {"P": fit[f"PAr_star_{key}"], "tau": fit[f"tau_{quencher}_{key}"],
                       "K_Ar": fit[f"K_Ar_Q_Ar_{key}"], "K_add": fit[f"K_Ar_Q_{quencher}_{key}"],
                       "population": f"Ar_{line}"}
    return lines


def _ir_required(config):
    return tuple(f"Ar_{line}" for line in config["lines"])


# --------------------------------------------------------------------------- N2(C) second positive
@component("n2_second_positive", required=("N2_star", "Ar_meta", "Ar_res", "Ar_dbleStar"))
def n2_second_positive(P, gases, n, config, params):
    """N2(C->B) UV: direct N2(C) plus transfer from Ar metastable/resonant/Ar** (ar_n2.py)."""
    x = params
    f = _additive(gases, config)
    radiative = (1 / x["tau_N2"]) / (1 / x["tau_N2"] + n * f * x["K_N2_Q_N2"] + n * (1 - f) * x["K_N2_Q_Ar"])
    meta = (x["K_ArMeta_Q_N2c"] * f * n) / ((x["K_ArMeta_Q_N2b"] + x["K_ArMeta_Q_N2c"]) * f * n
                                           + x["K_ArMeta_Q_2Ar"] * (1 - f) ** 2 * n ** 2)
    res = (x["K_ArRes_Q_N2c"] * f * n) / ((x["K_ArRes_Q_N2b"] + x["K_ArRes_Q_N2c"]) * f * n
                                         + x["K_ArRes_Q_2Ar"] * (1 - f) ** 2 * n ** 2)
    meta, res = np.nan_to_num(meta), np.nan_to_num(res)  # f = 0: no N2, no transfer
    scale = x["Nnorm"] * radiative / config["nnorm_reference"]
    from_ar = (P["Ar_meta"] * meta + P["Ar_res"] * res
               + P["Ar_dbleStar"] * x["P_Ar_dbleStar"] * (x["frac_Ar_dbleStar"] * meta + (1 - x["frac_Ar_dbleStar"]) * res))
    return {"N2_2PS_direct": scale * P["N2_star"] * x["P_N2"], "N2_2PS_from_Ar": scale * from_ar}


def load_n2_second_positive(config, folder):
    return read_fit(folder / config["parameters"])


# --------------------------------------------------------------------------- Ar2* second continuum
@component("ar_second_continuum", required=("Ar_dbleStar", "Ar_1s4", "Ar_1s5"), optional=("Ar_1s2_1s3",))
def ar_second_continuum(P, gases, n, config, params):
    """Ar2* singlet/triplet and direct Ar(11.624 eV) VUV (ar_second_continuum.py); absolute yields."""
    c = params["common"]
    f_ar = gases.get("Ar", 0.0)
    q_upper = q_4s = q_excimer = 0.0
    for gas, fraction in gases.items():
        if gas == "Ar" or fraction <= 0:
            continue
        rates = params["additives"].get(gas)
        if rates is None or any(not np.isfinite(rates[k]) for k in rates):
            raise ValueError(f"Second continuum: missing quenching coefficients for {gas} "
                             f"({config['parameters']}); fill them before using this model")
        q_upper += fraction * rates["K_Ar_dbleStar_Q"]
        q_4s += fraction * rates["K_Ar_4s_Q"]
        q_excimer += fraction * rates["K_Ar2star_Q"]

    def ratio(a, b):
        return a / b if b > 0 else 0.0

    productive_upper = 1 / c["tau_Ar_dbleStar_ns"] + n * f_ar * c["K_Ar_dbleStar_Q_Ar"]
    p_upper = ratio(productive_upper, productive_upper + n * q_upper)
    productive_4s = n * f_ar * c["K_Ar_4s_Q_Ar"]
    p_high_4s = ratio(productive_4s, productive_4s + n * q_4s)
    formation = n ** 2 * f_ar ** 2 * c["K_Ar_4s_Q_2Ar"]
    direct_rate = 1 / (c["r"] * c["tau_Ar_1s5_ns"])
    p_form_1s4 = ratio(formation, formation + n * q_4s)
    p_form_1s5 = ratio(formation, formation + n * q_4s + direct_rate)
    p_direct_1s5 = ratio(direct_rate, formation + n * q_4s + direct_rate)
    p_singlet = ratio(1 / c["tau_S_ns"], 1 / c["tau_S_ns"] + n * q_excimer)
    p_triplet = ratio(1 / c["tau_T_ns"], 1 / c["tau_T_ns"] + n * q_excimer)

    cascade = P["Ar_dbleStar"] * c["W_Ar_dbleStar_to_1s"] * p_upper + P.get("Ar_1s2_1s3", 0.0) * p_high_4s
    fed_1s4 = 0.5 * cascade + P["Ar_1s4"]
    fed_1s5 = 0.5 * cascade + P["Ar_1s5"]
    excimer = fed_1s4 * p_form_1s4 + fed_1s5 * p_form_1s5
    scale = c["scale_Ar2nd"]
    return {"Ar2_singlet": scale * excimer * c["f_1Sigma"] * p_singlet,
            "Ar2_triplet": scale * c["triplet_weight"] * excimer * c["f_3Sigma"] * p_triplet,
            "Ar_1s5_direct": scale * fed_1s5 * p_direct_1s5}


def load_ar_second_continuum(config, folder):
    """Ar2nd_continuum.csv: common rows + per-additive k (m3/s) -> rates in ns^-1 at Loschmidt."""
    table = pd.read_csv(folder / config["parameters"])
    common = {row.name: float(row.value) for row in table[table.scope.eq("common")].itertuples()}
    loschmidt = common.get("loschmidt_m3", LOSCHMIDT_M3)
    two_body = lambda k: k * loschmidt * NS  # noqa: E731
    common["K_Ar_dbleStar_Q_Ar"] = two_body(common["k_Ar_dbleStar_Q_Ar_m3_s"])
    common["K_Ar_4s_Q_Ar"] = two_body(common.get("k_Ar_4s_Q_Ar_m3_s", common["k_Ar_dbleStar_Q_Ar_m3_s"]))
    common["K_Ar_4s_Q_2Ar"] = common["k_Ar_4s_Q_2Ar_m6_s"] * loschmidt ** 2 * NS
    total = common["f_1Sigma"] + common["f_3Sigma"]
    common["f_1Sigma"], common["f_3Sigma"] = common["f_1Sigma"] / total, common["f_3Sigma"] / total
    common["triplet_weight"] = float(np.clip(common.get("triplet_weight", 1.0), 0, 1))
    common.setdefault("scale_Ar2nd", 1.0)
    additives = {}
    rows = table[table.scope.eq("additive")]
    for gas, group in rows.groupby("additive"):
        values = {row.name: pd.to_numeric(row.value, errors="coerce") for row in group.itertuples()}
        additives[gas] = {"K_Ar_dbleStar_Q": two_body(values.get("k_Ar_dbleStar_Q_m3_s", np.nan)),
                          "K_Ar_4s_Q": two_body(values.get("k_Ar_4s_Q_m3_s", np.nan)),
                          "K_Ar2star_Q": two_body(values.get("k_Ar2star_Q_m3_s", np.nan))}
    return {"common": common, "additives": additives}


LOADERS = {
    "arcf4_visible_uv": load_arcf4_visible_uv,
    "ar_ir_lines": load_ar_ir_lines,
    "n2_second_positive": load_n2_second_positive,
    "ar_second_continuum": load_ar_second_continuum,
}
REQUIRED_EXTRA = {"ar_ir_lines": _ir_required}
