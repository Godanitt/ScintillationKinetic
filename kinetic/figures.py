"""Shared figures (same layout as ScintillationCascade), so outputs are comparable.

``points``/``curves`` tables need: detector, pressure_label, pressure_bar, CF4_pct and the
400-800 nm yields total, CF3, CF3_direct, Ar (photons per avalanche electron).
"""

import logging

import matplotlib

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)
import matplotlib.pyplot as plt
import numpy as np

# Validated categorical slots 1-3 (all-pairs safe); fixed per pressure rank.
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.linewidth": 2, "pdf.fonttype": 42,
})


def pressure_text(label):
    return label.replace("mbar", " mbar").replace("bar", " bar").replace("m bar", "mbar")


def pressures_of(table):
    order = table.drop_duplicates("pressure_label").sort_values("pressure_bar")
    return list(order.pressure_label)


def plot_scintillation(points, curves, detector, title, path, *, cf3_title, direct_label, curve_label,
                       per="avalanche electron", source_label="simulated mixture",
                       xlim=(0.08, 115), extension_label=None, estimate_label=None):
    """Three panels vs CF4 %: total 400-800 nm, CF3 visible (dashed: e- impact part), Ar IR lines in 600-800 nm."""
    data = points[points.detector == detector]
    curves = curves[curves.detector == detector]
    fig, (total, cf3, ar) = plt.subplots(1, 3, figsize=(14, 4.2), layout="constrained", sharex=True)
    marker = dict(ms=4.5, mec="white", mew=0.8, ls="none")
    for color, label in zip(COLORS, pressures_of(data)):
        rows = data[data.pressure_label == label].sort_values("CF4_pct")
        curve = curves[curves.pressure_label == label].sort_values("CF4_pct")
        if "extrapolated" in curve:
            extension = curve[curve.extrapolated]
            curve = curve[~curve.extrapolated]
        else:
            extension = curve.iloc[0:0]
        if "near_pure_estimate" in rows:
            estimate = rows[rows.near_pure_estimate]
            rows = rows[~rows.near_pure_estimate]
        else:
            estimate = rows.iloc[0:0]
        total.plot(curve.CF4_pct, curve.total, "-", color=color, label=pressure_text(label))
        total.plot(rows.CF4_pct, rows.total, "o", color=color, **marker)
        cf3.plot(curve.CF4_pct, curve.CF3, "-", color=color)
        cf3.plot(curve.CF4_pct, curve.CF3_direct, "--", color=color, lw=1.4)
        cf3.plot(rows.CF4_pct, rows.CF3, "o", color=color, **marker)
        ar.plot(curve.CF4_pct, curve.Ar, "-", color=color)
        ar.plot(rows.CF4_pct, rows.Ar, "o", color=color, **marker)
        if not extension.empty:
            total.plot(extension.CF4_pct, extension.total, "--", color=color)
            cf3.plot(extension.CF4_pct, extension.CF3, "--", color=color)
            ar.plot(extension.CF4_pct, extension.Ar, "--", color=color)
        if not estimate.empty:
            total.plot(estimate.CF4_pct, estimate.total, "^", color=color, **marker)
            cf3.plot(estimate.CF4_pct, estimate.CF3, "^", color=color, **marker)
            ar.plot(estimate.CF4_pct, estimate.Ar, "^", color=color, **marker)
    total.set(title="Total 400–800 nm", ylabel=f"Photons per {per}")
    cf3.set(title=cf3_title)
    ar.set(title="Ar IR lines (600–800 nm)")
    for ax in (total, cf3, ar):
        ax.set(xscale="log", xlabel="CF$_4$ concentration (%)", xlim=xlim)
        ax.set_ylim(bottom=0)
    handles, labels = total.get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=MUTED, marker="o", ls="none", ms=4.5),
                plt.Line2D([], [], color=MUTED)]
    labels += [source_label, curve_label]
    if extension_label:
        handles.append(plt.Line2D([], [], color=MUTED, ls="--"))
        labels.append(extension_label)
    if estimate_label:
        handles.append(plt.Line2D([], [], color=MUTED, marker="^", ls="none", ms=5))
        labels.append(estimate_label)
    total.legend(handles, labels, title="Pressure", fontsize=8)
    cf3.legend([plt.Line2D([], [], color=MUTED), plt.Line2D([], [], color=MUTED, ls="--", lw=1.4)],
               ["all CF$_3$ (Ar** transfer + e$^-$ impact)", direct_label], fontsize=7.5)
    fig.suptitle(f"{detector.upper()} — Ar/CF$_4$ scintillation yield, {title}", color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)


def plot_ir_yield(points, curves, title, path, *, ir_range_nm, per="MeV", source_label="Degrad file",
                  curve_label="interpolated populations\n+ cascade", xlim=(0.08, 115),
                  extension_label=None, estimate_label=None):
    """Ar IR yield vs CF4 %: all Ar IR lines, split at the 800 nm edge of the visible window.

    ``points``/``curves`` need CF4_pct, IR, IR_window (600-800 nm, the part summed with CF3* in the
    400-800 nm total) and IR_beyond (> 800 nm); optional booleans
    ``near_pure_estimate`` (points, drawn as triangles) and ``extrapolated`` (curves, dashed).
    """
    fig, ax = plt.subplots(figsize=(7.5, 4.6), layout="constrained")
    marker = dict(ms=4.5, mec="white", mew=0.8, ls="none")
    extrapolated = curves.get("extrapolated", False)
    estimate = points.get("near_pure_estimate", False)
    curve, extension = curves[~extrapolated], curves[extrapolated]
    estimates, rows = points[estimate], points[~estimate]
    low, high = ir_range_nm
    series = [("IR", f"all Ar IR lines ({low:.0f}–{high:.0f} nm)"),
              ("IR_window", "Ar IR lines 600–800 nm\n(summed with CF$_3$* in the 400–800 nm total)"),
              ("IR_beyond", "Ar IR lines > 800 nm")]
    for color, (column, label) in zip(COLORS, series):
        lw = 2 if column == "IR" else 1.5
        ax.plot(curve.CF4_pct, curve[column], "-", color=color, lw=lw, label=label)
        ax.plot(rows.CF4_pct, rows[column], "o", color=color, **marker)
        if not extension.empty:
            ax.plot(extension.CF4_pct, extension[column], "--", color=color, lw=lw)
        if not estimates.empty:
            ax.plot(estimates.CF4_pct, estimates[column], "^", color=color, **marker)
    ax.set(xscale="log", xlabel="CF$_4$ concentration (%)", ylabel=f"Photons per {per}", xlim=xlim)
    ax.set_ylim(bottom=0)
    handles, labels = ax.get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=MUTED, marker="o", ls="none", ms=4.5),
                plt.Line2D([], [], color=MUTED)]
    labels += [source_label, curve_label]
    if extension_label:
        handles.append(plt.Line2D([], [], color=MUTED, ls="--"))
        labels.append(extension_label)
    if estimate_label:
        handles.append(plt.Line2D([], [], color=MUTED, marker="^", ls="none", ms=5))
        labels.append(estimate_label)
    ax.legend(handles, labels, fontsize=8)
    fig.suptitle(f"Ar/CF$_4$ IR scintillation yield, {title}", color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)


def plot_spectra(points, spectrum_at, detector, title, path, *, notes, interpolated_label,
                 wavelength_range=(200, 800), per="avalanche electron", per_unit=r"e$^{-1}$",
                 source_label="simulated (Garfield file)", column="CF4_pct", gas="CF$_4$"):
    """Mosaic: one subplot per CF4 concentration with a file at any pressure; 3 pressures each.

    ``spectrum_at(series, cf4_pct, grid) -> (curve, simulated)``; non-simulated curves are dashed.
    """
    data = points[points.detector == detector]
    pressures = pressures_of(data)
    concentrations = sorted(data[column].unique())
    ncols = 4
    nrows = int(np.ceil((len(concentrations) + 1) / ncols))
    low, high = wavelength_range
    grid = np.linspace(low, high, 5 * (high - low) + 1)  # 0.2 nm step
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 2.9 * nrows), layout="constrained")
    axes = axes.ravel()
    for ax, cf4 in zip(axes, concentrations):
        for color, label in zip(COLORS, pressures):
            curve, simulated = spectrum_at(data[data.pressure_label == label], cf4, grid)
            ax.fill_between(grid, curve, color=color, alpha=0.12 if simulated else 0.05, lw=0)
            ax.plot(grid, curve, color=color, lw=1.2, ls="-" if simulated else "--",
                    label=pressure_text(label))
        name = f"pure {gas}" if np.isclose(cf4, 100) else f"Ar/{gas} {100 - cf4:g}/{cf4:g}"
        ax.set_title(name, fontsize=9, color=INK)
        ax.set_ylim(bottom=0)
        ax.set_xlim(low, high)
    for ax in axes[len(concentrations):]:
        ax.axis("off")
    legend_ax = axes[len(concentrations)]
    handles, labels = axes[0].get_legend_handles_labels()
    handles = [plt.Line2D([], [], color=h.get_color(), lw=1.6) for h in handles]
    handles.append(plt.Line2D([], [], color=MUTED, lw=1.2))
    labels.append(source_label)
    if interpolated_label:
        handles.append(plt.Line2D([], [], color=MUTED, lw=1.2, ls="--"))
        labels.append(interpolated_label)
    legend_ax.legend(handles, labels, title="Pressure", loc="upper left", fontsize=8)
    legend_ax.text(0, 0.30, notes, transform=legend_ax.transAxes, va="top", color=MUTED, fontsize=8)
    for ax in axes[::ncols]:
        ax.set_ylabel(rf"$dN_\gamma/d\lambda$ (ph nm$^{{-1}}$ {per_unit})")
    for ax in axes[max(0, len(concentrations) - ncols):len(concentrations)]:
        ax.set_xlabel("Wavelength (nm)")
    fig.suptitle(f"{detector.upper()} — emission spectra {low:g}–{high:g} nm per {per}, {title}",
                 color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)
