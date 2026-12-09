"""Figures of a kinetic model: window yields vs additive concentration and spectra mosaics.

Tables need: series (folder name), x (additive %) and one column per window.
"""

import logging

import matplotlib

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)  # font timestamps warnings when embedding in PDF
import matplotlib.pyplot as plt
import numpy as np

# Validated categorical slots (all-pairs safe), one per series.
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#8a5cd1", "#d1a12a", "#c43d7a"]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
MARKER = dict(ms=4.5, mec="white", mew=0.8, ls="none")

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.linewidth": 2, "pdf.fonttype": 42,
})


def gas_label(gas):
    return gas.replace("4", "$_4$").replace("2", "$_2$")


def plot_yields(points, curves, panels, labels, path, *, title, gas):
    """One panel per window; markers = files, lines = PCHIP-interpolated populations + model."""
    fig, axes = plt.subplots(1, len(panels), figsize=(3.6 * len(panels) + 1, 4.2), layout="constrained",
                             sharex=True, squeeze=False)
    axes = axes[0]
    for color, (series, label) in zip(COLORS, labels.items()):
        rows = points[(points.series == series) & (points.x > 0)].sort_values("x")  # log axis
        curve = curves[(curves.series == series) & (curves.x > 0)].sort_values("x")
        for ax, panel in zip(axes, panels):
            ax.plot(curve.x, curve[panel], "-", color=color, label=label)
            ax.plot(rows.x, rows[panel], "o", color=color, **MARKER)
    for ax, panel in zip(axes, panels):
        ax.set(xscale="log", xlabel=f"{gas_label(gas)} concentration (%)", title=panel.replace("_", " "))
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel("Photons per avalanche electron")
    handles, names = axes[0].get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=MUTED, marker="o", ls="none", ms=4.5), plt.Line2D([], [], color=MUTED)]
    names += ["Garfield file", "interpolated populations\n+ kinetic model"]
    axes[0].legend(handles, names, fontsize=8)
    fig.suptitle(title, color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)


def plot_spectra(concentrations, labels, spectrum_at, path, *, title, gas, base, wavelength_range, notes=""):
    """Mosaic: one subplot per concentration, one curve per series; dashed = interpolated."""
    ncols = 4
    nrows = int(np.ceil((len(concentrations) + 1) / ncols))
    low, high = wavelength_range
    grid = np.linspace(low, high, 20 * (high - low) + 1)  # 0.05 nm: resolves the 0.25 nm Ar line
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 2.9 * nrows), layout="constrained")
    axes = axes.ravel()
    for ax, x in zip(axes, concentrations):
        for color, series in zip(COLORS, labels):
            result = spectrum_at(series, x, grid)
            if result is None:
                continue
            curve, simulated = result
            ax.fill_between(grid, curve, color=color, alpha=0.12 if simulated else 0.05, lw=0)
            ax.plot(grid, curve, color=color, lw=1.2, ls="-" if simulated else "--")
        if np.isclose(x, 100) or np.isclose(x, 0):
            name = f"pure {gas_label(gas) if x > 50 else base}"
        else:
            name = f"{base}/{gas_label(gas)} {100 - x:g}/{x:g}"
        ax.set_title(name, fontsize=9, color=INK)
        ax.set_ylim(bottom=0)
        ax.set_xlim(low, high)
    for ax in axes[len(concentrations):]:
        ax.axis("off")
    legend_ax = axes[len(concentrations)]
    handles = [plt.Line2D([], [], color=color, lw=1.6) for color in COLORS[:len(labels)]]
    handles += [plt.Line2D([], [], color=MUTED, lw=1.2), plt.Line2D([], [], color=MUTED, lw=1.2, ls="--")]
    legend_ax.legend(handles, [*labels.values(), "Garfield file", "interpolated (no file)"], loc="upper left", fontsize=8)
    legend_ax.text(0, 0.25, notes, transform=legend_ax.transAxes, va="top", color=MUTED, fontsize=8)
    for ax in axes[::ncols]:
        ax.set_ylabel(r"$dN_\gamma/d\lambda$ (ph nm$^{-1}$ e$^{-1}$)")
    fig.suptitle(f"{title} — emission spectra {low:g}–{high:g} nm per avalanche electron", color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)
