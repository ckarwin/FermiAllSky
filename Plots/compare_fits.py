"""Overlay the results of several inner-Galaxy fits.

Run: python compare_fits.py

Each fit is a plot folder made by make_all_plots.py (Plots/<plots_subdir>,
written at the end of run_3ML_master.py). Edit RUNS below. Makes, in
OUTPUT_DIR:

* gce_overlay.png: the GCE spectrum of each fit (best fit and 68% band)
  over the Ajello et al. (2016) Figure 13 envelopes.
* bubbles_overlay.png: the bubble spectra of each fit over Ackermann et
  al. (2017), converted to the fit ROI.
* loopI_overlay.png: the Loop I spectrum of the all-sky fit used by each
  fit, over the Ackermann et al. (2015) Loop I spectra (models A, B, C).
* residuals_overlay.png: the fractional counts residual (D - M)/M of
  each fit.

A plot is skipped (with a message) when no fit has the files it needs.
"""

import json
import sys
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

PLOTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(PLOTS_DIR))
sys.path.insert(0, str(PLOTS_DIR / "compare_bubbles"))
sys.path.insert(0, str(PLOTS_DIR / "compare_loopI"))
sys.path.insert(0, str(PLOTS_DIR.parent / "Main"))
from plot_style import GRID, LABEL_SIZE, LEGEND_SIZE, RUN_COLOURS, TICK_SIZE, DPI  # noqa: E402

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

# (plot folder, label): folders are taken from Plots/ unless absolute.
RUNS = [
    ("baseline_with_all_components_pl_bubbles", "Baseline"),
]

# Output folder (taken from Plots/ unless absolute).
OUTPUT_DIR = "compare_fits_output"

# Y range of the residual overlay.
RESIDUAL_YLIM = (-0.1, 0.1)

# GCE overlay: opacity of the Ajello et al. (2016) envelope hatching (0-1)
# and of the fits' 68% bands.
GCE_ENVELOPE_ALPHA = 0.45
GCE_BAND_ALPHA = 0.2

# Marker of each fit (in the order of RUNS), drawn on its curve.
RUN_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "*"]

# Label of the published bubble spectra.
BUBBLES_REFERENCE_LABEL = "Ackermann+17"

# Y range of the Loop I overlay.
LOOPI_YLIM = (1e-6, 1e-3)

# Y range of the bubbles overlay (both panels; same units as the plot).
# None keeps the compare_bubbles default (3e-9, 8e-7).
BUBBLES_YLIM = None

# Loop I results to compare with (files in compare_loopI/reference/).
# and their legend labels.
LOOPI_REFERENCES = {
    "igrb2015_modelA.yaml": "Ackermann+15, model A",
    "igrb2015_modelB.yaml": "Ackermann+15, model B",
    "igrb2015_modelC.yaml": "Ackermann+15, model C",
}


# ---------------------------------------------------------------------------


def _folder(path):
    path = Path(path)
    return path if path.is_absolute() else PLOTS_DIR / path


def _save(fig, outdir, name):
    fig.savefig(outdir / f"{name}.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {outdir / name}.png")


def gce_overlay(runs, outdir):
    """GCE spectra of all fits over the Figure 13 envelopes."""
    from compare_gce_ajello2016 import LEGEND_SIZE as GCE_LEGEND_SIZE, style_gce_axes

    tables = []
    for (folder, label), colour in runs:
        path = folder / "gce_spectrum.csv"
        if not path.is_file():
            print(f"GCE overlay: no gce_spectrum.csv in {folder}, skipped")
            continue
        header = [line for line in path.read_text().splitlines() if line.startswith("#")]
        roi = next(line.split("=", 1)[1].strip() for line in header if "comparison_roi_deg" in line)
        scale = float(next(line.split("=", 1)[1] for line in header if "paper_scale" in line))
        tables.append((label, colour, np.loadtxt(path), roi, scale))
    if not tables:
        print("GCE overlay: no fit has gce_spectrum.csv, skipped")
        return
    if len({t[3] for t in tables}) > 1:
        raise ValueError("The fits use different GCE comparison regions; overlay is not meaningful.")
    roi = tuple(float(v) for v in tables[0][3].strip("()").split(","))

    fig, ax = plt.subplots(figsize=(10, 7), constrained_layout=True)
    _draw_envelopes(ax, tables[0][4])
    # Each fit: 68% band, then its best fit as a line with markers, outlined
    # in white so it stays visible over the hatching. Markers sit at the
    # same energies for all fits, shifted a little per fit so they do not
    # hide each other.
    fit_handles = []
    for i, (label, colour, table, _, _) in enumerate(tables):
        energy, best, low, high = table.T
        ax.fill_between(energy, low, high, color=colour, alpha=GCE_BAND_ALPHA, lw=0, zorder=9)
        shift = 0.25 * i / len(tables)
        marks = np.unique(np.searchsorted(energy, 10 ** np.arange(3.05 + shift, 5, 0.25)))
        marks = marks[marks < len(energy)]
        marker = RUN_MARKERS[i % len(RUN_MARKERS)]
        ax.plot(energy, best, color=colour, lw=2.5, zorder=10 + i,
                path_effects=[pe.Stroke(linewidth=5, foreground="white"), pe.Normal()])
        ax.plot(energy[marks], best[marks], ls="", marker=marker, ms=8, color=colour,
                mec="white", mew=1.2, zorder=10 + i)
        fit_handles.append(Line2D([], [], color=colour, lw=2.5, marker=marker, ms=8,
                                  mec="white", mew=1.2, label=label))
    style_gce_axes(ax, roi)
    ax.set_title("")
    # Two legends: the published envelopes, and the fits.
    paper_handles = ax.get_legend_handles_labels()[0]
    paper_legend = ax.legend(handles=paper_handles, fontsize=GCE_LEGEND_SIZE, loc="upper right",
                             frameon=False, title="Ajello et al. 2016",
                             title_fontsize=GCE_LEGEND_SIZE)
    ax.add_artist(paper_legend)
    ax.legend(handles=fit_handles, fontsize=GCE_LEGEND_SIZE, loc="lower left", frameon=False,
              ncol=2 if len(fit_handles) > 4 else 1)
    _save(fig, outdir, "gce_overlay")


def _draw_envelopes(ax, paper_scale):
    """The Figure 13 envelopes as in compare_gce_ajello2016, with fainter
    hatching (GCE_ENVELOPE_ALPHA) so the fits stand out."""
    from compare_gce_ajello2016 import FIG13_ENVELOPES, FIG13_FLOOR, FIG13_HATCHES, FIG13_LABELS
    from matplotlib.colors import to_rgba

    floor = FIG13_FLOOR * paper_scale
    for color in ("red", "blue", "green", "black"):
        energy, lo, hi = FIG13_ENVELOPES[color].T
        lo, hi = lo * paper_scale, hi * paper_scale
        visible_lo = np.where(np.isfinite(lo), lo, floor)
        ax.fill_between(energy, visible_lo, hi, color=color, alpha=0.08, lw=0)
        ax.fill_between(energy, visible_lo, hi, facecolor="none",
                        edgecolor=to_rgba(color, GCE_ENVELOPE_ALPHA),
                        hatch=FIG13_HATCHES[color], linewidth=1, label=FIG13_LABELS[color])
        ax.plot(energy, lo, color=color, lw=0.8, alpha=GCE_ENVELOPE_ALPHA)
        ax.plot(energy, hi, color=color, lw=0.8, alpha=GCE_ENVELOPE_ALPHA)


def bubbles_overlay(runs, outdir):
    """Bubble spectra of all fits over Ackermann et al. (2017)."""
    import compare_bubbles as cb

    present = [(f, l, c) for (f, l), c in runs
               if (f / "bubbles_low_flux.dat").is_file() and (f / "bubbles_high_flux.dat").is_file()]
    if not present:
        print("Bubbles overlay: no fit has bubbles_*_flux.dat, skipped")
        return
    paper = cb.paper_spectra()
    fig, axes = cb.comparison_figure()
    fig.suptitle("")  # no "Integrated over ..." title
    for ax, (tag, _, _, _) in zip(axes, cb.COMPONENTS):
        p = paper[tag]
        ax.errorbar(p["energy"], p["sed"], yerr=p["error"], fmt="o", ms=4, color="black",
                    capsize=2, label=BUBBLES_REFERENCE_LABEL)
        for folder, label, colour in present:
            energy, sed = cb.load_fit_spectrum(folder / f"bubbles_{tag}_flux.dat")
            ax.plot(energy, sed, color=colour, lw=2.5, label=label)
        ax.legend(fontsize=LEGEND_SIZE, frameon=False, loc="lower right")
    if BUBBLES_YLIM is not None:
        axes[0].set_ylim(*BUBBLES_YLIM)  # shared y axis: sets both panels
    _save(fig, outdir, "bubbles_overlay")


def loopI_overlay(runs, outdir):
    """Loop I spectra (of the all-sky fit used by each fit) over the published ones."""
    import compare_loopI as cl

    present = []
    for (folder, label), colour in runs:
        info_file = folder / "run_info.json"
        allsky = json.loads(info_file.read_text()).get("allsky_results_dir") if info_file.is_file() else None
        if allsky:
            present.append((allsky, label, colour))
        else:
            print(f"Loop I overlay: no all-sky results folder recorded in {folder}, skipped")
    if not present:
        print("Loop I overlay: no fit has an all-sky results folder, skipped")
        return
    references = cl.load_references([cl.REFERENCE_DIR / name for name in LOOPI_REFERENCES])
    for ref, label in zip(references, LOOPI_REFERENCES.values()):
        ref["label"] = label
    fig, ax = plt.subplots(figsize=(9, 7))
    cl.draw_references(ax, references)
    regions = []
    for allsky, label, colour in present:
        energy, curves, _ = cl.fit_curves(allsky, references)
        drawn = set()
        for c in curves:
            key = cl.region_text(c["ref"]["region"])
            if key in drawn:
                continue
            drawn.add(key)
            if key not in regions:
                regions.append(key)
            ls = cl.REGION_STYLES[regions.index(key) % len(cl.REGION_STYLES)]
            ax.plot(energy, c["total"], color=colour, ls=ls, lw=2)
        ax.plot([], [], color=colour, lw=2, label=label)
    cl.style_spectrum_axes(ax)
    ax.set_ylim(*LOOPI_YLIM)
    # Legend without the note on hollow points.
    handles, labels = ax.get_legend_handles_labels()
    keep = [i for i, text in enumerate(labels) if not text.startswith("hollow")]
    ax.legend([handles[i] for i in keep], [labels[i] for i in keep], fontsize=9,
              loc="lower left", frameon=False)
    _save(fig, outdir, "loopI_overlay")


def residuals_overlay(runs, outdir):
    """Fractional counts residuals (D - M)/M of all fits (make_counts_plot.py)."""
    present = [(f, l, c) for (f, l), c in runs if (f / "counts_spectrum.csv").is_file()]
    if not present:
        print("Residual overlay: no fit has counts_spectrum.csv, skipped")
        return
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for folder, label, colour in present:
        table = np.genfromtxt(folder / "counts_spectrum.csv", delimiter=",", names=True)
        # Every fit at its energy-bin centres, so the points of one bin line up.
        energy = table["energy_MeV"]
        ax.errorbar(energy, table["frac_resid"], yerr=table["frac_resid_err"], ls="",
                    marker="s", ms=5, color=colour, capsize=2, label=label)
    ax.axhline(y=0, ls="-", color="grey", lw=1)
    ax.set_xscale("log")
    ax.set_xlim(3e2, 0.1e6)
    ax.set_ylim(*RESIDUAL_YLIM)
    ax.set_xlabel("Energy [MeV]", fontsize=LABEL_SIZE)
    ax.set_ylabel("(D - M)/M", fontsize=LABEL_SIZE)
    ax.tick_params(axis="both", labelsize=TICK_SIZE)
    ax.grid(**GRID)
    ax.legend(fontsize=LEGEND_SIZE, frameon=False, ncol=2)
    _save(fig, outdir, "residuals_overlay")


def main():
    outdir = _folder(OUTPUT_DIR)
    outdir.mkdir(parents=True, exist_ok=True)
    runs = [((_folder(folder), label), RUN_COLOURS[i % len(RUN_COLOURS)])
            for i, (folder, label) in enumerate(RUNS)]
    for folder, _ in (r[0] for r in runs):
        if not folder.is_dir():
            raise FileNotFoundError(f"Plot folder not found: {folder}")
    for overlay in (gce_overlay, bubbles_overlay, loopI_overlay, residuals_overlay):
        overlay(runs, outdir)


if __name__ == "__main__":
    main()
