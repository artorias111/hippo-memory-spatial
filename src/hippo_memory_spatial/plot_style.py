"""Viridis + Solway matplotlib style."""
import matplotlib as mpl
import numpy as np
from cycler import cycler

SERIF = ["Solway", "DejaVu Serif"]
SANS = ["Google Sans", "DejaVu Sans"]
MONO = ["Google Sans Code", "DejaVu Sans Mono"]

INK, MUTED, GRID = "#16161A", "#55555C", "#E2E2DA"

VIRIDIS_CAT = {
    3: ["#440154", "#2A788E", "#7AD151"],
    4: ["#440154", "#39568C", "#1F988B", "#7AD151"],
    5: ["#440154", "#414487", "#2A788E", "#22A884", "#7AD151"],
    6: ["#440154", "#453781", "#32648E", "#228B8D", "#2CB17E", "#7AD151"],
}


def palette(n):
    """Categorical colors for n series, trimmed so none is pale yellow."""
    if n in VIRIDIS_CAT:
        return VIRIDIS_CAT[n]
    cmap = mpl.colormaps["viridis"]
    return [mpl.colors.to_hex(cmap(x)).upper() for x in np.linspace(0, 0.8, n)]


def apply(n_colors=4):
    mpl.rcParams.update({
        "font.family": SANS,
        "font.size": 9,
        "text.color": INK,
        "axes.labelsize": 9,
        "axes.labelcolor": INK,
        "axes.titlesize": 10,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.grid.axis": "y",
        "axes.axisbelow": True,
        "axes.prop_cycle": cycler(color=palette(n_colors)),
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "xtick.color": INK,
        "ytick.color": INK,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "lines.linewidth": 1.6,
        "image.cmap": "viridis",
        "figure.facecolor": "white",
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "svg.fonttype": "path",
    })


def panel_title(ax, letter, title):
    """Serif panel letter + left-aligned serif title."""
    ax.text(-0.02, 1.14, letter, transform=ax.transAxes, fontfamily=SERIF,
            fontsize=12, fontweight="bold", ha="right", va="bottom")
    ax.set_title(title, loc="left", fontfamily=SERIF, fontsize=10,
                 fontweight=500, pad=8)


def annotate(ax, x, y, text, **kw):
    """Monospace annotation in data coordinates."""
    kw.setdefault("fontfamily", MONO)
    kw.setdefault("fontsize", 7)
    kw.setdefault("color", MUTED)
    return ax.text(x, y, text, **kw)


def finalize(fig):
    """Call right before savefig: sets tick labels to the monospace font."""
    fig.canvas.draw()
    for ax in fig.axes:
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_fontfamily(MONO)
    return fig
