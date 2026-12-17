"""MATLAB-default look for report figures: white axes, full box, inward ticks, MATLAB colour order,
histogram bars in MATLAB blue with thin dark edges. Import and call use() before plotting."""
import matplotlib as mpl

BLUE, ORANGE, YELLOW, PURPLE, GREEN, CYAN, RED = (
    "#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30", "#4DBEEE", "#A2142F")


def use():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 10,
        "axes.prop_cycle": mpl.cycler(color=[BLUE, ORANGE, YELLOW, PURPLE, GREEN, CYAN, RED]),
        "axes.linewidth": 0.6,
        "axes.edgecolor": "#262626",
        "axes.spines.top": True,
        "axes.spines.right": True,
        "axes.grid": False,
        "axes.titlesize": 11,
        "axes.titleweight": "normal",
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "lines.linewidth": 1.2,
        "legend.frameon": True,
        "legend.edgecolor": "#262626",
        "legend.fancybox": False,
        "legend.fontsize": 9,
        "figure.dpi": 100,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    })


def hist(ax, data, bins, **kw):
    """MATLAB histogram(): blue bars, FaceAlpha 0.6, thin dark edges."""
    kw.setdefault("color", BLUE)
    return ax.hist(data, bins=bins, alpha=0.6, edgecolor="#262626", linewidth=0.4, **kw)
