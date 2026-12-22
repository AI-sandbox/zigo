"""Shared style for the paper figures: palette, fonts, sizes and saving.

Tool colors were checked with the
dataviz palette validator (all pairs pass the CVD and normal-vision floors); peddy is a neutral gray and always
carries its own marker and a direct label.
"""
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

import reuleaux as ru  # noqa: F401

WORK = Path(os.environ["ZIGO_WORK"])
CODE = Path(__file__).resolve().parents[1]

FIG_DIR = WORK / "figures"
MM = 1 / 25.4
SINGLE, DOUBLE = 85 * MM, 174 * MM  # column widths (inches); page width of AJHG (OUP): 178 mm

MALE, FEMALE = "#d85925", "#3ebec6"
MALE_DARK, FEMALE_DARK = "#a02525", "#2d787d"
MALE_LIGHT, FEMALE_LIGHT = "#f38760", "#76cfd3"
SEX = {0: MALE, 1: FEMALE}
INK, INK2, MUTED, GRID = "#222222", "#555555", "#8a8a8a", "#e6e6e6"

TOOLS = {  # color, marker
    "Zigo": ("#2a78d6", "o"),
    "PLINK": ("#eda100", "s"),
    "Hail": ("#e87ba4", "D"),
    "BCFtools": ("#008300", "^"),
    "peddy": ("#6b6b6b", "v"),
}

# Datasets: key in features/, label, marker
DATASETS = [("kgp", "1KGP", "o"), ("hgdp", "HGDP", "^"), ("ukb", "UK Biobank", "v"),
            ("hgdp-single", "HGDP-Single", "*")]

THRESHOLD = 0.11345  # het/hom_alt; male below
INTERCEPT = -8.814545
PEDDY_CUTOFF = 0.6


def setup():
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        # 8 pt: capitals 2 mm high at the final size, the minimum of the journal
        "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
        "ytick.color": INK2, "text.color": INK, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 600, "pdf.fonttype": 42,
        "ps.fonttype": 42, "axes.titleweight": "bold", "axes.titlelocation": "left",
    })


def panel(ax, letter, x=-0.02, y=1.02):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")


def save(fig, name):
    """PDF (vector, dense points rasterized), PNG and TIFF at 600 dpi."""
    from PIL import Image
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight", pad_inches=0.02)
    png = FIG_DIR / f"{name}.png"
    fig.savefig(png, bbox_inches="tight", pad_inches=0.02, dpi=600)
    with Image.open(png) as im:
        im.convert("RGB").save(FIG_DIR / f"{name}.tiff", compression="tiff_lzw", dpi=(600, 600))
        print(f"{name}: {im.width / 600 * 25.4:.0f} x {im.height / 600 * 25.4:.0f} mm")


def ratio(X):
    """het/hom_alt from proportions (inf when hom_alt = 0)."""
    import numpy as np
    with np.errstate(divide="ignore", invalid="ignore"):
        return X[:, 1] / X[:, 2]


def p_male(X):
    """The rule: P(male) = sigmoid(hom_alt/het + INTERCEPT)."""
    import numpy as np
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(X[:, 1] > 0, X[:, 2] / np.where(X[:, 1] > 0, X[:, 1], 1) + INTERCEPT, 500)
    return 1 / (1 + np.exp(-np.clip(z, -500, 500)))


def simplex(ax, vertex_size=12, lw=1.6, n_side=700):
    """Reuleaux triangle of the genotype proportions with P(male) as background and its 0.5 boundary.
    Returns the mappable for the color bar."""
    import matplotlib.tri as mtri
    import numpy as np

    X = ru.simplex_grid(n_side)
    XY = ru.simplex_to_reuleaux(X)
    surface = ax.tripcolor(mtri.Triangulation(*XY.T), p_male(X), shading="gouraud", cmap=ru.SOFT_COOLWARM, vmin=0, vmax=1,
                           rasterized=True, zorder=0)
    x0 = np.linspace(0, 1, 800)  # boundary: from the het--hom-alt edge to the hom-ref vertex
    x2 = (1 - x0) / (1 + THRESHOLD)
    ax.plot(*ru.simplex_to_reuleaux(np.stack([x0, THRESHOLD * x2, x2], axis=1)).T, color="white", lw=lw,
            ls=(0, (4, 2)), zorder=2)
    for edge in ru.reuleaux_edges():
        ax.plot(*edge, color="black", lw=1.0, zorder=3)
    for P, lab, dx, dy, ha, va in ((ru.A, "100% hom-ref", 0.02, -0.04, "right", "top"),
                                   (ru.B, "100% het", -0.02, -0.04, "left", "top"),
                                   (ru.C, "100% hom-alt", 0, 0.03, "center", "bottom")):
        ax.scatter(*P, color="k", s=vertex_size, zorder=5)
        ax.text(P[0] + dx, P[1] + dy, lab, ha=ha, va=va, fontsize=8)
    ax.set_aspect("equal")
    ax.axis("off")
    return surface
