"""Fig 1: real samples on the Reuleaux projection of the genotype simplex, with P(male) as background and
its 0.5 boundary (het/hom-alt = 0.113). Palette, markers, projection, color map and layout of the original figure.
Datasets: 1KGP evaluation set, its five common-variant subsets (1KGP AF), HGDP, UKB and HGDP-Single.
Usage: python figures/fig1_simplex.py
"""
import matplotlib.pyplot as plt
import numpy as np

import style as st
from common import load
from style import ru

# datasets, label, marker, male color, female color
SETS = [(["kgp"], "1KGP", "o", "#a02525", "#76cfd3"),
        ([f"kgp-af-{k}" for k in range(1, 6)], "1KGP common", "x", "#b64b4b", "#3ebec6"),
        (["hgdp"], "HGDP", "^", "#e08e8e", "#489ba1"),
        (["ukb"], "UKB array", "v", "#d85925", "#63aab0"),
        (["hgdp-single"], "HGDP-Single", "*", "#f38760", "#2d787d")]


def points(ax, xy, marker, color, s=1.0):
    kw = dict(linewidths=0.7) if marker == "x" else dict(linewidths=0)
    ax.scatter(*xy.T, marker=marker, c=color, s=s * {"x": 5, "*": 16}.get(marker, 7), zorder=2.5, rasterized=True, **kw)


def main():
    st.setup()
    fig, ax = plt.subplots(figsize=(st.DOUBLE, st.DOUBLE * 0.66))
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    surface = st.simplex(ax)
    for names, _, marker, *colors in SETS:
        Xs, ys = zip(*[load(n)[:2] for n in names])
        X, y = np.concatenate(Xs), np.concatenate(ys)
        for sex in (0, 1):
            points(ax, ru.simplex_to_reuleaux(X[y == sex]), marker, colors[sex], s=1.5)

    # legend as in the original: male marker | dataset | female marker
    xm, xt, xf, y0, dy = -0.40, -0.21, -0.02, 0.90, 0.055
    for x, s in ((xm, "Males"), (xt, "Dataset"), (xf, "Females")):
        ax.text(x, y0, s, ha="center", va="center", fontsize=8.5, fontweight="bold")
    ax.plot([xm - 0.06, xf + 0.075], [y0 - 0.032] * 2, color="black", lw=0.5)
    for k, (_, name, marker, *colors) in enumerate(SETS):
        y = y0 - 0.015 - (k + 1) * dy
        for x, c in ((xm, colors[0]), (xf, colors[1])):
            ax.scatter(x, y, marker=marker, c=c, s=42 if marker == "*" else 26, linewidths=1.4 if marker == "x" else 0)
        ax.text(xt, y, name, ha="center", va="center", fontsize=8)

    ax.set_xlim(-0.48, 1.22)
    ax.set_ylim(-0.18, 0.945)
    cax = ax.inset_axes([1.10, 0.12, 0.028, 0.62], transform=ax.transData)
    bar = fig.colorbar(surface, cax=cax, ticks=[0, 0.25, 0.5, 0.75, 1])
    bar.set_label("P(male)")
    bar.outline.set_linewidth(0.5)
    st.save(fig, "fig1_simplex")


if __name__ == "__main__":
    main()
