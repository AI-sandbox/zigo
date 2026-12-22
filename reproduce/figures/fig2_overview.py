"""Fig 2: X-chromosome zygosity in real data and why current implementations fail.
(A) hom-ref fraction and (B) het/hom-alt per dataset and recorded sex; (C) Wahlund effect on F of the 1KGP
females (PLINK, frequencies from the whole cohort, per genetic region, per population); (D) het/hom-alt in UKB
with the alleles as in the file and after polarization.
Usage: python figures/fig2_overview.py
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import style as st
from common import LOG_TICKS, ZERO, labels, load, read_sexcheck, tool_output

DS = [("kgp", "1KGP"), ("kgp-af-5", "1KGP\ncommon"), ("hgdp", "HGDP"), ("ukb", "UKB\narray"),
      ("hgdp-single", "HGDP-\nSingle")]
rng = np.random.default_rng(7)


def strips(ax, groups, width=0.13, s=2.2):
    """groups: list of (x, values, sex)."""
    for x, v, sex in groups:
        ax.scatter(x + rng.uniform(-width, width, len(v)), v, s=s, c=st.SEX[sex], alpha=0.45, linewidths=0,
                   rasterized=True, zorder=2)


def clean(ax):
    ax.grid(axis="y", color=st.GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", length=0)


def log_ratio(ax, x_label):
    ax.set_yscale("log")
    ax.set_yticks(*LOG_TICKS)
    ax.set_yticks([], minor=True)
    ax.set_ylim(ZERO / 1.6, 14)
    ax.axhline(st.THRESHOLD, color=st.INK, lw=0.9, ls="--", zorder=1)
    ax.text(x_label, st.THRESHOLD * 1.15, "0.113", ha="right", va="bottom", fontweight="bold")
    clean(ax)


def per_dataset(ax, value):
    g = []
    for i, (name, _) in enumerate(DS):
        X, y, _ = load(name)
        v = value(X)
        g += [(i - 0.19, v[y == 0], 0), (i + 0.19, v[y == 1], 1)]
    strips(ax, g)
    ax.set_xticks(range(len(DS)), [lab for _, lab in DS])
    ax.set_xlim(-0.5, len(DS) - 0.45)


def panel_a(ax):
    per_dataset(ax, lambda X: X[:, 0])
    ax.set_ylabel("hom-ref fraction")
    ax.set_ylim(-0.03, 1)
    ax.set_title("Hom-ref calls follow the file")
    clean(ax)


def panel_b(ax):
    per_dataset(ax, lambda X: np.clip(st.ratio(X), ZERO, None))
    log_ratio(ax, len(DS) - 0.47)
    ax.set_ylabel("het / hom-alt")
    ax.set_title("het/hom-alt follows sex")


def panel_c(ax):
    y = labels("kgp")
    rows = [("pooled", "whole\ncohort"), ("region", "within\nregions"), ("population", "within\npopulations")]
    ax.axhspan(0.2, 0.8, color="#eeeeee", lw=0, zorder=0)
    for i, (lv, _) in enumerate(rows):
        d = read_sexcheck(st.WORK / f"results/wahlund/kgp.{lv}.sexcheck")
        f = d[d.IID.map(y) == 2].F.values
        strips(ax, [(i, np.clip(f, -0.6, 1.05), 1)], width=0.28)
        ax.text(i, 1.13, f"{((f >= 0.2) & (f <= 0.8)).sum()}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.text(2.42, 1.13, "undetermined", ha="left", va="bottom")
    ax.text(2.42, 0.5, "0.2 ≤ F ≤ 0.8", ha="left", va="center", color=st.INK2)
    ax.set_xticks(range(3), [lab for _, lab in rows])
    ax.set_xlim(-0.5, 3.6)
    ax.set_ylim(-0.6, 1.32)
    ax.set_yticks([-0.5, 0, 0.5, 1])
    ax.set_ylabel("F of 1KGP females")
    ax.set_xlabel("source of the allele frequencies", labelpad=3, x=0.38)
    ax.set_title("Pooled frequencies inflate F")
    ax.tick_params(axis="x", length=0)


def panel_d(ax):
    y = labels("ukb")
    p = pd.read_csv(tool_output("ukb", "peddy")[0], sep="\t")
    p["sex"] = p["sample"].map(y) - 1
    X, yy, _ = load("ukb")
    r = st.ratio(X)
    g = []
    for sex, dx in ((0, -0.19), (1, 0.19)):
        g += [(dx, np.clip(p[p.sex == sex].het_ratio.values, ZERO, None), sex),
              (1 + dx, np.clip(r[yy == sex], ZERO, None), sex)]
    strips(ax, g)
    log_ratio(ax, 1.55)
    ax.axhline(st.PEDDY_CUTOFF, color=st.MUTED, lw=0.9, ls=":", zorder=1)
    ax.text(-0.5, st.PEDDY_CUTOFF * 1.15, "0.6 (peddy)", ha="left", va="bottom", color=st.INK2)
    ax.set_xticks([0, 1], ["alleles as\nin the file", "polarized to the\nmajor allele"])
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylabel("het / hom-alt")
    ax.set_title("Arrays need polarization (UKB)")


def main():
    st.setup()
    fig, axes = plt.subplots(2, 2, figsize=(st.DOUBLE, st.DOUBLE * 0.68), gridspec_kw=dict(hspace=0.55, wspace=0.27))
    for f, ax, letter in zip((panel_a, panel_b, panel_c, panel_d), axes.flat, "ABCD"):
        f(ax)
        st.panel(ax, letter, x=-0.13)
    h = [plt.Line2D([], [], ls="none", marker="o", ms=4.5, color=c, label=t)
         for c, t in ((st.MALE, "recorded male"), (st.FEMALE, "recorded female"))]
    fig.legend(handles=h, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.93), handletextpad=0.1)
    st.save(fig, "fig2_overview")


if __name__ == "__main__":
    main()
