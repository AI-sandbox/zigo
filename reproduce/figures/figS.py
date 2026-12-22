"""Supplemental figures. S1 female het/hom-alt by genetic region; S2 single-sample F and peddy's first 10,000 sites;
S3 simulated profiles on the simplex; S4 robustness to random and common-variant subsets.
Usage: python figures/figS.py
"""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import style as st
from common import LOG_TICKS, ZERO, labels, load, read_sexcheck, simulated, tool_output
from fig2_overview import clean, strips
from style import ru

rng = np.random.default_rng(3)
N_VAR = [262991, 131495, 65747, 32873, 16436, 8218, 4109, 2054, 1027, 513]
MIN_MAF = [0.257, 0.372, 0.438, 0.469, 0.484]  # minimum MAF of kgp-af-1..5 in the evaluation set


def cohort_legend(ax, **kw):
    h = [plt.Line2D([], [], ls="none", marker=m, ms=4, color=c, label=t)
         for m, c, t in (("o", st.FEMALE, "1KGP"), ("^", st.FEMALE_DARK, "HGDP"))]
    ax.legend(handles=h, handletextpad=0.1, **kw)


def ancestry():
    meta = pd.read_csv(st.CODE / "data/sample_meta.tsv", sep="\t").set_index("sample")
    rows = []
    for name, cohort in (("kgp", "1KGP"), ("hgdp", "HGDP")):
        X, y, ids = load(name)
        d = pd.DataFrame(dict(sample=ids, sex=y, ratio=st.ratio(X), cohort=cohort)).join(meta, on="sample")
        rows.append(d[d.sex == 1])
    d = pd.concat(rows)
    order = d.groupby("region").ratio.median().sort_values().index.tolist()
    fig, ax = plt.subplots(figsize=(st.DOUBLE * 0.75, st.DOUBLE * 0.42))
    ax.set_yscale("log")
    for cohort, mk, dx, c in (("1KGP", "o", -0.16, st.FEMALE), ("HGDP", "^", 0.16, st.FEMALE_DARK)):
        g = d[d.cohort == cohort]
        x = np.array([order.index(r) for r in g.region]) + dx + rng.uniform(-0.1, 0.1, len(g))
        ax.scatter(x, np.clip(g.ratio, ZERO, None), s=4 if mk == "o" else 6, marker=mk, c=c, alpha=0.6, linewidths=0,
                   rasterized=True, zorder=2)
        for s, lab, off, ha in (("HG03511", "HG03511 (one X, no Y)", 6, "left"), ("NA10854", "NA10854", 6, "left"),
                                ("HGDP01219", "HGDP01219", 6, "left"), ("HGDP01056", "HGDP01056", -6, "right"),
                                ("HGDP01273", "HGDP01273 (one X, one Y)", -6, "right")):
            i = np.flatnonzero(g["sample"].values == s)
            if len(i):
                ax.annotate(lab, (x[i[0]], max(g.ratio.values[i[0]], ZERO)), xytext=(off, -1 if s != "NA10854" else -6),
                            textcoords="offset points", ha=ha, va="center", fontsize=8)
    ax.axhline(st.THRESHOLD, color=st.INK, lw=0.9, ls="--", zorder=1)
    ax.axhline(st.PEDDY_CUTOFF, color=st.MUTED, lw=0.9, ls=":", zorder=1)
    ax.text(-0.48, st.THRESHOLD * 1.1, "0.113", va="bottom", fontweight="bold")
    ax.text(-0.48, st.PEDDY_CUTOFF * 0.9, "0.6 (peddy)", va="top", color=st.INK2)
    names = {"OCE": "Oceania", "AFR": "Africa", "EAS": "East\nAsia", "AMR": "Americas", "EUR": "Europe",
             "MID": "Middle\nEast", "CSA": "Central and\nSouth Asia"}
    ax.set_xticks(range(len(order)), [names[r] for r in order])
    ax.set_xlim(-0.5, len(order) - 0.4)
    ax.set_yticks(*LOG_TICKS)
    ax.set_yticks([], minor=True)
    ax.set_ylim(ZERO / 1.6, 14)
    ax.set_ylabel("het / hom-alt")
    clean(ax)
    cohort_legend(ax, loc="lower left", bbox_to_anchor=(0, 1), ncol=2)
    st.save(fig, "figS1_ancestry")


def single_f(ax):
    y = labels("hgdp-single")
    ax.axhspan(0.2, 0.8, color="#eeeeee", lw=0, zorder=0)
    for k, m in enumerate(("plink", "plink-ext")):
        d = pd.concat(read_sexcheck(p) for p in tool_output("hgdp-single", m))
        strips(ax, [(k + dx, d[d.IID.map(y) == sex].F.values, sex - 1) for sex, dx in ((1, -0.18), (2, 0.18))],
               width=0.1, s=5)
    ax.text(-0.47, 0.5, "undetermined", va="center", color=st.INK2)
    ax.set_xticks([0, 1], ["frequencies\nfrom the file", "external 1KGP\nfrequencies"])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(-1.12, 1.12)
    ax.set_yticks([-1, -0.5, 0, 0.5, 1])
    ax.set_ylabel("F (PLINK)")
    ax.tick_params(axis="x", length=0)
    h = [plt.Line2D([], [], ls="none", marker="o", ms=4, color=c, label=t)
         for c, t in ((st.MALE, "male"), (st.FEMALE, "female"))]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(0, 1), ncol=2, handletextpad=0.1)


def peddy_sites(ax):
    lo = 0.1
    for ds, mk, c in (("kgp", "o", st.FEMALE), ("hgdp", "^", st.FEMALE_DARK)):
        y = labels(ds)
        first, every = (pd.read_csv(tool_output(ds, m)[0], sep="\t").set_index("sample").het_ratio
                        for m in ("peddy", "peddy-all"))
        d = pd.DataFrame(dict(first=first, every=every))
        d = d[d.index.map(y) == 2]
        d = d[d.every > 0.05]  # the two females whose X calls are those of a single X (Table S4)
        ax.scatter(d.every, np.clip(d["first"], ZERO, None), s=5, marker=mk, c=c, alpha=0.6, linewidths=0, rasterized=True)
    ax.set_xscale("log")
    ax.set_yscale("log")
    for f in (ax.axhline, ax.axvline):
        f(st.PEDDY_CUTOFF, color=st.MUTED, lw=0.9, ls=":")
    ax.plot((lo, 15), (lo, 15), color="#cccccc", lw=0.8, zorder=0)
    ax.set_xlim(lo, 15)
    ax.set_ylim(ZERO / 1.6, 14)
    ax.set_yticks(*LOG_TICKS)
    ax.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    for a in (ax.xaxis, ax.yaxis):
        a.set_minor_locator(plt.NullLocator())
    ax.set_xlabel("het / hom-alt, every site")
    ax.set_ylabel("het / hom-alt, first 10,000 sites")
    cohort_legend(ax, loc="lower left", bbox_to_anchor=(0, 1), ncol=2)


def simulated_simplex():
    X, y, v = simulated()
    fig, ax = plt.subplots(figsize=(st.DOUBLE * 0.8, st.DOUBLE * 0.46))
    st.simplex(ax)
    for view, mk, s in (("joint", "o", 4), ("single", "*", 9)):
        for sex in (1, 0):
            idx = np.flatnonzero((v == view) & (y == sex))
            idx = rng.choice(idx, min(2500, len(idx)), replace=False)
            ax.scatter(*ru.simplex_to_reuleaux(X[idx]).T, marker=mk, s=s, c=st.SEX[sex], alpha=0.6, linewidths=0,
                       zorder=2.5, rasterized=True)
    h = [plt.Line2D([], [], ls="none", marker="o", ms=4.5, color=st.MALE, label="male"),
         plt.Line2D([], [], ls="none", marker="o", ms=4.5, color=st.FEMALE, label="female"),
         plt.Line2D([], [], ls="none", marker="o", ms=4.5, color=st.MUTED, label="joint view (15 MAF thresholds)"),
         plt.Line2D([], [], ls="none", marker="*", ms=6.5, color=st.MUTED, label="single-sample view")]
    ax.legend(handles=h, loc="center left", bbox_to_anchor=(0.66, 0.55), handletextpad=0.2, labelspacing=0.6)
    ax.set_xlim(-0.2, 1.95)
    ax.set_ylim(-0.17, 0.95)
    st.save(fig, "figS3_simulated")


def robustness():
    B = json.loads((st.WORK / "results/benchmark.json").read_text())
    methods = [("zigo", "Zigo"), ("bcftools", "BCFtools"), ("plink", "PLINK"), ("hail", "Hail"), ("peddy", "peddy")]
    # Zigo and BCFtools (and PLINK and Hail) coincide: the second of each pair is drawn dashed on top
    under, over = dict(lw=2.4, ms=5, zorder=3), dict(lw=1.0, ls=(0, (3, 2)), ms=3, zorder=4)
    style = dict(zigo=under, plink=under, bcftools=over, hail=over, peddy=dict(lw=1.3, ms=4, zorder=3))
    fig, axes = plt.subplots(1, 2, figsize=(st.DOUBLE, st.DOUBLE * 0.36), sharey=True, gridspec_kw=dict(wspace=0.08))
    for ax, sets, x, lab in ((axes[0], ["kgp"] + [f"kgp-random-{k}" for k in range(1, 10)], N_VAR, "variants in the file"),
                             (axes[1], [f"kgp-af-{k}" for k in range(1, 6)], MIN_MAF, "minimum MAF")):
        for m, name in methods:
            color, mk = st.TOOLS[name]
            r = [B[f"{d}/{m}"] for d in sets]
            ax.plot(x, [q["err"] + q["indet"] for q in r], color=color, marker=mk, label=name, mec="white", mew=0.3,
                    **style[m])
        ax.set_yscale("log")
        ax.set_yticks([1, 3, 10, 30, 100, 300], ["1", "3", "10", "30", "100", "300"])
        ax.set_yticks([], minor=True)
        ax.set_ylim(0.6, 500)
        ax.set_xlabel(lab)
        ax.grid(axis="y", color=st.GRID, lw=0.5)
    axes[0].set_xscale("log")
    axes[0].invert_xaxis()
    axes[0].set_xticks([2e5, 5e4, 1e4, 2e3, 5e2], ["200,000", "50,000", "10,000", "2,000", "500"])
    axes[0].set_xticks([], minor=True)
    axes[0].set_ylabel("misclassified + undetermined")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.95),
               columnspacing=1.6)
    st.panel(axes[0], "A", x=-0.05)
    st.panel(axes[1], "B", x=0.0)
    st.save(fig, "figS4_robustness")


def main():
    st.setup()
    ancestry()
    fig, axes = plt.subplots(1, 2, figsize=(st.DOUBLE, st.DOUBLE * 0.42), gridspec_kw=dict(wspace=0.3))
    single_f(axes[0])
    peddy_sites(axes[1])
    for ax, letter in zip(axes, "AB"):
        st.panel(ax, letter, x=-0.12)
    st.save(fig, "figS2_single_peddy")
    simulated_simplex()
    robustness()


if __name__ == "__main__":
    main()
