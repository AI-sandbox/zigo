"""Fig 3: het/hom-alt of simulated profiles and of the real samples, with the threshold.
Usage: python figures/fig3_sim_vs_real.py
"""
import matplotlib.pyplot as plt
import numpy as np

import style as st
from common import LOG_TICKS, ZERO, load, simulated


def main():
    st.setup()
    X, y, _ = simulated()
    rng = np.random.default_rng(5)
    fig, (top, ax) = plt.subplots(2, 1, figsize=(st.DOUBLE * 0.66, st.DOUBLE * 0.36), sharex=True,
                                  gridspec_kw=dict(height_ratios=[1, 2.1], hspace=0.08))
    bins = np.logspace(np.log10(ZERO), 1.2, 60)
    real = [load(n)[:2] for n in ("kgp", "hgdp", "ukb", "hgdp-single")]
    for sex in (0, 1):
        h, _ = np.histogram(np.clip(st.ratio(X[y == sex]), ZERO * 1.01, None), bins)
        ax.stairs(h / h.max(), bins, fill=True, color=st.SEX[sex], alpha=0.75, lw=0)
        r = np.clip(np.concatenate([st.ratio(Xr[yr == sex]) for Xr, yr in real]), ZERO, None)
        r = r * np.where(r <= ZERO, rng.uniform(0.85, 1.2, len(r)), 1)  # width for the pile at zero
        top.scatter(r, rng.uniform(-1, 1, len(r)), s=2.5, c=st.SEX[sex], alpha=0.45, linewidths=0, rasterized=True)
    for a, lab in ((top, "real\nsamples"), (ax, "simulated\nprofiles")):
        a.axvline(st.THRESHOLD, color=st.INK, lw=0.9, ls="--")
        a.set_yticks([])
        a.spines["left"].set_visible(False)
        a.set_ylabel(lab, rotation=0, ha="right", va="center")
    top.spines["bottom"].set_visible(False)
    top.tick_params(axis="x", which="both", length=0)
    top.set_ylim(-1.3, 1.3)
    ax.set_ylim(0, 1.08)
    ax.set_xscale("log")
    ax.set_xlim(ZERO / 1.35, 16)
    ax.set_xticks(*LOG_TICKS)
    ax.set_xticks([], minor=True)
    ax.set_xlabel("het / hom-alt")
    ax.text(st.THRESHOLD * 1.1, 1.0, "0.113", fontweight="bold", va="top")
    ax.text(0.021, 0.62, "males", color=st.MALE_DARK, fontsize=9, fontweight="bold", ha="right")
    ax.text(0.68, 0.62, "females", color=st.FEMALE_DARK, fontsize=9, fontweight="bold", ha="right")
    st.save(fig, "fig3_sim_vs_real")


if __name__ == "__main__":
    main()
