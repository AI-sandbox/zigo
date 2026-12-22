"""Data loaders shared by the figure and table scripts."""
import numpy as np
import pandas as pd

import style as st

RESULTS = st.WORK / "results"
TIMING = RESULTS / "timing"
DATASETS = ("kgp", "hgdp", "ukb", "hgdp-single")
ZERO = 2e-3  # samples without het calls are drawn here on log axes
LOG_TICKS = ([ZERO, 0.01, 0.1, 1, 10], ["0", "0.01", "0.1", "1", "10"])


def load(name):
    """Proportions (hom-ref, het, hom-alt), sex (0 = male, 1 = female) and sample IDs."""
    d = np.load(st.WORK / f"features/{name}.npz")
    return d["X"], d["y"], d["sample_ids"]


def labels(ds):
    """Recorded sex (1 = male, 2 = female) per sample."""
    return pd.read_csv(st.WORK / f"data/labels/{ds.split('-')[0]}.ped", sep="\t").set_index("Individual ID")["Gender"]


def read_sexcheck(path):
    d = pd.read_csv(path, sep=r"\s+", header=None, skiprows=1).iloc[:, :6]
    d.columns = ["FID", "IID", "PEDSEX", "SNPSEX", "STATUS", "F"]
    return d


def tool_output(ds, method):
    return sorted((RESULTS / ds / method / "parts").glob("*.txt"))


def simulated():
    """Simulated proportions, sex (0 = male) and view (joint or single)."""
    X, y, v = (np.load(st.WORK / "simulation" / f) for f in ("X.npy", "y.npy", "views.npy"))
    return X, y, v


def timing():
    """Median wall time per dataset and tool: 8 threads if supported, 1 for peddy and for single-sample files."""
    rows = []
    for ds in DATASETS:
        for suffix in ("v2", "", "peddy", "hail-session"):
            p = TIMING / (f"{ds}.{suffix}.tsv" if suffix else f"{ds}.tsv")
            if p.exists():
                rows.append(pd.read_csv(p, sep="\t").assign(src=suffix or "v1"))
    out = {}
    for ds, g in pd.concat(rows).groupby("dataset"):
        out[ds] = {}
        for tool, t in g.groupby("tool"):
            if (t.src == "v2").any():
                t = t[t.src == "v2"]
            want = 1 if ds == "hgdp-single" or tool.startswith("peddy") else 8
            t = t[t.threads == want] if (t.threads == want).any() else t
            out[ds][tool] = float(t.wall_s.median())
    return out
