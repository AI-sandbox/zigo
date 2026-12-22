"""Projection of the genotype proportions (hom-ref, het, hom-alt) onto a Reuleaux triangle."""
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

A = np.array([0.0, 0.0])  # #0 = 1
B = np.array([1.0, 0.0])  # #1 = 1
C = np.array([0.5, np.sqrt(3) / 2])  # #2 = 1
V = np.stack([A, B, C])
O = np.array([0.5, np.sqrt(3) / 6])
SIDE = 1.0



def _truncate_cmap(name, lo, hi, n=100):
    cmap = plt.get_cmap(name)
    return mcolors.LinearSegmentedColormap.from_list(f"{name}_{lo}_{hi}", cmap(np.linspace(lo, hi, n)))


SOFT_COOLWARM = _truncate_cmap("coolwarm", 0.35, 0.65)


def _cross(u, v):
    return u[..., 0] * v[..., 1] - u[..., 1] * v[...,0]


def simplex_to_reuleaux(X):
    """Maps proportions (n, 3) to 2D points inside the Reuleaux triangle, stretching each ray
    from the centroid so that the triangle edges land on the arcs."""
    X = np.atleast_2d(np.asarray(X, dtype=np.float64))
    d = X @ V - O
    norm = np.linalg.norm(d, axis=1)
    out = np.tile(O, (len(X), 1))
    ok = norm > 1e-12
    d = d[ok]

    t_edge = np.full(len(d), np.inf)
    for P, Q in ((A, B), (B, C), (C, A)):
        e = Q - P
        den = _cross(d, e)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = _cross(P - O, e) / den
            s = _cross(P - O, d) / den
        valid = (np.abs(den) > 1e-12) & (t >= 0) & (s >= 0) & (s <= 1)
        t_edge = np.where(valid, np.minimum(t_edge, t), t_edge)

    # O lies inside the three circles, so only the larger root is positive
    t_reul = np.full(len(d), np.inf)
    a = np.einsum("ij,ij->i", d, d)
    for center in (A, B, C):
        oc = O - center
        b = 2 * d @ oc
        c = oc @ oc - SIDE**2
        t_reul = np.minimum(t_reul, (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a))

    out[ok] = O + (t_reul / t_edge)[:, None] * d
    return out


def reuleaux_edges(n=400):
    def arc(center, p1, p2):
        a1 = np.arctan2(*(p1 - center)[::-1])
        a2 = np.arctan2(*(p2 - center)[::-1])
        t = np.linspace(min(a1, a2), max(a1, a2), n)
        return center[0] + SIDE * np.cos(t), center[1] + SIDE * np.sin(t)

    return arc(C, A, B), arc(A, B, C), arc(B, C, A)


def simplex_grid(n_side=200):
    g = np.linspace(0, 1, n_side)
    X0, X1 = np.meshgrid(g, g)
    m = X0 + X1 <= 1 + 1e-12
    x0, x1 = X0[m], X1[m]
    return np.stack([x0, x1, np.clip(1 - x0 - x1, 0, 1)], axis=1)
