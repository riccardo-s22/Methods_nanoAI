"""Shared style + data helpers for the reviewer-concerns figures (Figures R1-R3).

Every random seed is pinned (random_state=0 where any estimator is used).
Text is kept editable in the vector outputs: svg.fonttype=none, pdf.fonttype=42.
Colour-blind-safe (Okabe-Ito); nothing is encoded by colour alone - every
timepoint also carries a distinct line style / hatch / marker.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rev_paths
FIGDIR = os.path.join(str(rev_paths.OUT), "figures")
DIRS = {"2h": str(rev_paths.EXP2 / "2h"),
        "24h": str(rev_paths.EXP2 / "24h")}
EXC = [570, 640, 670, 750, 780]

# Okabe-Ito
C2H   = "#E69F00"   # orange   -> 2 h   (always also solid line / '//' hatch / circle)
C24H  = "#0072B2"   # blue     -> 24 h  (always also dashed line / '\\\\' hatch / square)
CGAIN = "#009E73"   # green    -> gain (relative increase) regions
CLOSS = "#CC79A7"   # pink     -> loss band (relative decrease)
CREF  = "#555555"   # reference lines
CMARK = "#000000"

STYLE = {
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "axes.unicode_minus": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "lines.linewidth": 1.4,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
}


def use_style():
    plt.rcParams.update(STYLE)


def panel(ax, letter, dx=-0.085, dy=1.035):
    """Bold lower-case panel label, no figure title (the caption carries that)."""
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", va="bottom", ha="left")


def save(fig, stem):
    os.makedirs(FIGDIR, exist_ok=True)
    out = []
    for ext, kw in (("png", {"dpi": 300}), ("pdf", {}), ("svg", {})):
        p = os.path.join(FIGDIR, "%s.%s" % (stem, ext))
        fig.savefig(p, **kw)
        out.append(p)
    plt.close(fig)
    for p in out:
        print("saved", p)
    return out


# ---------------------------------------------------------------- data helpers
def _loader():
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "01_swcnt_blast_classification"))
    import exp2_load
    return exp2_load


def shape_norm(C):
    """Each well's spectrum at each excitation / its own sum over the 512 channels."""
    S = C.astype(float).copy()
    for k in range(S.shape[2]):
        S[:, :, k] /= S[:, :, k].sum(1, keepdims=True)
    return S


def load_tp(tag):
    """(cube, em, rows, cols, grp) for one timepoint. Well 0 (A1) is the synthetic
    ramp placeholder; it is a negctrl-column well and is excluded everywhere below."""
    L = _loader()
    L.DIR = DIRS[tag]
    cube, em = L.load_all()
    rows, cols, grp = L.labels()
    return cube, em, rows, cols, grp


def diff_spectrum(tag):
    """blast mean - sham mean of shape-normalised spectra, averaged over the five
    excitations. Returns (em, diff_mean_over_exc)."""
    cube, em, rows, cols, grp = load_tp(tag)
    tbi = np.where((grp == "TBI"))[0]
    sham = np.where((grp == "sham"))[0]
    tbi, sham = tbi[tbi != 0], sham[sham != 0]
    ds = shape_norm(cube[tbi]).mean(0) - shape_norm(cube[sham]).mean(0)   # (512,5)
    return em, ds.mean(1)


def gain_structure(em, d, cut=1130.0, min_frac=0.02):
    """How the gain mass of a difference spectrum is arranged about the loss band.

    Reproduces FACTS F14 (scripts/check_lobe_structure.py). Returns
    (frac_blue, frac_red, runs): the fraction of the total gain mass below and
    at-or-above `cut` nm, and the contiguous positive runs carrying more than
    `min_frac` of the gain mass, as (lo_nm, hi_nm, mass_fraction).

    A centre-of-mass ("centroid") summary of the gain is deliberately NOT
    offered here: the gain is multimodal, so its centroid falls where there is
    no gain at all - at 2 h it lands in the bottom of the loss trough. See
    FACTS F14.
    """
    g = np.clip(d, 0.0, None)
    tot = g.sum()
    runs, st, n = [], None, len(g)
    for i in range(n):
        pos = g[i] > 0
        if pos and st is None:
            st = i
        if st is not None and (not pos or i == n - 1):
            e = i if not pos else i + 1
            runs.append((em[st], em[e - 1], g[st:e].sum() / tot))
            st = None
    return (g[em < cut].sum() / tot, g[em >= cut].sum() / tot,
            [r for r in runs if r[2] > min_frac])


def channel_auc(tag):
    """Sham-vs-blast AUC for each of the 512 individual normalised emission channels.
    The shape-normalised spectrum is first averaged over the five excitations, then
    each channel is scored on its own, sign-aligned to the blast direction.
    This reproduces FACTS F5 (logs/exp2_mix_features_*.log)."""
    from sklearn.metrics import roc_auc_score
    cube, em, rows, cols, grp = load_tp(tag)
    F = shape_norm(cube).mean(2)                       # (96 wells, 512 channels)
    sham = np.where(grp == "sham")[0]; sham = sham[sham != 0]
    tbi = np.where(grp == "TBI")[0];   tbi = tbi[tbi != 0]
    y = np.r_[np.zeros(len(sham)), np.ones(len(tbi))]
    auc = np.empty(F.shape[1])
    for j in range(F.shape[1]):
        vs, vt = F[sham, j], F[tbi, j]
        sgn = np.sign(vt.mean() - vs.mean()) or 1.0
        auc[j] = roc_auc_score(y, sgn * np.r_[vs, vt])
    return em, auc
