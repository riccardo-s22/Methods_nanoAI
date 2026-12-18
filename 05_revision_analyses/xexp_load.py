"""
Harmonized loader for the three independent blast exposures.

All three experiments share the SAME 512-point emission axis (852.629-1675.87 nm,
verified max|delta| = 0.005 nm) and all contain the five excitations
570/640/670/750/780 nm, so spectra are comparable channel-by-channel.

Datasets returned (sham vs blast only; mixes, neg controls and drug arms excluded):
  exp1_2h   16 sham (plate cols 2-5) vs 16 blast (cols 6-9)   BLOCKED layout
  exp1_24h  same wells, 24 h read
  exp2_2h   32 sham (even cols 2-8) vs 32 blast (odd cols 3-9) INTERLEAVED layout
  exp2_24h  same wells, 24 h read
  exp3_3H   32 sham (SHAM plate cols1-4) vs 32 blast (TBI plate cols5-8)  SPLIT-PLATE
  exp3_6H   same wells, 6 h read

Feature vector per well == exp2 pipeline: L1 shape-normalize each excitation
separately, then concatenate -> 2560 channels.
"""
import os, re, glob
import numpy as np

import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
EXP1, EXP2, EXP3 = str(rev_paths.EXP1), str(rev_paths.EXP2), str(rev_paths.EXP3)
EXC = [570, 640, 670, 750, 780]
NEM = 512

# ---------------------------------------------------------------- exp1
# exp1 column order: col0 = 570 nm (acquired first), cols 1..70 = 505,510,...,850.
# Index of excitation e (505<=e<=850) is e//5 - 100; 570 resolves to col 0.
def _exp1_cols():
    out = []
    for e in EXC:
        out.append(0 if e == 570 else e // 5 - 100)
    return out

_E1COLS = _exp1_cols()

def _exp1_grid_txt(fp):
    """exp1 24h .txt comes in two shapes:
       (512,71) = 71 data cols in TI order;
       (512,73) = [emission axis, TI-as-column, 71 data cols].
       Data therefore starts at offset ncols-71 in both."""
    t = np.loadtxt(fp)
    assert t.shape[0] == 512 and t.shape[1] in (71, 73), (fp, t.shape)
    off = t.shape[1] - 71
    if off == 2:                              # verify the label column matches TI order
        assert abs(t[0, 1] - 570) < 1e-6 and abs(t[1, 1] - 505) < 1e-6, (fp, t[:2, 1])
    return t[:, [off + c for c in _E1COLS]]   # (512, 5)

def _exp1_grid_xlsx(fp):
    from openpyxl import load_workbook
    wb = load_workbook(fp, data_only=True, read_only=True)
    rs = list(wb.active.iter_rows(values_only=True)); wb.close()
    lab = []
    for h in rs[0]:
        m = re.search(r"(\d+\.?\d*)", str(h)) if h not in (None, "") else None
        lab.append(float(m.group(1)) if m else np.nan)
    d = np.array([[float(c) if isinstance(c, (int, float)) else 0.0 for c in r]
                  for r in rs[1:]], float)
    assert d.shape[0] == 512, (fp, d.shape)
    l2c = {}
    for j, e in enumerate(lab):
        if not (e is None or np.isnan(e)):
            l2c.setdefault(int(round(e)), j)
    return np.column_stack([d[:, l2c[e]] for e in EXC])

def _exp1_grid_mx(well):
    mx = np.loadtxt(os.path.join(EXP1, "tbi", f"{well}__570_MX.txt"))
    ti = np.loadtxt(os.path.join(EXP1, "tbi", f"{well}__570_TI.txt"))
    l2c = {}
    for j, e in enumerate(ti):
        l2c.setdefault(int(round(float(e))), j)
    return np.column_stack([mx[:, l2c[e]] for e in EXC])

def _col_of(w):
    return int(re.match(r"[A-H](\d+)", w).group(1))

def load_exp1(tp):
    """tp in {'2h','24h'} -> cube (n,512,5), wells, y (1=blast)."""
    if tp == "24h":
        d = os.path.join(EXP1, "tbi_24")
        wells = sorted(os.path.basename(f).replace("__570.txt", "")
                       for f in glob.glob(os.path.join(d, "*__570.txt")))
        get = lambda w: _exp1_grid_txt(os.path.join(d, f"{w}__570.txt"))
    elif tp == "2h":
        d = os.path.join(EXP1, "tbi")
        xw = sorted(os.path.basename(f).replace("__570.opj.xlsx", "")
                    for f in glob.glob(os.path.join(d, "*__570.opj.xlsx")))
        wells = sorted(set(xw + ["E1", "E2"]), key=lambda w: (w[0], _col_of(w)))
        get = lambda w: (_exp1_grid_mx(w) if w in ("E1", "E2")
                         else _exp1_grid_xlsx(os.path.join(d, f"{w}__570.opj.xlsx")))
    else:
        raise ValueError(tp)
    keep = [w for w in wells if 2 <= _col_of(w) <= 9]
    keep.sort(key=lambda w: (_col_of(w), w))
    cube = np.stack([get(w) for w in keep])                    # (n,512,5)
    y = np.array([1 if _col_of(w) >= 6 else 0 for w in keep])
    return cube, np.array(keep), y

# ---------------------------------------------------------------- exp2
def load_exp2(tp):
    d = os.path.join(EXP2, tp)
    files = {int(f.split("__")[-1].split(".")[0]): f
             for f in glob.glob(os.path.join(d, "*.txt"))}
    cube = np.zeros((96, NEM, len(EXC)))
    for k, ex in enumerate(EXC):
        t = np.loadtxt(files[ex], delimiter="\t")
        cube[:, :, k] = t[:, 1:].T
    wells, y, idx = [], [], []
    for i in range(96):
        c = i % 12 + 1
        if c in (2, 4, 6, 8):
            g = 0
        elif c in (3, 5, 7, 9):
            g = 1
        else:
            continue
        idx.append(i); y.append(g); wells.append("ABCDEFGH"[i // 12] + str(c))
    return cube[idx], np.array(wells), np.array(y)

# ---------------------------------------------------------------- exp3
def _exp3_plate(plate, tp):
    out = {}
    for f in glob.glob(os.path.join(EXP3, "*.txt")):
        b = os.path.basename(f)
        if "__" not in b or not b.upper().startswith(plate) or tp not in b:
            continue
        out[int(b.split("__")[-1].split(".")[0])] = f
    assert set(out) == set(EXC), (plate, tp, sorted(out))
    cube = np.zeros((96, NEM, len(EXC)))
    for k, ex in enumerate(EXC):
        t = np.loadtxt(out[ex], delimiter="\t")
        cube[:, :, k] = t[:, 2:].T          # col0 axis, col1 ramp marker
    return cube

def load_exp3(tp):
    """sham = SHAM plate cols1-4 ; blast = TBI plate cols5-8."""
    sh = _exp3_plate("SHAM", tp); tb = _exp3_plate("TBI", tp)
    si = [r * 12 + c for r in range(8) for c in range(0, 4)]
    ti = [r * 12 + c for r in range(8) for c in range(4, 8)]
    cube = np.concatenate([sh[si], tb[ti]])
    wells = np.array(["S:" + "ABCDEFGH"[i // 12] + str(i % 12 + 1) for i in si] +
                     ["T:" + "ABCDEFGH"[i // 12] + str(i % 12 + 1) for i in ti])
    y = np.array([0] * len(si) + [1] * len(ti))
    return cube, wells, y

# ---------------------------------------------------------------- features
def shape_features(cube):
    """L1-normalize each excitation per well, flatten -> (n, 2560)."""
    S = cube.astype(float).copy()
    for k in range(S.shape[2]):
        s = S[:, :, k].sum(1, keepdims=True)
        S[:, :, k] /= s
    return S.reshape(len(S), -1)

DATASETS = ["exp1_2h", "exp1_24h", "exp2_2h", "exp2_24h", "exp3_3H", "exp3_6H"]

def load(name):
    exp, tp = name.split("_")
    cube, wells, y = {"exp1": load_exp1, "exp2": load_exp2, "exp3": load_exp3}[exp](tp)
    return shape_features(cube), y, wells, cube
