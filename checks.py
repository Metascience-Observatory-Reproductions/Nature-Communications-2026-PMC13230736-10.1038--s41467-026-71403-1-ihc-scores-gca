"""Consistency checks that need no generator beyond replay.py's own R-stream code (run: python checks.py).

1. Rounding margins of the recipe in replay.py.
2. The region of (intercept, slope on GCA, sd on z) that reproduces every printed score (linear programming).
3. Specificity: the same exact-fit test at every other stream offset.
4. What the draws or GCA alone reproduce.
5. Range of the scores and of the unrounded generated values.
6. Correlations (the paper's Fig. S10 A-C relate GCA, DHHC9 and SOX14).
7. The GCA row: sorted, ties, and whether it is itself a block of the stream.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import pearsonr, spearmanr

import replay

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "PMC13230736-ihc-scores-gca.csv", encoding="utf-8")))
N = len(rows)
gca = np.array([float(r["GCA"]) for r in rows])
Y = {c: np.array([float(r[c]) for r in rows]) for c in ("SOX14(IHC)", "DHHC9(IHC)")}
z = replay.r_rnorm(replay.SEED, 5900)
OFF = {c: off for c, off, *_ in replay.BLOCKS}
PAR = {c: (a, b, k) for c, _, a, b, k in replay.BLOCKS}


def lp_margin(y, zz):
    """Largest t such that y - 0.5 + t <= a + b*GCA + c*z <= y + 0.5 - t is solvable; t > 0 means exact fit."""
    X = np.c_[np.ones(N), gca, zz]
    A = np.r_[np.c_[X, np.ones(N)], np.c_[-X, np.ones(N)]]
    bb = np.r_[y + 0.5, -(y - 0.5)]
    r = linprog([0, 0, 0, -1], A_ub=A, b_ub=bb, bounds=[(None, None)] * 4, method="highs")
    return r.x[3] if r.status == 0 else -np.inf


print("1. Rounding margins of the replay.py recipe")
for c, (a, b, k) in PAR.items():
    g = a + b * gca + k * z[OFF[c]:OFF[c] + N]
    dist = np.abs(np.abs(g - np.floor(g)) - 0.5)       # distance of the unrounded value from a .5 boundary
    print(f"   {c}: smallest distance to a rounding boundary {dist.min():.4f}; "
          f"largest |published - generated| {np.abs(Y[c] - g).max():.4f} (must stay below 0.5)")

print("\n2. Region of (intercept a, slope b on GCA, sd c on z) that reproduces all 308 printed scores")
for c in Y:
    zz = z[OFF[c]:OFF[c] + N]
    X = np.c_[np.ones(N), gca, zz]
    A = np.r_[X, -X]
    bb = np.r_[Y[c] + 0.5, -(Y[c] - 0.5)]
    parts = []
    for j, nm in enumerate("abc"):
        e = np.eye(3)[j]
        lo = linprog(e, A_ub=A, b_ub=bb, bounds=[(None, None)] * 3, method="highs").fun
        hi = -linprog(-e, A_ub=A, b_ub=bb, bounds=[(None, None)] * 3, method="highs").fun
        parts.append(f"{nm} in [{lo:.5f}, {hi:.5f}]")
    print(f"   {c}: " + "; ".join(parts) + f"; largest margin {lp_margin(Y[c], zz):.4f}")

print("\n3. Specificity: exact-fit test at every stream offset (positions 0-5591), same three-parameter family")
for c in Y:
    hits = [k for k in range(0, 5900 - N + 1) if lp_margin(Y[c], z[k:k + N]) > 0]
    print(f"   {c}: {len(hits)} of {5900 - N + 1} offsets give an exact fit: {hits}")

print("\n4. What the draws or GCA alone reproduce")
for c in Y:
    zz = z[OFF[c]:OFF[c] + N]
    for label, X in (("z only", np.c_[np.ones(N), zz]), ("GCA only", np.c_[np.ones(N), gca])):
        coef = np.linalg.lstsq(X, Y[c], rcond=None)[0]
        n_ok = int((np.rint(X @ coef) == Y[c]).sum())
        print(f"   {c}, least-squares {label}: {n_ok} of {N} scores reproduced after rounding")

print("\n5. Ranges")
for c in Y:
    a, b, k = PAR[c]
    g = a + b * gca + k * z[OFF[c]:OFF[c] + N]
    print(f"   {c}: printed scores {int(Y[c].min())}-{int(Y[c].max())}; unrounded generated {g.min():.3f} to {g.max():.3f}; "
          f"{int((Y[c] == Y[c].max()).sum())} scores at {int(Y[c].max())}, {int((Y[c] == Y[c].min()).sum())} at {int(Y[c].min())}")

print("\n6. Correlations over the 308 patients (Pearson r / Spearman rho)")
for u, v in (("GCA", "SOX14(IHC)"), ("GCA", "DHHC9(IHC)"), ("DHHC9(IHC)", "SOX14(IHC)")):
    x = gca if u == "GCA" else Y[u]
    y = gca if v == "GCA" else Y[v]
    print(f"   {u} vs {v}: r = {pearsonr(x, y)[0]:.3f}, rho = {spearmanr(x, y)[0]:.3f}")
X1 = np.c_[np.ones(N), gca]
res = {c: Y[c] - X1 @ np.linalg.lstsq(X1, Y[c], rcond=None)[0] for c in Y}
print(f"   DHHC9(IHC) vs SOX14(IHC) after removing the linear effect of GCA from both: r = "
      f"{pearsonr(res['DHHC9(IHC)'], res['SOX14(IHC)'])[0]:.3f}; "
      f"the two draw blocks themselves correlate at r = {pearsonr(z[5236:5236 + N], z[5544:5544 + N])[0]:.3f}")

print("\n7. The GCA row")
print(f"   sorted in descending order: {bool(np.all(np.diff(gca) <= 0))}; range {gca.min()}-{gca.max()}; "
      f"{N - len(set(gca))} repeated values; all printed to one decimal: "
      f"{bool(np.all(np.abs(gca * 10 - np.rint(gca * 10)) < 1e-6))}")
best = max((abs(np.corrcoef(np.sort(z[k:k + N])[::-1], gca)[0, 1]), k) for k in range(0, 5900 - N + 1))
print(f"   best correlation of GCA with any sorted block of 308 consecutive normal draws: {best[0]:.3f} at offset {best[1]} "
      "(not an exact affine match; GCA is not claimed to come from this stream)")
print(f"   stream offsets 5236 and 5544 are 17 * 308 and 18 * 308: {5236 == 17 * N and 5544 == 18 * N}")
