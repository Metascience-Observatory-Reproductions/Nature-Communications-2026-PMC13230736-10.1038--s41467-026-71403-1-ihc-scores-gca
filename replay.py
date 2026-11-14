"""Regenerate the SOX14(IHC) and DHHC9(IHC) rows of block 'S10' (Source Data, Sheet1) of PMC13230736
from R's set.seed(123); rnorm(), with NumPy only.

Paper: Zhao S., Zhang J., Mi Y., et al., "Inhibition of circulating glycocholic acid-regulated signaling
potentiates immune checkpoint therapy in colorectal cancer", Nature Communications 17, 4893 (2026).
https://doi.org/10.1038/s41467-026-71403-1
Data: 41467_2026_71403_MOESM6_ESM.xlsx, Sheet1, rows 1501-1503 (GCA, SOX14(IHC), DHHC9(IHC); 308 patients),
transcribed in PMC13230736-ihc-scores-gca.csv.

The stream is R's default generator: set.seed(123), then one long rnorm(). R scrambles the seed, loads the
Mersenne Twister, and turns each normal from two uniforms by inversion (norm.type "Inversion"). This script does
all of that itself (R's RNG.c, norm_rand.c and qnorm.c, algorithm AS 241); NumPy's raw MT19937 only supplies the
32-bit words. z[k] is the k-th rnorm() draw counting from 0 (R's rnorm(n)[k + 1]).

Recipe (patient i = 0..307 in column order; GCA is the published GCA row, used as an input):
  SOX14(IHC)   = round(3.3415 + (1/60) * GCA[i] + (5/3) * z[5236 + i])    stream positions 5236-5543 (17 * 308)
  DHHC9(IHC)   = round(4.04   + 0.014  * GCA[i] + 1.53  * z[5544 + i])    stream positions 5544-5851 (18 * 308)
The two blocks are adjacent. The three numbers of each row are the roundest ones that reproduce all 308 printed
scores; each is one point of a small region (see checks.py), so they are not claimed to be the authors' numbers.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero if any cell differs)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 123
N = 308

# column, first stream position, intercept, slope on GCA, sd on the draw
BLOCKS = [
    ("SOX14(IHC)", 5236, 3.3415, 1 / 60, 5 / 3),
    ("DHHC9(IHC)", 5544, 4.04, 0.014, 1.53),
]


def r_unif(seed, n):
    """R: set.seed(seed); runif(n) as floats (Mersenne Twister, R's own seed scrambling)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                                   # R: initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                                  # R: 625 words, the first one is overwritten
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}   # R: dummy[0] = 624
    raw = bg.random_raw(n).astype(np.float64)
    u = raw * 2.3283064365386963e-10                      # R: MT_genrand() = genrand * 2^-32
    return np.clip(u, 0.5 * 2.328306437080797e-10, 1 - 0.5 * 2.328306437080797e-10)   # R: fixup()


def qnorm(p):
    """R's qnorm(p), lower tail, mean 0, sd 1 (Wichura's AS 241), vectorised."""
    p = np.asarray(p, dtype=np.float64)
    q = p - 0.5
    out = np.empty_like(p)
    c = np.abs(q) <= 0.425
    r = 0.180625 - q[c] * q[c]
    out[c] = q[c] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                         + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    t = ~c
    r = np.where(q[t] < 0, p[t], 1.0 - p[t])
    r = np.sqrt(-np.log(r))
    val = np.empty_like(r)
    m = r <= 5.0
    a = r[m] - 1.6
    val[m] = (((((((a * 7.7454501427834140764e-4 + 0.0227238449892691845833) * a + 0.24178072517745061177) * a
                  + 1.27045825245236838258) * a + 3.64784832476320460504) * a + 5.7694972214606914055) * a
               + 4.6303378461565452959) * a + 1.42343711074968357734) / (
        ((((((a * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * a + 0.0151986665636164571966) * a
            + 0.14810397642748007459) * a + 0.68976733498510000455) * a + 1.6763848301838038494) * a
          + 2.05319162663775882187) * a + 1.0)
    a = r[~m] - 5.0
    val[~m] = (((((((a * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * a + 0.0012426609473880784386) * a
                   + 0.026532189526576123093) * a + 0.29656057182850489123) * a + 1.7848265399172913358) * a
                + 5.4637849111641143699) * a + 6.6579046435011037772) / (
        ((((((a * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * a + 1.8463183175100546818e-5) * a
            + 7.868691311456132591e-4) * a + 0.0148753612908506148525) * a + 0.13692988092273580531) * a
          + 0.59983220655588793769) * a + 1.0)
    val = np.where(q[t] < 0, -val, val)
    out[t] = val
    return out


def r_rnorm(seed, n):
    """R: set.seed(seed); rnorm(n)  (norm.type 'Inversion': two uniforms per normal, BIG = 2^27)."""
    big = 134217728.0
    u = r_unif(seed, 2 * n)
    u1, u2 = u[0::2], u[1::2]
    return qnorm((np.floor(big * u1) + u2) / big)


def main():
    z = r_rnorm(SEED, max(off for _, off, *_ in BLOCKS) + N)
    rows = list(csv.DictReader(open(HERE / "PMC13230736-ihc-scores-gca.csv", encoding="utf-8")))
    assert len(rows) == N
    gca = np.array([float(r["GCA"]) for r in rows])
    out = [{"patient": r["patient"], "cell_column": r["cell_column"], "GCA": r["GCA"]} for r in rows]
    ok = n = 0
    for col, off, a, b, c in BLOCKS:
        gen = a + b * gca + c * z[off:off + N]            # unrounded; the sheet holds round(gen)
        k = 0
        for i, r in enumerate(rows):
            pub = float(r[col])
            g = float(gen[i])
            d = pub - g
            k += pub == float(np.rint(g))
            out[i][col + "_published"] = r[col]
            out[i][col + "_generated"] = repr(g)
            out[i][col + "_diff"] = "0" if d == 0 else f"{d:.2e}"
        print(f"{col}: {k} of {N} scores reproduced (stream positions {off}-{off + N - 1}, "
              f"round({a} + {b:.6g} * GCA + {c:.6g} * z))")
        ok += k
        n += N
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"\n{ok} of {n} scores reproduced (SOX14(IHC) and DHHC9(IHC), 308 patients each).")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
