# Reproducing data in "Inhibition of circulating glycocholic acid-regulated signaling potentiates immune checkpoint therapy in colorectal cancer" with a random number generator

**Summary**

- **All 616 values of two rows of the Source Data file are reproduced exactly**: the `SOX14(IHC)` and `DHHC9(IHC)` scores of 308 colorectal-cancer patients (block "S10", `Sheet1`), each as `round(a + b × GCA + c × z)`, where `GCA` is the sheet's own serum-GCA row and `z` are consecutive draws of R's `set.seed(123); rnorm()`.
- The two rows take adjacent stretches of the stream, positions 5236–5543 and 5544–5851 (17 × 308 and 18 × 308 draws from the start).
- The paper presents these as patient-level staining scores of a clinical cohort ("Cohort III", 308 patients) and says that serum GCA "was associated with the expression of DHHC9 or SOX14". It does not say they were simulated.
- The fit is specific: of 5,593 possible stream offsets, only 5236 (SOX14) and 5544 (DHHC9) give an exact fit (`checks.py`, item 3). The three numbers of each row are fitted, so they are not claimed to be the authors' numbers.

## Paper

Zhao S., Zhang J., Mi Y., Quan B., Hu Z., Zhong X., Xu Y., Cai S., Li X., Wei P., Chen W., Zhu Y., Tang J., Li D. "Inhibition of circulating glycocholic acid-regulated signaling potentiates immune checkpoint therapy in colorectal cancer." *Nature Communications* 2026; 17: 4893. [doi:10.1038/s41467-026-71403-1](https://doi.org/10.1038/s41467-026-71403-1) · [Europe PMC](https://europepmc.org/article/PMC/PMC13230736).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`PMC13230736-ihc-scores-gca.csv` is rows 1501–1503 of `Sheet1` in `41467_2026_71403_MOESM6_ESM.xlsx` (the Source Data file; block heading "S10"), transcribed as stored with `transcribe.py`: one line per patient (columns B to KW), with the three rows `GCA`, `SOX14(IHC)` and `DHHC9(IHC)`. The `GCA` row is sorted in descending order (278.3 to 52.1); the scores are integers from 1 to 12.

What the paper says about them:
- Methods, *Patient biopsies*: "A cohort of 308 patients (Cohort III) with colorectal cancer (CRC) was enrolled between January 2008 and September 2009 at Fudan University Shanghai Cancer Center."
- Results: "We further confirmed our results that the serum level of GCA was associated with the expression of DHHC9 or SOX14 in tumors of CRC patients in another cohort (Fig. S10A, B). Additionally, DHHC9 staining was correlated with SOX14 staining in these CRC tumors (Fig. S10C)."
- Data availability: "All data are available either in the main text or in the Supplementary Information upon request. Source data are provided with this paper."
- The article text contains no description of how Cohort III tissue was stained or scored. The Supplementary Information file that holds Fig. S10 was not available for this reproduction (see Open checks).
- The only sentence about randomness concerns animals: "The mice were randomly assigned into experimental groups." No sentence calls any values simulated, random, synthetic or illustrative.

## Finding

A complete R program consistent with the numbers (it prints the 308 generated scores of each row):

```r
# serum GCA of the 308 patients, as printed in the Source Data (row 'GCA', columns B to KW)
GCA <- c(
  278.3, 277.1, 277.1, 276.8, 275.8, 274.2, 273.5, 273.4, 272.8, 272.7, 272.6, 270.8, 270.1, 269.7,
  269.6, 269.2, 268.3, 268.3, 267.7, 267.6, 266.9, 266.7, 266.4, 266, 265.8, 265.8, 265.5, 264.9,
  264.4, 264.1, 263.8, 263.1, 262.6, 261.8, 261.5, 261.3, 260.1, 258.7, 257.3, 256.7, 256.6, 255.9,
  255.2, 254.4, 253.6, 253.6, 252.7, 251.5, 251.3, 250.4, 249.9, 249.3, 248.3, 247.7, 246.4, 245,
  244.1, 243.6, 242.5, 241.9, 241.2, 239.9, 238.7, 237.8, 237, 235.5, 234.7, 233.3, 231.8, 230.4,
  229.6, 228.3, 227.9, 227.5, 226.1, 224.9, 224.7, 224.3, 223, 221.6, 220.8, 219.3, 218.7, 217.1,
  216.6, 215.4, 213.8, 213.1, 212.5, 210.9, 209.6, 208.3, 207.7, 206.4, 204.8, 203.5, 202.6, 201.2,
  200.7, 200.2, 199.1, 198.6, 198.5, 197.9, 196.5, 195.3, 193.6, 191.1, 189.7, 188.2, 186.6, 185.4,
  184.9, 183.2, 179, 176.9, 174.4, 172.5, 171.1, 169.9, 168.4, 168, 166.8, 165.7, 164.2, 163.6,
  162.4, 161.8, 160.6, 159.3, 157.5, 156.2, 154.7, 153.9, 145.8, 141.6, 138.5, 135.1, 132.7, 129.5,
  125.7, 122.5, 119.8, 116.7, 112.4, 109.3, 107.8, 103.4, 101.5, 100.3, 99.9, 98.6, 97.5, 96.8,
  96.5, 95.2, 94.6, 94.3, 93.6, 93.3, 92.8, 92.5, 92, 91.6, 91.2, 90.9, 90.5, 90.1,
  89.6, 89.3, 89, 88.7, 88.4, 88, 87.7, 87.6, 87.2, 86.7, 86.3, 86.1, 86, 85.9,
  85.7, 84.8, 84.5, 84.2, 83.7, 83.3, 82.8, 82.3, 81.9, 81.6, 81.5, 81, 80.6, 80.3,
  79.6, 79.2, 78.7, 78.2, 77.6, 77.2, 76.8, 76.5, 75.6, 75.4, 74.7, 74.3, 73.9, 73.4,
  72.6, 72.2, 71.8, 71.5, 70.8, 70.7, 69.9, 69.4, 69, 68.7, 68.7, 68, 67.7, 67.5,
  66.9, 66.6, 65.9, 65.3, 64.6, 64.1, 63.7, 63.7, 63.5, 63.5, 63.4, 63.3, 63.2, 63.2,
  63.2, 63.1, 63.1, 63.1, 63, 63, 63, 63, 62.9, 62.8, 62.8, 62.6, 62.6, 62.6,
  62.5, 62.5, 62.5, 62.3, 62.3, 62.3, 62.3, 62.3, 62.2, 62.2, 62.1, 62.1, 62.1, 62,
  62, 61.9, 61.9, 61.8, 61.8, 61.7, 61.6, 61.6, 61.5, 61.4, 61.4, 61.4, 61.4, 61.4,
  61.3, 61.2, 61.2, 61.1, 61.1, 61, 60.8, 60.8, 60.6, 60.5, 60.2, 60.2, 60.1, 60,
  59.8, 59.2, 59.1, 59, 58.7, 58.6, 58.3, 57.6, 57.3, 56.9, 56.5, 55.6, 54.3, 52.1
)

set.seed(123)
junk <- rnorm(5236)                 # positions 0-5235 (17 blocks of 308 draws), not matched to any published row
z1 <- rnorm(308)                    # positions 5236-5543
z2 <- rnorm(308)                    # positions 5544-5851
SOX14 <- round(3.3415 + GCA / 60 + 5 / 3 * z1)
DHHC9 <- round(4.04 + 0.014 * GCA + 1.53 * z2)
print(SOX14)                        # row 'SOX14(IHC)', columns B to KW
print(DHHC9)                        # row 'DHHC9(IHC)', columns B to KW
```

- Each row is a linear function of the patient's GCA value plus a normal draw, rounded to an integer. The normal draws are in patient order (column B first).
- Each of the two rows needs its own 308 consecutive draws. A draw-only or GCA-only map does not do it: the best least-squares map reproduces 32 and 49 scores (draws only) or 82 and 80 scores (GCA only) of 308 (`checks.py`, item 4).
- The intercept, slope and sd are one choice (the roundest) from a small region that reproduces every score: for SOX14, a 3.339–3.346, b 0.01663–0.01669, c 1.665–1.670; for DHHC9, a 4.03–4.07, b 0.0136–0.0141, c 1.52–1.54 (`checks.py`, item 2). The SOX14 recipe has little slack: its smallest distance to a rounding boundary is 0.0006 (item 1).
- The unrounded generated values span 0.987–12.014 (SOX14) and 0.999–12.002 (DHHC9), almost exactly the printed range 1–12 (item 5). We did not determine whether the authors' program rescaled to that range.
- The paper does not say these values were simulated.

**Replay**: `python replay.py` writes `compare.csv` and ends with

```
616 of 616 scores reproduced (SOX14(IHC) and DHHC9(IHC), 308 patients each).
```

`Rscript replay.R` ends with `616 of 616 scores reproduced in R.`

## Published vs generated values

"Generated" is the unrounded `a + b × GCA + c × z`; the printed score is its nearest integer. All 308 patients per row are in `compare.csv`.

<table>
<tr><th rowspan="2">patient</th><th rowspan="2">sheet column</th><th rowspan="2">GCA (input)</th><th colspan="2">SOX14(IHC)</th><th colspan="2">DHHC9(IHC)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>B</td><td>278.3</td><td>7</td><td>6.847</td><td>9</td><td>9.011</td></tr>
<tr><td>2</td><td>C</td><td>277.1</td><td>9</td><td>8.650</td><td>9</td><td>8.885</td></tr>
<tr><td>3</td><td>D</td><td>277.1</td><td>9</td><td>8.571</td><td>8</td><td>8.490</td></tr>
<tr><td>4</td><td>E</td><td>276.8</td><td>8</td><td>7.540</td><td>7</td><td>7.370</td></tr>
<tr><td>5</td><td>F</td><td>275.8</td><td>7</td><td>6.711</td><td>8</td><td>7.824</td></tr>
<tr><td>6</td><td>G</td><td>274.2</td><td>8</td><td>8.235</td><td>9</td><td>9.223</td></tr>
<tr><td colspan="7">… patients 7–305: see <code>compare.csv</code> …</td></tr>
<tr><td>306</td><td>KU</td><td>55.6</td><td>6</td><td>5.955</td><td>6</td><td>5.607</td></tr>
<tr><td>307</td><td>KV</td><td>54.3</td><td>5</td><td>5.130</td><td>6</td><td>6.008</td></tr>
<tr><td>308</td><td>KW</td><td>52.1</td><td>3</td><td>3.284</td><td>1</td><td>1.478</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Rounding margins.** The largest |published − generated| is 0.4994 (SOX14) and 0.4966 (DHHC9), so every score is the nearest integer, but the SOX14 recipe sits close to a boundary (0.0006).
2. **Region of exact fits.** Linear programming over (a, b, c) finds exact reproduction of all 308 scores for both rows, with a largest margin of 0.0013 (SOX14) and 0.0078 (DHHC9).
3. **Specificity.** The same exact-fit test at all 5,593 offsets of the seed-123 stream succeeds only at 5236 (SOX14) and 5544 (DHHC9).
4. **Each ingredient is needed.** Draws alone reproduce 32 and 49 of 308 scores, GCA alone 82 and 80.
5. **Range.** Scores 1–12 in both rows; unrounded generated values 0.987–12.014 and 0.999–12.002; SOX14 has 4 scores at 1 and 2 at 12, DHHC9 3 at 1 and 1 at 12.
6. **Correlations** (the paper's Fig. S10 relates the same three variables): GCA vs SOX14 r = 0.628, GCA vs DHHC9 r = 0.571, DHHC9 vs SOX14 r = 0.449. After removing the linear effect of GCA from both scores, the DHHC9–SOX14 correlation is 0.142, and the two draw blocks themselves correlate at 0.156: in the recipe the two rows share only the GCA term and independent draws.
7. **The GCA row** is sorted in descending order and has 38 repeated values, all printed to one decimal. No block of 308 normal draws matches it (best correlation of a sorted block with GCA 0.931, not an affine match), so it is treated as an input.

## Not explained

- The exact program and parameters of the authors. The region in item 2 is not a single point, and the unrounded values' span of 1–12 suggests a scaling or clipping step that was not identified.
- The origin of the `GCA` row. It is not reproduced by this stream. The Methods describe bile-acid measurements for cohorts I and II but do not say how serum GCA was measured for the 308 patients of Cohort III.
- The 5,236 draws before the first block (17 whole blocks of 308) and the draws after 5851: no other row of the workbook matched them in the screen (it tested 919 sequences of the workbook; only these two rows matched).
- Other sheets or blocks of the Source Data file were not shown to come from this stream; the screen reported none.

## Open checks

- Fig. S10 is in the Supplementary Information PDF, which is not in the paper folder. Its caption, and any description of IHC scoring of Cohort III, should be read.
- Whether Cohort III IHC scores appear in an earlier publication or dissertation by the same group (not searched).
- A person should ask whether a legitimate procedure (for example a placeholder or simulation step) could have written these rows.

## Technical notes

- R's `rnorm()` uses inversion: two 32-bit uniform draws make one normal, so positions count normals, not uniforms. `replay.py` re-implements R's seed scrambling, the Mersenne Twister word stream, `unif_rand` and Wichura's AS 241 `qnorm`; NumPy only supplies the raw 32-bit words.
- `replay.R` and `replay.py` give the same scores. Positions are 0-based: position `p` is `rnorm(p + 1)[p + 1]` in R.
- The screen's own report fitted four separate affine maps without GCA (positions 5236–5295, 5403–5543, 5544–5624, 5686–5844; 440 values) and found 363 values reproduced exactly in R with 77 more within one unit of the last printed digit; the model above covers all 616 scores and the positions between those blocks (see `rngdetect_replay_kit/README.md`).

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Related reproductions

- [Nature-Communications-2025-PMC11806061-10.1038--s41467-025-56714-z-wnt11-tma-cohorts](https://github.com/Metascience-Observatory-Reproductions/Nature-Communications-2025-PMC11806061-10.1038--s41467-025-56714-z-wnt11-tma-cohorts): Jiang W., Guan B., Sun H., Mi Y., Cai S., Wan R., Li X., Lian P., Li D., Zhao S. "WNT11 Promotes immune evasion and resistance to Anti-PD-1 therapy in liver metastasis." *Nature Communications* 2025; 16: 1429. Shared authors: Senlin Zhao, Yushuai Mi, Sanjun Cai, Xinxiang Li, Dawei Li (the ORCIDs of Zhao, X. Li and D. Li match in both articles' XML). Both papers present immunohistochemistry values of colorectal-cancer patients from Fudan University Shanghai Cancer Center that equal R `set.seed()` streams, with a different seed (333 there, 123 here).

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2026_71403_MOESM6_ESM.xlsx [Sheet1], row 'DHHC9(IHC)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(5845, 5.138664605227934, 1.4638965352450009)` | 5686–5844 | 129 of 159 |
| F1B2 | 41467_2026_71403_MOESM6_ESM.xlsx [Sheet1], row 'SOX14(IHC)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(5544, 4.546609486255482, 1.6834317587379943)` | 5403–5543 | 113 of 140 |
| F1B3 | 41467_2026_71403_MOESM6_ESM.xlsx [Sheet1], row 'DHHC9(IHC)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(5625, 7.577148512258038, 1.5531468679612301)` | 5544–5624 | 68 of 81 |
| F1B4 | 41467_2026_71403_MOESM6_ESM.xlsx [Sheet1], row 'SOX14(IHC)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(5296, 7.791446166652448, 1.6251337986570493)` | 5236–5295 | 53 of 60 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC13230736-ihc-scores-gca.csv` | the published GCA, SOX14(IHC) and DHHC9(IHC) rows, 308 patients |
| `transcribe.py` | builds the CSV from the Source Data workbook (`sources/`, not committed) |
| `replay.py` | NumPy-only replay of R's `set.seed(123); rnorm()`; writes `compare.csv`; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `compare.csv` | published, generated (exact) and diff for every score |
| `checks.py` | the supporting observations above |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "The authors would like to acknowledge the following funding sources for supporting this work: National Nature Science Foundation of China (81972293, 82473078, DWL); National Nature Science Foundation of China (82003088, SLZ); National Nature Science Foundation of China (82273240, 82573187, PW); Shanghai Rising-Star Program (22QA1401800, SLZ); Program of Shanghai Academic/Technology Research Leader (22XD1420500, DWL); Intramural Research Program of NIH, NIDCR, USA (WJC)."
