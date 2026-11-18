# Reproducing data in "Effects of the Chinese herbal medicine Hong Huang decoction, on myocardial injury in breast cancer patients who underwent anthracycline-based chemotherapy" with a random number generator

**Summary**

- 648 cells of the supplementary spreadsheet `Data_Sheet_1.xlsx` (45 column windows: SOD, NO, TNF-a, CK-MB, LDH, IL-6, IL-10, GLS) equal `a + b*z`, where `z` is a window of MATLAB's default `randn` stream (`rng('default')`), at the printed precision. 49 are 15-digit unrounded SOD numbers with whole-number `a` and `b`.
- The windows line up: the six TNF-a columns start at stream positions 180, 205, 230, 255, 280, 305; the GLS columns at 921 + 40k (treatment) and 938 + 40k (placebo).
- The article presents these columns as serum and echocardiography measurements of the trial's patients; it does not say they were simulated. The only randomness it names is the allocation sequence.
- The sheet also gives the means and SDs of Tables 3-6 (51 of 60 pairs) and most printed P values (33 of 46). In most columns only some rows match the stream.

## Paper

Cao S, Xue J, Chen L, Hao Y, Lu M, Feng M, Wang H, Zhou J, Yao C. "Effects of the Chinese herbal medicine Hong Huang decoction, on myocardial injury in breast cancer patients who underwent anthracycline-based chemotherapy". *Frontiers in Cardiovascular Medicine* 9 (2022), article 921753. DOI: [10.3389/fcvm.2022.921753](https://doi.org/10.3389/fcvm.2022.921753). Europe PMC: [PMC9353583](https://europepmc.org/article/PMC/PMC9353583).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`Data_Sheet_1.xlsx` is the article's supplementary material (sheets General, EF and GLS, Myocardial enzym, Inflammatory plasma markers, SOD, NO, TNF-A; labels in Chinese). Each marker has 25 patients per group (试验组 = treatment, 对照组 = placebo) at three times (化疗前 = before chemotherapy, then 3 and 6 months). `data_sheet_1_values.csv` transcribes its 1,500 numeric patient cells.

What the article says the values are. Methods, "Measuring diagnostic markers of acute myocardial infarction": "Blood samples (5 ml) were extracted 1 day before undergoing chemotherapy and again at 3 and 6 months after initiation of chemotherapy." Methods, "Detection of the levels of inflammatory cytokines": "Serum levels of nitric oxide (NO) and SOD were measured at 550 nm using the Shimadzu-UV-160 spectrophotometer"; TNF-α, IL-6 and IL-10 "in the sera were evaluated by enzyme-linked immunosorbent assay". Methods, "Secondary outcome measures": "GLS was measured with the above STE using the GE Vivid E9 system." Data availability: "The data presented in the study are deposited in the Resman IPD, accession number ChiCTR1900022394." The only randomness mentioned (Methods, "Randomization"): "The random sequence was generated using the random number function of the Microsoft® Excel software." No sentence of the article calls the laboratory or echocardiography values simulated, synthetic or random.

## Finding

```matlab
rng('default')                    % Mersenne Twister, seed 5489
z = randn(2250, 1);
% one window of z per spreadsheet column, e.g.
tnf_placebo_before = round(251.26 + 69.42 * z(256:280), 2);          % sheet TNF-A, I3:I27, all 25 cells
sod_placebo_before = 888 + 200 * z(357:381);                          % sheet SOD, G3:G27, unrounded: only the 13 cells with 15 digits
gls_treatment_before = round(21.36 + 1.06 * z(922:946), 1) + 0.06;    % sheet EF and GLS, G2:G26, rows 11-26
```

- **Distributions.** Standard normal draws scaled per column; `a` and `b` are listed in `blocks.csv` (SOD: whole numbers; laboratory columns: two decimals, e.g. 251.26 and 69.42; GLS: a one-decimal value plus a constant of 0.01-0.09). SOD uses the same `b` in both groups (200, 360, 251 for before, 3 and 6 months).
- **Stream positions** (0-based, offset of the segment's first row, claimed cells in brackets):

  | sheet | marker | group | before | 3 months | 6 months |
  |---|---|---|---|---|---|
  | SOD | SOD | placebo | 356 (13) | 386 (7) | 416 (12) |
  | SOD | SOD | treatment | 441 (8) | 471 (6) | 501 (3) |
  | NO | NO | treatment | 30 (13) | 55 (10) | - |
  | NO | NO | placebo | 150 (20) | 175 (17) | 200 (19) |
  | TNF-A | TNF-a | treatment | 180 (22) | 205 (19) | 230 (19) |
  | TNF-A | TNF-a | placebo | 255 (25) | 280 (21) | 305 (17) |
  | Myocardial enzym | CK-MB | treatment | 1875 (11) | 1915 (10) | - |
  | Myocardial enzym | CK-MB | placebo | 1900 (25) | 1940 (25) | 1979 (25) |
  | Myocardial enzym | LDH | treatment | 1994 (7) | 2034 (9) | 2074 (9) |
  | Myocardial enzym | LDH | placebo | 2019 (25) | 2059 (25) | 2099 (25) |
  | Inflammatory plasma markers | IL-6 | treatment | 2115 (10) | 2125 (10) | 2135 (10) |
  | Inflammatory plasma markers | IL-10 | treatment | 2145 (10) | 2155 (8) | - |
  | Inflammatory plasma markers | IL-6 | placebo | 2175 (10) | 2185 (10) | 2195 (9) |
  | Inflammatory plasma markers | IL-10 | placebo | 2205 (10) | 2215 (10) | 2225 (8) |
  | EF and GLS | GLS | treatment | 921 (16) | 961 (16) | 1001 (16) |
  | EF and GLS | GLS | placebo | 938 (16) | 978 (16) | 1018 (16) |

  Time columns of a marker are 25 (TNF-a, NO), 30 (SOD), 40 (CK-MB, LDH, GLS; 39 once) or 10 (IL-6, IL-10, rows 18-27 and 47-56 only) draws apart; the treatment and placebo windows of CK-MB and LDH are 25 draws apart.
- **Which cells.** Only cells whose printed value equals the generated one are claimed. TNF-a placebo before reproduces in all 25 rows; the treatment CK-MB and LDH columns only in their lower rows, IL-6 and IL-10 (both groups) only in their last ten rows, GLS from row 10 or 11 on. `not_reproduced.csv` lists the other cells of every window.
- **Derived columns.** None found: no ratio or difference of the time columns equals a stream window (`screen/window_search.txt`; not informative for CK-MB and placebo EF, whose small integers give tolerances that are too wide).

Run `python replay.py` (NumPy only; exits non-zero unless every claimed cell reproduces); its last line is

```
648 of 648 claimed cells reproduced
```

`octave --no-gui --quiet replay.m` (or MATLAB) prints the same last line.

## Published vs generated values

Generated values are the replay's output (bold = equal to the published value at the printed precision; italic in brackets = generated value that does not equal the published one). First and last rows only; every claimed cell is in `compare.csv`, the others in `not_reproduced.csv`.

<table>
<tr><th rowspan="2">sheet row</th>
<th colspan="2">TNF-a, placebo, before (sheet "TNF-A", column I)</th>
<th colspan="2">SOD, placebo, before (sheet "SOD", column G)</th>
<th colspan="2">GLS, treatment, before (sheet "EF and GLS", column G)</th>
<th colspan="2">LDH, placebo, before (sheet "Myocardial enzym", column Q)</th>
</tr><tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td>
<td>-</td><td>-</td>
<td>-</td><td>-</td>
<td>21.50</td><td><i>(21.24)</i></td>
<td>171</td><td><b>171</b></td>
</tr>
<tr><td>3</td>
<td>234.85</td><td><b>234.85</b></td>
<td>935.61</td><td><i>(908.671944462)</i></td>
<td>22.80</td><td><i>(21.02)</i></td>
<td>147</td><td><b>147</b></td>
</tr>
<tr><td>4</td>
<td>391.74</td><td><b>391.74</b></td>
<td>861.65</td><td><i>(1000.63339103)</i></td>
<td>23.10</td><td><i>(22.23)</i></td>
<td>174</td><td><b>174</b></td>
</tr>
<tr><td>5</td>
<td>94.49</td><td><b>94.49</b></td>
<td>1090.52</td><td><i>(910.719399347)</i></td>
<td>19.00</td><td><i>(21.88)</i></td>
<td>150</td><td><b>150</b></td>
</tr>
<tr><td>6</td>
<td>406.03</td><td><b>406.03</b></td>
<td>664.34</td><td><i>(707.05475744)</i></td>
<td>20.50</td><td><i>(22.17)</i></td>
<td>159</td><td><b>159</b></td>
</tr>
<tr><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td></tr>
<tr><td>26</td>
<td>251.26</td><td><b>251.26</b></td>
<td>815.58</td><td><i>(1095.19518165)</i></td>
<td>21.86</td><td><b>21.77</b></td>
<td>221</td><td><b>221</b></td>
</tr>
<tr><td>27</td>
<td>247.45</td><td><b>247.45</b></td>
<td>1007.34</td><td><i>(1372.89222899)</i></td>
<td>-</td><td>-</td>
<td>-</td><td>-</td>
</tr>
</table>

## Supporting observations (`python checks.py`, `python window_search.py`)

1. The replayed stream starts 0.5377 1.8339 -2.2588 0.8622, as MATLAB documents for `rng('default'); randn`.
2. SOD: all 49 cells with more than two decimals (up to 12) are claimed, equal to `a + b*z` within 5e-12; the other 101 SOD cells have two decimals and are not claimed.
3. Each block's claimed cells fit exactly one of about 16,000 possible stream positions; after shuffling a block's cells, on average no position fits (`screen/window_search.txt`; SOD D has only 3 cells).
4. Tables 3-6: 51 of 60 printed mean ± SD pairs equal the sheet's (to 0.06). All 6 BNP pairs differ (e.g. printed 34.96 ± 17.31, sheet 31.95 ± 18.23), as do LVEF before (2) and IL-10 placebo 6 months (printed "68.").
5. 33 of 46 printed numeric P values equal the sheet's (t-test between groups, paired t-test within groups); 13 (LVEF, GLS, BNP, one CK-MB) differ.
6. Patient numbers: the sheets and Table 2 add up to 25 + 25 = 50; the text says "A total of 54 patients were assessed for eligibility, of which 51 cases were enrolled as study subjects."
7. GLS: in each column the cells above the claimed rows are one-decimal numbers; the claimed cells are one-decimal numbers plus a constant (second decimal 6, 6, 5 for treatment, 9, 2, 1 for placebo).
8. Windows of different sheets overlap in stream position (NO placebo 150-224, TNF-a 180-329), so the sheets were not drawn in one continuous run.

## Technical notes

- `rng('default')` is MT19937 seeded with 5489. `replay.py` rebuilds MATLAB's `randn` (ziggurat) from NumPy's raw 32-bit words; `replay.m` uses MATLAB's own `randn`, or under Octave `zig_randn_from_state.m` with `mt19937_seed5489_state.txt`.
- Rounding is half away from zero. The roundest `a`, `b` that reproduce every claimed cell are used; they are not known to be the authors' values. For GLS, `a` and `shift` are determined only together and modulo 0.1.
- Four isolated cells inside windows also equal the stream and are not claimed, because one match among 25 cells of small integers is within chance (CK-MB treatment before row 9, LDH treatment before row 12, LDH treatment 3 months row 10, IL-6 placebo 3 months row 44); `not_reproduced.csv` marks them "not claimed".

## Not explained

- 852 of the 1,500 numeric cells are not claimed. Not reproduced at all: the six EF and six BNP columns, CK-MB, NO and IL-10 treatment 6 months. No 10-row stretch of these columns fits any window of the first 16,000 draws at integer, one- or two-decimal precision (`screen/window_search.txt`), and the screen found no ordered, sorted or trend match (`screen/`).
- Why a window covers only some rows of a column, and what the other cells are (e.g. the 2-decimal SOD cells), is not known; nor the GLS constants (0.01-0.09), the non-round `a`, `b` of the laboratory columns, or placebo GLS row 16 (unmatched in P, Q, R).
- The differing BNP, LVEF and GLS summaries (Tables 3-5) and 51 vs 50 patients are unexplained.

## Open checks

- `replay.m` was run in GNU Octave only (which rebuilds the ziggurat); MATLAB itself would check `replay.py`'s `randn`.
- The registry data (ChiCTR1900022394) and the authors' raw records were not available. Earlier versions (references 13 and 16 of the article, and a Frontiers in Oncology paper by overlapping authors) were not compared.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-14).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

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
| F1B1 | Data_Sheet_1.xlsx [Inflammatory plasma markers], column 'IL-10' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 2160–2169 | — of 10 |
| F1B2 | Data_Sheet_1.xlsx [Inflammatory plasma markers], column 'IL-10' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 2220–2229 | — of 10 |
| F1B3 | Data_Sheet_1.xlsx [Inflammatory plasma markers], column '化疗后3个月' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 2230–2239 | — of 10 |
| F2B1 | Data_Sheet_1.xlsx [Myocardial enzym], column 'LDH' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 2019–2043 | — of 25 |
| F2B2 | Data_Sheet_1.xlsx [Myocardial enzym], column '176.0' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 2059–2083 | — of 25 |
| F2B3 | Data_Sheet_1.xlsx [Myocardial enzym], column '175.0' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 2099–2123 | — of 25 |
| F3B1 | Data_Sheet_1.xlsx [NO], column 'NO' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 155–166 | — of 12 |
| F4B1 | Data_Sheet_1.xlsx [TNF-A], column 'TNF-a' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 255–279 | — of 25 |
| F4B2 | Data_Sheet_1.xlsx [TNF-A], column 'TNF-a' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 182–203 | — of 21 |
| F4B3 | Data_Sheet_1.xlsx [TNF-A], column '化疗后3个月' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 208–222 | — of 14 |
| F4B4 | Data_Sheet_1.xlsx [TNF-A], column '化疗后6个月' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 239–248 | — of 9 |
| F4B5 | Data_Sheet_1.xlsx [TNF-A], column '化疗后3个月' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 286–294 | — of 9 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `data_sheet_1_values.csv`, `transcribe_xlsx.py` | the 1,500 numeric cells of `Data_Sheet_1.xlsx`, and the script that builds them |
| `replay.py` | NumPy replay; writes `compare.csv` (claimed cells) and `not_reproduced.csv`; exits non-zero on a mismatch |
| `replay.m`, `zig_randn_from_state.m`, `mt19937_seed5489_state.txt` | the same recipe in MATLAB / GNU Octave |
| `blocks.csv` | the 45 blocks: stream offset, `a`, `b`, decimals, shift, claimed rows |
| `checks.py`, `window_search.py` | checks of summaries, digits and counts; position uniqueness, stretch and derived-column searches (`screen/window_search.txt`) |
| `readme_tables.py`, `screen/` | README tables; saved search output |
| `requirements.txt`, `.gitignore` | `numpy`, `scipy`; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python window_search.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This study was supported by a program funded by the National Natural Science Foundation of China (Grant No. 81873305), the peak of academic talent project of Jiangsu Provincial Hospital of traditional Chinese medicine (Grant No. Y2021rc09), a grant from the Natural Science Foundation Project of Jiangsu Province (Grant No. SBK2019042518), and as well as the Postgraduate Research & Practice Innovation Program of Jiangsu Province (Grant No. KYCX22_1921)."
