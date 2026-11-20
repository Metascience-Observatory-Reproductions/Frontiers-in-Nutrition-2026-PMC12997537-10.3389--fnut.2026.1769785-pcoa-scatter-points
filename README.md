# Reproducing data in "Effects of functional dietary fiber supplementation combined with home-based exercise on gut microbiota diversity and low-grade inflammation in urban sedentary adults" with a random number generator

**Summary**

- All 112 plotted points of Figure 2B (PCoA scatter of beta diversity: 28 points in each of INT (BL), CTR (BL), INT (W24), CTR (W24)), 224 coordinates in all, equal `mean + sd * z` for the standard normals `z` of MATLAB's `rng(789); randn`. `python replay.py` reproduces all 224 within 0.01 pt of the PDF.
- The eight series (PCoA1 and PCoA2 of the four groups, 28 draws each) are consecutive draws 0-223 of one stream, with round means and SDs (for example `-0.05 + 0.045 z`, `0.18 + 0.035 z`).
- The paper presents the points as the beta diversity ordination of its participants: "Panel B contains a PCoA scatter plot demonstrating distinct clustering for groups by time point". It never says they were simulated.
- The screen reported 84 of these values (PCoA1 of three groups); the other 140 (PCoA2 of all four groups and PCoA1 of CTR (BL)) follow from the same stream.
- Each group has 28 points, while the paper reports a final analysis of 58 intervention and 61 control participants.

## Paper

Wang W, Tao Y, Zhu M. "Effects of functional dietary fiber supplementation combined with home-based exercise on gut microbiota diversity and low-grade inflammation in urban sedentary adults". *Frontiers in Nutrition* 2026; 13: 1769785.
DOI: [10.3389/fnut.2026.1769785](https://doi.org/10.3389/fnut.2026.1769785) · Europe PMC: [PMC12997537](https://europepmc.org/article/PMC/PMC12997537)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 2 (page 7 of the article PDF) has four panels; panel B is the PCoA scatter plot with four marker types: INT (BL) hollow blue circles, CTR (BL) hollow grey squares, INT (W24) solid blue circles and CTR (W24) solid grey squares. Axes: "PCoA1 (32.4%)" and "PCoA2 (18.7%)". No data table or spreadsheet accompanies the paper; the values here are the marker positions in the figure's vector graphics, read with `extract_figure_points.py` and converted to axis units with the tick marks (the tick labels are outlined glyphs, so their values were read off the printed figure).

What the paper says:

- Figure 2 caption: "Effects of the combined intervention on gut microbiota diversity and taxonomic composition. (A) Alpha diversity (Shannon Index); (B) Beta diversity (PCoA); (C) Phylum-level composition; (D) Fold change of beneficial genera." Its description adds: "Panel B contains a PCoA scatter plot demonstrating distinct clustering for groups by time point, reflecting changes in beta diversity."
- Results: "Beta diversity analysis performed through principal coordinate analysis using Bray-Curtis dissimilarity indicated the existence of different patterns of clusters between the groups at the end of the study, as shown in Figure 2. At baseline, there was significant overlap in both groups' samples, suggesting the existence of similar microbial profiles. At week 24, the samples in the intervention group demonstrated large changes in the first coordinate axis, showing significant separation from the other group."
- Study design: "Random allocation was performed in a 1:1 ratio using a computer-generated stratified block randomization sequence." The Statistical analysis section mentions a "quasi-Bayesian Monte Carlo simulation" for mediation. Neither concerns these points.
- Data availability: raw 16S data in the SRA (PRJNA1429892) and "All processed datasets, analysis scripts, SCFA measurements, inflammatory biomarker data, anthropometric datasets, and questionnaire results are included in the Zenodo repository" (DOI 10.5281/zenodo.18798564). The Zenodo record was not downloaded or checked here.

## Finding

```matlab
rng(789);
n = 28;
int_bl_x  = -0.05 + 0.045 * randn(n, 1);   % INT (BL)  PCoA1, draws 0-27
int_bl_y  =  0.01 + 0.04  * randn(n, 1);   % INT (BL)  PCoA2, draws 28-55
ctr_bl_x  =  0.00 + 0.045 * randn(n, 1);   % CTR (BL)  PCoA1, draws 56-83
ctr_bl_y  = -0.02 + 0.04  * randn(n, 1);   % CTR (BL)  PCoA2, draws 84-111
int_w24_x =  0.18 + 0.035 * randn(n, 1);   % INT (W24) PCoA1, draws 112-139
int_w24_y =  0.12 + 0.035 * randn(n, 1);   % INT (W24) PCoA2, draws 140-167
ctr_w24_x = -0.15 + 0.035 * randn(n, 1);   % CTR (W24) PCoA1, draws 168-195
ctr_w24_y = -0.12 + 0.035 * randn(n, 1);   % CTR (W24) PCoA2, draws 196-223
```

- Each series is 28 consecutive standard normal draws, taken in the order x then y for INT (BL), CTR (BL), INT (W24), CTR (W24), the legend order of the figure. The eight windows tile draws 0-223 with no gap.
- The values are unrounded generator output. Means and SDs are round numbers: an unconstrained fit of each series gives the constants above to 5 decimals (`checks.py`, item 1). The baseline groups share the PCoA1 SD 0.045 and PCoA2 SD 0.04; both week-24 groups use SD 0.035 on both axes.
- The paper does not state that the points were simulated.

**Tolerance.** A marker has no printed digits. The PDF stores positions to 0.001 pt, so `replay.py` counts a coordinate as reproduced when it lies within 0.01 pt (about 4e-5 axis units) of the generated value. The largest difference is 0.0035 pt (`compare.csv`); the differences come mostly from the tick calibration, since the free fit residuals are at most 0.0007 pt. The replay kit generated by the screen (section "Generator details" below) reads "0 of 80 reproduced" for these blocks because its tolerance is 1e-8 pt, which a plotted position cannot meet; its "fit tolerance" column accepts all of them.

`python replay.py` (NumPy only; MATLAB's `randn` is rebuilt on the Mersenne Twister, see Technical notes) and `octave --no-gui --quiet replay.m` both end with:

```
224 of 224 plotted coordinates reproduced within 0.01 pt (largest difference 0.0035 pt).
```

## Published vs generated values

`published` is the marker position read from the PDF, in axis units; `generated` is `mean + sd * z`. Points 1, 2, 3 and 28 of each group are shown; `compare.csv` has all 224 values with their draw numbers.

<table>
<tr><th rowspan="3">point</th><th colspan="4">INT (BL)</th><th colspan="4">CTR (BL)</th><th colspan="4">INT (W24)</th><th colspan="4">CTR (W24)</th></tr>
<tr><th colspan="2">PCoA1</th><th colspan="2">PCoA2</th><th colspan="2">PCoA1</th><th colspan="2">PCoA2</th><th colspan="2">PCoA1</th><th colspan="2">PCoA2</th><th colspan="2">PCoA1</th><th colspan="2">PCoA2</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>-0.0634</td><td>-0.0634</td><td>0.0088</td><td>0.0088</td><td>0.0105</td><td>0.0106</td><td>-0.0184</td><td>-0.0184</td><td>0.2036</td><td>0.2036</td><td>0.1188</td><td>0.1188</td><td>-0.1371</td><td>-0.1371</td><td>-0.1351</td><td>-0.1351</td></tr>
<tr><td>2</td><td>-0.0606</td><td>-0.0606</td><td>0.0477</td><td>0.0477</td><td>0.0389</td><td>0.0389</td><td>-0.0292</td><td>-0.0292</td><td>0.1643</td><td>0.1644</td><td>0.0935</td><td>0.0935</td><td>-0.1372</td><td>-0.1372</td><td>-0.1303</td><td>-0.1303</td></tr>
<tr><td>3</td><td>-0.0123</td><td>-0.0122</td><td>0.0732</td><td>0.0732</td><td>-0.0394</td><td>-0.0394</td><td>-0.0025</td><td>-0.0025</td><td>0.1914</td><td>0.1914</td><td>0.0869</td><td>0.0869</td><td>-0.1806</td><td>-0.1806</td><td>-0.0713</td><td>-0.0713</td></tr>
<tr><td>28</td><td>-0.0084</td><td>-0.0084</td><td>0.0505</td><td>0.0505</td><td>0.0110</td><td>0.0110</td><td>-0.0173</td><td>-0.0173</td><td>0.1808</td><td>0.1808</td><td>0.1083</td><td>0.1083</td><td>-0.1380</td><td>-0.1379</td><td>-0.1021</td><td>-0.1021</td></tr>
</table>

## Figure overlays

Red ring: a published point the generator reproduces. Black `+`: the generated value, at its own position on both axes. Grey ring: an extracted point that is not reproduced (there is none). The close-up shows the crowded baseline groups.

![Figure 2: 112 of 112 points reproduced](overlays/figure_2_overlay.png)
Figure 2 of Wang et al. 2026 (CC BY 4.0), with markers added.

![Figure 2, baseline groups, close-up](overlays/figure_2_zoom_baseline.png)
Close-up of Figure 2 of Wang et al. 2026 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Round constants.** A free fit of `a + b z` to each series gives a = -0.05001, 0.01000, -0.00001, -0.02000, 0.17999, 0.12000, -0.15001, -0.12000 and b = 0.04500, 0.04000, 0.04500, 0.04000, 0.03500, 0.03500, 0.03500, 0.03500; residuals at most 0.0007 pt.
2. **No gap.** The windows start at draws 0, 28, 56, 84, 112, 140, 168 and 196.
3. **Other seeds.** The same windows tried with MATLAB seeds 0-199 other than 789 give a largest |r| of 0.633 for any series; seed 789 gives 1.000000 for all eight.
4. **Sample size.** 28 points per group (112 in all). The paper: 140 randomized, "70 each allocated to intervention and control, with final analysis including 58 and 61 participants respectively". Whether the panel shows a subset of participants is not stated.
5. **No relation visible.** r(PCoA1, PCoA2) within a group is between -0.13 and +0.19; baseline and week-24 PCoA1 series correlate at -0.02 (INT) and -0.07 (CTR). This is an observation, not a test.
6. **Other markers.** Of the other marker groups of 8 or more on pages 5-13 (38 series of 8-88 markers), none correlates above 0.982 with any window of the first 6,000 draws, while the Figure 2B series are at 1.00000; none was reproduced.
7. **Independent screen.** `rngdetect screen` of the eight series as columns (`screen/summary.txt`) returns eight tier 1 hits, all `matlab:normal`, seed 789, draws 0-27, 28-55, 56-83, 84-111, 112-139, 140-167, 168-195 and 196-223.

## Not explained

- **How the coordinates reached the figure.** A match does not say. The paper prints no coordinates, so nothing else can be compared.
- **The dashed ellipses** around INT (W24) and CTR (W24) were not examined.
- **The rest of the figure.** Panels A, C and D (means with error bars, stacked and grouped bars) are not point data and were not tested. Markers in the other figures were not matched to this stream (item 6). The Zenodo record was not examined.
- **Stream gap.** Nothing else in the paper was found at draws 224 and later; whether the same program produced other values is unknown.

## Technical notes

- MATLAB's `randn` is a 256-layer ziggurat on the Mersenne Twister with 53-bit mantissas. `replay.py` rebuilds it from the raw 32-bit outputs of NumPy's `RandomState(789)` (two words per draw, an extra uniform for wedge or tail draws). The same code agrees with draws exported from MATLAB R2026b by the screen to about 4e-15 for seed 789.
- `replay.m` runs in MATLAB with `rng(789); randn`. Under GNU Octave, whose own `randn` differs, it loads the Mersenne Twister state of `rng(789)` from `mt19937_seed789_state.txt` and rebuilds the ziggurat.
- The screen found the stream as `matlab:normal`, seed 789, positions 0-27, 112-139 and 168-195 (tier 1), as blocks of three of the series. The screen reported only the x axis of the figure, and none of the CTR (BL) series; the hollow squares of CTR (BL) are one stroked PDF path rather than separate markers, which may be why. This was not checked.

## Open checks

- The authors' analysis scripts and processed data (Zenodo 10.5281/zenodo.18798564) would show how the coordinates were produced. They were not checked.
- A vector figure from the authors would confirm the 0.0035 pt residual is calibration, not a property of the data.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Related reproductions

None found: no other flagged paper in the screen folders shares two authors with this one (single common names such as W. Wang and M. Zhu appear elsewhere, unconfirmed).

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
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12997537.1/PMC12997537.1.pdf [page 7], x 'p7-fam5' | `matlab:normal`, seed 789, value = `400.0299096533661 + 11.593228645750001 * draw` | — | 0–27 | 0 of 27 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12997537.1/PMC12997537.1.pdf [page 7], x 'p7-fam6' | `matlab:normal`, seed 789, value = `459.28447147344536 + 9.016951371657559 * draw` | — | 112–139 | 0 of 27 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12997537.1/PMC12997537.1.pdf [page 7], x 'p7-fam7' | `matlab:normal`, seed 789, value = `374.2671910874426 + 9.016999223163433 * draw` | — | 168–195 | 0 of 26 |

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
| `Frontiers-in-Nutrition-2026-PMC12997537-10.3389--fnut.2026.1769785-pcoa-scatter-points.csv` | the 112 plotted points read from the PDF: PDF coordinates (pt) and PCoA1, PCoA2 |
| `extract_figure_points.py` | reads the markers and axis ticks from `sources/10.3389--fnut.2026.1769785.pdf` and writes the CSV |
| `replay.py` | regenerates the 224 values with NumPy, writes `compare.csv`, exits non-zero on a mismatch |
| `replay.m`, `mt19937_seed789_state.txt` | the same recipe in MATLAB / GNU Octave |
| `compare.csv` | published, generated and difference for every value |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/` | overlay figures |
| `readme_tables.py` | builds the table above from `compare.csv` |
| `screen/` | input and summary of an independent `rngdetect screen` |
| `requirements.txt` | numpy, pymupdf, matplotlib |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
python make_overlays.py
cd rngdetect_replay_kit && python replay.py
```

(`extract_figure_points.py`, `checks.py` item 6 and `make_overlays.py` need the open-access article PDF saved as `sources/10.3389--fnut.2026.1769785.pdf`.)

**Funding stated** (funding statement). "The author(s) declared that financial support was not received for this work and/or its publication."
