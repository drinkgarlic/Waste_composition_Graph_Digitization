# Waste composition graph digitization: Pohang food waste, Park et al. (2022)

Monthly physicochemical characteristics of food waste collected in Pohang, Korea (November 2020 to
October 2021), read from Fig. 1 of the paper below, together with the methane yields of its Table 2,
and a validation of every value against the numbers the paper prints in its text and tables.

> Park, S. H., Jannat, M. A. H., & Hwang, S. (2022). Annual physicochemical characteristics and biogas potential
> of food waste from a coastal city in Korea. *Journal of the Korea Society of Waste Management*, 39(3), 267-279.
> https://doi.org/10.9786/kswm.2022.39.3.267

Most monthly values in that paper exist only as bars and markers in Fig. 1. This repository turns them into
numbers with a script that can be rerun on the PDF, so that every value can be traced back to a pixel
position and checked. The data are the feedstock input of the
[PyADM1ODE Pohang food waste simulator](https://github.com/drinkgarlic/PyADM1ODE-based-Pohang-Food-Waste-Anaerobic-Digestion-Simulator)
and of Appendix III of the final research report 「바이오가스 제조공정 안전관리 방안(음식물 폐기물 처리 공정
중심)」 (2026); both are compared with this dataset below.

![monthly overview](figures/monthly_overview.png)

## Data

| file | content |
|---|---|
| `data/pohang_fw_monthly.csv` | **the dataset**: 12 months x 13 characteristics from Fig. 1 + BMP and Rm from Table 2, units in the column names |
| `data/data_dictionary.csv` | every column with unit, description, source panel and the value of one pixel |
| `data/fig1_digitized_long.csv` | one row per digitized point: pixel position, unrounded value, match score or edge spread |
| `data/fig1_calibration.csv` | axis calibration of each panel (ticks found, slope, largest tick residual) |
| `data/table2_bmp.csv` | Table 2 as printed (no October test) |
| `data/paper_stated_values.csv` | 66 numbers printed in the paper, with page, Korean quotation and whether they were used in the checks |

| column | unit | read from | one pixel = |
|---|---|---|---|
| `TS_g_per_L`, `VS_g_per_L` | g/L | Fig. 1(a) bars | 0.61 g/L |
| `MC_pct_wet` | % (w/w, wet) | Fig. 1(a) markers | 0.081 % |
| `COD_g_per_L`, `SCOD_g_per_L` | g/L | Fig. 1(b) bar / markers | 0.92 g/L |
| `Carbohydrate_pct_VS`, `Protein_pct_VS`, `Lipid_pct_VS` | % (w/w, VS) | Fig. 1(c) bars | 0.20 % |
| `CN_gCOD_per_gTKN` | g COD/g TKN | Fig. 1(c) markers | 0.12 |
| `GHV_kcal_per_g_wet` | kcal/g (wet) | Fig. 1(d) markers | 0.0033 |
| `pH` | - | Fig. 1(e) markers | 0.0061 |
| `TVFAs_g_per_L` | g/L | Fig. 1(f) bars | 0.020 g/L |
| `TAN_g_per_L` | g/L | Fig. 1(f) markers | 0.0020 g/L |
| `BMP_COD_mLCH4_per_gCOD`, `BMP_VS_mLCH4_per_gVS`, `Rm_mLCH4_per_gCOD_per_d`, `R2` | as named | Table 2 | as printed |

Things to keep in mind when using the numbers

* They describe **raw food waste as collected** at the transfer station, before any pre-treatment, not the
  digester feed.
* Each month is the mean of the samples taken that month: one sample in February, April, July and August,
  two in the other months, 20 in total (p.269). The column `n_samples` carries this.
* BMP and Rm come from one sample per month; October was not tested.
* Two points were read with less precision and are marked in the `notes` column: July VS (top of the bar under an
  error-bar cap, whole-pixel precision) and August protein (top of the bar hidden behind the white-filled C/N
  marker; the value is the marker centre, +-2.3 % VS).
* Error bars were not digitized.

## How the values were read

`digitize/digitize_fig1.py` takes Fig. 1 out of the PDF (the embedded 2283 x 2225 px raster, nothing is
re-rendered) and finds everything else in the image:

1. **Axes.** The axis lines and every tick mark on each value axis are detected. A straight line is fitted
   through all ticks (9 to 31 per axis). The number of ticks must equal (max - min) / step + 1 from the printed
   labels, so a wrong step or a missed tick stops the run. The largest tick residual is 1 px.
2. **Months.** The plot width is split into 12 equal slots; the detected category ticks lie within 3 px of the
   slot boundaries.
3. **Bars.** For each pixel column of a bar, the top edge is located to a fraction of a pixel from the colour
   coverage of the pixels around it (chroma for coloured bars, darkness for the grey protein bars, so grey
   error-bar caps and anti-aliasing do not count as bar). Columns crossed by error bars or markers are left out
   and the median of the rest is used.
4. **Markers.** The marker of one clean month (no error bar) is cut out as a template and matched against all
   twelve months by normalised cross-correlation; the peak is refined to a fraction of a pixel. All 72 markers
   match with a score of 0.62 or more (1.0 = the template itself).

The only hand-made input is `digitize/config_fig1.json`: axis ranges and tick steps as printed, bar colours,
the legend boxes to ignore and the template month of each marker series. With `--overlay` the script draws
every detected point on the figure (`qa/fig1_overlay.png`, kept out of the repository with the PDF).

## Validation

`validation/validate.py` compares the dataset with everything the paper states in numbers. The tolerance is
1 % of the axis span of the panel (2-5 px). The full table with the paper's wording is in
[`validation/validation_report.md`](validation/validation_report.md).

| group | checks | reproduced |
|---|---|---|
| A. axis calibration | 15 | 15 |
| B. marker matching | 6 | 6 |
| C. monthly values stated in the text (MC, carbohydrate, protein, lipid, C/N, pH) | 20 | 20 |
| D. annual means of Table 1 (n = 20) | 12 | 11 |
| E. seasonal and cluster means stated in the text | 19 | 18 |
| F. SCOD/COD ranges by season | 3 | 3 |
| G. physical consistency (VS <= TS, SCOD <= COD, C + P + L <= 100 %) | 3 | 3 |
| H. Table 2 transcription (its Avg. and Stdev. rows) | 6 | 6 |
| I. earlier digitization (simulator workbook = final report, Appendix III monthly table) | 12 | 11 |
| J. seasonal table of the final report, Appendix III | 22 | 19 |

![validation summary](figures/validation_summary.png)

What the checks show

* The monthly values printed in the text are matched closely: for example carbohydrate January 26.80
  (paper 26.82), protein April 61.08 (61.12), lipid July 21.77 (21.87), moisture September 84.16 (84.14).
* The paper does not say how its seasonal and cluster means were averaged, so both the sample-weighted mean and
  the plain mean of the monthly values are reported; the closer one is used. The cluster means on p.274
  (COD, SCOD, carbohydrate, protein and lipid of both clusters, ten numbers) are all reproduced within 0.8,
  most within 0.1, when they are taken as plain means over **June-October** and **November-April**. The text
  gives the first cluster as May-October; with May included, its COD, SCOD, carbohydrate and protein means miss
  by 2.5 to 13. May appears to have formed its own group in the paper's cluster analysis (its Fig. S1). This is
  an inference from the numbers, not something the paper states.
* Not reproduced:
  * Table 1 annual carbohydrate mean: paper 41.87 %, digitized 40.75 % (1.1 points, just outside the
    tolerance). Every other carbohydrate check agrees within 0.2 points, so a uniform reading error of this size
    is unlikely.
  * Summer TAN mean: paper 0.56 g/L, digitized 0.61 (plain) or 0.63 (sample-weighted). The three summer markers
    read 0.69, 0.46 and 0.68 g/L and match their template with scores of 0.88-0.92.
* Six numbers in the BMP section were not used: they describe the single BMP sample of a month (e.g. June
  carbohydrate 71.76 %) or contradict Table 2 (the text gives the VS-based minimum as 349.74 in September; Table 2
  has 349.74 in August and 313.88 in September).

### Comparison with the earlier digitization and the final report

The simulator repository's workbook (`pohang_fw_yaml_monthly.xlsx`, sheet 표1) holds an earlier, manual
digitization (`validation/reference/simulator_input_table1.csv`). The monthly table of the final report,
<표 부록Ⅲ-6> 「포항 음식물류폐기물 월별 성상」 (`validation/reference/report_appendix3_monthly.csv`), carries
exactly the same numbers, and its BMP and Rm columns equal Table 2; October, which had no BMP test, is the mean
of September and November in the report (marked *). Group I of the validation compares them with this dataset:

* **June VS: 156.6 -> 162.7 g/L** and January VS 184.0 -> 187.2 g/L differ by more than the tolerance.
  In June the moisture-content marker sits on top of the VS bar, which most likely misled the earlier reading.
* TS, VS and COD of the earlier set run 1-2 g/L (2-3 px) lower on average. The new values fit the paper's
  seasonal means better, for example winter TS 211.5 against the paper's 211.68 (earlier 209.9) and winter VS
  190.95 against 190.96 (earlier 189.0).
* The other variables agree within the tolerance.

The report's seasonal table <표 부록Ⅲ-2> 「계절별 평균 성상 비교」 (`validation/reference/report_appendix3_seasonal.csv`)
is checked in group J:

* Every cell is rebuilt from the report's own monthly table within the printed rounding (plain mean of the
  months, ratios as the mean of the monthly ratios, BMP without the October estimate).
* Rebuilt from this dataset instead, all 52 cells stay within the tolerance
  (`validation/report_appendix3_seasonal_rebuilt.csv`). The largest changes are VS in summer 190.0 -> 193.0 g/L
  (at the tolerance), TS +1.2 to +1.6 g/L and COD +1.7 to +1.9 g/L in every season, and VS/TS in summer
  88.7 -> 89.7 %. The seasonal picture of the report does not change.
* Against the paper's own seasonal statements, the report's winter pH (5.12 vs. 5.06) and winter TAN
  (0.49 vs. 0.47 g/L) differ because the paper averaged over samples and the report over months; the summer TAN
  (0.61 vs. 0.56 g/L) is the value that Fig. 1 itself does not support (group E).

## Run it

```bash
pip install -r requirements.txt
# put the paper in source/park2022.pdf (see source/README.md)
python digitize/digitize_fig1.py --overlay   # Fig. 1 -> data/fig1_digitized_long.csv (+ qa/fig1_overlay.png)
python digitize/build_dataset.py             # -> data/pohang_fw_monthly.csv, data/data_dictionary.csv
python validation/validate.py                # -> validation/validation_checks.csv, validation_report.md
python figures/make_figures.py               # -> figures/*.png
```

Only the first step needs the PDF. The paper is not redistributed here; the digitizer checks the SHA-256 of
the file and the size of the figure raster before it reads anything.

## Related repositories

* [PyADM1ODE-based-Pohang-Food-Waste-Anaerobic-Digestion-Simulator](https://github.com/drinkgarlic/PyADM1ODE-based-Pohang-Food-Waste-Anaerobic-Digestion-Simulator): monthly gas production from these data
* [biogas-pvrv-BN](https://github.com/drinkgarlic/biogas-pvrv-BN): digester pressure model and Bayesian network for relief-valve opening
* [biogas-pvrv-qra](https://github.com/drinkgarlic/biogas-pvrv-qra): dynamic quantitative risk assessment of relief venting

## Licence and citation

Code: MIT (see `LICENSE`). The numbers are measurements by Park, Jannat and Hwang (2022); when you use them,
cite that paper as the source of the data and this repository for the digitization.
