> Exported unedited on 18 December 2026 from the project's working record (originally `claude/carib_seasonal_05b_rules.md`). Rules were recorded before the analysis they govern was run; amendments, deviations and results were appended later, each with its date.

# Caribbean beach seasonality: rules for the glint-aware fit (notebook 05b), written before it was run

Recorded 15 December 2026, before notebook 05b was run on real data. The glint-aware analysis must follow these rules and report every check below, whatever the results. Any change after this date is logged at the end as a deviation, with its reason and date.

## What was already known when these rules were written

- Study set: 243 unique beaches (250 selected, minus 7 found twice; region labels corrected by `cs.site_corrections`, cs_common 0.5.1).
- Strict fit (notebook 05, Table04_seasonal_fits_all): glint-free optical images only (open-water SWIR-1 ≤ 0.025). Tier A: 11 sites, all narrowest Nov–Feb. Tier B (radar-dependent): 7.
- Notebook 02e:
  - Of all Apr–Sep acquisitions, 49% were rejected as bright water, 43% lost to cloud, 6% kept.
  - Near-shore brightness follows the sun–satellite glint angle (99–100% bright below 20°, 6% above 50°). 85% of bright summer images are bright out to sea (glint). None are surf only. Floating algae is flagged in about 10% of overpasses every year, which suggests mostly misclassified glint.
  - Blind check, 12 images per level: rejected Sentinel-2 images put the Otsu shoreline 9–16 m further landward than kept ones. Landsat Otsu shifted only 1.5–2 m (±10 m).
- If only the Landsat cut-off were raised (an upper bound), sites with ≥ 3 optical images in every Apr–Sep month would go from 72 to 123 (0.04), 216 (0.07) or 240 (no limit).

## Method (fixed)

1. For each site, rebuild the shoreline series with optical images up to open-water SWIR-1 = **0.15** (`GLINT_CAP`). Use the same tides, slope, QC and storm windows as notebook 05. Include Sentinel-1 only where notebook 05 accepted it.
2. For each site and detection method (Otsu, fixed), run a joint least-squares fit with:
   - one offset per sensor/orbit;
   - a linear trend;
   - annual and semi-annual harmonics;
   - one linear glint slope per optical sensor (S2, Landsat).
3. Pooled slope = the **median of site slopes** per sensor and method. A site's slope is left out if it has fewer than 40 images of that sensor, a glint standard deviation below 0.005, or season/offset/trend explaining more than **90%** of its glint variation. The interval comes from 2000 bootstrap resamples of sites.
4. Refit every site with its glint term removed using the pooled slope. 200 moving-block bootstrap replicates (60-day blocks), each with a pooled slope drawn from the site bootstrap, so the slope's uncertainty is carried into the timing and amplitude intervals.

## Tier G (a site's glint-aware cycle counts as resolved)

All of:
- ≥ 3 optical images (S2 + Landsat, glint ≤ 0.15) in every month Apr–Sep;
- 95% timing interval ≤ 3 months and p < 0.01;
- Otsu and fixed-threshold timings within 1.5 months;
- the annual amplitude of the removed glint term ≤ the remaining annual amplitude (correction share ≤ 1).

## Validation (decides how the result is used)

- **V1, reproduce the strict result:** at the strict tier A sites, the glint-aware narrowest month is within 1.5 months of the strict one at **≥ 80%** of sites.
- **V2, agree where the strict fit is well determined:** at all sites with optical summer coverage and a pinned strict timing (`optical_cov_ok` and `timing_ok` in Table 4), glint-aware within 1.5 months at **≥ 80%** of sites.
- **V3, the pooled slope transfers:** split the sites in two halves (alternate sites by ID). Estimate the pooled Otsu slope on one half and apply it to the other, both ways, for each sensor. The median remaining glint slope on the test half must be ≤ **25%** of its uncorrected median.

**Decision:**
- If V1, V2 and V3 all pass, tier G is the paper's main regional result, and strict tier A is shown as the confirmation.
- If any one fails, the glint-aware fit is reported only as an exploratory sensitivity analysis. The strict result stays the main result, and the failure is reported.

## Reporting commitments

- Report V1–V3 with their numbers and pass/fail, Table S16 (pooled slopes) and Table 05 (all sites), whatever they show.
- Main timing result: the share of resolved sites narrowest in Nov–Feb versus mid-Aug–Oct (the high-sea-level season), for tier G and for strict tier A side by side.
- The thresholds above (0.15, 90%, 40 images, 0.005, 3 images, 3 months, p < 0.01, 1.5 months, correction share 1, 80%, 25%) are not changed after seeing 05b's results. Any further variant is reported as a labelled sensitivity test, never as a replacement.
- The waves vs sea level attribution (notebooks 06–07) uses the site set this decision selects.

## Deviations

(none)

---

## Results (notebook 05b, run 15 December 2026, after these rules were recorded)

Run exactly as specified: all thresholds as above, cs_common 0.6.0, 243 sites.

**Pooled glint slopes (Table S16)**, shoreline shift for open water 0.05 brighter (negative = landward):

| Method | Sensor | Sites | Shift (m) | 95% interval of slope (m per unit) |
|---|---|---|---|---|
| Otsu | S2 | 237 | −5.7 | −120.8 to −102.8 |
| Otsu | Landsat | 240 | −7.1 | −152.3 to −132.4 |
| Fixed | S2 | 236 | +2.3 | 40.9 to 55.1 |
| Fixed | Landsat | 240 | +2.4 | 39.0 to 59.8 |

The two methods are biased in opposite directions: glint pulls Otsu shorelines landward and fixed-threshold shorelines seaward. Site-to-site spread is large (interquartile range 64–85 m per unit).

**Validation**
- **V1: PASS.** All 11 tier A sites reproduced within 1.5 months.
- **V2: PASS.** 43 of 45 sites with a well-determined strict fit agree within 1.5 months.
- **V3: PASS.** Median remaining Otsu slope on held-out sites: S2 −0.9 and +0.9 (from −113.6 and −112.7); Landsat −7.7 and +7.7 (from −148.1 and −140.4).

**Decision (by the rule above):** all three pass, so **tier G is the main regional result**, with strict tier A as confirmation.

**Tier G**
- 243 sites: summer coverage OK 243, timing OK 189, methods agree 178, correction share ≤ 1 at 84, **tier G 73**.
- By region: ABC 4, BAH 1, BLZ 2, COL 4, CRN 7, CUB 8, CYM 1, GTM 0, HIS 4, HON 6, JAM 2, LAN 3, LAS 4, MEX 6, PAN 4, PRV 6, SAP 0, TTO 8, VEN 3.

**Main timing result**

| Set | Sites | Narrowest Nov–Feb | Narrowest mid-Aug–Oct |
|---|---|---|---|
| Tier G | 73 | 55 (75%) | 6 |
| Strict tier A | 11 | 11 (100%) | 0 |

**Points to follow up (not changes to these rules)**
- The pooled Landsat Otsu shift (−7.1 m per 0.05) is larger than the blind check's −1.5 to −2 m. That check had only 12 images per level (±10 m), so the two do not conflict.
- Glint brightness may also vary with wind (wave set-up and run-up). To check in notebook 06: repeat the slope estimate with ERA5 wind speed as an extra covariate, as a labelled sensitivity test. *(Done in notebook 07, S1: pass; see the attribution doc.)*

---

## Blind seasonal-error check (notebook 02d, run 17 December 2026)

**Design**
- **Sites:** the 7 new extended-pilot sites.
- **Images:** 99, chosen only from images that entered the strict fit (notebook 05, glint ≤ 0.025), balanced by sensor and season.
- **Blinding:** the operator placed the waterline without seeing the date, site or method. The line started at a random offset of up to ±25 m.
- **Pass rule (set in the notebook before it was run):** the pooled summer-minus-winter difference may fake no more than 25% of the median annual amplitude, using fake amplitude ≈ 0.64 × |difference|.

**Data-quality issue and fix**
- In the first pass, 38 of 88 placed lines were saved exactly at their random start, so they recorded the start position, not a judgement.
- Those 38 answers were cleared, given new random starts, and redone. The other 50 answers were kept.
- The results below are from the corrected set: 88 lines placed and 11 "can't tell".
- First-pass result, superseded and kept only for the record: Otsu +1.5 m [−0.8, +7.5], 25%.

**Results (Tables S11–S12, Figure S8)**

| Method | Summer − winter error, pooled | 95% interval | Fake amplitude | Share of median A1 (3.85 m) | Verdict |
|---|---|---|---|---|---|
| Otsu (used) | +1.1 m | −1.5 to +5.1 m | 0.7 m | 18% | **pass** |
| Fixed | +2.9 m | +0.4 to +7.2 m | 1.8 m | 35% | caution |

- **Size of the error:** the median absolute error against the eye-placed waterline is 9.0 m for Otsu and 9.3 m for fixed, about one Sentinel-2 pixel.
- **Can't tell:** up to 20% of Landsat summer images, 0% of S2 summer images.
- **Direction:** both methods sit further seaward in summer than in winter. A bias like that would make beaches look narrower in winter, which is the same direction as the main finding. So it could inflate the measured cycle, not create the opposite one.
  - The Otsu interval includes 0.
  - At its upper end (+5.1 m), the bias could fake about 3.3 m, which cannot be ruled out with 88 images.
- **Per-site results:** only 4–8 images per season per site, so they are mostly noise. Two sites have intervals excluding 0 for Otsu:
  - BAH_0288: +4.5 m [1.3, 7.3]. This is the same beach as CUB_0125, kept as the duplicate.
  - MEX_0011: +7.5 m [3.0, 14.0].
- **ABC_0035** has no usable summer optical images.

**How it will be reported**
- The pooled Otsu result passes the pre-set rule.
- The paper reports the point estimate, the interval and the direction.
- A planned sensitivity test drops CUB_0125/BAH_0288 and MEX_0011 from tier G if they are in it.
