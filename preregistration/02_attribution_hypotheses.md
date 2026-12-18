> Exported unedited on 18 December 2026 from the project's working record (originally `claude/carib_seasonal_attribution_hypotheses.md`). Rules were recorded before the analysis they govern was run; amendments, deviations and results were appended later, each with its date.

# Caribbean beach seasonality: attribution hypotheses (notebook 07), written before the forcing data were seen

Recorded 15 December 2026, after notebook 06 was built and before it was run on real data, so neither of us has seen the forcing yet. Amended the same day, still before notebook 06 was run, to add H5, H3b, the detection-limit report and the storm-window sensitivity (see "Amendments" at the end). Notebook 07 must test exactly these hypotheses and report all of them, whatever the results. Any change after notebook 06 has run is logged at the end as a deviation, with its reason and date.

## Site sets (fixed by `claude/carib_seasonal_05b_rules.md`)

- **Main:** tier G, the 73 sites from the glint-aware fit (Table 05).
- **Confirmation:** strict tier A, the 11 sites (Table 04). Every test on tier G is repeated on it, and the result reported, even where the sample is too small for significance.
- **All sites:** the 243 study sites. H3b, H5 and the detection-limit report use them, because tier G favours large cycles and a purely passive sea-level response would be small (see "Why all sites").

## Forcing (notebook 06, Table S17)

- **Shore-normal wave power Pn:** ERA5 hourly, 0.49·Hs²·T × cos(wave direction − seaward normal), onshore only. Taken at a point 20 km offshore along the beach normal, or 40 or 70 km if the nearest wave cell is land.
- **Sea level:** DUACS monthly sea-level anomaly, nearest ocean cell, 2013 to Oct 2024.
- **Onshore wind:** ERA5.
- **Seasonal timing:** month of the maximum of the annual harmonic of each monthly series.
- **Our shorelines:** tide-corrected with FES2022 *without* the Sa/Ssa constituents, so any passive response to seasonal sea level is still in the shoreline cycle and can be tested.
- **Monthly shoreline series (H3, H3b, H5):** each site's monthly mean glint-corrected shoreline anomaly (Otsu; notebook 05b method and pooled slopes). A month counts only if it has at least 2 optical images.

## Hypotheses

**H1. Waves, not sea level, set the timing.** At tier G sites, the narrowest month is closer (on the 12-month circle) to the month of maximum shore-normal wave power than to the month of maximum sea level.
- Test: one-sided paired Wilcoxon signed-rank test on d_sea − d_wave, where d is the circular distance in months.
- Supported if p < 0.05 **and** the median d_wave ≤ 2 months.
- Also reported: the same test with onshore wind in place of waves.

**H2. Passive flooding by seasonal sea level cannot explain the cycle.** The passive prediction for each site:
- shoreline amplitude = sea-level annual amplitude ÷ beach slope (slope from notebook 05);
- narrowest month = the month of maximum sea level.

Supported if **both** hold:
- the observed amplitude A1 exceeds the passive amplitude at ≥ 75% of tier G sites;
- the observed narrowest month is within 1.5 months of the passive one at < 25% of tier G sites.

**H3. Waves move the shoreline beyond the shared calendar.** Month-to-month, not just in the average year:
- Data: remove each site's monthly climatology from the shoreline, Pn and sea level, leaving year-to-year departures.
- Model: pooled regression of shoreline departure on standardised Pn (mean of the same and previous month) and standardised sea level (same month), with site fixed effects, on tier G sites.
- Interval: 95% from 2000 bootstrap resamples of whole sites.
- Supported if the Pn coefficient is negative (more onshore wave energy, narrower beach) and its interval excludes 0.
- Also reported: the sea-level coefficient and its interval.

**H3b (secondary). The same regression on all 243 sites.** Same model and interval. Reports both coefficients, so a sea-level effect is visible even where single sites' cycles are too small to resolve.

**H4 (descriptive, no test).** Narrowest month by beach orientation (N-, E-, S-, W-facing) and reef setting: circular mean, spread and counts.

**H5. Which force dominates at each beach (all 243 sites, descriptive classification).**
- Data and model: each site's full monthly shoreline series (seasonal and year-to-year variation together) regressed on standardised Pn (mean of the same and previous month), standardised sea level (same month) and a linear trend.
- Interval: 95% from a moving-block bootstrap over months (12-month blocks, 2000 replicates).
- Requirements: at least 48 valid months. If Pn and sea level correlate with |r| > 0.8 at the site, it is "unresolved (forces move together)".
- Classes (W = Pn coefficient negative with interval excluding 0; S = sea-level coefficient negative with interval excluding 0):

  | Class | Condition |
  |---|---|
  | wave-dominated | W only |
  | sea-level-dominated | S only |
  | mixed | both W and S; report which standardised coefficient is larger |
  | opposite sign | either coefficient positive with interval excluding 0 (reported separately) |
  | unresolved | neither |

- Reported: counts and shares of each class, for all sites, tier G and strict tier A, and a map. The 6 tier G sites narrowest mid-Aug–Oct are listed with their class.

## Detection limit (reported, no test)

- **What we can resolve:** the smallest A1 among tier G sites and its 10th percentile.
- **Expected passive cycle:** sea-level annual amplitude ÷ beach slope, at every site.
- **Number of sites below the limit:** sites whose expected passive cycle is below the tier G 10th percentile. A sea-level-driven cycle there could exist and still be too small for us to see.
- **Why the other sites failed:** for non-tier-G sites, the share failing on each tier G criterion (timing, methods, correction share).
- **Purpose:** so the paper can state what "not seen" means and does not imply that sea level plays no role.

## Check of the glint correction (S1)

- Method: re-estimate each site's glint slopes with ERA5 wind speed at the image time (nearest hour) as an extra covariate, then pool as in 05b.
- If the pooled Otsu slope changes by less than 25% for both sensors, the correction stands.
- If not, rerun 05b with the wind-adjusted slopes as a labelled sensitivity test, and report whether V1–V3, the tier G count and H1–H3 change.

## Storm-window sensitivity (S2)

- Hurricane season (Aug–Oct) coincides with high seasonal sea level. Removing images up to 45 days after storms within 300 km thins Sep–Oct data at some sites.
- Method: rerun the glint-aware fits keeping the 05b pooled slopes, but without the IBTrACS storm windows. The Hurricane Melissa window (20 Oct 2025 onward) is still removed, because its damage would dominate the later record.
- Report whether the tier G count, the Nov–Feb vs mid-Aug–Oct shares, H1, H2 and the H5 class counts change.
- This is a labelled sensitivity test; the main analysis keeps the storm windows.

## How results will be worded

- **H1, H2 and H3 all supported:** "the seasonal cycle of Caribbean beaches is set by waves, not by sea level."
  - If H5 also finds sea-level-dominated beaches, the claim is qualified with their number, location and the H3b sea-level coefficient.
  - If the detection-limit report shows that many sites could hide a passive cycle below our resolution, the paper states this limit next to the claim.
- **H1 supported, H3 not:** the timing matches waves, but month-to-month links are not shown.
- **H2 not supported, or H5/H3b show a clear sea-level effect:** sea level contributes. We say where, at how many beaches, and how large (amplitude ratio and coefficient).
- **Any other outcome:** reported as found, with these same tests.

## Why all sites

A purely passive response to the 5–10 cm seasonal sea-level cycle on a slope of about 0.1 would move the shoreline only about 0.5–1 m. Tier G needs a tightly timed cycle larger than its glint correction, so it favours larger (often wave-driven) cycles. H1, H2 and H3 on tier G alone could therefore understate sea level's role. H3b, H5 and the detection-limit report do not depend on a site's cycle being resolved.

## Amendments (before notebook 06 was run)

- 15 December 2026: added H3b, H5, the detection-limit report, the storm-window sensitivity (S2) and the related wording. The reason was the concern that tier G is biased against small, sea-level-driven cycles. No forcing data had been seen.

## Implementation notes (written with notebook 07, before it was run)

These settle points the hypotheses above leave open. None changes a test or a threshold.

- **Standardisation (H3, H3b, H5):** Pn and sea level are standardised within each site, after the monthly climatology is removed for H3/H3b. Coefficients are therefore metres of shoreline per site standard deviation of the forcing.
- **Site fixed effects (H3, H3b):** done by removing each site's mean departure before pooling. Sites need at least 24 valid months to enter.
- **H5 class order:** "wave-dominated", "sea-level-dominated" and "mixed" are decided first. "Opposite sign" is used only when neither W nor S holds and at least one coefficient is positive with its interval excluding 0.
- **Strict tier A versions of H1 and H2:** these use the strict fit's narrowest month and A1 (Table 04), not the glint-aware fit's.
- **S1 comparison:** the verdict compares the wind-adjusted pooled slope with the 05b pooled slope (Table S16), as written. The change against a refit of the same images without wind is also reported. The pooling filter is the same as 05b's: a site's slope is used only where its seasonal R² ≤ 0.9. If S1 fails, the sensitivity refit (notebook 07 step 8b) does three things:
  - uses the wind-adjusted pooled Otsu slopes, and scales the fixed-threshold slopes by the same ratio;
  - reports V1, V2, the tier G count, H1 and H2;
  - does not rerun H3, which uses the monthly series.
- **S2 uncertainty:** the 05b pooled-slope uncertainty is carried through as a normal distribution matching the Table S16 95% interval. It approximates 05b's own site-bootstrap draws, which were not saved. S2 uses 200 bootstrap replicates per site, as 05b does.

## Deviations

- **15 December 2026, notebook 06 (forcing extraction), after forcing had been seen for 231 of 243 sites.**
  - What failed: ERA5 returned no wave data out to 70 km along the beach normal at 11 sites, because the normal points at nearby land or into a strait. These were HIS_0015, HIS_0093, HIS_0099, ABC_0011, VEN_0003, VEN_0006, VEN_0015, VEN_0115, BLZ_0090, BLZ_0143 and MEX_0004. A twelfth site, COL_0035, failed on a CDS server error.
  - Change: for sites without a valid point on the normal, the offshore point may now be rotated ±45° or ±90° from the normal, at 20 or 40 km, in that order. The rotation used is recorded per site in Table S17 (offset_deg). Pn is still projected on the beach's own seaward normal.
  - Effect: the 231 sites already fetched are unchanged, because the normal is always tried first. No hypothesis, test or threshold changes.
- **15 December 2026, notebooks 06–07: two sites without wave forcing.** HIS_0015 and VEN_0115 have no ERA5 wave cell in any direction tried (0% of hours with a wave height). They are left out of every wave-based test. H3b, H5 and the detection limit therefore use 241 sites, not 243. Neither site is in tier G or strict tier A.

## Results (notebook 07, run 15 December 2026)

All numbers are from the user's runs of notebook 07 (Table 06, Tables S18–S20). Steps 1–8 were run twice and gave the same results, except S1 (see below).

**Hypothesis tests.**

| Test | Sites | Result | Verdict |
|---|---|---|---|
| Timing | tier G | 55/73 narrowest Nov–Feb; 6 mid-Aug–Oct | |
| H1 | tier G | median 1.0 month from the wave-power peak vs 3.0 from the sea-level peak; p = 9.5e-08 | supported |
| H1, onshore wind | tier G | 1.5 vs 3.0 months; p = 0.00031 | supported |
| H1 | strict tier A (11) | 1.1 vs 2.7 months; p = 0.051 | not supported (same direction, misses p < 0.05) |
| H1, onshore wind | strict tier A | 1.3 vs 2.7 months; p = 0.074 | not supported |
| H2 | tier G | A1 above passive at 100%; timed like passive at 10%; median A1/passive 6.0 | supported |
| H2 | strict tier A | 100%; 18%; 6.1 | supported |
| H3 | tier G (73 sites, 6473 months) | waves −0.68 m [−0.96, −0.41]; sea level −0.19 m [−0.57, +0.20] | supported |
| H3 | strict tier A (11 sites) | waves +0.34 m [−0.05, +0.68]; sea level +0.12 m [−0.90, +1.55] | not supported (wave sign opposite, interval includes 0) |
| H3b | all sites (241 sites, 22143 months) | waves −0.30 m [−0.41, −0.19]; sea level −0.45 m [−0.61, −0.28] | supported; **clear sea-level effect** |

H3 and H3b coefficients are metres of shoreline per site standard deviation of the forcing departure; negative means narrower.

**H5 classes.**

| Class | All sites | Tier G | Strict tier A |
|---|---|---|---|
| wave-dominated | 55 | 24 | 2 |
| sea-level-dominated | 46 | 10 | 3 |
| mixed | 73 | 30 | 4 |
| opposite sign | 18 | 4 | 2 |
| unresolved | 48 | 5 | 0 |
| unresolved (too few months) | 1 | 0 | 0 |

The 6 tier G sites narrowest mid-Aug–Oct:

| Site | Region | Class |
|---|---|---|
| CUB_0059 | CUB | mixed |
| CUB_0073 | CUB | sea-level-dominated |
| CUB_0085 | CUB | sea-level-dominated |
| TTO_0036 | TTO | mixed |
| VEN_0006 | ABC | sea-level-dominated |
| BLZ_0151 | HON | sea-level-dominated |

**H4 (tier G).** Circular mean of the narrowest month (spread in brackets):

| Group | Sites | Mean month |
|---|---|---|
| N-facing | 34 | 1.0 (sd 1.3 months) |
| E-facing | 20 | 1.6 (sd 1.7) |
| W-facing | 8 | 1.1 (sd 1.7) |
| S-facing | 11 | 8.5 (sd 3.5) |
| Reef-fronted | 39 | 12.8 |
| Not reef-fronted | 34 | 1.6 |

**Detection limit.**
- Tier G A1 ranges from a minimum of 0.99 m; its 10th percentile is 2.51 m.
- The expected passive A1 has a median of 0.62 m. At 239 of 241 sites it is below the tier G 10th percentile.
- Share of non-tier-G sites failing each tier G criterion:

  | Criterion | Share failing |
  |---|---|
  | coverage | 0% |
  | timing | 32% |
  | methods agree | 38% |
  | correction share | 94% |

**Sensitivity tests.**
- **S1:** PASS in both runs; the second run is the one to report.

  | Run | Sites (S2 / Landsat) | Change in pooled slope, S2 | Change, Landsat |
  |---|---|---|---|
  | First | 154 / 160 | 13% | 12% |
  | Second | 233 / 238 | 10.5% | 8.6% |

  - In the second run, the refit without wind reproduces the 05b pooled slopes exactly.
  - The notebooks do not show why fewer sites matched hourly wind in the first run.
- **S2 (no storm windows):** essentially no change.
  - tier G stays at 73, with 55 (75%) narrowest Nov–Feb and 6 in Aug–Oct;
  - H1 and H2 stay supported;
  - H5 all-site counts become wave 54, sea level 45, mixed 80, opposite 14 and unresolved 48.

**Wording that applies under the rules above.**
- H1, H2 and H3 are all supported on tier G, so the main claim is that the seasonal cycle is set by waves.
- It must be qualified, because H5 and H3b show a clear sea-level effect:
  - 46 sea-level-dominated beaches (10 in tier G), plus 73 mixed;
  - the H3b sea-level coefficient, −0.45 m [−0.61, −0.28] per standard deviation, is larger than the wave coefficient across all sites;
  - 4 of the 6 autumn-narrowest tier G beaches are sea-level-dominated.
- The detection limit is stated next to the claim: a purely passive cycle (median 0.62 m) is below what the harmonic fit resolves at almost every site.
- The strict tier A results are reported as found, including H1 at p = 0.051 and the positive H3 wave coefficient. These are 11 sites.

## Post-hoc checks (added after the results above were seen; not pre-registered)

Notebook 07 step 11 adds four checks. They will be reported as post-hoc in the paper.

- **(a) Trend check:** H3 and H3b repeated with a linear trend removed from each series. The reason is that sea level rose through 2013–2024, so a shared shoreline trend could pass for a sea-level effect in H3b.
- **(b) Size relative to passive flooding:** the sea-level effect expressed as a ratio to passive flooding (predictor −Δη/slope, so 1 = passive). This answers "how large" under the wording rules.
- **(c) H5 classes by region.**
- **(d) Sites with no onshore wave power in any month:** listed, because they explain a runtime warning in H5.

**Post-hoc results (Table S19, Table S20).**

| Sites | Detrended | Waves (m per s.d.) | Sea level (m per s.d.) | Sea level ÷ passive |
|---|---|---|---|---|
| tier G | no | −0.68 [−0.96, −0.41] | −0.19 [−0.57, +0.20] | 0.35 [−0.57, 1.21] |
| tier G | yes | −0.62 [−0.82, −0.42] | −0.41 [−0.61, −0.22] | 0.89 [0.42, 1.40] |
| all sites | no | −0.30 [−0.41, −0.19] | −0.45 [−0.61, −0.28] | 0.90 [0.54, 1.24] |
| all sites | yes | −0.32 [−0.40, −0.25] | −0.42 [−0.50, −0.35] | 0.98 [0.80, 1.17] |

What the post-hoc checks show:
- **The sea-level effect is not a trend artefact.** Removing trends leaves it unchanged across all sites. At tier G, removing trends makes the sea-level effect clear (−0.41 m), so trend noise had masked it there.
- **The year-to-year sea-level effect is about the size of passive flooding** (ratio 0.98 [0.80, 1.17] across all sites).
  - This is measured against each site's beach slope from notebook 05. Those slopes come from the shoreline's response to tides.
  - So the result means: shorelines respond to monthly sea-level departures the way they respond to tides.
- **The waves effect also holds without trends.**
- **Sea-level-dominated beaches are relatively common in four regions:** ABC 6 of 12, MEX 5 of 12, VEN 6 of 18 and CUB 8 of 32.
- **Wave-dominated beaches are relatively common in two regions:** LAS 7 of 16 and HON 6 of 14.
- **Mostly opposite-sign or unresolved:** BLZ, with 8 of 11 beaches.
- **One site has no onshore wave power in any month:** LAS_0092, a beach facing away from all waves. Its H5 class rests on sea level alone.

**Draft reading for the paper (post-hoc, to be worded as such):**
- Waves make the large seasonal cycle: its timing, and its size of about 6 times passive.
- Sea level adds a smaller, passive shift of about the size flooding predicts. It is visible year to year at most beaches, and it dominates at low-energy coasts in the southern Caribbean and Yucatán.
