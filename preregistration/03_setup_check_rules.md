> Exported unedited on 18 December 2026 from the project's working record (originally `claude/carib_seasonal_setup_check_rules.md`). Rules were recorded before the analysis they govern was run; amendments, deviations and results were appended later, each with its date.

# Caribbean beach seasonality: wave setup and runup check (S3), rules written before it was built or run

Recorded 17 December 2026, before notebook 07b exists and before any shoreline has been corrected for waves. This test is added after the attribution results were seen (see `claude/carib_seasonal_attribution_hypotheses.md`), so the paper reports it as a post-hoc robustness test, labelled as such. Its rules are fixed here, before any result is seen.

## Why

Satellite waterlines sit higher on the beach when waves are bigger, because of wave setup and runup. Winter waves are larger, so part of the "narrow in winter" cycle and of the H3 wave effect could be a water-level artefact rather than sand movement.

The literature check (`carib_seasonality_literature.md`) shows three things:
- **The effect is real at these slopes:** a rough Stockdon estimate is about 1.3 m between winter and summer at slope 0.1, roughly a third of a 4 m cycle.
- **The correction can make steep, reflective and reef-lined beaches less accurate** (Konstantinou 2023; Mikkelsen 2026).
- **ERA5 overestimates nearshore waves at islands** (Mikkelsen 2026). So any ERA5-based correction is an upper bound, and the test brackets the effect instead of picking one correction.

## Corrections (three variants)

**Inputs, for every image in the main analysis (glint-aware fit, notebook 05b method):**
- ERA5 Hs and mean wave period (mwp), from the same ERA5 point as notebook 06, at the nearest hour (within 90 minutes).
- Peak period Tp ≈ 1.2 × mwp. This is an approximation: ERA5 peak period was not downloaded. A 10% error in Tp changes setup by about 5%.
- Deep-water wavelength L0 = g·Tp²/2π.
- β is the site's beach slope from notebook 05.

**Variants, by elevation z:**

| Variant | Elevation z | Source |
|---|---|---|
| A (lower) | 0.016·√(Hs·L0) | slope-invariant setup, as used at Waikīkī |
| B (benchmark) | 0.35·β·√(Hs·L0) | Stockdon 2006 setup, as in the Vos 2023 benchmark |
| C (extreme) | 1.1·[0.35·β·√(Hs·L0) + ½·√(Hs·L0·(0.563·β² + 0.004))] | Stockdon 2006 full R2% runup |

**Shift:** the shoreline is moved seaward by z/β, after the tide correction, the same way as the tide correction.

**Everything else is unchanged from the main analysis:**
- tides (FES2022 without Sa/Ssa), QC, storm windows, Hurricane Melissa window, glint cap 0.15;
- the 05b pooled glint slopes (Table S16), not re-estimated;
- 200 block-bootstrap replicates;
- the tier G criteria.

Sites without ERA5 waves (HIS_0015, VEN_0115) are excluded, as in the attribution.

## What is reported, for each variant

1. **Tier G:** count, and the share narrowest Nov–Feb and mid-Aug–Oct.
2. **Timing:** at the main analysis's 73 tier G sites, the share whose narrowest month stays within 1.5 months of the main result.
3. **Amplitude:** the median ratio of A1 after correction to A1 in the main analysis, at those 73 sites.
4. **Hypotheses:** H1 and H2 on the variant's tier G; H3 on the main tier G set; H3b on all sites.
5. **Passive sea-level ratio:** the post-hoc ratio to passive flooding (all sites, trends removed).

**Two subset checks, run on variant B only:**
- **Reef setting:** items 2–3 reported separately for reef-fronted and non-reef sites.
- **02d exclusions:** the main analysis repeated without MEX_0011 and CUB_0125 (the beach also listed as BAH_0288), the two sites where the blind check found a clear seasonal detection error. Reported: tier G Nov–Feb share, H1 and H3.

## Decision and wording

**The main result counts as robust to wave setup if, under variant B, all of these hold:**
- at least 80% of the main tier G sites keep their narrowest month within 1.5 months;
- the variant's tier G is still at least 60% narrowest in Nov–Feb;
- H1 and H3 (tier G) are still supported.

**Wording by outcome:**
- **Robust under B and C:** the paper says the seasonal cycle and the wave effect are not artefacts of wave-driven water level. It reports the median amplitude reduction under B as the share of the cycle that setup could explain.
- **Robust under B, not C:** as above. C is reported as an extreme bound that over-corrects. The paper notes that runup cannot be corrected image by image (wave phase unknown) and that ERA5 overstates island waves.
- **Not robust under B:**
  - the paper describes the result as seasonality of the satellite waterline, in which waves act through both sand movement and water level;
  - amplitudes are presented as upper bounds;
  - the claim that waves move sand seasonally is removed unless it holds under A.
- **Either way:** variants A–C are reported side by side in a supplementary table. The amplitude ratio is reported whatever it is.

These thresholds (80%, 60%, 1.5 months) are not changed after seeing results.

## Implementation notes (written with notebook 07b, before it was run)

- **Variant A is not always the smallest.** Its horizontal shift (0.016·√(Hs·L0)/β) is smaller than B's (0.35·√(Hs·L0), which does not depend on slope) only where β > 0.046. On gentler beaches A shifts more than B. The labels "lower" and "benchmark" describe the typical steep Caribbean beach, not every site. This changes no test.
- **Bootstrap draws:** the pooled-slope uncertainty is drawn from a normal distribution matching the Table S16 interval, as in notebook 07's S2.
- **Seasonal size of the correction:** reported per site as the annual harmonic amplitude of the shift, and its median at the main tier G sites.

## Deviations

(none)

---

## Results (notebook 07b, run 17 December 2026, after these rules were recorded)

Run exactly as specified on 241 sites (Table S21, Figure S14). The main analysis has 73 tier G sites, 55 (75%) of them narrowest Nov–Feb.

| Variant | Seasonal shift removed* | Tier G | Narrowest Nov–Feb | Mid-Aug–Oct | Main tier G timing kept | A1 ratio** | H1 | H2 | H3 waves (m per s.d.) | H3b sea level | Passive ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | 0.27 m | 68 | 48 (71%) | 7 | 100% | 0.96 | supported (p < 0.001) | supported | −0.59 [−0.85, −0.33] | −0.46 [−0.62, −0.29] | 0.99 [0.80, 1.17] |
| B | 0.47 m | 66 | 46 (70%) | 7 | 100% | 0.90 | supported (p < 0.001) | supported | −0.55 [−0.81, −0.28] | −0.47 [−0.63, −0.30] | 0.99 [0.80, 1.17] |
| C | 1.33 m | 60 | 26 (43%) | 18 | 94.5% | 0.79 | not supported (p = 0.47) | not supported | −0.28 [−0.53, −0.02] | −0.51 [−0.67, −0.33] | 1.00 [0.81, 1.19] |

\* Median annual amplitude of the shift at the main tier G sites.
\*\* Median ratio of the corrected to the main A1 at the main tier G sites.

H3b waves: −0.24 (A), −0.21 (B), −0.04 (C).

**Variant B by reef setting** (main tier G sites):

| Setting | Sites | Timing kept | A1 ratio | Shift A1 |
|---|---|---|---|---|
| Reef-fronted | 39 | 100% | 0.90 | 0.49 m |
| Not reef-fronted | 34 | 100% | 0.90 | 0.41 m |

**Without MEX_0011 and CUB_0125.** MEX_0011 was in tier G. The rerun gives tier G 72, of which 54 (75%) are narrowest Nov–Feb. H1 is supported (p = 1.5e−7). H3 waves are −0.72 m [−0.98, −0.45], supported.

**Decision (by the rule above): robust under B, not under C.**
- B passes all four tests: timing kept 100% (≥ 80%), Nov–Feb 70% (≥ 60%), H1 supported, H3 supported.
- C fails the Nov–Feb share (43%) and H1.
- C is reported as an extreme bound that over-corrects.

**Reading for the paper:**
- **The seasonal cycle and the wave effect are not artefacts of wave setup.** At the 73 tier G sites, removing Stockdon setup leaves every narrowest month within 1.5 months and shrinks the annual amplitude by a median 10%. So about a tenth of the measured cycle could be wave-driven water level rather than sand.
- **The passive sea-level ratio does not change with any correction** (0.99–1.00). The sea-level result is independent of the wave correction.
- **Variant C over-corrects.** Full R2% runup removes a 1.3 m seasonal shift on top of the setup. At the 73 main sites, 94.5% still keep their timing and H3 waves still holds (−0.28 m, interval excluding 0). But C's own tier G set shifts toward autumn-narrow sites, and H1 fails there.
- **How the paper words it:** C is an upper bound. Runup cannot be corrected image by image, because the wave phase at image time is unknown. ERA5 overstates island waves (Mikkelsen 2026). Even so, the paper states plainly that under full runup the winter-narrow share falls to 43% of that variant's resolved set.
