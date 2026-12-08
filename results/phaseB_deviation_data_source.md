# Phase B – data-source and data-model deviations (documented 2026-12-05; analysis, thresholds and tests unchanged)

prereg_v2.md (sha256 432664ad…) and 02_fit.py (sha256 5e79d816…) are untouched. Neither forbids non-ESA sources; 00_PLAN_B.md names ARI/CDS/AIP mirrors as fallbacks for catalogue tables.

## Data sources actually used (anonymous, no sign-up, no installs)
| Product | Source | When (ET) | Notes |
|---|---|---|---|
| Tabby epoch astrometry (DataLink EPOCH_ASTROMETRY, 96 rows, 201,842 B) | ESA https://gea.esac.esa.int/data-server | 2026-12-05 15:31 | ESA DataLink is the only DR4 epoch-astrometry source; ARI mirror has only bright_source_epoch_astrometry (G<~3; 0 rows for Tabby) |
| gaia_source / all_source_astrometry / all_source_flags / NSS rows for Tabby and neighbour | ESA TAP (https://gea.esac.esa.int/tap-server/tap) and ARI Heidelberg TAP (https://gaia.ari.uni-heidelberg.de/tap) – both, files `*_ari.csv` are the mirror copies | 2026-12-05 15:12–15:33 | |
| Control candidate list (controls_dr4.csv, 1349 candidates; first 500 by source_id used) | see data_dr4/controls_source.txt (ESA) | 2026-12-05 15:32 | |
| Control epoch astrometry | ESA DataLink | in progress | |

## Consistency check (ESA vs ARI mirror, same source_id)
Tabby DR4 row identical on both (ruwe 0.96395403, parallax 2.231746597427422, astrometric_n_good_obs_al 798, 6-column spot check done 12-05); full comparison in data_dr4/*_ari.csv vs ESA files.

## Data-model adaptations (live DR4 differs from the draft model used when 01_fetch_dr4.py was written)
1. `astrometric_params_solved` does not exist in DR4 gaia_source; column is `astrometric_params`. Every DR4 source in the control region (1350 of 1350 with G 11.2–12.4, colour cut, RUWE<1.4) has value 95 (Tabby too), so the prereg control criterion "5-parameter solution (31)" is implemented as astrometric_params=95 (i.e. the standard DR4 solution). The fit itself still uses the 5-parameter M0 on epoch astrometry as frozen.
2. `astrometric_excess_noise_sig` and `duplicated_source` are not in gaia_source (duplicated_source taken from all_source_astrometry); not used by the decision rule.
3. Controls are selected ORDER BY source_id with has_epoch_astrometry='true' (all_source_flags) and the lowest 500 are used; same region, magnitude, colour and RUWE cuts as prereg Section 2.
4. Fetch scripts 01b_fetch_resilient.py and 01c_fetch_controls_parallel.py (new files; 01_fetch_dr4.py unchanged) add retries/parallelism only.

## Later deviation (2026-12-07)
Pointer: the parse-failure check deviation (CCD samples with used_by_agis_al=False excluded from the 10% parse check; phaseB/02_fit_v3.py, Steve approved 2026-12-07 ~6:58 PM ET) is documented in results/phaseB_deviation_parse_check.md.
