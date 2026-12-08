# Phase B – disclosed deviation: parse-failure check and CCD samples with used_by_agis_al=False

**Status: decided after seeing the data (post-data). Steve approved it on Dec 7, 2026 at about 6:58 PM ET ("Yes, apply the fix as a disclosed deviation and rerun").**
**Outcome of the rerun: still no verdict. 02_fit_v3.py aborted on the script's own fitter-hash check before it read any data (see "Rerun" below).**

## Trigger
autorun2 ran the frozen v2 fitter `phaseB/02_fit.py` at 4:49 PM ET on Dec 7, 2026, with `--data-dir data_dr4 --out writeup/phaseB_result.md --plot results/phaseB_fit.png`, after all 500 control files had arrived. The prereg, prereg_v2 and 02_fit.py hashes all matched. The run aborted with exit code 2:
```
ABORT: data_dr4/ctl_2068706633468803968.csv: 115/1040 samples failed to parse (>10%)
```

## Diagnosis (read-only), recomputed Dec 7 ~7:00 PM ET
Scope: the 500 controls used by the fit (the lowest 500 by source_id in controls_dr4.csv that have a ctl_*.csv) plus Tabby's file.
- CCD samples in total: 485,770. Counted as "failed to parse": **37,093**.
- **All 37,093 are CCD samples with used_by_agis_al=False.** Among the samples with used_by_agis_al=True (397,925), **0** failed to parse.
- The unused samples that failed have blank values. 27,550 of them are blank in scan_pos_angle, centroid_pos_al, centroid_pos_error_al, parallax_factor_al and obs_time_bary_corr. The other 9,543 are blank in scan_pos_angle, centroid_pos_al and centroid_pos_error_al. The other 50,752 unused samples parse fine and are skipped later anyway.
- The control that triggered the abort, ctl_2068706633468803968: 115 of 1,040 failed (11.1%). All 115 are unused. It has 218 unused samples, and 0 of its used samples failed.
- Tabby's file: 71 of 960 failed (7.4%). All 71 are unused. It has 162 unused samples, and 0 of its used samples failed.
- Under the frozen check, 39 of the 500 controls are over 10%. Under the used-only check, 0 of 500 controls and Tabby are over 10%.

## What changed and why
In `collapse()`, the frozen script adds every CCD sample to `total`. If a sample fails to parse, it adds it to `failed`, and only after that does it skip samples that are not used (line 59 runs before line 61). So Gaia's own "not used" samples, which are often left blank on purpose, count as parse failures. prereg_v2 says: "Use only CCD samples with used_by_agis_al=True".

**Approved change (and nothing more):** CCD samples with used_by_agis_al=False are left out of both the numerator (`failed`) and the denominator (`total`) of the 10% parse check. So the 10% check now applies to used samples only.

**Unchanged:** the samples that go into the fit, the model, the statistic, the tests, the thresholds (13.82 / control 99th percentile, 19.1), the gates including the 200-control minimum, the control set (500, lowest by source_id), the 10% threshold itself, the barycentric-range validation (which still runs on every sample), and the array-length-mismatch branch.

Check: I compared the per-transit collapsed data from the frozen script and from v3 for every file. The data was identical for all 462 files the frozen script got through. The other 39 controls are the ones where the frozen script aborted and v3 did not. So the deviation changes only whether the run stops. It does not change any input to the fit.

## Files and hashes
| File | sha256 |
|---|---|
| phaseB/02_fit.py (frozen v2, untouched) | 5e79d81632f8500472c4a57295ec2e59c8046582bc6aa2307e424adbab45e783 |
| phaseB/02_fit_v3.py (copy + this deviation) | bb00423dfaaaad6a537161854b4feeaa5c3380d62db9bbe49edbb1411eecfc1d |
| prereg_v2.md (untouched) | 432664ad096b266eb67546215240ea2cbf0fe5a5e8af8c6131d25197d21f4a33 |

The v3 hash is appended to results/hashes.txt with a dated label. The existing lines are kept.

Diff (frozen -> v3):
```diff
--- 02_fit.py	2026-12-02 16:19:29.514777200 -0500
+++ 02_fit_v3.py	2026-12-07 19:02:29.813453360 -0500
@@ -49,7 +49,8 @@
     total+=n; failed+=n; continue
    for j in range(n):
     v={k:a[j if len(a)>1 else 0] for k,a in arrays.items()}
-    total+=1
+    # v3 disclosed deviation (Steve approved 2026-12-07): CCD samples with used_by_agis_al=False are excluded from the parse-failure count
+    if v['used_by_agis_al'] not in ('false','f','0','0.0'): total+=1
     vals=np.array([number(v[k]) for k in keys if k!='used_by_agis_al'])
     valid_bool=v['used_by_agis_al'] in ('true','t','1','1.0','false','f','0','0.0')
     time,angle,y,err,pf,excess,corr=vals
@@ -57,7 +58,8 @@
     if real and np.isfinite(time) and np.isfinite(corr) and not (2456860<=jd<=2458870 and abs(corr/1e9)<=600):
      raise DataValidationError(f'ABORT: {path}: barycentric JD must be within 2456860..2458870 and |obs_time_bary_corr| <= 600 s (input ns); got JD={jd}, correction={corr/1e9} s')
     if not np.isfinite(vals).all() or not valid_bool:
-     failed+=1; continue
+     if v['used_by_agis_al'] not in ('false','f','0','0.0'): failed+=1
+     continue
     if v['used_by_agis_al'] not in ('true','t','1','1.0'): continue
     if err<0 or excess<0 or err*err+excess*excess<=0: continue
     groups.setdefault(row['transit_id'],[]).append([2455197.5+(time+sign*corr)/86400e9,np.deg2rad(angle),y,pf,1/(err*err+excess*excess)])
```

## Rerun (Dec 7, 7:02 PM ET)
Command: `phaseB/02_fit_v3.py --data-dir data_dr4 --out writeup/phaseB_result.md --plot results/phaseB_fit.png`, log in results/phaseB_rerun_v3.log.
```
ABORT: phaseB/02_fit.py hash mismatch or entry missing
Prereg hash match: True
prereg_v2.md hash match: True
02_fit.py hash match: False
rerun v3 done rc=2
```
Cause: `fitter_hash_status()` computes the sha256 of the file that is running (`__file__`) and compares it with the **last** `phaseB/02_fit.py` entry in results/hashes.txt (5e79d816…). When 02_fit_v3.py runs, `__file__` is the v3 file (bb00423d…), so the check fails and the script exits before `pipeline()` is called. prereg and prereg_v2 matched. This is the script protecting the frozen code. It is not a data problem, and it has nothing to do with the parse check.

No writeup/phaseB_result.md or results/phaseB_fit.png was produced. Per the instruction, no further changes were made. The hash guard in v3 was not edited, and hashes.txt was not changed to make v3 pass. Either of those would be a second post-data change and would need Steve's yes.

Possible ways forward (none done, all need Steve's decision):
(a) In v3 only, change the fitter self-check so it looks up a `phaseB/02_fit_v3.py` entry in hashes.txt (already appended) instead of `phaseB/02_fit.py`. This is a second disclosed deviation.
(b) Record the v3 hash as the last `phaseB/02_fit.py` entry in hashes.txt. This is **not recommended**: it would make the frozen 02_fit.py fail its own check.

## Second disclosed deviation (v3b): self-fingerprint check. Steve approved Dec 7, 2026 at about 7:12 PM ET
**Post-data:** this was decided after the first v3 run had aborted.

**Trigger:** the first v3 run, at 7:02 PM ET, aborted with rc=2 before reading any data: "ABORT: phaseB/02_fit.py hash mismatch or entry missing". `fitter_hash_status()` hashed the running file (`__file__` = 02_fit_v3.py, bb00423d…) and compared it with the last `phaseB/02_fit.py` line in results/hashes.txt (5e79d816…).

**Change (in phaseB/02_fit_v3.py only):** the self-check now looks up the `phaseB/02_fit_v3.py` entry. `hash_status()` uses the last matching line, so it picks up the latest v3 line, labelled "v3b". The prereg and prereg_v2 hash checks are unchanged. phaseB/02_fit.py is untouched and still passes its own self-check.

Diff (v3 -> v3b):
```diff
--- phaseB/02_fit_v3.py (v3, before v3b)	2026-12-07 19:02:29.813453360 -0500
+++ phaseB/02_fit_v3.py	2026-12-07 19:13:52.827525569 -0500
@@ -26,7 +26,7 @@
  return bool(matches and matches[-1]==sha(target))
 
 def fitter_hash_status(path):
- return hash_status(path,'phaseB/02_fit.py',__file__)
+ return hash_status(path,'phaseB/02_fit_v3.py',__file__)  # v3b disclosed deviation (Steve approved 2026-12-07 ~7:12 PM ET): check running v3 file against the latest phaseB/02_fit_v3.py line
 
 class DataValidationError(RuntimeError): pass
 
```

| File | sha256 |
|---|---|
| phaseB/02_fit.py (frozen v2, untouched) | 5e79d81632f8500472c4a57295ec2e59c8046582bc6aa2307e424adbab45e783 |
| phaseB/02_fit_v3.py, v3 (parse-check deviation only) | bb00423dfaaaad6a537161854b4feeaa5c3380d62db9bbe49edbb1411eecfc1d |
| phaseB/02_fit_v3.py, v3b (+ self-check deviation) | 990a98d55278b6eb742052473dbe450e60cf9cc3657c8ab339e8ea91bd36c79c |

### Rerun v3b (Dec 7, 7:14 PM ET), log results/phaseB_rerun_v3b.log
- First attempt, launched with the working directory set to phaseB/: FileNotFoundError for `data_dr4/tabby_dr4_source.csv`, rc=1. This was an operator path slip on my part, not a script or data problem, and nothing was written.
- Rerun from the project root with the same arguments: all three hash checks matched and rc=0.
- **Verdict: CLAIM EXCLUDED (strong).** All gates G1–G4 passed. Controls n=500, none excluded. Tabby N FoV=91.
- Outputs: writeup/phaseB_result.md (a provenance section was appended afterwards, saying it was produced by v3 under the two disclosed deviations) and results/phaseB_fit.png.
