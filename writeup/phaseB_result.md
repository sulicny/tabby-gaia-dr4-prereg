# CLAIM EXCLUDED (strong)
Synthetic dry run: False. Prereg hash match: True.
Rule: prereg_v2 (supersedes v1)
prereg_v2.md SHA256: 432664ad096b266eb67546215240ea2cbf0fe5a5e8af8c6131d25197d21f4a33
prereg.md SHA256: c5374c6e41de69304483b3c1faba2804e66e57cf33240e7d0bf290e53e2eb5d6
02_fit.py SHA256: 990a98d55278b6eb742052473dbe450e60cf9cc3657c8ab339e8ea91bd36c79c
N FoV=91; median sigma=0.026438 mas; RUWE=0.96395403; chi2/dof=105.477/86; M0 diagnostic s2=1.2265.
Parallax fit=2.2323213 +/- 0.0049948; catalogue=2.2317466 +/- 0.0045128 mas.

|Window|S|S opposite|T|a mas|a/alpha_nom|node PA deg|M95 MJup|DETECT|EXCLUDE|WEAK-EXCLUDE|delta BIC|s2 W|s2 opposite|
|---|---:|---:|---:|---:|---:|---:|---:|---|---|---|---:|---:|---:|
|W1|0.0075|0.0910|13.8200|0.000521|0.0151|58.44|3.2905|False|True|True|9.0142|1.2556|1.2543|
|W2|0.0086|0.1140|13.8200|0.000559|0.0161|33.92|3.2879|False|True|True|9.0131|1.2555|1.2540|
|W3|1.1122|1.2608|18.3370|0.007393|0.1700|326.78|3.7721|False|True|True|7.9096|1.2393|1.2371|
|W4|1.0458|1.0682|17.2588|0.007082|0.1574|328.31|3.6152|False|True|True|7.9759|1.2402|1.2399|
|W5|1.0013|0.9632|17.0867|0.006916|0.1513|329.17|3.5460|False|True|True|8.0204|1.2409|1.2414|

Excluded control IDs: none.
Barycentric +/- sign diagnostic is weak: a sign flip need not fail G2.

|Gate|Pass|Cause / criterion|
|---|---|---|
|G1|True|>=60 FoV and RUWE<1.4|
|G2|True|parallax agreement within 3 combined sigma|
|G3|True|>=200 valid controls; FPR>1.5% raises T to max(13.82, control 99th percentile)|
|G4|True|both IPD values <= control 95th percentiles|

Controls n=500; median s2=1.1026.
|Window|FPR S>13.82|9.4 MJup recovery|median a_fit/alpha|
|---|---:|---:|---:|
|W1|0.0040|0.2160|0.9809|
|W2|0.0040|0.2340|0.9612|
|W3|0.0220|0.2680|0.9925|
|W4|0.0200|0.2480|0.9936|
|W5|0.0180|0.2580|0.9798|

Exploratory M1 delta BIC=8.508940553371755; Mfree (delta BIC, period d)=(np.float64(19.45026002218781), 597.0149253731344). BIC uses rescaled chi2; Mfree counts the searched period as a fifth added parameter.
NSS: no Tabby rows available.


Caveats: draft DR4 serialization/units and barycentric sign require Dec 2 verification; BJD TCB is used directly with the supplied transit anchor. Controls injection uses opposite-convention truth and is reported only. Bayesian limits use flat amplitude and uniform orientation; other parameters profiled. Null simulations are Gaussian, not a validation of real DR4 systematics. No post hoc changes to prereg.md.

## Provenance: produced by v3 under two disclosed post-data deviations
This result was produced by `phaseB/02_fit_v3.py` (sha256 990a98d55278b6eb742052473dbe450e60cf9cc3657c8ab339e8ea91bd36c79c, the "v3b" line in results/hashes.txt), not by the frozen v2 `phaseB/02_fit.py` (sha256 5e79d81632f8500472c4a57295ec2e59c8046582bc6aa2307e424adbab45e783, untouched). The line "02_fit.py SHA256" above is the sha256 of the running file, which is v3.
Both deviations were decided after seeing the data, and Steve approved each one:
1. Parse-failure check (approved Dec 7, 2026, ~6:58 PM ET): CCD samples with used_by_agis_al=False are left out of the 10% parse-failure check. The frozen run aborted on it at 4:49 PM ET: "ctl_2068706633468803968.csv: 115/1040 samples failed to parse".
2. Self-fingerprint check (approved Dec 7, 2026, ~7:12 PM ET): the v3 self-check compares the running file with the latest `phaseB/02_fit_v3.py` line in results/hashes.txt instead of the `phaseB/02_fit.py` line. The first v3 run aborted on it at 7:02 PM ET.
The model, statistic, tests, thresholds, gates, 500-control set and 200-control minimum are unchanged. Details: results/phaseB_deviation_parse_check.md. Run log: results/phaseB_rerun_v3b.log.
