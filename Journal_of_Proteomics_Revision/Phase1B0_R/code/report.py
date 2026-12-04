from base import *
from collections import Counter

def main():
 a=read(O/'REAL_DESIGN_NUMERICAL_AUDIT.tsv')
 s={'rows':len(a),'regions':dict(Counter(r['region_full'] for r in a)),'status':dict(Counter(r['status'] for r in a))}
 for k in ['condition_full','max_condition_delete','roundoff_indicator_full','max_roundoff_indicator_delete']:s['max_'+k]=max(float(r[k]) for r in a)
 for k in ['n_complete','rank_full','min_rank_delete','rank_margin_full','min_rank_margin_delete','P_RSS_threshold_ratio_full','min_P_RSS_ratio_delete','SD_threshold_ratio_full','min_SD_ratio_delete','P_residual_variance_full','min_P_residual_variance_delete']:s['min_'+k]=min(float(r[k]) for r in a)
 for k in ['n_gene_case_deletions','n_unchanged_active_deletions','n_near_threshold_deletions','n_failed_deletions']:s['sum_'+k]=sum(int(r[k]) for r in a)
 assert len(a)==62320 and s['status']=={'PASS':62320}
 genes=[r['gene_id'] for r in read(A/'S2_DS3116_MEMBERSHIP.tsv')]
 cohorts=[]
 for c in sorted({r['cancer'] for r in a}):
  row={'cancer':c}
  for t in 'AB':
   d=[r for r in a if r['cancer']==c and r['representation']==t];assert {r['gene_id'] for r in d}==set(genes) and len(d)==3116
   row[t+'_nmin']=min(int(r['n_complete']) for r in d);row[t+'_nmax']=max(int(r['n_complete']) for r in d);row[t+'_active']=int(d[0]['n_gene_case_deletions'])+int(d[0]['n_unchanged_active_deletions']);row[t+'_max_condition']=max(float(r['condition_full']) for r in d)
  cohorts.append(row)
 support=[r for r in read(A/'results/AB_CASE_SUPPORT.tsv') if r['gene_id'] in set(genes)]
 for row in cohorts:
  d=[r for r in support if r['cancer']==row['cancer']];assert len(d)==3116
  row['AB_different_masks']=sum(r['identical_case_support']!='1' for r in d)
  row['A_only_gene_case_entries']=sum(len(list(filter(None,r['A_only_cases'].split(';')))) for r in d)
  row['B_only_gene_case_entries']=sum(len(list(filter(None,r['B_only_cases'].split(';')))) for r in d)
 s['AB_different_mask_gene_cancer_pairs']=sum(r['AB_different_masks'] for r in cohorts)
 s['cohorts']=cohorts
 checks=[]
 for f in sorted((O/'results').glob('*_MP_geometry_checks.tsv')):
  if not f.name.startswith('._'):checks+=read(f)
 s['MP_checks']=len(checks);s['MP_status']=dict(Counter(r['status'] for r in checks));s['MP_max_basis_gap']=max(float(r['M0_subspace_gap_double_MP100']) for r in checks);s['MP_max_P_gap']=max(float(r['P_unit_vector_gap_double_MP100']) for r in checks)
 assert set(s['MP_status'])=={'PASS'}
 b=read(O/'results/KERNEL_COST_BENCHMARK.tsv');s['small26_B199_seconds']=sum(float(r['all_RHS_projection_seconds']) for r in b[:26]);s['BRCA_perdraw_seconds']=float(b[-1]['seconds_per_draw']);s['total_active_twenty']=sum(r['A_active']+r['B_active'] for r in cohorts)
 s['small26_confirmation_kernel_seconds']=s['small26_B199_seconds']*2000*1999/199
 s['full20_perdraw_seconds']=s['BRCA_perdraw_seconds']*s['total_active_twenty']/109
 s['full260_confirmation_days']=s['full20_perdraw_seconds']*13*2000*1999/86400
 s['real20_B1999_minutes']=s['full20_perdraw_seconds']*1999/60
 (O/'qc/AGGREGATE_DIAGNOSTICS.json').write_text(json.dumps(s,indent=2))
 pcheck=read(O/'qc/PRODUCTION_KERNEL_JACKKNIFE_CHECKS.tsv');assert len(pcheck)==273 and all(r['status']=='PASS' for r in pcheck)
 err=max(float(r['absolute_error']) for r in pcheck)
 cfg=json.loads((O/'config/FROZEN_CONFIRMATORY_DESIGN.json').read_text());assert sha(O/'config/FROZEN_CONFIRMATORY_DESIGN.json')==(O/'config/FROZEN_CONFIRMATORY_DESIGN.sha256').read_text().strip()
 for name,value in cfg['kernel_sources'].items():assert sha(O/'code'/name)==value
 membership=sha(A/'S2_DS3116_MEMBERSHIP.tsv');canonical=hashlib.sha256(('\n'.join(sorted(genes))+'\n').encode()).hexdigest()
 assert membership=='b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206'
 assert canonical=='a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213'
 table='| Cancer | Complete cases A | Complete cases B | Active-case union | Max condition A | Max condition B | Different A/B masks |\n|---|---:|---:|---:|---:|---:|---:|\n'+''.join(f"| {r['cancer']} | {r['A_nmin']}–{r['A_nmax']} | {r['B_nmin']}–{r['B_nmax']} | {r['A_active']} | {r['A_max_condition']:.4f} | {r['B_max_condition']:.4f} | {r['AB_different_masks']} |\n" for r in cohorts)
 history='''The Phase0, Phase1A, Phase1A_R and Phase1B0 phase-owned manifests and payloads passed before/after SHA256 checks: 514 entries, including the four historical manifests themselves. This is not a rehash of all original acquisition files. No real protein-abundance matrix was opened. Thirty predictor input files were hashed before/after; GENCODE, principal mapping, historical analysis sources and all Phase1B0 frozen configurations were separately checked. See manifests/ and qc/HISTORICAL_CONFIGURATION_AUDIT.json.

The exact S2_DS3116 membership SHA256 is `b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206`; the sorted newline-terminated canonical gene list SHA256 is `a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213`. Original S2 remains the 3,126-gene target. S2_DS3116 remains POST_HOC_NUMERICAL_STABILITY_SENSITIVITY. No member was added or removed.

Historical development failures remain HC2–Rademacher 3/26, HC2–Mammen 6/26, HC3–Rademacher 4/26 and HC3–Mammen 6/26. Historical HC2–Rademacher independent validation remains 26/26 passing. These are separate evidence sets. The later passes do not erase the earlier failures. Historical master seed 2026112801 used domain20 for development,30 for independent qualification,40 for alternatives and601 for the three numerical examples. Exact old configs and their hashes are recorded in qc/HISTORICAL_CONFIGURATION_AUDIT.json; neither configs nor historical results were changed.'''
 boundary='''## Statistical interpretation boundaries

The analytic gene-level null reference is Beta(1/2, df_M1/2), with mean 1/(df_M1+1), for one added regressor under fixed, full-rank design and independent homoscedastic Gaussian errors. It is an assumption-based finite-sample reference. The mean observed partial R² minus the mean gene-specific analytic reference can remain a **descriptive analytic null-excess sensitivity**, retaining negative values and actual residual degrees of freedom. It is not empirical error calibration or an unbiased biological effect.

A synthetic empirical null describes the specified artificial data-generating process. A future real-data conditional null would condition on observed designs, masks, restricted fits/residuals and the selected stability set. Neither is the unconditional sampling distribution of the observed biological effect. Central 95% or99% null-reference intervals are not confidence intervals for that effect. Existing observed-effect Jackknife/Hartung–Knapp intervals retain their original meaning and are not replaced here.

Shared case weights preserve, in expectation conditional on the adjusted residuals, the within-case cross-gene second-moment products on intersecting masks: E[(a_gi W_i)(a_hi W_i)]=a_gi a_hi. This is a statement about adjusted residuals and verified second-order structure; it does not reproduce the full joint residual distribution, MNAR mechanisms, across-case dependence or uncertainty from selecting S2_DS3116. HC2 scales residuals and thus does not exactly preserve the unadjusted residual covariance. A/B share weights by stable case ID; differing case supports do not become paired estimates merely because gene membership is identical.

Any future REML calibration using fixed observed cancer-level Jackknife SEs and re-estimating tau² in every draw is **conditional calibration**. An equal-weight ten-cancer mean must also be reported. Missing cancer estimates must remain unavailable; a six-cancer substitute is not acceptable. This phase computes neither statistic from real protein outcomes. No inference about causality, isoform-specific protein abundance, protein functional loss or external predictive improvement is supported.'''
 def out(name,txt):(O/name).write_text(txt.strip()+'\n')
 out('REAL_DESIGN_CONDITION_REPORT.md',f'''# Real predictor-only numerical audit

Date:2026-11-28. Scope: all3,116 frozen genes, ten cancers, Literal A/B, plus every applicable case deletion. No protein outcomes were read. The process installed an open-file audit hook that rejects the protein-matrix path; only RNA isoforms, CNV, purity, annotations and frozen historical case-membership metadata were used. Protein-dependent complete-case support was reused as frozen metadata, not reconstructed from protein values. Thus support is conditioned upon, not independently revalidated against outcomes.

## Coverage and support

{table}

There are {len(a):,} full designs and {s['sum_n_gene_case_deletions']:,} informative within-gene case-deletion designs. An additional {s['sum_n_unchanged_active_deletions']:,} active-case deletions remove a case outside the gene's mask and leave its geometry unchanged. Case unions are the A/B union for that cancer; they do not assert identical A/B gene-level case support. Exact historical A-only/B-only/shared IDs determine each mask. There are {s['AB_different_mask_gene_cancer_pairs']:,} gene–cancer pairs with differing A/B case supports; numerical counts and A-only/B-only gene-case entry totals are in qc/AGGREGATE_DIAGNOSTICS.json. Identical case counts do not imply identical IDs. Predictor-only NPZ caches preserve these IDs and masks. Every combination contains exactly the same frozen3,116 genes. Minimum complete-case count is {int(s['min_n_complete'])}.

## Frozen boundaries

Let epsilon=2.220446049250313e-16, m=max(n,p), tau=m epsilon s_max, and kappa=s_max/s_min for the identical standardized design. Numerical rank counts singular values greater than tau. The screening indicator is [64m epsilon/(1−64m epsilon)]kappa. REGULAR means indicator≤1e-10; MODERATE means1e-10<indicator≤1e-8; HIGH means indicator>1e-8 while rank margin s_min/tau>10; NEAR_RANK_THRESHOLD takes priority when margin≤10. Any SD, raw-P residual-RSS or rank margin≤10 is separately flagged as approaching its historical threshold.

These machine-precision/size-based rules were frozen before the real audit in config/FROZEN_GEOMETRY_RULES.json. The indicator is a conservative screening heuristic, not a rigorous bound on partial-R² error. It is checked against high-precision calculations and cannot certify arbitrary responses with nearly zero restricted RSS. The new response guard is specified separately; real outcomes were not inspected to apply it.

## Results

All62,320 full designs are REGULAR and rank5. Maximum full-design condition number is {s['max_condition_full']:.12g}; maximum after any informative deletion is {s['max_max_condition_delete']:.12g}. Maximum screening indicators are {s['max_roundoff_indicator_full']:.6g} and {s['max_max_roundoff_indicator_delete']:.6g}. All deletions remain rank5. There are **zero** near-threshold full designs, zero near-threshold deletions and zero numerical eligibility failures.

The smallest full/deletion rank margins are {s['min_rank_margin_full']:.6g}/{s['min_min_rank_margin_delete']:.6g}; raw-P residual-RSS threshold ratios are {s['min_P_RSS_threshold_ratio_full']:.6g}/{s['min_min_P_RSS_ratio_delete']:.6g}; SD threshold ratios are {s['min_SD_threshold_ratio_full']:.6g}/{s['min_min_SD_ratio_delete']:.6g}. Minimum raw-P residual variances (RSS/n) are {s['min_P_residual_variance_full']:.6g}/{s['min_min_P_residual_variance_delete']:.6g}. These raw-scale values must not be confused with standardized-P residual variances in the synthetic adjudication.

Geometry-only selection of the three largest-condition full designs and the smallest P-residual threshold margin per cancer/representation produced {len(checks)} distinct high-precision checks (overlap deduplicated). All passed. Largest double/MP100 M0 subspace gap is {s['MP_max_basis_gap']:.6g}; largest P-unit-vector gap is {s['MP_max_P_gap']:.6g}. MP50/MP100 geometry was also compared. These are targeted independent numerical checks, not a high-precision recomputation of every real design or any real outcome.

The three historical problem designs have conditions approximately1.90e10,1.90e12 and1.90e13. They lie far outside the real predictor region observed here. Their numerical discrepancy cannot be assumed to explain the historical Type-I errors in regular simulation designs. No genes were deleted to obtain these audit results. Predictor numerical eligibility passes; outcome-dependent RSS eligibility and real-data bootstrap validity remain untested.

## Reproduction

code/launch_real.py runs code/real_designs.py with one-thread arithmetic and hash-checked per-cancer checkpoints. REAL_DESIGN_NUMERICAL_AUDIT.tsv supplies full singular spectra and worst-deletion spectra, worst-case IDs, rank and residual-variance margins. Per-cancer *_failures.tsv contain NO_RECORDS when empty. The audit took351.685 seconds and peaked at623,132,672 bytes RSS. Its output does not change any historical estimator.
''')
 out('NUMERICAL_KERNEL_SPECIFICATION.md',f'''# Version2 numerical kernel specification

Status: numerically qualified for fixed-input projection within the tested domain; bootstrap statistical qualification is pending. Implementation: code/kernel.py, sha256 `{sha(O/'code/kernel.py')}`. Geometry rules and source hashes are frozen separately from historical estimators.

## Identical inputs and estimand

Raw columns are [log2(G), principal-transcript proportion P, WES purity, CNV]. Each uses population SD and is standardized using the same rounded float64 matrix across every compared method. Add an intercept, giving X=[1,z_logG,z_P,z_purity,z_CNV]; M0 takes columns0,1,3,4. No algorithm-specific restandardization is permitted for a given fit. Deleting a case recomputes centering/scaling from the retained raw predictors, consistent with the historical rule. Fixed gene membership and denominator remain mandatory. Deleting a case outside a gene mask leaves that gene's fit unchanged.

Use the original SD eligibility rule SD_j>1e-8 max(1,max|x_j|), original rank cutoff max(n,p) epsilon s_max and original raw-P residual-RSS rule RSS_P>1e-18 max(1,P'P). A valid rank is necessary but is not a numerical-accuracy certificate. Do not tighten the historical rank rule to remove genes. Refer to the frozen dimension/epsilon screening regions in REAL_DESIGN_CONDITION_REPORT.md.

## Shared stable projection

For indicator≤1e-8, form a column-pivoted Householder QR basis Q0 for M0. Residualize standardized P against Q0 twice; normalize to unit v. For indicator>1e-8, construct Q0 and v with100-decimal-digit two-pass modified Gram–Schmidt on the **same float64 X**, then cast the accurate orthonormal vectors to float64. This computes high-precision geometry once per fixed design, not for every simulated outcome. Compare MP100 and float64 ranks using the same original cutoff; a disagreement stops the design. The original three designs pass that rank check, including all deletion fits.

Require max absolute Q0'Q0−I, Q0'v and v'v−1≤1e-12; require M0 leverage h_i<1−epsilon. Project every response through the same geometry: fitted0=Q0Q0'y; r0=y−fitted0, with one additional Q0 re-projection; t=v'r0; r1=r0−vt. Compute RSS0=r0'r0, RSS1=r1'r1, partial R²=t²/RSS0. This avoids subtracting independently fitted ill-conditioned predictions. Require |(RSS0−RSS1)/RSS0−partial R²|≤1e-10 and partial R²≤1+1e-10. Do not clip out-of-range estimates to hide failures.

Require finite inputs and RSS0>64n epsilon max(y'y,tiny). This is an explicit **new** response-accuracy domain restriction, not a retrospective change to historical results. If any raw-scale eligibility, rank, leverage, orthogonality, RSS or consistency check fails, retain NA and stop inference for that fixed target. No recursive removal, altered denominator or cancer substitution is permitted. Tiny synthetic response residuals may fail even with a well-conditioned design; no real response was inspected here.

## Independent reference and acceptance

MP50 and MP100 two-pass orthogonalization must agree within1e-35 in partial R² on the three reconstructed designs. A separate MP100 normal-equation/LU fit of M0 and M1 must agree with MP100 orthogonalization within1e-60. Normal equations are used only as an independent high-precision check, never as the production float64 solver. Each exact float64 input is converted directly to arbitrary precision; this does not recreate unrounded source measurements.

All compared implementations use the same X, synthetic y and RSS definition: NumPy SVD coefficients and SVD projectors, SciPy gelsd/gelss, pivoted QR, FWL, historical QR, new geometry and independent MP references. Explicit SVD cutoffs match the original max(n,p)epsilon rule. SciPy documents the singular-value cutoff and drivers in its [least-squares documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.lstsq.html); the [mpmath matrix documentation](https://github.com/mpmath/mpmath/blob/master/docs/matrices.rst) describes its arbitrary-precision linear algebra. Numerical results, not driver names, determine acceptance.

## Adjudication and Jackknife qualification

For epsilon perturbations1e-10,1e-12,1e-13, reference partial R² is approximately0.0005670791612078059,0.0005672695825487946,0.0005692131127002959. MP50/MP100 agree to better than1e-41; independent MP100 methods agree to better than1e-90. Neither historical QR nor ordinary SVD meets the1e-10 absolute agreement limit consistently. Original ranks remain5: the discrepancy is not caused by discarding singular values under the original threshold. Conditioning degrades the calculated subspace and coefficient-based fitted values; independent M0/M1 fits can amplify the problem.

The actual production class passed all3 full fits and270 deletion fits against the MP100 reference, maximum absolute partial-R² error {err:.6g}. Tests include rank agreement, restandardization and fixed-input projection. They do not recompute historical statistical Jackknife confidence intervals or establish bootstrap Type-I control.

One-ULP perturbation of a standardized CNV input changes reference partial R² by about2.76e-10,2.76e-8 and2.76e-7, respectively. A one-ULP P change in the tested location changes it by only about2e-20. These examples implicate near-collinear nuisance geometry and input sensitivity rather than a generally tiny residual P. High precision adjudicates a fixed rounded matrix; it cannot remove sensitivity to uncertainty in that input. The real-design audit finds no such condition-number region. Results and all synthetic M0 residuals are preserved in results/; historical estimates are untouched.
''')
 out('HC2_RADEMACHER_REQUALIFICATION_PLAN.md',f'''# HC2–Rademacher requalification plan

Recommendation: submit Version2 for one independent confirmatory design review. It is a candidate, not a currently qualified empirical-null method. No new statistical confirmation was executed in Phase1B0_R. Improved arithmetic resolves the numerical kernel issue; it has not been shown to resolve historical calibration failures.

## Immutable historical evidence

{history}

In particular, HC2–Rademacher development failures were B_fitted/A (rate.0666667,95% Wilson .0341653–.1260513), F_collinear/A (.075,.0399571–.1364092) and F_collinear/B (.0916667,.0519572–.1567085). Independent26/26 passing is promising evidence for another independent test, not a replacement for these failures. No four-method search will be repeated.

## Candidate generation

For each gene and representation, fit synthetic M0 with Version2 Q0; form HC2 residual a_gi=r0_gi/sqrt(1−h0_gi). Generate y*_gi=fitted0_gi+a_gi W_ci with Rademacher W in{{−1,+1}}, equiprobable. A stable case ID indexes weights shared across all genes and A/B; different cancer and outer/inner replicate indices have independent streams. Preserve original gene-specific masks. Use the same Q0/v to refit M0 and M1 on every generated outcome. Caching fixed-design bases is algebraically a refit, not reuse of observed coefficients as the bootstrap statistic.

## One prospective decision

Use all13 original null scenarios×A/B=26 cells, original12-gene synthetic panel and mask rule, unchanged error/coverage/failure gates. N_outer=2,000 and B_inner=1,999 are frozen before execution; new master2026112803 and separate seed domains are in CONFIRMATORY_SIMULATION_DESIGN.md. No optional stopping, extra replications until passing, gate relaxation or alternative method rescue is allowed. If a major cell fails, terminate the current HC2–Rademacher qualification application. If all pass, qualify Version2 only conditionally for the tested synthetic setting. Historical development failures remain permanently visible.

The 12 E_real_masks genes all have78 supported cases under the frozen rule. Preserve them; do not substitute a more convenient panel. This limits generalization to heterogeneous masks and says nothing about MNAR. The present full3116 predictor audit establishes geometric eligibility only. A separate future request would be needed for any full-target statistical extension or real-outcome calibration.

## Why continuation has value

The stable common-projection kernel now has an independently verified high-precision reference, and all real predictor designs occupy a regular numerical region. A single fixed confirmation can determine whether finite-sample reference distributions add useful robustness information beyond the analytic Beta mean in the specified synthetic designs. Failure would justify abandoning this method application, keeping the analytic null-excess descriptive and considering a descriptive publication route. The present evidence does not justify abandoning empirical calibration solely because of the resolved arithmetic discrepancy.

{boundary}
''')
 scenarios='\n'.join(f'{i+1}. {x}' for i,x in enumerate(cfg['scenarios']))
 out('CONFIRMATORY_SIMULATION_DESIGN.md',f'''# Prospective independent confirmation — frozen, not executed

Version:HC2_RADEMACHER_V2. Date:2026-11-28. Configuration SHA256:`{sha(O/'config/FROZEN_CONFIRMATORY_DESIGN.json')}`. Execution requires a subsequent human decision. All Phase1B1, real-data-bootstrap, CV, manuscript and public-archive authorizations remain FALSE.

## Primary design

Exactly the original26 qualification cells:13 DGPs×Literal A/B,12 synthetic genes each,90 cases except the frozen E_real_masks support. Preserve historical distributions, effect-free null generation, errors, masks, statistic and historical panel-selection rule. DGP definitions are the unchanged old engine source with SHA256 `{cfg['old_scenario_source_sha256']}` and old frozen plan `{cfg['old_frozen_plan_sha256']}`. A future driver must load those definitions without editing historical files, substituting the new RNG seed mapping and Version2 kernel in memory.

{scenarios}

The scientific gene target remains the frozen3,116 genes. The primary historical qualification panel is12 genes; passing it cannot establish statistical calibration for all3,116 genes,20 real design combinations or every missingness pattern. A thirteen-scenario×twenty-combination×3,116-gene expansion has260 cells and is a separate, much larger resource projection, not a silent change to this26-cell design.

## Randomness and fixed sample sizes

New master seed2026112803. NumPy SeedSequence keys: design [master,10,scenario_index]; synthetic outcome [master,1101,scenario_index,outer_index]; shared weights [master,1102,scenario_index,outer_index]. The complete inner weight matrix is generated from that outer weight stream with rows indexed by inner replicate and columns by stable case ID. A/B reuse it. Scenarios and outer replicates have independent streams. A future multicancer extension must add a stable cancer index to the key; it is not part of these26 historical cells. No historical development or independent-qualification stream is reused.

N_outer=2,000 and B_inner=1,999, fixed once. At true rejection probability.05, outer Monte Carlo SE is.0048734 and approximate95% half-width.00955. The initial precision target.01 requires about1,825 outer trials, rounded prospectively to2,000. Inner p-value MCSE near.05 is also approximately.0048734 with2,000 denominator and resolution.0005; a target.005 requires at least1,900 draws/denominator, rounded prospectively. These are planning approximations; report exact Wilson intervals on realized counts, not normal intervals alone. Neither quantity establishes biological validity or removes finite inner-MC randomness.

## Unchanged qualification gates

For each outer synthetic outcome use T=mean gene partial R² with the fixed panel denominator. Compute p=(1+#{{T*≥T}})/(B+1), reject when p≤.05. Report rate and per-cell95% Wilson interval. Require Wilson upper≤.12, Wilson lower≤.075 and Wilson upper≥.025. These are the original permissive inflation/conservatism screens, not equivalence to exactly5% or familywise guarantees. All26 cells must pass.

For central95% bootstrap null-reference coverage, use the historical quantile/interpolation rule and count whether the observed null statistic falls inside the central null interval. Require Wilson lower≤.95 and upper≥.90. Preserve the old definition even though it is a reference-interval diagnostic, not confidence-interval coverage for a biological effect. Zero numerical failures are allowed. Record mean, median,95%/99% null quantiles, empirical p-values, Monte Carlo uncertainty and failures without dropping draws or genes. Shared-weight dependence checks and A/B stream checks remain diagnostic prerequisites; do not reselect a method on them.

If any cell or numerical prerequisite fails, terminate the current candidate application. Do not increase N/B, change thresholds, choose a runner-up method, revise masks or omit a scenario. Hard resource interruption resumes the same planned trials; it is not a statistical pass or fail. A later all-pass conclusion would be Version2 conditional qualification only; all old failures must remain reported.

## Execution and checkpoint specification

One arithmetic thread; stream inner outcomes in blocks of at most25; store summaries/counts and full random seed indices. Atomic checkpoints every50 outer trials, with config, engine/kernel, input-mask and completed-block hashes. Resume only matching hashes, with exact remaining outer indices; never skip an invalid trial. Validate first resumed block against deterministic seed replay. Three-GiB memory stop and four-hour wall budget are frozen; a resource stop preserves incomplete cells as NA. No trial-dependent extension of the budget or simulation count is permitted.

The present phase implemented the kernel and deterministic timing checks, not a new expanded statistical runner or any of these2,000×1,999 confirmation trials. Before future execution, review this design, implement a thin runner against the pinned engine, verify seed/mask equivalence and checkpoint replay, and obtain explicit authorization. The 26-cell candidate design is feasible within the planning budget; the full260-cell extension is not under the current implementation.

{boundary}
''')
 small=s['small26_confirmation_kernel_seconds'];big=s['full260_confirmation_days'];real=s['real20_B1999_minutes'];active=s['total_active_twenty'];gb=1999*3116*active*8/1e9
 out('COMPUTATIONAL_RESOURCE_ESTIMATE.md',f'''# Computational resource estimate

Planning only. No expanded confirmation or real-outcome bootstrap ran. Measurements use one arithmetic thread, Python3.11, NumPy2.4.6, SciPy1.17.1 and mpmath1.3.0 on this host. Timing-only responses are deterministic sin/cos vectors and ±1 patterns, not real proteins or a statistical empirical-null experiment. See results/KERNEL_COST_BENCHMARK.tsv. They benchmark numerical projection, not p-value calibration.

## Measurements and extrapolation

The26 original synthetic cells (12 genes,90 cases except E78) took {s['small26_B199_seconds']:.6f} seconds in aggregate for199 deterministic RHS per cell. A real BRCA predictor-only geometry with3,116 genes and109 active cases took.175385 seconds to prepare and.160353 seconds to project11 synthetic RHS, or {s['BRCA_perdraw_seconds']:.8f} seconds per draw. Predictor-only20-combination geometry auditing, including all deletions and targeted MP checks, took351.685 seconds, peak.580GiB RSS. The timing script's peak was.150GiB. Timings are brief samples; extrapolations are not runtime confidence intervals.

{table}

Sum of active-case union sizes across20 combinations is {active}; actual per-gene complete supports vary as above. For conservative projection, scale the BRCA per-draw time by this active-case total/109, giving {s['full20_perdraw_seconds']:.6f} seconds per20-combination draw. This uses union cases and overcounts missing gene-case entries. It assumes comparable overhead and no extra MP-dominant synthetic designs; it excludes external load variability, full per-draw Jackknife SE computation and end-to-end REML fitting overhead.

| Planned scope | Fixed workload | Projection-only baseline | Planning allowance | Status |
|---|---|---:|---:|---|
| Original primary confirmation |26 cells×12 genes×2,000 outer×1,999 inner | {small/60:.2f} min |2–5× baseline: {small*2/60:.1f}–{small*5/60:.1f} min, plus setup/checkpoint/diagnostic allowance up to4h | Feasible for review; not executed |
| Full-target scenario extension |13 scenarios×20 combinations×3,116 genes×2,000 outer×1,999 inner | {big:.2f} days |2–5× baseline: {big*2:.1f}–{big*5:.1f} days | Outside4h budget; not authorized |
| One future real-data conditional reference |20 combinations×3,116 genes×1,999 inner; no outer or13-scenario multiplier | {real:.2f} min |2–5× projection: {real*2:.1f}–{real*5:.1f} min plus data/preparation/REML overhead | Resource projection only; real-outcome access not authorized |

The2–5× allowance is an explicit engineering safety factor, not measured statistical uncertainty. Nonlinear high-precision geometry costs or nested Jackknife refitting would invalidate this simple scale-up. Do not call the full3,116-gene×260-cell confirmation feasible on this budget. Substantial vectorization, additional compute or a separately reviewed scope/resource decision would be required; none was undertaken. Small-panel success would not resolve that validation gap.

## Memory and disk

Use float64 predictor arrays, masks and cached Q0/v, then one case-weight vector shared across genes. At3,116×109 cases, a single25-RHS array requires about64.8MiB; several working arrays fit below3GiB when processed one cancer/representation at a time. Actual peak must be measured before any new full-target statistical run; the measured predictor audit used.580GiB. Small-panel confirmation can operate well below1GiB, with3GiB as the hard stop.

Materializing all20 combinations×1,999 draws would require about {gb:.2f}GB for **one** outcome array alone at union-case sizes; storing this for13 scenarios×2,000 outer trials would require about {gb*13*2000/1e6:.3f}PB. Do not materialize it. Keep block-level moments, rejection/coverage counts, numerical failures, seed indices and optional cancer-level statistics. For26×2,000 rows, allow<100MB summary/checkpoints and1GB temporary headroom; for260×2,000 summary rows allow<1GB summaries and2GB headroom. These caps assume no per-gene/per-inner result dumps. Existing predictor caches belong to this audit and are separate from future runtime scratch needs.

## Precision and resume

At5% error probability, N=2,000 gives MCSE.0048734 and approximate95% half-width.00955. B=1,999 gives p resolution.0005 and near-threshold binomial MCSE about.0048734. All counts and Wilson intervals must be reported. Atomic50-outer checkpoints pin configuration/source/mask hashes and RNG keys; interrupted runs replay the same unfinished block. No adaptive extra repetitions are allowed. Resource exhaustion yields PARTIAL_RESOURCE_STOP with incomplete cells retained, not an artificially completed analysis.
''')
 gates=[
 ('G1','PASS','514 historical hashes before/after; membership/canonical/configuration/predictor hashes unchanged'),
 ('G2','PASS_NEW_KERNEL_ONLY','Three fixed-input discrepancies adjudicated; historical QR and ordinary SVD not accepted as universal references'),
 ('G3','PASS_FIXED_INPUT','MP50/100 and independent MP100 QR/LU converge; input-rounding sensitivity remains'),
 ('G4','PASS_PREDICTORS_ONLY',f"62320 full designs; {s['sum_n_gene_case_deletions']} informative deletions; zero near-boundary/failures; real outcomes untested"),
 ('G5','PASS_NUMERICAL_IMPLEMENTATION',f'273 production full/deletion checks; max error {err:.6g}; not a statistical bootstrap qualification'),
 ('G6','CANDIDATE_ONLY','Historical development failures preserved; one new Version2 confirmation is justified, no current statistical qualification'),
 ('G7','FEASIBLE_26_CELL_PLAN_ONLY','Fixed N2000 B1999; original26 cells within4h planning budget; full260-cell3116-gene extension outside budget'),
 ('G8','CONTINUE_CONDITIONALLY','Finite-sample sensitivity value; keep analytic null-excess descriptive; review confirmation before execution')]
 write(O/'PHASE1B0_R_GATE_DECISIONS.tsv',[dict(gate=g,status=t,evidence=e,final_decision='READY_FOR_PHASE1B0_CONFIRMATORY_REVIEW',execution_authorized=False) for g,t,e in gates])
 out('PHASE1B0_R_EXECUTIVE_REPORT.md',f'''# Phase1B0-R executive report

Date:2026-11-28. Project:CPTAC-Transcript-Usage-Protein-Abundance. Target:Journal of Proteomics. Parent:LIMITED_REDESIGN.

**Decision: READY_FOR_PHASE1B0_CONFIRMATORY_REVIEW.** This is readiness to review a frozen, independent26-cell synthetic qualification plan. It is not a bootstrap-method pass, a full-target statistical qualification, approval to execute confirmation or authorization for Phase1B1. The3,116-gene×20-combination×13-scenario extension exceeds the present compute budget and remains a separate unresolved validation scope.

## Answers to the six required questions

1. **The three QR/SVD discrepancies are resolved for the exact fixed float64 inputs.** Both ordinary QR and SVD implementations deviate from independent high-precision references. MP50/100 and100-digit orthogonalization versus independent LU agree. The new common-projection kernel, using100-digit geometry when indicated, passes the three full fits and270 case-deletion refits. Input sensitivity persists in the near-collinear artificial examples; high precision cannot recover unrounded data.
2. **The reference supports the shared M0/P projection with high-precision geometry fallback.** It does not support choosing SVD or QR simply by algorithm name. All original problem designs have rank5 under the unchanged rule. That rank rule alone is too permissive as an accuracy certificate; retain it for historical eligibility and add a separate precision guard rather than pruning genes.
3. **Zero real designs approach the frozen numerical boundary.** All62,320 full predictor designs and {s['sum_n_gene_case_deletions']:,} informative deletion designs pass. Maximum condition numbers are {s['max_condition_full']:.6g} full and {s['max_max_condition_delete']:.6g} deletion, compared with about1.90e10–1.90e13 in the artificial examples. Every full design is REGULAR. This is predictor-only eligibility; real outcome-dependent guards were not evaluated.
4. **HC2–Rademacher warrants one formal independent confirmation of Version2.** It remains a candidate. The three historical development failures and later26/26 independent passes are both preserved. A new kernel does not explain away old statistical failures. Freeze the original26 cells, new independent seeds,2,000 outer trials and1,999 inner draws; no confirmation ran this phase.
5. **There is no present numerical reason to abandon all empirical calibration.** A future failed confirmation terminates the current HC2–Rademacher qualification application. Full-target calibration also requires a separately reviewed validation/resource scope; small-panel success alone cannot qualify all3,116 genes and missingness patterns.
6. **Retain analytic null-excess as descriptive sensitivity.** It remains assumption-based, preserves negative values and actual residual degrees of freedom, and must not be called empirically calibrated or a biological effect.

## Historical integrity

{history}

## Gate decisions

| Gate | Status | Evidence |
|---|---|---|
'''+''.join(f'| {g} | {t} | {e} |\n' for g,t,e in gates)+f'''
## What was done and what remains

The exact three original synthetic designs, their raw/standardized matrices, singular spectra, M0 residuals, RSS values, partial R², ULP sensitivity and deletion tests are preserved under results/. Actual production-kernel comparison error is at most {err:.6g}. Real predictor reconstruction reused frozen support metadata without opening protein outcomes. All20×3,116 gene memberships were checked; no historical statistics were recomputed or overwritten.

The new source and geometry/confirmation configurations are frozen and hash-linked. Resource estimates include the original26-cell plan, the separate260-cell full-target extension and a hypothetical single real-data bootstrap, clearly separated. Timing checks used deterministic synthetic right-hand sides only. Statistical confirmation, real empirical calibration, CV, manuscript rewriting and archive updates did not run.

## Deliverables and review boundary

The ten requested root deliverables are present. Machine-readable evidence, protected-history comparisons, source code, frozen configs and predictor-only caches are organized below this phase directory. SHA256_MANIFEST.tsv hashes every non-AppleDouble payload and marks its own row SELF_EXCLUDED. See REAL_DESIGN_CONDITION_REPORT.md, NUMERICAL_KERNEL_SPECIFICATION.md and CONFIRMATORY_SIMULATION_DESIGN.md for scope and acceptance details.

Human review is the next step. PHASE1B1_AUTHORIZATION=FALSE; REAL_DATA_BOOTSTRAP_AUTHORIZATION=FALSE; CROSS_VALIDATION_AUTHORIZATION=FALSE; MANUSCRIPT_REWRITING_AUTHORIZATION=FALSE; PUBLIC_ARCHIVE_UPDATE_AUTHORIZATION=FALSE. Work stops after this phase.

{boundary}
''')
 print(json.dumps(s,indent=2));print('REPORTS_COMPLETE',flush=True)

if __name__=='__main__':main()
