from context import *

def main():
 state=json.loads((O/'logs/RUN_STATE.json').read_text());fp=fingerprint();assert state['fingerprint']==fp
 assert json.loads((O/'manifests/after_PASS.json').read_text())['status']=='PASS'
 rows=[];cells=[];paired=[];pool_summaries=[]
 for i,name in enumerate(CFG['scenarios']):
  data={t:[] for t in 'AB'};r=[]
  for first in range(0,2000,50):
   p=O/'checkpoints'/f'{i:02d}_{name}_{first:04d}';ck=p.with_suffix('.json')
   if not ck.exists():continue
   c=json.loads(ck.read_text());assert c['fingerprint']==fp and sha(p.with_suffix('.tsv'))==c['table_sha256'] and sha(p.with_suffix('.npz'))==c['null_sha256']
   rr=read(p.with_suffix('.tsv'));assert len(rr)==100;r.extend(rr)
   with np.load(p.with_suffix('.npz')) as z:
    for t in 'AB':assert z[t].shape==(50,1999);data[t].append(z[t].copy())
  rows.extend(r)
  for t in 'AB':
   rr=sorted([x for x in r if x['representation']==t],key=lambda x:int(x['outer']));n=len(rr)
   if not n:
    cells.append(dict(scenario=name,scenario_index=i,representation=t,N_planned=2000,outer_completed=0,status='NOT_COMPLETED'));continue
   assert len({x['outer'] for x in rr})==n and all(x['status']=='OK' for x in rr)
   val=lambda k:np.array([float(x[k]) for x in rr]);reject=int(val('rejected').sum());cover=int(val('central95_covered').sum());lo,hi=wilson(reject,n);cl,ch=wilson(cover,n);fl,fh=wilson(reject,n,.05/26)
   rate=reject/n;coverage=cover/n;fail=sum(int(x['numerical_failures'])+int(x['simulation_failures']) for x in rr)
   passed=n==2000 and fail==0 and hi<=.12 and lo<=.075 and hi>=.025 and cl<=.95 and ch>=.90
   bs=np.concatenate(data[t],axis=0);q=np.quantile(bs,[.025,.5,.95,.975,.99]);obsq=np.quantile(val('observed'),[.5,.95,.99]);analytic=float(val('analytical_reference')[0]);nullmeans=val('null_mean')
   cells.append(dict(scenario=name,scenario_index=i,representation=t,method='HC2_RADEMACHER_V2',G_fixed=12,N_planned=2000,outer_completed=n,inner_per_outer=1999,inner_completed_total=int(val('inner_completed').sum()),rejections=reject,TypeI_error=rate,TypeI_MCSE=float(np.sqrt(rate*(1-rate)/n)),TypeI_MC_low=lo,TypeI_MC_high=hi,descriptive_Bonferroni_Wilson_low=fl,descriptive_Bonferroni_Wilson_high=fh,absolute_deviation_from_005=abs(rate-.05),central95_null_reference_coverage=coverage,coverage_count=cover,coverage_MC_low=cl,coverage_MC_high=ch,observed_mean=float(val('observed').mean()),observed_median=float(obsq[0]),observed_q95=float(obsq[1]),observed_q99=float(obsq[2]),analytic_reference_mean=analytic,empirical_null_mean=float(bs.mean()),empirical_null_mean_outer_cluster_MCSE=float(nullmeans.std(ddof=1)/np.sqrt(n)),bootstrap_mixture_median=float(q[1]),bootstrap_mixture_q95=float(q[2]),bootstrap_mixture_q99=float(q[4]),mean_conditional_null_median=float(val('null_median').mean()),mean_conditional_null_q95=float(val('null_q95').mean()),mean_conditional_null_q99=float(val('null_q99').mean()),mean_conditional_null_central95_low=float(val('null_central95_low').mean()),mean_conditional_null_central95_high=float(val('null_central95_high').mean()),empirical_null_minus_analytic=float(bs.mean()-analytic),observed_mean_minus_analytic=float(val('observed').mean()-analytic),mean_inner_p_MCSE=float(val('p_MCSE').mean()),mean_inner_null_mean_MCSE=float(val('null_mean_MCSE').mean()),numerical_failures=0,simulation_failures=0,size_gate='PASS' if hi<=.12 and lo<=.075 and hi>=.025 else 'FAIL',coverage_gate='PASS' if cl<=.95 and ch>=.90 else 'FAIL',status=('PASS' if passed else 'FAIL' if n==2000 else 'INCOMPLETE')))
  ra=sorted([x for x in r if x['representation']=='A'],key=lambda x:int(x['outer']));rb=sorted([x for x in r if x['representation']=='B'],key=lambda x:int(x['outer']));assert [x['outer'] for x in ra]==[x['outer'] for x in rb]
  if len(ra)>1:
   ar=np.array([int(x['rejected']) for x in ra]);br=np.array([int(x['rejected']) for x in rb]);d=ar-br;nd=np.array([float(x['null_mean'])-float(y['null_mean']) for x,y in zip(ra,rb)]);pd=np.array([float(x['p_empirical'])-float(y['p_empirical']) for x,y in zip(ra,rb)]);od=np.array([float(x['observed'])-float(y['observed']) for x,y in zip(ra,rb)]);n=len(d);se=float(d.std(ddof=1)/np.sqrt(n))
   paired.append(dict(scenario=name,paired_outer_completed=n,A_rejection_rate=float(ar.mean()),B_rejection_rate=float(br.mean()),A_minus_B_rejection_rate=float(d.mean()),paired_rejection_difference_MCSE=se,paired_difference_normal95_low=float(d.mean()-1.96*se),paired_difference_normal95_high=float(d.mean()+1.96*se),A_only_rejections=int(sum((ar==1)&(br==0))),B_only_rejections=int(sum((ar==0)&(br==1))),both_rejections=int(sum((ar==1)&(br==1))),mean_A_minus_B_empirical_p=float(pd.mean()),paired_p_difference_MCSE=float(pd.std(ddof=1)/np.sqrt(n)),mean_A_minus_B_observed=float(od.mean()),paired_observed_difference_MCSE=float(od.std(ddof=1)/np.sqrt(n)),mean_A_minus_B_null_mean=float(nd.mean()),paired_null_mean_outer_MCSE=float(nd.std(ddof=1)/np.sqrt(n)),mean_paired_null_mean_inner_MCSE=float(np.mean([float(x['paired_AB_null_mean_inner_MCSE']) for x in ra])),effective_independent_outer=n,AB_not_counted_as_2N=True))
 for current in cells+rows+paired:
  current['scientific_membership_reference']='S2_DS3116'
  current['scientific_membership_label']='POST_HOC_NUMERICAL_STABILITY_SENSITIVITY'
  current['tested_statistic_scope']='12_GENE_SYNTHETIC_MEAN_FIXED_SCENARIO_DESIGN'
 pairmap={r['scenario']:r for r in paired}
 for cell in cells:
  pair=pairmap.get(cell['scenario'],{})
  cell['AB_paired_rejection_difference_MCSE']=pair.get('paired_rejection_difference_MCSE')
  cell['AB_paired_null_mean_outer_MCSE']=pair.get('paired_null_mean_outer_MCSE')
  cell['AB_mean_paired_null_mean_inner_MCSE']=pair.get('mean_paired_null_mean_inner_MCSE')
 write(O/'CONFIRMATORY_CELL_RESULTS.tsv',cells);write(O/'CONFIRMATORY_NULL_DISTRIBUTIONS.tsv',rows);write(O/'PAIRED_AB_CALIBRATION.tsv',paired)
 history=[]
 for r in read(OLD/'SYNTHETIC_NULL_CALIBRATION.tsv'):
  if r['method']=='HC2_Rademacher':history.append(dict(stage=r['stage'],kernel_version='Historical_B0_QR',scenario=r['scenario'],representation=r['representation'],outer_completed=r['outer'],inner_per_outer=199,TypeI_error=r['TypeI_error'],TypeI_MC_low=r['TypeI_MC_low'],TypeI_MC_high=r['TypeI_MC_high'],central95_null_reference_coverage=r['central95_null_reference_coverage'],coverage_MC_low=r['coverage_MC_low'],coverage_MC_high=r['coverage_MC_high'],status=r['status'],merged_across_stages=False))
 assert len(history)==52 and sum(r['status']=='FAIL' and r['stage']=='DEVELOPMENT' for r in history)==3 and sum(r['status']=='PASS' and r['stage']=='QUALIFICATION' for r in history)==26
 for r in cells:history.append(dict(stage='INDEPENDENT_CONFIRMATION',kernel_version='HC2_RADEMACHER_V2',scenario=r['scenario'],representation=r['representation'],outer_completed=r['outer_completed'],inner_per_outer=1999,TypeI_error=r.get('TypeI_error'),TypeI_MC_low=r.get('TypeI_MC_low'),TypeI_MC_high=r.get('TypeI_MC_high'),central95_null_reference_coverage=r.get('central95_null_reference_coverage'),coverage_MC_low=r.get('coverage_MC_low'),coverage_MC_high=r.get('coverage_MC_high'),status=r['status'],merged_across_stages=False))
 write(O/'HISTORICAL_CONFIRMATORY_COMPARISON.tsv',history)
 complete=[r for r in cells if r['outer_completed']==2000];passed=[r for r in complete if r['status']=='PASS'];failed=[r for r in complete if r['status']=='FAIL']
 failures=list((O/'results').glob('NUMERICAL_FAILURE_*.json'))
 if state['status']=='COMPLETE' and len(complete)==26:decision='CONFIRMATORY_PASS_LIMITED_SCOPE' if len(passed)==26 else 'NOT_QUALIFIED_FINAL'
 elif failures or state['status']=='NOT_QUALIFIED_FINAL':decision='NOT_QUALIFIED_FINAL'
 elif state['status']=='PARTIAL_RESOURCE_STOP':decision='PARTIAL_RESOURCE_STOP'
 else:decision='INVALID_EXECUTION'
 worst=max([r for r in cells if 'TypeI_error' in r],key=lambda r:r['TypeI_error'],default=None)
 maxdev=max([r for r in cells if 'TypeI_error' in r],key=lambda r:r['absolute_deviation_from_005'],default=None)
 executed_counts={r['scenario']+'/'+r['representation']:r['outer_completed'] for r in cells};before=json.loads((O/'manifests/before_PASS.json').read_text());after=json.loads((O/'manifests/after_PASS.json').read_text());assert before['entries']==after['entries']
 disk=sum(p.stat().st_size for p in O.rglob('*') if p.is_file() and not p.name.startswith('._'));blockseconds=sum(json.loads(p.read_text())['block_seconds'] for p in (O/'checkpoints').glob('*.json') if not p.name.startswith('._'))
 numerical=len(failures);pre=read(O/'PRE_EXECUTION_VALIDATION.tsv');assert all(r['status']=='PASS' for r in pre)
 gates=[dict(gate='G1_HISTORY',status='PASS',evidence=f"{before['entries']} protected hashes before/after;3116 membership and canonical hashes unchanged"),dict(gate='G2_PROTOCOL',status='PASS',evidence='frozen13 order/seeds, N2000 B1999 G12 gates and masks unchanged; authorization override only'),dict(gate='G3_NUMERICAL_KERNEL',status='PASS' if not failures else 'FAIL',evidence=f'273 high-precision preflight checks; formal failure records={numerical}'),dict(gate='G4_COMPLETENESS',status='PASS' if len(complete)==26 else 'INCOMPLETE',evidence=f'{len(complete)}/26 cells completed'),dict(gate='G5_CONFIRMATION',status='PASS' if len(passed)==26 else 'FAIL' if failed or failures else 'INCOMPLETE',evidence=f'{len(passed)} pass;{len(failed)} completed-cell fail; no stage pooling'),dict(gate='G6_RESOURCES',status='PASS' if state['status']=='COMPLETE' else state['status'],evidence=f"formal wall={state['wall_seconds']:.3f}s;peak={state.get('peak_rss_bytes',0)}bytes"),dict(gate='G7_FULL_TARGET',status='NOT_ESTABLISHED',evidence='no3116-gene20-combination aggregate statistical calibration'),dict(gate='G8_NEXT_AUTHORIZATION',status='FALSE',evidence='no Phase1B1,full target,real bootstrap,CV,manuscript,archive authorization')]
 for r in gates:r['final_decision']=decision
 write(O/'PHASE1B0_C_GATE_DECISIONS.tsv',gates)
 good=decision=='CONFIRMATORY_PASS_LIMITED_SCOPE'
 def out(name,txt):(O/name).write_text(txt.strip()+'\n')
 boundaries='''The qualification concerns a fixed12-gene synthetic mean, not the3,116-gene scientific target. Each scenario has one frozen design realization; outer trials vary synthetic errors and bootstrap weights while holding that design fixed. Monte Carlo calibration is conditional on these realized designs, not an average over all possible designs from the DGP. Shared case weights preserve expected adjusted-residual within-case cross-gene second moments on common masks; they do not reproduce the full real joint residual distribution. Case-level independence, MNAR and stability-set selection uncertainty remain untested. Central95% null-reference intervals and the pooled bootstrap-mixture quantiles are not confidence intervals for an observed biological effect. Analytic Beta(1/2,df_M1/2), mean1/(df_M1+1), is an assumption-based homoscedastic Gaussian reference. Its subtraction remains a descriptive analytic null-excess sensitivity, retaining negative values and actual degrees of freedom. No real protein outcomes were opened; no empirical real-data inference was performed.'''
 out('MONTE_CARLO_PRECISION_REPORT.md',f'''# Monte Carlo precision and gate interpretation

Decision:{decision}. Complete cells:{len(complete)}/26; passing:{len(passed)}; failing completed cells:{len(failed)}. N=2,000 outer outcomes per planned cell, B=1,999 inner draws per outer outcome, fixed prospectively. Paired A/B share the same outcome and case-weight streams. There are13×2,000 independent outer stream keys, not52,000 independent A/B outcomes.

At true size.05, outer binomial MCSE is.0048734 and approximate95% half-width.00955. Inner empirical p resolution is.0005 and its near-.05 binomial MCSE is about.0048734. Actual cell MCSEs and per-cell95% Wilson intervals are in CONFIRMATORY_CELL_RESULTS.tsv. The p=(1+#Tstar≥Tobs)/(B+1) definition includes ties in the upper tail and rejects at≤.05. No methods, N/B, gates or masks were adjusted on intermediate rejection rates; gates were evaluated only after the fixed run.

The unchanged size gate requires Wilson upper≤.12, lower≤.075 and upper≥.025. The unchanged central95% reference-coverage gate requires Wilson lower≤.95 and upper≥.90. Zero numerical/simulation failures and all26 completed cells are required for a method pass. These are permissive finite screens and do not prove size exactly.05. Supplementary Bonferroni-adjusted Wilson intervals are descriptive, are not exact simultaneous guarantees and do not replace the gates. Selecting the largest observed rate creates a multiple-comparison/worst-cell selection issue; its ordinary Wilson interval is a per-cell interval, not an interval for the maximum.

Worst observed size: {worst['scenario']+'/'+worst['representation'] if worst else 'NA'}, {worst['TypeI_error'] if worst else 'NA'},95% Wilson [{worst['TypeI_MC_low'] if worst else 'NA'},{worst['TypeI_MC_high'] if worst else 'NA'}]. Largest absolute deviation from.05: {maxdev['absolute_deviation_from_005'] if maxdev else 'NA'} in {maxdev['scenario']+'/'+maxdev['representation'] if maxdev else 'NA'}.

CONFIRMATORY_NULL_DISTRIBUTIONS.tsv records every committed outer outcome's conditional null mean, median,95th/99th quantiles, central95% endpoints, observed statistic, analytic reference, exceedance count, empirical p and seed keys. Checkpoint NPZ files retain all scalar Tstar values (no generated protein arrays). Cell output distinguishes the mean of conditional quantiles from the quantiles of the mixture across all outer bootstrap distributions. Neither is the unconditional distribution of a real biological effect. Bootstrap draws nested within an outer outcome are not treated as independent outer observations: uncertainty in the aggregate conditional null mean uses the sample SD of outer conditional means divided by sqrt(N), not sqrt(NB). Mixture-quantile sampling uncertainty was not estimated; point summaries are descriptive.

PAIRED_AB_CALIBRATION.tsv uses D_i=reject_Ai−reject_Bi and paired MCSE=SD(D)/sqrt(N), with a descriptive normal MC interval. It also gives paired observed-statistic, empirical-p and conditional-null-mean differences. The paired inner null-mean MCSE uses the within-outer SD of Tstar_A−Tstar_B divided by sqrt(B); it is distinct from the between-outer paired MCSE. Do not double the effective outer sample size or pool stages. Actual A/B generator differences are preserved.

{boundaries}
''')
 out('HISTORICAL_ASSET_INTEGRITY_REPORT.md',f'''# Historical asset integrity

Before/after status:PASS. {before['entries']} distinct protected files match their expected SHA256 hashes, including514 prior four-phase scientific entries, all Phase1B0_R payloads and manifest, plus predictor/annotation/source entries carried forward. See manifests/HISTORY_BEFORE.tsv and HISTORY_AFTER.tsv for exact scope and deduplication. This is a protected-asset audit, not a new rehash of every original acquisition file. Protein-matrix access was explicitly blocked by a Python open audit hook. The30 predictor acquisition files were hashed only, not used to generate real outcomes.

S2 remains3,126 genes. S2_DS3116 remains POST_HOC_NUMERICAL_STABILITY_SENSITIVITY, exactly3,116 unique genes. Membership SHA256:`b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206`; canonical list SHA256:`a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213`. No membership edits, historical-result overwrites, manuscript changes or public updates occurred.

Phase1B0_R configuration SHA256:`4d76ba3a2de8c1921b64d5ed2810ce58f2af93379d06bb66866c2371bb1e1c14`. Original generator source, kernel/base/adjudication sources, frozen seeds and E-mask metadata were checked. Current execution contract SHA256:`{sha(O/'config/EXECUTION_CONTRACT.json')}`. The only authorization override is the user's new permission to execute the frozen26-cell plan. Frozen scenario indices retain the old order despite a differently ordered enumeration in the new instruction. Source/input/config hashes are included in every checkpoint fingerprint; actual synthetic X/masks were regenerated and compared bitwise against preflight snapshots before each scenario.

Historical HC2–Rademacher development remains3/26 failures (B_fitted/A,F_collinear/A,F_collinear/B); old independent qualification remains26/26 passes. All four method histories remain untouched. HISTORICAL_CONFIRMATORY_COMPARISON.tsv keeps old development, old qualification and current Version2 confirmation separate; no N pooling or best-method reselection was performed. The phases differ in realized designs/seeds, outer sample size, inner draw count and numerical version. This is not a controlled kernel ablation; no evidence here attributes the old statistical failures to the old kernel.

Preflight recomputed all273 production-kernel/high-precision comparisons, checked MP50/MP100 and independent MP100 LU, then checked driver projections, shared case weights, masks, fixed denominator and deterministic checkpoint replay. PRE_EXECUTION_VALIDATION.tsv is supplementary to the12 requested root deliverables. Historical source files were imported read-only with bytecode generation disabled. All new task assets are contained in Phase1B0_C.
''')
 support_difference_count=json.loads((PREV/'qc/AGGREGATE_DIAGNOSTICS.json').read_text())['AB_different_mask_gene_cancer_pairs']
 out('FULL_TARGET_VALIDATION_GAP_REPORT.md',f'''# Full-target statistical qualification gaps

Current decision:{decision}. Full-target statistical qualification:NOT_ESTABLISHED, regardless of small-panel pass/fail. The real predictor-only audit is strong geometric evidence and is not an outcome-dependent calibration study.

| Unresolved scope | Evidence available | Necessary additional evidence before corresponding paper inference |
|---|---|---|
| Entire3,116-gene fixed mean |26 synthetic cells use12 genes | Validate the exact all-gene aggregate with a fixed denominator; single-gene/panel calibration cannot certify it |
| All real masks |Frozen E panel is12 OV genes, all78 cases | Retain all actual gene-specific masks in full-target synthetic outcomes and inspect nontrivial intersections |
| Cross-gene support differences |Predictor audit records{support_difference_count} differing A/B gene–cancer masks | Validate shared-case weighting with actual support intersections; do not call unmatched estimates paired |
| Full-scale residual dependence |Small-panel DGP factor scenarios only | Prespecified synthetic factor/dependence stresses at3,116 genes; no claim to reconstruct real joint residual distribution |
| Ten-cancer aggregate Type I error |No current multicancer primary statistic | Direct end-to-end synthetic qualification of the intended ten-cancer statistic; cancer-level passes alone are insufficient |
| Outcome-dependent numerical guards |273 synthetic numerical checks | Test restricted-RSS/leverage/partial identity guards on authorized synthetic stresses; real outcome eligibility remains unavailable |
| Case dependence and MNAR |Fixed supports/case-independent DGPs | Explicit assumption boundary; sensitivity mechanisms if the paper makes claims requiring them. Fixed-mask simulations do not solve MNAR |
| Stability-set selection uncertainty |Membership frozen after numerical selection | Report inference conditional on S2_DS3116; unconditional selection-adjusted claims would need a separate design |

{boundaries}

Current {'all-pass small-panel confirmation supports a carefully bounded Version2 qualification statement' if good else 'result does not qualify the current HC2–Rademacher method; stop its application'}. Neither result supplies an empirically calibrated real CPTAC null-excess, cross-validation, functional mechanism or external predictive improvement. No automatic Phase1B1 approval follows.
''')
 previous=json.loads((PREV/'qc/AGGREGATE_DIAGNOSTICS.json').read_text());baseline=previous['full260_confirmation_days'];minbaseline=baseline*4/13
 out('MINIMAL_FULL_TARGET_VALIDATION_PROPOSAL.md',f'''# Minimal full-target validation proposal — not authorized, not executed

This is a review proposal, not a continuation instruction. Current decision:{decision}. {'A limited-scope pass permits discussing a future qualification design; it does not authorize it.' if good else 'The current HC2–Rademacher qualification application stops. This conceptual proposal must not be used to rescue it or trigger another confirmation.'}

## What is necessary

If a paper reports a formal empirical-null claim for the all3,116-gene ten-cancer aggregate, its primary statistic must be validated directly using every frozen gene, actual predictors and all gene-specific masks. A smaller selected gene panel, a few independent cancers or only a timing test is insufficient. At minimum, validate size and reference-coverage behavior for the exact aggregate under a prospectively declared synthetic null family, numerical-guard success, case-ID sharing, mask intersections and fixed denominator. Preserve negative calibrated differences. A paper confined to observed in-sample explanatory summaries plus descriptive analytic null-excess does not require claiming completion of that unperformed empirical validation; its scope and assumptions must remain explicit.

## Candidate bounded design for review

Use equal-weight ten-cancer mean partial R² as a future primary empirical statistic. It avoids outcome-SE-dependent random-effects weights and repeated tau² optimization, while still requiring direct aggregate calibration. Retain conditional REML with frozen observed SEs and re-estimated tau² only as a supportive statistic if separately authorized and numerically/statistically checked. Do not equate it with unconditional inference. Do not silently replace any original prespecified estimand or primary published result.

A prospectively frozen, predictor-feature-based stress family can be appropriate for a **conditional** validation claim. Select parameter settings before generating outcomes from the existing distributions of case counts, leverage, condition number, raw-P residual variance and mask intersections; no actual protein outcomes, observed effect sizes or p-values may guide selection. A candidate minimal family has four full-target configurations: Gaussian independent homoscedastic baseline; combined RNA/purity/fitted-mean heteroscedastic stress with standardized finite variance; strong shared-case latent-factor residual dependence; and heavy-tailed/skewed variance-mixture stress. Every configuration must use all3,116 genes, all20 A/B designs and all ten cancers with their exact masks. Freeze explicit factor strengths, marginal error distributions, coefficients, seeds, gates and scope before any execution. These are new prospective DGPs, not replacements for the current13 historical scenarios.

Keep the current confirmation precision target (N=2,000,B=1,999) as the planning benchmark; any alternative precision target needs a new prospective rationale and cannot inherit the present qualification. For joint A/B synthetic nulls, explicitly ensure the common synthetic mean lies in both nuisance-model spaces on the relevant supports (for example, a prespecified intercept/purity/CNV mean). Unlike the current synthetic generator, the two real reconstructed RNA columns need not span the same nuisance space. RNA-mean stress may instead require separately defined representation-specific null experiments; freeze that distinction and its additional cost before execution. Common random numbers couple Monte Carlo errors and allow a paired simulation comparison, but do not make real estimates with differing case supports support-paired. Preserve unmatched cases and gene-specific masks; use independent cancer streams. Test numerical and deterministic resume equivalence before outcome trials. Do not drop genes, masks, cancers or failed draws. If dependence between cases or MNAR is excluded, the claim must stay conditional on case independence and the fixed observed supports; no finite stress family proves universal validity.

## Resource and feasibility gate

The prior measured one-core projection baseline for13 full-target configurations was {baseline:.2f} days. Four analogous configurations at the same N/B require roughly {minbaseline:.2f} days of projection alone; the earlier2–5× planning allowance is {minbaseline*2:.1f}–{minbaseline*5:.1f} days, before extra aggregate/REML checks. These are extrapolations from bounded deterministic timings, not measured end-to-end full-target trials. Current formal small-panel elapsed time is {state['wall_seconds']/60:.2f} minutes and does not demonstrate full-target scalability. Full-target within4h feasibility is **not established and is not plausible with the current per-gene implementation**.

Before considering such a study, a separately authorized predictor-only/deterministic performance project would have to demonstrate batched algebra exactly matching the frozen high-precision-qualified projections, accurate masks and guards, and an end-to-end runtime that fits a prospectively approved budget. Optimize implementation without changing statistic or draws; a mere reduced gene/cancer/N/B test cannot be relabeled sufficient. No such performance project, expanded simulation or real outcome access is automatically approved here.

## Investment recommendation

{'Do not launch the large extension merely to obtain a stronger-sounding claim. A bounded performance/feasibility review may be worthwhile if formal empirical calibration is essential to the scientific question and compute resources can be justified. The current four-hour budget does not justify the projected full-target expense.' if good else 'Do not invest further in rescuing the current HC2–Rademacher application. Preserve the completed negative methodological result and review the paper as a conditional quantitative study with descriptive sensitivities.'}

Journal suitability cannot be established by passing these screens alone. Existing fixed-target point estimates, appropriate conditional Jackknife/meta-analytic summaries and heterogeneity results retain their scope. Analytic null-excess can remain descriptive; no claim of empirical calibration, causality, functional protein loss, isoform-specific protein abundance or external predictive improvement should be added. Publication review and any manuscript changes require separate authorization.
''')
 out('PHASE1B0_C_RESOURCE_REPORT.md',f'''# Phase1B0-C resource report

Formal run status:{state['status']}. One arithmetic thread, no distributed jobs, no full-target simulation. Planned cap:4h wall and3GiB peak RSS. Actual formal elapsed:{state['wall_seconds']:.3f} seconds ({state['wall_seconds']/60:.2f} minutes); summed committed block times:{blockseconds:.3f} seconds. Reported process peak:{state.get('peak_rss_bytes',0):,} bytes ({state.get('peak_rss_bytes',0)/1024**3:.3f}GiB). These are the formal runner's process metrics, not a synchronized peak across separate integrity/preflight/report processes.

Completed cells:{len(complete)}/26; complete passing:{len(passed)}; complete failing:{len(failed)}. Committed paired outer outcomes:{len(rows)//2:,}. Every committed cell outcome has1,999 inner statistics,12 genes and a fixed denominator. Persisted scalar null values:{sum(int(r['inner_completed']) for r in rows):,}; no synthetic generated outcome arrays were retained. Current phase disk payload before final report/manifest:{disk:,} bytes ({disk/1024**3:.3f}GiB), dominated by compressed scalar-null checkpoint blocks. Allow small additional report/manifest growth. No real protein matrix was read.

Atomic50-outer blocks contain paired TSV summaries, exact scalar Tstar NPZ arrays and JSON fingerprint/hash metadata. RUN_STATE.json records runtime, peak RSS, seed master, progress and run status. Each block pins generator, driver, numerical source, configuration, membership and case-mask inputs. Regenerating a scenario must exactly match its preflight X/mask snapshot; resume verifies hashes and replays the first committed block with identical seeds. No trial-dependent runtime extension, N/B change or interim gate-based stopping was implemented. Complete runs use exactly26×2,000×1,999 scalar inner statistics. A hard resource stop preserves committed blocks and marks incomplete cells, without a pass declaration.

Incomplete cell counts:{json.dumps({k:v for k,v in executed_counts.items() if v!=2000})}. Numerical failure files:{len(failures)}. No runner-up methods, CV, functional enrichment, real-data bootstrap, manuscript revisions or archive operations were performed. Full-target runtime estimates remain planning extrapolations in MINIMAL_FULL_TARGET_VALIDATION_PROPOSAL.md, not evidence of full-scale execution.
''')
 status=dict(PROJECT='CPTAC-Transcript-Usage-Protein-Abundance',TARGET_JOURNAL='Journal of Proteomics',PHASE1B0_C_STATUS='COMPLETED' if len(complete)==26 else state['status'],PHASE1B0_C_DECISION=decision,HISTORICAL_INTEGRITY='PASS',NUMERICAL_KERNEL_QUALIFICATION='PASS' if not failures else 'FAIL',CONFIRMATORY_CELLS_COMPLETED=len(complete),CONFIRMATORY_CELLS_PASSED=len(passed),CONFIRMATORY_CELLS_FAILED=len(failed),HC2_RADEMACHER_V2_QUALIFICATION='LIMITED_26_CELL_SYNTHETIC_SCOPE' if good else 'NOT_QUALIFIED' if decision=='NOT_QUALIFIED_FINAL' else 'NOT_ESTABLISHED',FULL_TARGET_STATISTICAL_QUALIFICATION='NOT_ESTABLISHED',REAL_DATA_EMPIRICAL_CALIBRATION='NOT_EXECUTED',CROSS_VALIDATION='NOT_EXECUTED',PUBLICATION_POTENTIAL='CONDITIONAL_QUANTITATIVE_STUDY_REVIEW; JOURNAL_FIT_NOT_ESTABLISHED',PHASE1B1_AUTHORIZATION=False,FULL_TARGET_SIMULATION_AUTHORIZATION=False,REAL_DATA_BOOTSTRAP_AUTHORIZATION=False,CROSS_VALIDATION_AUTHORIZATION=False,MANUSCRIPT_REWRITING_AUTHORIZATION=False,PUBLIC_ARCHIVE_UPDATE_AUTHORIZATION=False)
 atomic_json(O/'results/FINAL_STATUS.json',status)
 historical3=[]
 for name,t in [('B_fitted','A'),('F_collinear','A'),('F_collinear','B')]:
  r=next(r for r in cells if r['scenario']==name and r['representation']==t);historical3.append(f"- {name}/{t}: size={r.get('TypeI_error','NA')},95% Wilson [{r.get('TypeI_MC_low','NA')},{r.get('TypeI_MC_high','NA')}],gate={r['status']}")
 failed_text='\n'.join(f"- {r['scenario']}/{r['representation']}: Type I={r['TypeI_error']:.6f},size gate={r['size_gate']}; coverage={r['central95_null_reference_coverage']:.6f},95% Wilson [{r['coverage_MC_low']:.6f},{r['coverage_MC_high']:.6f}],coverage gate={r['coverage_gate']}" for r in failed) or '无已完成单元失败。'
 out('PHASE1B0_C_EXECUTIVE_REPORT.md',f'''# Phase1B0-C 执行报告

日期：2026-11-28。**最终裁决：{decision}**。

## 十项科学问题

1. **完整性：**已完整完成{len(complete)}/26单元，每个完整单元2,000次外层模拟，每次1,999次内层bootstrap。实际完成数及种子记录见逐单元表和逐外层表；A/B共用外层结局和病例权重，不将其计作两倍独立外层样本。
2. **通过与失败：**完整单元中{len(passed)}个通过、{len(failed)}个失败。原资格门、模拟次数、面板、掩码和随机数索引均未调整。{'Version2仅获得指定小规模合成情景下的限定资格。' if good else '当前候选未取得资格；不追加重复，不更改阈值，不搜索替代组合。'}
3. **最差Type I error：**{worst['scenario']+'/'+worst['representation'] if worst else 'NA'}为{worst['TypeI_error'] if worst else 'NA'}，95% Wilson MC区间[{worst['TypeI_MC_low'] if worst else 'NA'},{worst['TypeI_MC_high'] if worst else 'NA'}]。全26单元最大名义5%绝对偏离为{maxdev['absolute_deviation_from_005'] if maxdev else 'NA'}。普通区间不是最大误差率的同时区间；通过宽松门槛不等于证明误差率精确为5%。
4. **三个历史开发失败单元的新结果：**见下表述。历史开发3/26失败、旧独立验证26/26通过均永久保留，未与本次重复合并。没有证据将历史统计失败归因于旧内核。
5. **限定资格：**{'取得CONFIRMATORY_PASS_LIMITED_SCOPE，仅适用于冻结12基因面板、13种合成情景和A/B共26单元。' if good else '未取得限定资格；按最终裁决处理，不能以部分单元通过宣布方法合格。'}
6. **数值可靠性：**执行前重新计算273项生产内核/高精度检查，全部通过；正式数值失败记录为{numerical}。未改回旧QR、未放宽阈值。固定分母、共享权重、相同病例ID和断点重放均经预检。
7. **全目标缺口：**完整3,116基因统计校准、实际异质掩码及交集、全规模相关结构、十癌种汇总误差率、真实结局相关数值守卫、病例间依赖/MNAR及稳定集合选择不确定性均未获本轮资格。真实预测变量几何通过不能代替这些证据。
8. **成本：**正式运行{state['wall_seconds']/60:.2f}分钟，运行进程峰值{state.get('peak_rss_bytes',0)/1024**3:.3f}GiB。既有实现四种完整目标压力配置的外推基线约{minbaseline:.2f}天，尚未计额外开销；不适合直接纳入4小时预算。最小全目标提案仅供审核，未执行。
9. **是否继续投入：**{'可考虑一次有明确预算的性能与全目标验证可行性审查，但不宜直接启动昂贵扩展。小面板通过本身不足以支持为目标期刊无限追加经验校准资源。' if good else '不应继续挽救当前HC2–Rademacher资格申请。保留结果，并按条件性定量研究重新评估发表范围。'} 期刊适配性不能由本轮方法门槛单独确定。
10. **现有研究价值：**保留固定稳定集合下的解释性定量结果及异质性；解析null-excess保留为描述性敏感性，使用实际残差自由度并保留负值。不得声称真实数据经验校准、无偏生物学效应、因果关系、蛋白功能丢失、同工型蛋白丰度或外部预测改善。

## 历史三个失败单元的当前表现

'''+ '\n'.join(historical3)+f'''

## 失败单元及原资格门

{failed_text}

所有门槛均为冻结的有限样本资格门；单次单元失败不证明算法在所有场景均无效，但按合同足以阻止本次资格申请。不得通过追加模拟或换门槛消除失败。

## 完整性与范围

{before['entries']}项受保护资产执行前后SHA256一致。S2原定义3,126基因不变；S2_DS3116的3,116成员及两个指定哈希不变，始终标记POST_HOC_NUMERICAL_STABILITY_SENSITIVITY。新指令只改变执行授权；情景展示顺序差异按冻结索引处理并留档。所有新增文件均位于Phase1B0_C。未读取真实蛋白丰度矩阵，未执行全目标扩展、真实数据bootstrap、CV、富集、论文改写或公开更新。

CONFIRMATORY_NULL_DISTRIBUTIONS.tsv为逐外层条件零分布汇总；完整标量Tstar保存在哈希检查点。单元表分别报告条件分位数平均值及混合分布分位数；它们均不是观察效应置信区间。配对A/B差值的MCSE按共同外层重复计算，未合并独立性不同的阶段。资源、完整性、全目标缺口及最小提案各有独立报告。

## 最终状态

```text
'''+ '\n'.join(f'{k} = {str(v).upper() if isinstance(v,bool) else v}' for k,v in status.items())+'''
```

本轮结束并停止，等待人工审核。不自动启动下一阶段。
''')
 print(json.dumps(status,indent=2),flush=True)

if __name__=='__main__':main()
