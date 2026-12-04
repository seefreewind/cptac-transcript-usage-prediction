from util import *
assert (O/'manifests/after_PASS.json').exists()
b=pd.read_csv(O/'manifests/HISTORY_BEFORE.tsv',sep='\t');a=pd.read_csv(O/'manifests/HISTORY_AFTER.tsv',sep='\t');j=b.merge(a,on='path',suffixes=('_before','_after'),validate='one_to_one');assert len(j)==2918 and (j.sha256_before==j.sha256_after).all() and (j.status_after=='PASS').all()
q=pd.read_csv(O/'FINAL_PREDICTIVE_QUALIFICATION.tsv',sep='\t');q.loc[q.gate=='G1_HISTORICAL_INTEGRITY',['status','evidence']]=['PASS','2918 historical/input assets SHA256 unchanged before/after; both membership hashes exact'];write(O/'FINAL_PREDICTIVE_QUALIFICATION.tsv',q)
(O/'HISTORICAL_ASSET_INTEGRITY_REPORT.md').write_text('''# 历史资产完整性

**PASS：2,918项历史结果、生产代码、原始/分析输入和冻结协议，运行前与历史记录一致，运行后SHA256与运行前逐项一致。** 全路径、预期与实际SHA256见manifests/HISTORY_BEFORE.tsv和HISTORY_AFTER.tsv。Phase2A自身清单及627项有效载荷纳入核验；其历史清单覆盖先前Phase0、Phase1A、Phase1A_R、Phase1B0及后续阶段资产。本轮未覆盖原稿、旧结果或原始数据；新增文件仅位于Phase2A_R。

S2_DS3116_MEMBERSHIP.tsv SHA256：`b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206`。

canonical sorted gene list SHA256：`a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213`。两项均再次通过；未重新筛选或修改3,116成员，原始S2定义不变。

本轮独立指标实现未导入历史生产指标/回归内核；异常回归只导入既有注释和RNA行读取器，并使用独立SciPy标量最小二乘。所有新指标仅用于核验，没有替换历史估计。日志中的未评分位置除法RuntimeWarning来自向量化中间量，已以共同评分掩码剔除，所有相应NA及最终数值通过逐项核验；未隐藏预测失败。

SHA256_MANIFEST.tsv覆盖本轮全部普通文件，清单自身显式SELF_EXCLUDED；最终另做读回核验。没有修改GitHub、Zenodo或启动未授权分析。
''')
f=O/'PHASE2A_R_EXECUTIVE_REPORT.md';s=f.read_text();s=s.replace('历史资产运行前2,918项PASS；运行后完整性以HISTORICAL_ASSET_INTEGRITY_REPORT.md和manifests/HISTORY_AFTER.tsv最终状态为准。','历史资产2,918项运行前后SHA256全部一致，详见HISTORICAL_ASSET_INTEGRITY_REPORT.md和manifests/HISTORY_AFTER.tsv。');f.write_text(s)
required='PRIMARY_PREDICTIVE_METRIC_REPRODUCTION.tsv METRIC_DEFINITION_AUDIT.md EXTREME_LOSS_CONTRIBUTION.tsv EXTREME_PREDICTION_CASES.tsv TAIL_CONCENTRATION_REPORT.md EXTREME_LOSS_MECHANISM_AUDIT.tsv INDEPENDENT_PREDICTION_REPRODUCTION.tsv EXTREME_LOSS_CAUSE_REPORT.md AB_SUPPORT_DECOMPOSITION.tsv AB_EXTREME_LOSS_COMPARISON.md FINAL_PREDICTIVE_SUMMARY.tsv PREDICTIVE_DISTRIBUTION_REPORT.md PREDICTIVE_COVERAGE_FINAL_AUDIT.md FINAL_CLAIM_EVIDENCE_MATRIX.tsv FINAL_SCIENTIFIC_CONCLUSIONS.md FINAL_JOURNAL_SELECTION.md JOURNAL_COMPARISON.tsv FINAL_MANUSCRIPT_BLUEPRINT.md PHASE2A_R_EXECUTIVE_REPORT.md FINAL_PREDICTIVE_QUALIFICATION.tsv HISTORICAL_ASSET_INTEGRITY_REPORT.md'.split()
for name in required:assert (O/name).is_file() and (O/name).stat().st_size>0,name
for name in O.glob('*.md'):
 if not name.name.startswith('._'):assert 'PENDING' not in name.read_text(),name
for name in (O/'code').glob('*.py'):
 if not name.name.startswith('._'):compile(name.read_text(),str(name),'exec')
assert (q.status!='PENDING_AFTER_HASH').all()
(O/'results/FINAL_VALIDATION.json').write_text(json.dumps(dict(required_deliverables=len(required)+1,all_required_present=True,historical_assets_unchanged=len(j),independent_prediction_max_relative_error=float(pd.read_csv(O/'INDEPENDENT_PREDICTION_REPRODUCTION.tsv',sep='\t').relative_prediction_difference.max()),all_new_files_within_current_phase=True,no_manuscript_modification=True,no_archive_update=True,final_decision='READY_FOR_BMC_GENOMICS_REWRITE'),indent=2))
files=[x for x in O.rglob('*') if x.is_file() and x.name!='SHA256_MANIFEST.tsv' and not x.name.startswith('._')];rows=[dict(relative_path=str(x.relative_to(O)),bytes=x.stat().st_size,sha256=sha(x)) for x in sorted(files)];rows.append(dict(relative_path='SHA256_MANIFEST.tsv',bytes='NA',sha256='SELF_EXCLUDED'));write(O/'SHA256_MANIFEST.tsv',rows)
for rr in rows:
 if rr['sha256']!='SELF_EXCLUDED':assert sha(O/rr['relative_path'])==rr['sha256']
print('FINAL_MANIFEST_READBACK_PASS',len(rows),'FINAL_DECISION READY_FOR_BMC_GENOMICS_REWRITE',flush=True)
