from pathlib import Path
import csv,hashlib,json
O=Path(__file__).resolve().parents[1];R=O.parents[1];E=O/'evidence'
before=list(csv.DictReader((E/'historical_sha256_before.tsv').open(),delimiter='\t')); checked=[]
for x in before:
 p=Path(x['path']);h=hashlib.sha256()
 if p.exists():
  with p.open('rb') as f:
   for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 actual=h.hexdigest() if p.exists() else 'MISSING';checked.append([x['path'],x['sha256'],actual,'PASS' if actual==x['sha256'] else 'FAIL'])
with (E/'historical_sha256_after.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['path','before','after','status']);w.writerows(checked)
failed=[x for x in checked if x[-1]!='PASS']; protected={x['path'] for x in before}; unexpected=[str(p) for p in R.rglob('*') if p.is_file() and 'Journal_of_Proteomics_Revision' not in p.relative_to(R).parts and not p.name.startswith('._') and '.git' not in p.parts and str(p) not in protected]
(O/'HISTORICAL_ASSET_INTEGRITY_REPORT.md').write_text(f'# Historical asset integrity\n\n执行前后核验{len(checked)}个历史文件，SHA256不一致/缺失{len(failed)}个。范围含原项目全部普通资产及下载目录5份投稿文件；排除AppleDouble资源分叉、.git内部数据库及新增修订目录。历史范围外意外新增普通文件{len(unexpected)}个。\n\n前后清单在evidence/historical_sha256_before.tsv及historical_sha256_after.tsv。本地归档205项payload验证通过，详见archive_verification.json。线上API访问受阻，未更新公开档案。\n\n失败项：'+json.dumps(failed,ensure_ascii=False)+'\n意外文件：'+json.dumps(unexpected,ensure_ascii=False)+'\n')
assert not failed and not unexpected
status='''PROJECT = CPTAC-Transcript-Usage-Protein-Abundance
TARGET_JOURNAL = Journal of Proteomics
PHASE0_STATUS = COMPLETE_WITH_DOCUMENTED_UNKNOWNS
PHASE0_DECISION = LIMITED_REDESIGN
JOURNAL_SCOPE_MATCH = PASS
NOVELTY_STATUS = PARTIAL
MEASUREMENT_QUALIFICATION = PARTIAL_CONDITIONAL_DUAL_REPRESENTATION
COMMON_GENE_SUPPORT = PASS_STRICT_3126
NULL_CALIBRATION_FEASIBILITY = PARTIAL_NOT_VALIDATED
CROSS_VALIDATION_FEASIBILITY = PASS_DESIGN_ONLY
PUBLICATION_POTENTIAL = CONDITIONAL
PHASE1_AUTHORIZATION = FALSE
PHASE2_AUTHORIZATION = FALSE
FULL_SCALE_SIMULATION_AUTHORIZATION = FALSE
MANUSCRIPT_REWRITING_AUTHORIZATION = FALSE
PUBLIC_ARCHIVE_UPDATE_AUTHORIZATION = FALSE
'''
with (O/'PHASE0_EXECUTIVE_REPORT.md').open('a') as f:f.write('\n## Final status\n\n```text\n'+status+'```\n')
# Frozen project checklist without manuscript edits
(O/'PROJECT_RULES.md').write_text('# Phase0 rules\n\n只读历史资产；新文件限本目录；无真实数据模型拟合；无自动下一阶段；未知测量信息保持未知；同时报告A/B和负结果；所有新增协议须单独授权。\n')
files=sorted(p for p in O.rglob('*') if p.is_file() and not p.name.startswith('._') and p.name not in ['PHASE0_DELIVERABLE_MANIFEST.tsv','PHASE0_SHA256_MANIFEST.tsv'])
with (O/'PHASE0_DELIVERABLE_MANIFEST.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['relative_path','kind','bytes']);
 for p in files:w.writerow([str(p.relative_to(O)),'report' if p.parent==O else p.parent.name,p.stat().st_size])
files.append(O/'PHASE0_DELIVERABLE_MANIFEST.tsv')
with (O/'PHASE0_SHA256_MANIFEST.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['relative_path','sha256','note']);
 for p in sorted(files):w.writerow([str(p.relative_to(O)),hashlib.sha256(p.read_bytes()).hexdigest(),''])
 w.writerow(['PHASE0_SHA256_MANIFEST.tsv','SELF_EXCLUDED','self hash excluded to avoid recursion'])
print('Integrity PASS',len(checked),'files; deliverable payloads',len(files));print(status)
