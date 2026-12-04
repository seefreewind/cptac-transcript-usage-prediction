from pathlib import Path
import time,os
O=Path(__file__).resolve().parents[1]
for _ in range(120):
 if (O/'manifests/historical_before.tsv').exists() and 'PASS' in (O/'logs/integrity_before.log').read_text():break
 time.sleep(10)
else:raise RuntimeError('Pre-analysis integrity did not complete; no regressions launched')
os.execv('/opt/homebrew/bin/python3.11',['/opt/homebrew/bin/python3.11',str(O/'code/run_analysis.py')])
