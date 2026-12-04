from pathlib import Path
import subprocess,sys,time
O=Path(__file__).resolve().parents[1]
while not (O/'manifests/before_PASS.json').exists():
 if (O/'manifests/historical_before.tsv').exists():raise RuntimeError('Historical verification did not pass')
 time.sleep(10)
with (O/'logs/analysis.log').open('w') as f:
 result=subprocess.run([sys.executable,'-B',str(O/'code/run.py')],stdout=f,stderr=subprocess.STDOUT)
sys.exit(result.returncode)
