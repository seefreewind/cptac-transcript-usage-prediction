from pathlib import Path
import sys,subprocess,time
O=Path(__file__).resolve().parents[1]
while not (O/'manifests/before_PASS.json').exists():
 if 'Traceback' in (O/'logs/integrity_before.log').read_text():raise RuntimeError('Historical verification failed')
 time.sleep(2)
with (O/'logs/real_designs.log').open('w') as f:subprocess.run([sys.executable,'-B',str(O/'code/real_designs.py')],stdout=f,stderr=subprocess.STDOUT,check=True)
