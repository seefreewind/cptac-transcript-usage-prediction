from pathlib import Path
import subprocess,sys,time
O=Path(__file__).resolve().parents[1];start=time.time()
while not (O/'logs/runtime.json').exists():
 if time.time()-start>3600:raise RuntimeError('Analysis did not complete; inspect analysis.log')
 time.sleep(10)
for script,args in [('summarize.py',[]),('verify_outputs.py',[]),('integrity.py',['after']),('reports.py',[])]:
 with (O/'logs'/('integrity_after.log' if script=='integrity.py' else script.replace('.py','.log'))).open('w') as f:
  subprocess.run([sys.executable,'-B',str(O/'code'/script)]+args,stdout=f,stderr=subprocess.STDOUT,check=True)
print('ANALYSIS_AND_PROTECTION_COMPLETE',flush=True)
