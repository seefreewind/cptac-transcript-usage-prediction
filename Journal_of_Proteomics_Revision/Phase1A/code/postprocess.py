from pathlib import Path
import time,subprocess,os
O=Path(__file__).resolve().parents[1];py='/opt/homebrew/bin/python3.11'
for _ in range(120):
 if (O/'logs/runtime.json').exists():break
 time.sleep(10)
else:raise RuntimeError('Analysis completion marker not available')
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
with (O/'logs/integrity_after.log').open('w') as h:
 integrity=subprocess.Popen([py,str(O/'code/integrity.py'),'after'],stdout=h,stderr=subprocess.STDOUT,env=env)
 with (O/'logs/summarize.log').open('w') as f:
  completed=subprocess.run([py,str(O/'code/summarize.py')],stdout=f,stderr=subprocess.STDOUT,env=env)
 status=integrity.wait()
 assert completed.returncode==0,'Summarization failed; see summarize.log'
 assert status==0,'Historical integrity failed'
print('POSTPROCESS_READY_FOR_VISUAL_QA',flush=True)
