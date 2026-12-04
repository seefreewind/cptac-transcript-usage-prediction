from pathlib import Path
import os,csv
O=Path(__file__).resolve().parents[1];os.environ['MPLCONFIGDIR']=str(O/'config/matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image,ImageOps,ImageDraw
rows=list(csv.DictReader((O/'results/COMMON_GENE_META_ANALYSIS.tsv').open(),delimiter='\t'))
plt.rcParams.update({'font.size':9,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(11,4.6))
for ax,t in zip(axes,'AB'):
 rr=[x for x in rows if x['representation']==t]
 for j,x in enumerate(rr):
  if not x['mu']:ax.text(.02,j,'CI/PI unavailable',fontsize=6,transform=ax.get_yaxis_transform())
  else:ax.plot([float(x['pi_low']),float(x['pi_high'])],[j,j],color='.65',lw=3);ax.plot([float(x['ci_low']),float(x['ci_high'])],[j,j],color='black',lw=1.5);ax.plot(float(x['mu']),j,'o',color='black')
 ax.set(yticks=range(len(rr)),yticklabels=[x['population'] for x in rr],ylim=(-.5,len(rr)-.5),xlabel='Pooled raw partial R² (thin CI; thick grey PI)',title=f'Literal {t}')
fig.tight_layout();fig.savefig(O/'figures/Figure_B.png',dpi=200);fig.savefig(O/'figures/Figure_B.svg');plt.close(fig)
canvas=Image.new('RGB',(1600,1800),'white');d=ImageDraw.Draw(canvas)
for j,n in enumerate('ABCDEF'):
 im=Image.open(O/f'figures/Figure_{n}.png').convert('RGB');im.thumbnail((790,550));x=(j%2)*800;y=(j//2)*600;canvas.paste(im,(x,y+25));d.text((x+15,y+5),'Figure '+n,fill='black')
canvas.save(O/'qc/Figure_contact_sheet.png')
