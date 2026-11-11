#!/usr/bin/env python3
import os
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow
P=Path(os.environ.get("EQ_REPO_ROOT", str(Path(__file__).resolve().parents[2])))
rows=list(csv.DictReader((P/'tables/gene-map-values.tsv').open(),delimiter='\t'))
print(sorted({r['case_id'] for r in rows}))
fig,axs=plt.subplots(3,1,figsize=(10,7),constrained_layout=True)
for ax,case,title in zip(axs,['CASE1','CASE3','CASE4'],['A  Ht-1: Kdp neighborhood','B  MO-1: choline/betaine neighborhood','C  Ht-8: trehalose neighborhood']):
 rr=[r for r in rows if r['case_id']==case]
 if case=='CASE1':rr.append(dict(start=4835205,end=4835282,strand='+',label_number='F',position='rescued',product='KdpF',locus='rescued_KdpF',module='Kdp'))
 assert rr,case
 xmin=min(int(r['start']) for r in rr);xmax=max(int(r['end']) for r in rr);span=xmax-xmin
 for r in rr:
  start,end=int(r['start']),int(r['end']);f=r['label_number']=='F';color='#15803d' if f else ('#bd3434' if r['position']=='0' else '#567b9d' if r['module'] else '#999999')
  y=0.2 if f else 0;dx=(end-start+1)*(1 if r['strand']=='+' else -1);x=start if dx>0 else end
  ax.add_patch(FancyArrow(x,y,dx,0,width=.12,head_width=.24,head_length=min(abs(dx)*.35,span*.025),length_includes_head=True,color=color))
  ax.text((start+end)/2,y+.22,r['label_number'],ha='center',fontsize=9)
 ax.set_xlim(xmin-span*.025,xmax+span*.025);ax.set_ylim(-.35,.7);ax.set_yticks([]);ax.set_title(title,loc='left',fontsize=11);ax.ticklabel_format(style='plain',axis='x',useOffset=False);ax.set_xlabel('Contig coordinate (bp)');ax.spines[['left','right','top']].set_visible(False)
fig.savefig(P/'publication-figures/gene-maps-print.pdf');fig.savefig(P/'publication-figures/gene-maps-print.png',dpi=180)
