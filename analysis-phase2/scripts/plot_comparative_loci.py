#!/usr/bin/env python3
from pathlib import Path
import csv,sys,collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow,Rectangle
p=Path(sys.argv[1]);a=p/'analysis/metabolism-summary-v1';out=p/'figures';out.mkdir(exist_ok=True)
read=lambda f:list(csv.DictReader(f.open(),delimiter='\t'));e=read(a/'gene-profile-evidence.tsv');comparisons=read(a/'focal-reference-comparisons.tsv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(8.2,6.8));gs=fig.add_gridspec(2,1,height_ratios=[1.05,2.2],hspace=.3);ax=fig.add_subplot(gs[0]);ax.axis('off');ax.text(0,1.15,'A  Selected genomic contrasts',fontweight='bold',fontsize=12,transform=ax.transAxes)
cases=[('C-27.9','M00033','Ectoine biosynthesis'),('P-G.22','ProU','ProU-family transporter'),('NaB-G.1','KdpABC','KdpABC transporter'),('D16_ont.3','KdpABC','Kdp component KOs*')]
cell=[]
for g,m,label in cases:
 rr={r['panel']:r for r in comparisons if r['focal']==g and r['module']==m and r['threshold_ratio']=='1.0'}
 cell.append([g,label,'Present',rr['all_deduplicated']['reference_complete_lower']+'/'+rr['all_deduplicated']['references'],rr['gtdb_CheckM2_QC_deduplicated']['reference_complete_lower']+'/'+rr['gtdb_CheckM2_QC_deduplicated']['references']])
t=ax.table(cellText=cell,colLabels=['Focal genome','System','Focal KO set','All references','QC references'],colWidths=[.15,.31,.16,.19,.19],cellLoc='left',loc='center');t.auto_set_font_size(False);t.set_fontsize(8.5);t.scale(1,1.65)
for (r,c),cell in t.get_celld().items():
 cell.set_edgecolor('white');cell.set_facecolor('#e4eef0' if r==0 else ('#f4f6f6' if r%2 else 'white'))
 if r==0:cell.set_text_props(weight='bold')
ax=fig.add_subplot(gs[1]);ax.text(0,1.08,'B  Local gene arrangements',fontweight='bold',fontsize=12,transform=ax.transAxes)
tracks=[('C-27.9',['K06718','K00836','K06720'],['ectA','ectB','ectC'],'contig_261'),('P-G.22',['K02002','K02001','K02000'],['ProX-family','ProW-family','ProV-family'],'contig_1219'),('NaB-G.1',['K01546','K01547','K01548'],['kdpA','kdpB','kdpC'],'contig_5278'),('D16_ont.3',['K01547','K01546','K01548'],['kdpB','kdpA fragments','kdpC'],'contig_401')]
colors={'K06718':'#2a7f81','K00836':'#5fadb0','K06720':'#a5d5d2','K02002':'#6b72a8','K02001':'#9198c2','K02000':'#b5bddb','K01546':'#d49642','K01547':'#516b86','K01548':'#91a5b9'}
for i,(g,ks,names,contig) in enumerate(tracks):
 y=3-i;rr=[r for r in e if r['genome']==g and r['ko'] in ks and r['contig']==contig and r['primary']=='True'];lo=min(int(r['gene_start']) for r in rr);hi=max(int(r['gene_end']) for r in rr);rev=all(r['strand']=='-1' for r in rr)
 ax.plot([0,hi-lo+1],[y,y],color='#b7c0c4',lw=1,zorder=0)
 for r in rr:
  start=int(r['gene_start']);end=int(r['gene_end']);x=hi-end if rev else start-lo;length=end-start+1;forward=(r['strand']=='1')!=rev;dx=length if forward else -length;origin=x if forward else x+length
  ax.add_patch(FancyArrow(origin,y,dx,0,width=.21,head_width=.36,head_length=min(95,length*.25),length_includes_head=True,color=colors[r['ko']],linewidth=0))
  name=names[ks.index(r['ko'])]
  if g=='D16_ont.3' and r['ko']=='K01546':name='KdpA N' if int(r['hmm_start'])<200 else 'KdpA C'
  ax.text(x+length/2,y+.27,name,ha='center',va='bottom',fontsize=8)
 ax.text(-100,y,g,ha='right',va='center',fontsize=9,fontweight='bold')
 if g=='C-27.9':note='EctABC protein sequences shared by four recovered genomes'
 elif g=='D16_ont.3':note='Identical 5,335-bp region in three ONT and two PacBio assemblies'
 else:note='Three neighbouring predicted coding sequences'
 ax.text(0,y-.35,note,fontsize=8,color='#47545b',va='top')
ax.set_xlim(-50,4700);ax.set_ylim(-.62,3.65);ax.set_yticks([]);ax.set_xlabel('Position from the first shown gene (bp; transcription oriented)');ax.spines['left'].set_visible(False);ax.set_xticks([0,1000,2000,3000,4000]);fig.subplots_adjust(left=.18,right=.98,top=.91,bottom=.11)
fig.savefig(out/'comparative-loci.pdf');fig.savefig(out/'comparative-loci.png',dpi=180);print(out/'comparative-loci.pdf')
