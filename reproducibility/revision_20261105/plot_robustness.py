from pathlib import Path
import csv
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
rows=list(csv.DictReader((ROOT/'reviews/revision-20261105/intervention-structural-sensitivity.tsv').open(),delimiter='\t'))
items=[('rain-schedule','four','Four showers'),('rain-schedule','daily','Daily drizzle'),('mulch-only','1.0','Full mulch'),('shade-only','1.0','Shade only'),('mulch-and-shade','1.0','Mulch and shade'),('warmer-soil-only','4.0','Soil warming'),('warmer-climate','4.0','Climate warming'),('irrigation-interval','1.0','Daily irrigation'),('irrigation-interval','10.0','10-day irrigation'),('biochar-dose','5.0','5% biochar'),('offroad-passes','50.0','50 vehicle passes'),('panel-cover','1.0','Solar-panel cover')]
modes=['threshold','dry_floor_1pct','dry_floor_5pct','diffusion_only'];colors=['#0072B2','#009E73','#E69F00','#CC79A7']
fig,ax=plt.subplots(figsize=(8.0,6.2))
for j,(mode,col) in enumerate(zip(modes,colors)):
 for i,(series,level,label) in enumerate(items):
  r=[x for x in rows if x['series']==series and x['level']==level and x['activation']==mode]
  vals=[float(x['change_pct']) for x in r];central=float(next(x['change_pct'] for x in r if x['parameter_set']=='reference'))
  y=len(items)-1-i+(j-1.5)*.17
  ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1.5)
  ax.scatter([central],[y],color=col,s=14,zorder=4,label=['Threshold','1% dry activity','5% dry activity','Diffusion only'][j] if i==0 else None)
ax.axvline(0,color='#777777',lw=.7);ax.set_yticks(range(len(items)),[x[2] for x in items[::-1]])
ax.set_xscale('symlog',linthresh=20);ax.set_xticks([-100,-50,0,50,100,300,800],['−100','−50','0','50','100','300','800'])
ax.set_xlabel('Change in 14-day hydrogen uptake relative to the paired baseline (%)')
ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',alpha=.2)
ax.legend(loc='upper center',bbox_to_anchor=(.45,1.1),ncol=2,frameon=False,fontsize=9)
fig.tight_layout();fig.savefig(ROOT/'paper/figures/intervention_structural_sensitivity.pdf');fig.savefig(ROOT/'paper/figures/intervention_structural_sensitivity.png',dpi=180)
