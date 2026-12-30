"""Run after python -m notebooks.39_patent_shift."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
d = pd.read_csv(root/'data/processed/v3/patent_shift.csv')
a = d.groupby(['Patent Number','assay_class']).agg(
    n=('row','size'),q25=('pIC50',lambda y:y.quantile(.25)),median=('pIC50','median'),
    q75=('pIC50',lambda y:y.quantile(.75)),fold=('source_fold','first'),
    sim_s=('scaffold_sim','median'),sim_p=('source_sim','median'),
    mae_s=('scaffold_ae','mean'),mae_p=('source_ae','mean'),bias_p=('source_error','mean')
).reset_index().sort_values('n',ascending=False).reset_index(drop=True)
a['extra_ae']=a.n*(a.mae_p-a.mae_s)
a['share_abs_error']=a.n*a.mae_p/d.source_ae.sum()
a.to_csv(root/'study/10-patents.csv',index=False)
print(a.round(3).to_string(index=False))
for _,t in d.groupby('source'):
    other=d.drop(t.index)
    print(t.source.iloc[0],round((other.source_ae-other.scaffold_ae).mean(),3))
print('worse rows',sum(d.source_ae>d.scaffold_ae),'lower similarity',sum(d.source_sim<d.scaffold_sim))
fig,axes=plt.subplots(1,3,figsize=(12.6,8.8))
fig.subplots_adjust(left=.218,right=.97,top=.83,bottom=.117,wspace=.19)
navy='#152945'
plt.rcParams['text.color']=navy
fig.text(.034,.935,'KRAS G12D   /   Patent-level diagnostics',size=20,weight='bold')
fig.text(.035,.889,'v3    •    1,659 rows    /    18 patents    /    17 source groups',size=11)
fig.text(.56,.889,'●  Binding',color='#7541a5')
fig.text(.665,.889,'●  Exchange',color='#007f79')
fig.text(.79,.889,'○  Scaffold     ●  Source',color=navy)
for j,(ax,title,xlim) in enumerate(zip(axes,['Measured pIC50','Nearest train similarity','Mean absolute error'],[(4,10.2),(0,1),(0,max(1.6,a.mae_p.max()+.15))])):
    ax.set_title(title,pad=12,fontsize=12,loc='left',color=navy,weight='bold')
    ax.set_ylim(len(a)-.45,-.6)
    ax.set_xlim(*xlim)
    ax.set_yticks(range(len(a)))
    ax.set_yticklabels([f"{r['Patent Number']}   ({r.n})" for _,r in a.iterrows()] if j==0 else [])
    ax.tick_params(length=0,colors=navy,labelsize=9,pad=6)
    ax.spines[:].set_visible(False)
    ax.grid(axis='x',color='#e2e9f2')
    for i,r in a.iterrows():
        if i%2==0: ax.axhspan(i-.48,i+.48,color='#f5f8fc',zorder=-1)
        color='#7541a5' if r.assay_class=='binding' else '#007f79'
        if j==0:
            ax.plot([r.q25,r.q75],[i,i],lw=4,color=color,alpha=.42)
            ax.scatter(r['median'],i,color=color,s=36,zorder=3)
        else:
            x,y=(r.sim_s,r.sim_p) if j==1 else (r.mae_s,r.mae_p)
            ax.plot([x,y],[i,i],color='#9eacbf',lw=2)
            ax.scatter(x,i,facecolors='white',edgecolors=navy,s=45,zorder=3)
            ax.scatter(y,i,color=color,s=27,zorder=4)
fig.text(.035,.04,'Left: median and middle 50%     /     Center: median maximum Tanimoto similarity     /     Right: held-out MAE in pIC50 units',size=10)
fig.savefig(root/'study/10-patents.png',dpi=145)
