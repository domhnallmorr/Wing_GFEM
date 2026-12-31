"""Summarise the largest absolute median in each bay and its closest competitor."""
from collections import defaultdict, Counter
import csv
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap

out=Path(__file__).resolve().parents[3]/'05_Analysis/static/L12-fittings'
parts=['Upper skin','Upper stringers','Front upper cap','Rear upper cap','Lower skin','Lower stringers','Front lower cap','Rear lower cap','Front web','Rear web']
def rows(name):
    with (out/name).open() as f:return list(csv.DictReader(f))
def main():
    vals=defaultdict(list)
    for r in rows('bays.csv'):
        if r['component'] in parts:
            vals[r['component'],int(r['location'][3:])].append((float(r['median_MPa']),r['case_id']))
    ordered=[];rowsout=[]
    for part in parts:
        row=[]
        for b in range(1,27):
            options=sorted(vals[part,b],key=lambda q:-abs(q[0]))
            assert len(options)==36
            (peak,cid),(second,other)=options[:2]
            row.append(cid)
            rowsout.append([part,b,cid,peak,other,second,100*(1-abs(second/peak))])
        ordered.append(row)
        print(part,Counter(row))
    with (out/'critical_bays.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow('component bay case_id median_MPa runner_up runner_up_MPa gap_pct_of_peak'.split())
        writer.writerows(rowsout)
    keys=list(dict.fromkeys(c for row in ordered for c in row))
    palette=['#14667a','#e3963c','#914766','#8ba956','#6660a4','#b84735','#6696b9','#57705d','#a05e2d','#813f60']
    if len(keys)>len(palette):palette=plt.cm.tab20.colors
    mat=np.array([[keys.index(c) for c in row] for row in ordered])
    fig,ax=plt.subplots(figsize=(13,5.4))
    fig.subplots_adjust(left=.155,right=.979,top=.75,bottom=.18)
    ink='#173650'
    fig.text(.035,.91,'Governing load case by wing bay',weight='bold',size=19,color=ink)
    fig.text(.035,.85,'Largest absolute bay median across all 36 L12 solutions   /   Axial stress for covers and caps, shear magnitude for webs',color=ink,size=11)
    ax.imshow(mat,cmap=ListedColormap(palette[:len(keys)]),aspect='auto',interpolation='nearest',vmin=-.5,vmax=len(keys)-.5)
    ax.set_xticks(range(26),range(1,27)); ax.xaxis.tick_top()
    ax.set_yticks(range(len(parts)),parts)
    ax.set_xticks(np.arange(-.5,26,1),minor=True);ax.set_yticks(np.arange(-.5,len(parts),1),minor=True)
    ax.grid(which='minor',color='white',linewidth=1.2)
    ax.spines[:].set_visible(False);ax.tick_params(which='both',length=0,labelcolor=ink,pad=6)
    for i,(_,b,_,peak,*_) in enumerate(rowsout):
        j=i//26
        color='white' if mat[j,b-1] in (0,2,4,5,7,9) else '#142c40'
        ax.text(b-1,j,f'{peak:.0f}',ha='center',va='center',color=color,fontsize=8)
    fig.legend(handles=[Patch(color=palette[i],label=k) for i,k in enumerate(keys)],loc='lower left',bbox_to_anchor=(.025,.071),ncol=5,frameon=False,fontsize=9)
    fig.text(.035,.035,'Values in MPa, rounded after ranking. Negative axial stress indicates compression. Bay 9 spans WA09–WA10.',color=ink,fontsize=10)
    fig.savefig(out/'critical_bays.png',dpi=150)
    plt.close(fig)
if __name__=='__main__':main()
