"""Regenerate the publication plots from the released input deck and CSVs."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
base=Path(__file__).resolve().parent
figs=base/'report/figures'
def rows(name):
    with (base/name).open(newline='') as stream:
        return list(csv.DictReader(stream))
ink,teal,orange,blue='#14324c','#007972','#c15320','#3968a6'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.color':ink,'ytick.color':ink,'axes.titleweight':'bold','font.size':10})
def save(name):
    plt.savefig(figs/(name+'.png'),dpi=165,bbox_inches='tight',pad_inches=.21)
    plt.close()
def title(fig,t,s):
    fig.text(.07,.96,t,fontsize=18,weight='bold')
    fig.text(.07,.905,s,fontsize=11)
stations=rows('WB-02/external_loads/runs/L12/stations.csv')
case='L12E-AC06-P25'
fig,axs=plt.subplots(3,1,figsize=(11,8),sharex=True)
fig.subplots_adjust(top=.84,hspace=.42,left=.09,right=.96,bottom=.12)
title(fig,'Wing section loads   /   AC06','Right wing   •   Signed outboard resultants at each section   •   Point loads retained on both sides of each jump')
for ax,key,label in zip(axs,['vertical_up_kN','bending_up_kNm','torsion_kNm'],['Vertical shear   /   kN','Bending moment   /   kN m','Torsion   /   kN m']):
    for cid,c,ls,name in [(case,teal,'-','Elliptical  +2.5g'),(case.replace('E','S'),orange,'--','Schrenk  +2.5g'),(case.replace('P25','N10'),blue,'-','Elliptical  −1g')]:
        xy=np.array([(float(r['y_m']),float(r[key])) for r in stations if r['case_id']==cid])
        ax.plot(*xy.T,color=c,ls=ls,lw=2,label=name)
    ax.grid(axis='y',alpha=.2)
    ax.axhline(0,color=ink,lw=.6)
    ax.margins(y=.16)
    ax.axvline(5.7805,ls=':',color=ink)
    ax.set_title(label,loc='left',size=11)
axs[0].text(5.93,0,'Engine',va='bottom')
axs[0].legend(ncol=3,bbox_to_anchor=(1,1.29),loc='upper right',fontsize=9,frameon=False)
axs[-1].set_xlabel('Distance from aircraft centreline, Y  /  m')
save('loads')
coords={}; nodes={}; polys={}; mode=''
for line in (base/'example.inp').read_text().splitlines():
    if line.startswith('*'):
        mode=line.upper()
        if mode.startswith('*MATERIAL'):break
    elif mode=='*NODE':
        i,x,y,z=map(float,line.split(','))
        coords[int(i)]=np.array([x,y,z])/1000
        nodes[int(i)]=(y/1000,x/1000)
    elif mode.startswith('*ELEMENT,') and 'TYPE=S' in mode:
        k,*ids=map(int,line.split(','))
        polys[k]=[nodes[i] for i in ids[:len(ids)//2]]
el=rows('results/elements.csv')
fig,axs=plt.subplots(1,2,figsize=(13,5.6))
fig.subplots_adjust(top=.83,bottom=.19,left=.07,right=.97,wspace=.15)
title(fig,'Cover stresses   /   36 manoeuvres','Extreme signed spanwise stress per element   •   Plan view, forward up   •   Each element can have a different governing case')
for ax,part,key,label in zip(axs,['Upper skin','Lower skin'],['min_MPa','max_MPa'],['Upper   /   minimum','Lower   /   maximum']):
    data={int(r['element']):float(r[key]) for r in el if r['component']==part}
    pc=PolyCollection([polys[i] for i in data],array=np.array(list(data.values())),norm=Normalize(-350,350),cmap='RdBu_r',lw=.07,edgecolors='#16345065')
    ax.add_collection(pc);ax.autoscale();ax.set_aspect('equal')
    ax.set_title(label,loc='left',fontsize=12)
    ax.set_xlabel('Y  /  m')
    ax.set_ylabel('X  /  m')
    k=max(data,key=lambda i:abs(data[i]))
    ax.annotate(f'Element {k}  •  {data[k]:+.1f} MPa',np.mean(polys[k],axis=0),xytext=(7,-.55),arrowprops=dict(arrowstyle='->',color=ink),fontsize=9,weight='bold')
fig.colorbar(pc,cax=fig.add_axes([.25,.075,.5,.027]),orientation='horizontal',label='Compression (−)     /     axial stress in MPa     /     tension (+)')
save('covers')
fig,ax=plt.subplots(figsize=(11,4.4))
fig.subplots_adjust(top=.83,left=.035,right=.965,bottom=.09)
title(fig,'Aircraft equilibrium   /   L12E-AC06-P25','Side view   •   Resultants for both wings and engines   •   Force arrows show direction only')
ax.axis('off');ax.set(xlim=(0,12),ylim=(-2,2))
ax.plot([.55,11.35],[0,0],lw=3,color=ink)
ax.plot([10.1,11.6],[.42,.42],lw=3,color=ink)
def arrow(x,y,u,v,s,c,tx,ty):
    ax.annotate('',(u,v),(x,y),arrowprops=dict(arrowstyle='-|>',lw=2.4,color=c,mutation_scale=15))
    ax.text(tx,ty,s,ha='center',color=c,weight='bold')
arrow(5.9,0,5.9,1.35,'Wing   +1,945.72 kN',teal,5.9,1.5)
arrow(10.85,.42,10.85,-.95,'Tail   −57.94 kN',orange,10.6,-1.23)
arrow(5.1,0,5.1,-1.35,'Inertia   1,887.78 kN',orange,5.1,-1.67)
arrow(3.35,-.84,.85,-.84,'Thrust   216.80 kN',blue,2.1,-1.17)
arrow(6.6,.38,9.1,.38,'Drag   216.80 kN',blue,7.85,.65)
ax.scatter(5.1,0,color=ink,s=55);ax.text(4.93,.19,'CG',ha='right')
ax.text(.55,.21,'Nose',ha='left')
ax.text(11.45,1.52,'Aft  →',ha='right')
ax.text(11.5,-1.89,'Schematic   /   offsets exaggerated   /   couples in text',ha='right',fontsize=9)
save('trim')
fig,ax=plt.subplots(figsize=(10.5,4.5))
fig.subplots_adjust(top=.79,left=.09,right=.96,bottom=.15)
title(fig,'Equilibrium residuals   /   972 comparisons','Largest absolute component at each station as a percentage of the case-specific acceptance threshold')
cuts=rows('results/sections.csv')
source=rows('WB-02/external_loads/runs/L12/cuts.csv')
for t,col,name in [('F',teal,'Force'),('M',orange,'Moment')]:
    ext=lambda r:max(abs(float(r[k])) for k in r if k.startswith(t))
    den={cid:max(ext(r) for r in source if r['case_id']==cid and r['station_id'].startswith('WA')) for cid in set(r['case_id'] for r in cuts)}
    vals=[max(1e6*max(abs(float(r['d'+t+k])) for k in (['x_N','y_N','z_N'] if t=='F' else ['x_Nm','y_Nm','z_Nm']))/den[r['case_id']] for r in cuts if int(r['WA'][2:])==i) for i in range(1,28)]
    assert max(vals)<100
    ax.plot(range(1,28),vals,'o-',color=col,label=name,lw=2,ms=4)
ax.set(xlim=(.5,27.5),ylim=(0,105),xlabel='Wing station',ylabel='Percentage of threshold',xticks=range(1,28))
ax.grid(axis='y',alpha=.2);ax.axhline(100,color=ink,ls='--',lw=1);ax.legend(frameon=False,ncol=2)
save('checks')
# Orthographic view of the actual shell corner nodes with the top covers removed.
from matplotlib.patches import Patch
fig,ax=plt.subplots(figsize=(12,5))
title(fig,'Inside the wing box   /   WB-02','Right wing   •   Upper covers hidden   •   Shell mesh at model scale')
palette={'Lower skin':'#c7deea','Main ribs':'#219288','Front web':'#325f83','Rear web':'#163b5b','Gear covers':'#ecaa59','Gear webs':'#cc672d','Pylon fittings':'#b94138'}
faces=[]
for line in (base/'example.inp').read_text().splitlines():
    if line.startswith('*'):
        mode=line.upper()
        if mode.startswith('*MATERIAL'):break
    elif mode.startswith('*ELEMENT,') and 'TYPE=S' in mode:
        k,*ids=map(int,line.split(','))
        faces.append((k,np.array([coords[i] for i in ids[:len(ids)//2]])))
comp={int(r['element']):r['component'] for r in el}
view=np.array([.56,.12,-.82]);view/=np.linalg.norm(view)
right=np.cross(view,[0,0,-1]);right/=np.linalg.norm(right)
up=np.cross(view,right)
patches=[];colors=[]
for k,xyz in sorted(faces,key=lambda item:item[1].mean(0)@view):
    part=comp[k]
    if part not in palette or (part=='Gear covers' and next(r for r in el if int(r['element'])==k)['group']=='UPPER_GEAR'):continue
    patches.append(xyz@np.array([right,up]).T)
    colors.append(palette[part])
ax.add_collection(PolyCollection(patches,facecolors=colors,edgecolors='#183648',linewidth=.17))
ax.autoscale();ax.set_aspect('equal');ax.axis('off')
fig.subplots_adjust(left=.01,right=.99,top=.89,bottom=.11)
fig.legend(handles=[Patch(color=c,label=n) for n,c in palette.items()],loc='lower center',ncol=7,frameon=False,fontsize=9)
save('wing')
