"""Plot v0.1 properties from the powered deck and P04 member register."""
from pathlib import Path
import csv,re,collections
base=Path(__file__).resolve().parent
p04=base/'WB-02/GFEM/M01L/P04'
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
s=(base/'example.inp').read_text().upper().replace(' ','')
tags={k:list(map(int,re.findall(r'\d+',v))) for k,v in re.findall(r'^\*ELSET,ELSET=(\w+)\n([^*]+)',s,re.M)}
t={i:float(v) for k,v in re.findall(r'^\*SHELLSECTION,ELSET=(\w+),.*\n([\d.]+)',s,re.M) for i in tags[k]}
els={int(r['element']):r for r in read(p04/'mass/elements.csv')}

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection,LineCollection
from matplotlib.patches import Rectangle,Patch

out=base/'report/figures'
beams={k:[int(line.split(',')[0]) for line in v.strip().splitlines()]
       for k,v in re.findall(r'^\*ELEMENT,TYPE=B32R,ELSET=(\w+)\n([^*]+)',s,re.M)}
dims={i:tuple(map(float,v.split(','))) for k,v in re.findall(
    r'^\*BEAMSECTION,ELSET=(\w+),.*\n([\d.,]+)',s,re.M) for i in beams[k]}
assert len(t)==11175 and len(dims)==8410 and set(els)==(set(t)&set(els))|set(dims)
assert not set(t)&set(dims)
parts=read(p04/'members.csv')
assert set(dims)=={int(r['element']) for r in parts}
groups=collections.defaultdict(dict)
bays=collections.defaultdict(set)
local=collections.defaultdict(set)
for i,r in els.items():
    if i in t:
        if r['component'].startswith('Gear'):
            local[r['group']].add(t[i])
        else:
            bays[r['component'],int(r['bay'])].add(t[i])
for k in ['FWD7','FWD8','SPIGOT_PLATE','AFT_LUG','AFT_WEB']:
    local[k].update(t[i] for i in tags[k])
for r in parts:
    i=int(r['element'])
    assert dims[i]==(float(r['depth_mm']),float(r['width_mm']))
    groups[r['source']][r['part']]=dims[i]
assert sum(map(len,groups.values()))==8410
lines=[]
for k,sec in groups.items():
    r=els[int(k)]
    name,b=r['component'],int(r['bay'])
    area=sum(a*w for a,w in sec.values())
    bays[name,b].add(area)
    if 'stringers' in name:
        bays['Wall',b].add(sec['WEB'][1])
        assert len(sec)==(3 if name.startswith('Upper') else 2)
    else:
        d,w=sec['SPAR']
        bays['Cap size',b].add(f'{w:g} × {d:g}')
for p in parts:
    if p['part']=='FOOT':
        lines.append((p['line'],[int(p[x]) for x in ('start','mid','end')],int(p['source'])))
assert all(len(a)==1 for a in list(bays.values())+list(local.values()))
def value(name,b):
    v,=bays[name,b]
    return v
def gauge(name):
    v,=local[name]
    return v
labels=['Upper skin','Lower skin','Front web','Rear web','Main ribs','Wall','Upper stringers','Lower stringers','Cap size','Spar caps']
B=range(1,27)
with (base/'results/initial_properties.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.writer(f)
    w.writerow(['bay','upper_mm','lower_mm','front_web_mm','rear_web_mm','main_rib_mm','stringer_wall_mm',
                'upper_I_mm2','lower_T_mm2','cap_width_x_depth_mm','each_cap_mm2'])
    for b in B:w.writerow([b]+[value(n,b) for n in labels])
ink='#142f49'
plt.rcParams.update({'text.color':ink,'font.size':11,'axes.labelcolor':ink,'xtick.color':ink})
def start(title,sub,height):
    f=plt.figure(figsize=(14,height))
    f.text(.045,.943,title,weight='bold',size=22)
    f.text(.045,.896,sub,size=12)
    return f
def save(f,name):
    f.savefig(out/(name+'.png'),dpi=165)
    plt.close(f)
fig=start('Initial wing box properties','WB-02   /   P04     •     Right wing     •     Bay numbers run from the root to the tip',9)
ax=fig.add_axes([.045,.14,.92,.72])
ax.set(xlim=(-6.6,26),ylim=(11.65,-1.7))
ax.axis('off')
ax.text(-6.6,-.74,'BAY',weight='bold',size=10)
for b in B:ax.text(b-.5,-.74,str(b),ha='center',weight='bold',size=10)
for x in [4,8,13,19]:
    ax.text(x,-1.44,f'WA{x+1:02}',size=10,ha='center',color='#a34415',weight='bold')
    ax.plot([x,x],[-1.22,5.05 if x in (4,13) else 10.94],color='#a34415',lw=.95,zorder=3)
ys=[0,1,2,3,4,5.55,6.55,7.55,9.1,10.1]
names=['Upper cover','Lower cover','Front spar web','Rear spar web','Main rib','Stringer wall','Upper I section','Lower T section','Cap width × depth','Each spar cap']
for j,(key,y) in enumerate(zip(labels,ys)):
    unit='mm²' if j in (6,7,9) else 'mm'
    ax.text(-6.6,y+.43,names[j],va='center',weight='bold')
    ax.text(-.4,y+.43,unit,ha='right',va='center',color='#557087')
    palette=plt.cm.Blues if j<5 else plt.cm.BuGn if j<8 else plt.cm.Purples
    vals=[value(key,b) for b in B]
    for lo,hi in zip([0,4,8,13,19] if j<5 else [0,8,19],[4,8,13,19,26] if j<5 else [8,19,26]):
        v=vals[lo]
        assert all(i==v for i in vals[lo:hi])
        scale=(v-2)/7 if j<5 else {0:1,8:.55,19:.12}[lo]
        ax.add_patch(Rectangle((lo,y),hi-lo,.86,facecolor=palette(.17+.71*scale)))
        ax.text((lo+hi)/2,y+.43,v if isinstance(v,str) else f'{v:g}',va='center',ha='center',
                weight='bold',size=13,color='white' if scale>.67 else ink)
fig.text(.045,.115,'Areas are per member. Both covers use the same stringer wall thickness. All four spar caps use the same section.',size=11)
fig.text(.045,.072,'Gear extension   /   Upper and lower covers %.1f and %.1f mm    •    False spar %g mm    •    Other gear webs %g mm'%
    tuple(map(gauge,['UPPER_GEAR','LOWER_GEAR','FALSESPAR','GEARRIB'])))
fig.text(.045,.034,'Pylon attachments   /   Four plates %g mm    •    Aft web %g mm    •    Material throughout   /   Generic aluminium, E = 70 GPa, ν = 0.33'%
    (gauge('FWD7'),gauge('AFT_WEB')))
save(fig,'initial_properties')

xy={}
for line in s.split('*NODE\n',1)[1].split('*')[0].strip().splitlines():
    i,x,y,z=map(float,line.split(','))
    xy[int(i)]=(y/1000,x/1000)
faces={}
for block in re.findall(r'^\*ELEMENT,TYPE=S(?:8R|6),.*\n([^*]+)',s,re.M):
    for line in block.strip().splitlines():
        i,*nodes=map(int,line.split(','))
        faces[i]=[xy[n] for n in nodes[:len(nodes)//2]]
assert set(faces)==set(t)
colors=['#133c66','#226898','#409cb4','#86cfc6','#b0ded4','#e0f3e7']
beamcolors=['#144675','#008673','#c06a10']
for mode in ('covers','stringers'):
    cover=mode=='covers'
    fig=start('Cover thickness' if cover else 'Stringer section area',
              'Right wing in plan    /    Forward up    •    Y measured from the aircraft centreline    •    '+('Shell thickness in mm' if cover else 'Area per stringer in mm², excluding skin'),6.6)
    for j,side in enumerate(['Upper','Lower']):
        left=.045+.49*j
        ax=fig.add_axes([left,.21,.435,.566])
        ax.set(xlim=(1.68,16.55),ylim=(-8.15,.22),aspect='equal',yticks=[],xticks=np.arange(2,17,2))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
        ax.set_xlabel('Y  (m)',labelpad=7)
        ids=[i for i,r in els.items() if r['component']==side+' skin' or r['group']==side.upper()+'_GEAR']
        values=sorted({t[i] for i in ids},reverse=True)
        col=dict(zip(values,colors[j:j+5],strict=True))
        ax.add_collection(PolyCollection([faces[i] for i in ids],facecolors=[col[t[i]] if cover else '#edf2f6' for i in ids],
            edgecolors='#16345035' if cover else '#d8e2eb',linewidth=.18))
        if not cover:
            a=sorted({value(side+' stringers',b) for b in B},reverse=True)
            col=dict(zip(a,beamcolors,strict=True))
            lineparts=[([xy[i] for i in ns],col[value(side+' stringers',int(els[k]['bay']))]) for l,ns,k in lines if l.startswith(side.upper())]
            ax.add_collection(LineCollection([p for p,c in lineparts],colors=[c for p,c in lineparts],linewidths=1.65))
        fig.text(left,.811,side+' cover' if cover else side+(' I stringers' if not j else ' T stringers'),size=15,weight='bold')
        fig.legend(handles=[Patch(color=c,label=f'{v:g}') for v,c in col.items()],bbox_to_anchor=(left,.10),loc='center left',
                   frameon=False,ncol=len(col),columnspacing=1.25,handlelength=1.35,borderaxespad=0)
        for b in ([5,9,14,20] if cover else [9,20]):
            pts=[xy[int(p['start'])] for p in parts if p['line']==('CAP_02' if not j else 'CAP_04') and int(els[int(p['element'])]['bay'])==b]
            x,y=min(pts)
            ax.annotate(f'WA{b:02}',(x,y),xytext=(x+.42,y+1.24),fontsize=9,weight='bold',arrowprops=dict(arrowstyle='-',color=ink,lw=.8))
    fig.text(.045,.029,'Both covers share the same colour scale. The inboard aft extension includes the gear covers.' if cover else 'Beam paths follow the actual mesh. A line ending inside the box marks a stringer termination or interruption.',size=10)
    save(fig,'initial_'+mode)
print(len(t),'shells,',len(dims),'beam parts,',len(lines),'stringer segments')

# Separate plan views keep the ribs and the two spar webs legible.
fig=start('Spar web and rib thickness','Right wing in plan    /    Forward up    •    Main box only    •    All gauges in mm',6.6)
for j,items in enumerate([['Front web','Rear web'],['Main ribs']]):
    left=.045+.49*j
    ax=fig.add_axes([left,.21,.435,.566])
    ax.set(xlim=(1.68,16.55),ylim=(-8.15,.22),aspect='equal',yticks=[],xticks=np.arange(2,17,2))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    ax.set_xlabel('Y  (m)',labelpad=7)
    ax.add_collection(PolyCollection([faces[i] for i,r in els.items() if r['component']=='Upper skin'],facecolors='#edf2f6',edgecolors='none'))
    ids=[i for i,r in els.items() if r['component'] in items]
    values=sorted({t[i] for i in ids},reverse=True)
    colors=['#142f59','#2d63b4','#008986','#d49827','#ad5434','#885795']
    col=dict(zip(values,colors))
    ax.add_collection(PolyCollection([faces[i] for i in ids],facecolors=[col[t[i]] for i in ids],
            edgecolors=[col[t[i]] for i in ids],linewidth=2.7 if not j else 1.65))
    fig.text(left,.811,['Front and rear spar webs','Main ribs'][j],size=15,weight='bold')
    fig.legend(handles=[Patch(color=c,label=f'{v:g}') for v,c in col.items()],bbox_to_anchor=(left,.10),loc='center left',
               frameon=False,ncol=len(col),columnspacing=1.15,handlelength=1.25,borderaxespad=0)
    for b in [5,9,14,20]:
        pts=[xy[int(p['start'])] for p in parts if p['line']=='CAP_02' and int(els[int(p['element'])]['bay'])==b]
        x,y=min(pts)
        ax.annotate(f'WA{b:02}',(x,y),xytext=(x+.42,y+1.24),fontsize=9,weight='bold',arrowprops=dict(arrowstyle='-',color=ink,lw=.8))
    if not j:
        ax.text(2.05,-.005,'Front',weight='bold',va='bottom')
        ax.text(2.05,-3.65,'Rear',weight='bold')
fig.text(.045,.029,'Each panel has its own gauge legend. Web and rib outlines are widened for visibility. Rib 27 uses the same gauge as rib 26.',size=10)
save(fig,'initial_webs')
