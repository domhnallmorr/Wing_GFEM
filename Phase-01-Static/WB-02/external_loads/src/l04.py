"""Cumulative dry-wing relief, evaluated at WA and both sides of each point mass."""
import csv
import json
import platform
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import l02
from generate import HEADER, ROOT, M01, digest, read, resultant, verify_archive

out = ROOT/'runs/L04'
ledger = 'mass_model/ledger.csv'
groups = {
    'L03': ['engine_pylon'],
    'L04A': ['structure'],
    'L04B': ['leading_edge','trailing_edge','wingtip'],
    'L04C': ['flight_controls','hydraulics','fuel_equipment','electrical','anti_ice'],
    'L04D': ['main_gear'],
}
labels = ['Engine','Primary','Secondary','Systems','Gear']
colors = ['#34485d','#197ac1','#88449b','#d98212','#008375']
metrics = 'vertical_up_kN bending_up_kNm torsion_kNm'

def save(name,header,rows):
    with (out/name).open('w',newline='') as f:
        csv.writer(f).writerows([header.split(),*rows])

def references(pts,wa,special):
    refs = [(r['WA'],pts[i],l02.basis(pts,i),True) for i,r in enumerate(wa)]
    for label,y in special.items():
        j = np.searchsorted(pts[:,1],y)
        t = (y-pts[j-1,1])/(pts[j,1]-pts[j-1,1])
        p = pts[j-1]+t*(pts[j]-pts[j-1])
        p[1] = y
        s = (1-t)*refs[j-1][2][1]+t*refs[j][2][1]
        s /= np.linalg.norm(s)
        f = np.cross(s,[0,0,1])
        f /= np.linalg.norm(f)
        R = np.array([f,s,np.cross(f,s)])
        refs.extend([(label+'_IN',p,R,True),(label+'_OUT',p,R,False)])
    return sorted(refs,key=lambda r:r[1][1])

def plot(refs,values):
    y = np.array([p[1] for _,p,_,_ in refs])
    ticks = [i for i,(name,*_) in enumerate(refs) if name in
             ('WA01','WA04','WA07','WA10','WA13','WA16','WA19','WA22','WA25','WA27')]
    titles = ['Vertical shear (kN)','Flapwise bending (kN·m)','Torsion (kN·m)']
    fig,axes = plt.subplots(3,2,figsize=(12,9),sharex='col',width_ratios=[1.55,1])
    fig.subplots_adjust(left=.075,right=.975,top=.84,bottom=.11,hspace=.36,wspace=.16)
    fig.text(.075,.95,'WB-02    /    Dry wing mass relief',size=18,color=colors[0],weight='bold')
    fig.text(.075,.914,'Right wing    •    65,000 kg    /    1g    /    Elliptical lift    /    No fuel',color='#47647b')
    for k,(ax,dx) in enumerate(axes):
        ax.set_title(titles[k],loc='left',size=11,color=colors[0],weight='bold')
        dx.set_title('Change from preceding case  ('+('kN' if k==0 else 'kN·m')+')',
                     loc='left',size=10,color=colors[0],weight='bold')
        for i,(case,v) in enumerate(zip(groups,values)):
            ax.plot(y,v[:,k],color=colors[i],lw=1.9,ls=['--','-','-','--','-'][i],
                    label=case+'  '+('' if i==0 else '+ ')+labels[i],zorder=6-i)
            if i:
                dx.plot(y,v[:,k]-values[i-1,:,k],color=colors[i],lw=1.9)
        for panel in [ax,dx]:
            panel.grid(axis='y',alpha=.16)
            panel.spines[:].set_visible(False)
            panel.tick_params(length=0,pad=5,labelsize=8)
            panel.axhline(0,color='#8799a6',lw=.8,zorder=0)
            for name,p,_,_ in refs:
                if name.endswith('_IN'):
                    panel.axvline(p[1],color='#77899a',ls=':',lw=1,zorder=0)
            panel.set_xlim(1.6,16.6)
            panel.margins(y=.12)
        if k==0:
            for x,label in [(2.625,'Gear'),(5.7805,'Engine')]:
                ax.text(x+.12,.93,label,transform=ax.get_xaxis_transform(),size=8,color='#526679')
    axes[-1,0].set_xticks(y[ticks],[refs[i][0]+'\n'+f'{y[i]:.2f}' for i in ticks])
    axes[-1,1].set_xticks([2,4,6,8,10,12,14,16])
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.065,.905),
               ncol=5,frameon=False,fontsize=9)
    fig.text(.075,.034,'Station and Y from centreline (m)',color=colors[0],size=10)
    fig.text(.655,.034,'Y from centreline (m)',color=colors[0],size=10)
    fig.savefig(out/'overlay.png',dpi=135)
    plt.close(fig)

def main():
    verify_archive()
    out.mkdir(exist_ok=True,parents=True)
    wa = read(l02.stations)
    pts = np.array([[float(r[k+'_m']) for k in 'xyz'] for r in wa])
    masses = []
    special = {}
    for r in read(ledger):
        if r['side']!='right' or r['state']!='dry' or r['component']=='fuel':
            continue
        name = r['component']
        p = np.array([float(r[k+'_mm']) for k in 'xyz'])/1000
        if not r['bay']:
            special[{'engine_pylon':'ENGINE','main_gear':'GEAR'}[name]] = p[1]
        masses.append((r['bay'] or name,name,p,float(r['kg'])))
    assert {r[1] for r in masses}==set(sum(groups.values(),[]))
    refs = references(pts,wa,special)
    edges = np.unique(np.r_[l02.ys,pts[:,1],list(special.values())])
    loads,bounds = [],{}
    for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
        source = 'centre' if hi<=pts[0,1] else ('tip' if lo>=pts[-1,1] else 'exposed')
        key = f'S{i:02}'
        loads.append((key,source,*l02.strip(lo,hi)))
        bounds[key] = (lo,hi)
    cases,applied,cuts,local,comparison,values,roots = {},[],[],[],[],[],[]
    total = 0
    for case,names in groups.items():
        added = 0
        for key,name,p,m in masses:
            if name in names:
                added += m
                loads.append((key,name,p,np.array([0,0,m*l02.c['g_m_s2']*l02.c['n'],0,0,0])))
        total += added
        cases[case] = dict(add=names,added_kg=added,cumulative_kg=total)
        for key,name,p,w in loads:
            applied.append([case,0,key,'WB02',*p,*w,name,*bounds.get(key,('',''))])
        vals = []
        for j,(label,p,R,include) in enumerate(refs):
            w = resultant(loads,p,include)
            v = np.array([-w[2],-R[0]@w[3:],R[1]@w[3:]])/1000
            step = v-values[-1][j] if values else np.zeros(3)
            change = v-values[0][j] if values else np.zeros(3)
            cuts.append([case,0,label,'WB02',*p,*w])
            local.append([case,label,p[1],*v,-R[2]@w[:3]/1000,*R[1]])
            comparison.append([case,label,p[1],*v,*step,*change])
            if j==0:
                roots.append([case,added,total,*v,*step,*change])
            vals.append(v)
        values.append(np.array(vals))
    columns = ' '.join(prefix+k for prefix in ['','step_','vs_L03_'] for k in metrics.split())
    save('applied.csv',HEADER+' source y_start_m y_end_m',applied)
    save('cuts.csv',HEADER,cuts)
    save('stations.csv','case_id WA y_m '+metrics+' local_up_kN span_x span_y span_z',local)
    save('comparison.csv','case_id WA y_m '+columns,comparison)
    save('root.csv','case_id added_kg cumulative_kg '+columns,roots)
    plot(refs,np.array(values))
    meta = dict(cases=cases,frame='WB02',mass_state='M01 dry subsets',lift=l02.c,
                trim=False,time_s=0,altitude_m=None,speed_m_s=None,gust_sign=None,H_m=None,
                solver=None,python=platform.python_version(),numpy=np.__version__,matplotlib=matplotlib.__version__,
                sha256={p.name:digest(p) for p in [Path(__file__),Path(l02.__file__),ROOT/'src/generate.py',
                                                 l02.config,M01/l02.stations,M01/ledger]})
    (out/'cases.json').write_text(json.dumps(meta,indent=2))

if __name__=='__main__':
    main()
