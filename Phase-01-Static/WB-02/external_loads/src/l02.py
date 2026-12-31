"""L02. Elliptical lift only on WB-02. Local projections of global cut sums."""
import json
import platform
import tomllib
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from generate import ROOT, M01, HEADER, digest, read, resultant, verify_archive
import csv

config = ROOT/'config/L02.toml'
c = tomllib.loads(config.read_text())
out = ROOT/'runs'/c['revision']
stations = 'GFEM/frozen/I02/stations.csv'
ys = np.array(c['y_m'])
a = ys[-1]
chord = np.array(c['chord_m'])
xq = (chord[0]-chord)/4 - c['aft_m']
zq = -np.array(c['rise_m'])
W = c['mass_kg']*c['g_m_s2']*c['n']
case = 'L02_ELLIPSE_1G'

def save(name,header,rows):
    with (out/name).open('w',newline='') as f:
        csv.writer(f).writerows([header.split(),*rows])

def strip(lo,hi):
    # Integrate force and its three first moments. Split at every geometry break.
    u,v = np.arcsin(np.array([lo,hi])/a)
    nodes,weights = np.polynomial.legendre.leggauss(8)
    t = (v+u)/2 + nodes*(v-u)/2
    y = a*np.sin(t)
    dL = W/np.pi*(v-u)*weights*np.cos(t)**2
    points = np.column_stack((np.interp(y,ys,xq),y,np.interp(y,ys,zq)))
    return np.average(points,axis=0,weights=dL),np.array([0,0,-sum(dL),0,0,0])

def basis(points,i):
    span = points[min(i+1,len(points)-1)]-points[max(0,i-1)]
    span /= np.linalg.norm(span)
    forward = np.cross(span,[0,0,1])
    forward /= np.linalg.norm(forward)
    return np.array([forward,span,np.cross(forward,span)])

def plot(y,values):
    fig,axes = plt.subplots(3,1,figsize=(10,8),sharex=True)
    fig.subplots_adjust(left=.11,right=.96,top=.86,bottom=.12,hspace=.34)
    fig.text(.11,.945,'WB-02    /    Elliptical lift only',fontsize=18,weight='bold',color='#17354b')
    fig.text(.11,.905,'L02     •     Right wing     /     65,000 kg     /     1g     /     Quarter-chord lift',color='#456071')
    for ax,v,label,color in zip(axes,values.T,
            ['Vertical shear  ·  kN','Flapwise bending  ·  kN m','Torsion  ·  kN m'],
            ['#136e79','#26538c','#af5625']):
        ax.set_title(label,loc='left',size=11,weight='bold',color=color)
        ax.axhline(0,color='#8799a6',lw=.8)
        ax.axvline(ys[1],color='#8395a2',ls='--',lw=1)
        ax.plot(y,v,'o-',ms=4,color=color,lw=2)
        ax.fill_between(y,v,color=color,alpha=.07)
        ax.grid(axis='y',alpha=.18)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,labelsize=9)
        ax.margins(y=.16)
        for i in [0,-1]:
            ax.annotate(f'{v[i]:,.2f}',(y[i],v[i]),xytext=(7,1) if i==0 else (-6,10),
                        textcoords='offset points',ha='left' if i==0 else 'right',color=color,weight='bold',size=9)
    axes[0].text(ys[1]+.14,.86,'Planform kink',transform=axes[0].get_xaxis_transform(),size=9,color='#536876')
    ix=[0,3,6,9,12,15,18,21,24,26]
    axes[-1].set_xticks(y[ix],[f'WA{i+1:02}\n{y[i]:.2f}' for i in ix])
    axes[-1].set_xlim(y[0]-.25,y[-1]+.4)
    fig.text(.5,.038,'Station and distance from centreline (m)',ha='center',size=10)
    fig.savefig(out/'distributions.png',dpi=145)
    plt.close(fig)

def main():
    verify_archive()
    out.mkdir(exist_ok=True,parents=True)
    rows = read(stations)
    points = np.array([[float(r[k+'_m']) for k in 'xyz'] for r in rows])
    edges = np.unique(np.r_[ys,points[:,1]])
    loads,applied,cuts,local = [],[],[],[]
    for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
        p,w = strip(lo,hi)
        source = 'centre' if hi<=points[0,1] else ('tip' if lo>=points[-1,1] else 'exposed')
        name = f'S{i:02}'
        loads.append((name,source,p,w))
        applied.append([case,0,name,'WB02',*p,*w,source,lo,hi])
    for i,(row,p) in enumerate(zip(rows,points)):
        w = resultant(loads,p)
        R = basis(points,i)
        f,m = R@w[:3],R@w[3:]
        cuts.append([case,0,row['WA'],'WB02',*p,*w])
        local.append([row['WA'],p[1],-w[2]/1000,-m[0]/1000,m[1]/1000,-f[2]/1000,*R[1]])
    save('applied.csv',HEADER+' source y_start_m y_end_m',applied)
    save('cuts.csv',HEADER,cuts)
    save('stations.csv','WA y_m vertical_up_kN bending_up_kNm torsion_kNm local_up_kN span_x span_y span_z',local)
    plot(points[:,1],np.array([r[2:5] for r in local]))
    meta=dict(case_id=case,config=c,frame='WB02',mass_state=None,trim=False,time_s=0,
              altitude_m=None,speed_m_s=None,gust_sign=None,H_m=None,solver=None,
              geometry='I02 via M01',python=platform.python_version(),numpy=np.__version__,
              matplotlib=matplotlib.__version__,sha256={p.name:digest(p) for p in
              [config,Path(__file__),ROOT/'src/generate.py',M01/stations]})
    (out/'cases.json').write_text(json.dumps(meta,indent=2))

if __name__=='__main__':
    main()
