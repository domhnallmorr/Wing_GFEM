"""L09. Recover 1g right-wing external loads using L08 longitudinal balance."""
import csv
import json
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from generate import ROOT, HEADER, M01, digest, read, weight, resultant, verify_archive
from l04 import references, metrics

out = ROOT/'runs/L09'
air = ROOT.parent/'aircraft'
inputs = [ROOT/'runs/L07/applied.csv', ROOT/'runs/L08/balance.csv',
          air/'frozen/AC-01/cases.csv', air/'AM-02/cg.csv', air/'AM-02/groups.csv',
          air/'frozen/AM-01/manifest.json', M01/'manifest.json', ROOT/'config/L07.toml',
          ROOT/'config/L02.toml', ROOT/'config/L01.toml', air/'frozen/AC-01/aircraft.toml',
          *[ROOT/'src'/name for name in ('l09.py','generate.py','l04.py','l02.py')]]


def rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def save(name, header, data):
    with (out/name).open('w',newline='') as f:
        csv.writer(f).writerows([header.split(),*data])


def vector(row, keys):
    return np.array([float(row[k]) for k in keys.split()])


def project(w,R):
    f,s,d = R
    return np.array([-w[2],-f@w[3:],s@w[3:],-d@w[:3]])/1000


def main():
    verify_archive()
    out.mkdir(exist_ok=True,parents=True)
    strips,balances,cases,cgs = map(rows,inputs[:4])
    fuel = {r['case_id']:float(r['wing_pair_fuel_kg']) for r in cases}
    gross = {r['case_id']:float(r['gross_kg']) for r in cases}
    ledger = read('mass_model/ledger.csv')
    g = tomllib.loads(inputs[10].read_text())['g_m_s2']
    dry = weight(ledger,'dry')
    wet = [r for r in weight(ledger,'high') if r[1]=='fuel']
    capacity = sum(w[2] for _,_,_,w in wet)/g
    wa = read('GFEM/frozen/I02/stations.csv')
    pts = np.array([vector(r,'x_m y_m z_m') for r in wa])
    special = {tag:next(p[1] for _,src,p,_ in dry if src==item)
               for tag,item in [('GEAR','main_gear'),('ENGINE','engine_pylon')]}
    refs = references(pts,wa,special)
    applied,cuts,local,roots,deltas,jumps = [],[],[],[],[],[]
    curves = {}
    for case in balances:
        key,law = case['case_id'],case['law']
        cid = 'L09'+law[0]+'-'+key
        ref = 'L07'+law[0]+'-D'
        L,W,scale = vector(case,'wing_up_N weight_N L07_lift_scale')
        assert abs(W-gross[key]*g)<1e-6
        assert abs(float(case['xcg_m'])-float(next(r['x_m'] for r in cgs if r['case_id']==key)))<1e-9
        loads,extra = [],[]
        for r in strips:
            if r['case_id']!=ref or not r['y_start_m']:
                continue
            p = vector(r,'x_m y_m z_m')
            w = vector(r,'Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm')
            w[2] *= scale
            tag = (r['station_id'],r['source'],p)
            loads.append((*tag,w))
            extra.append((*tag,np.array([0,0,w[2]*(1-W/L),0,0,0])))
            applied.append([cid,0,tag[0],'WB02',*p,*w,tag[1],r['y_start_m'],r['y_end_m']])
        assert abs(2*sum(w[2] for _,_,_,w in loads)+L)<1e-6
        weights = dry+[(k,src,p,w*fuel[key]/(2*capacity)) for k,src,p,w in wet]
        for k,src,p,w in weights:
            applied.append([cid,0,k,'WB02',*p,*w,src,'',''])
        loads.extend(weights)
        profile = {}
        for name,p,R,include in refs:
            total = resultant(loads,p,include)
            value = project(total,R)
            change = project(resultant(extra,p,include),R)[:3]
            profile[name] = np.r_[p[1],value[:3]]
            cuts.append([cid,0,name,'WB02',*p,*total])
            local.append([cid,name,p[1],*value,*R[1]])
            deltas.append([cid,name,p[1],*(value[:3]-change),*value[:3],*change])
            if name=='WA01':
                roots.append([cid,key,law,gross[key],fuel[key],L/1000,*value[:3],*change])
        for tag in special:
            diff = profile[tag+'_OUT']-profile[tag+'_IN']
            jumps.append([cid,tag,special[tag],*diff[1:]])
        curves[law,key] = np.array(list(profile.values()))
    delta = ' '.join('delta_'+k for k in metrics.split())
    before = ' '.join('untrimmed_'+k for k in metrics.split())
    save('applied.csv',HEADER+' source y_start_m y_end_m',applied)
    save('cuts.csv',HEADER,cuts)
    save('stations.csv','case_id WA y_m '+metrics+' local_up_kN span_x span_y span_z',local)
    save('root.csv','case_id aircraft law gross_kg wing_pair_fuel_kg wing_lift_kN '+metrics+' '+delta,roots)
    save('comparison.csv','case_id WA y_m '+before+' '+metrics+' '+delta,deltas)
    save('jumps.csv','case_id point y_m '+delta,jumps)
    # Signed extrema at each sampled plane, preserving the governing IDs.
    envelope = []
    for j,(name,p,_,_) in enumerate(refs):
        vals = [name,p[1]]
        for k in range(1,4):
            ordered = sorted((profile[j,k],'L09'+law[0]+'-'+case)
                             for (law,case),profile in curves.items())
            vals.extend([*ordered[0],*ordered[-1]])
        envelope.append(vals)
    fields = [field for key in metrics.split() for sign in ('min','max')
              for field in (sign+'_'+key,sign+'_'+key+'_case')]
    save('envelope.csv','WA y_m '+' '.join(fields),envelope)
    meta = dict(revision='L09',balance='L08',n=1,flight=tomllib.loads(inputs[7].read_text()),
                sha256={p.relative_to(ROOT.parent).as_posix():digest(p) for p in inputs})
    (out/'cases.json').write_text(json.dumps(meta,indent=2))
    plot(curves,special)


def plot(curves,special):
    fig,axes = plt.subplots(3,2,figsize=(14,10),sharex=True,sharey='row')
    fig.subplots_adjust(left=.085,right=.97,bottom=.10,top=.81,hspace=.18,wspace=.07)
    ink='#183651'
    fig.text(.085,.948,'L09    /    Right wing loads in longitudinal balance',weight='bold',size=19,color=ink)
    fig.text(.085,.906,'1g   •   150 m/s TAS   •   Upward shear, upward bending and nose-up torsion are positive',size=11,color=ink)
    labels=['Vertical shear (kN)','Flapwise bending (kN·m)','Torsion (kN·m)']
    for col,law in enumerate(['Elliptical','Schrenk']):
        axes[0,col].set_title(law,loc='left',size=14,weight='bold',color=ink,pad=10)
        for j,ax in enumerate(axes[:,col]):
            if not col:
                ax.set_ylabel(labels[j],color=ink)
            for tag,y in special.items():
                ax.axvline(y,ls=':',lw=1,color='#8295a1')
                if j==2:
                    ax.text(y+.11,.93,tag.title(),transform=ax.get_xaxis_transform(),size=8,color=ink)
            if j==2:
                ax.set_ylim(-188,65)
            ax.axhline(0,color='#9da9b1',lw=.8)
            for i,(color,style) in enumerate(zip(['#788997','#146bb4','#00816c','#aa4991','#182c54','#e16a12'],
                                                   ['-','-','-','--','-','--']),1):
                key=f'AC{i:02}'
                v=curves[law,key]
                ax.plot(v[:,0],v[:,j+1],style,color=color,lw=1.85,label=key)
            ax.spines[:].set_visible(False)
            ax.grid(axis='y',alpha=.18)
            ax.tick_params(length=0,labelsize=9)
            ax.set_xlim(1.75,16.5)
            if j==2:
                ax.set_xlabel('Y from centreline (m)')
    fig.legend(*axes[0,0].get_legend_handles_labels(),ncol=6,loc='upper left',bbox_to_anchor=(.075,.895),frameon=False)
    fig.text(.085,.025,'WA01–WA27   /   Both sides of the gear and engine are sampled. AC05 and AC06 nearly coincide. AC02 is the zero-fuel boundary.',color=ink,size=10)
    fig.savefig(out/'distributions.png',dpi=155)
    fig.savefig(out/'distributions.svg')
    fig.savefig(out/'preview.png',dpi=85)
    plt.close(fig)


if __name__=='__main__':
    main()
