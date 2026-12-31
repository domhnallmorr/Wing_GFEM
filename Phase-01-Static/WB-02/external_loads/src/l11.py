"""First-pass symmetric manoeuvre load pack, using L09 sources and L08 geometry."""
import csv
import json
from zipfile import ZipFile, ZIP_DEFLATED
import numpy as np
from generate import ROOT, HEADER, digest, resultant, verify_archive
from l09 import rows, vector, project, metrics

base = ROOT/'runs/L09'
out = ROOT/'runs/L11'
balance = ROOT/'runs/L08/balance.csv'
factors = {'P25':2.5,'N10':-1.,'P10':1.}
xyz = 'x_m y_m z_m'
wrench = 'Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm'


def save(name,header,items):
    with (out/name).open('w',newline='') as stream:
        csv.writer(stream).writerows([header.split(),*items])


def main():
    verify_archive()
    out.mkdir(exist_ok=True,parents=True)
    (out/'cases').mkdir(exist_ok=True)
    archived = json.loads((base/'cases.json').read_text())
    for name,h in archived['sha256'].items():
        if digest(ROOT.parent/name)!=h:
            raise ValueError(f'Rebuild L09 first. Input changed: {name}')
    applied,cuts,local = [rows(base/file) for file in ('applied.csv','cuts.csv','stations.csv')]
    stations,global_cuts,roots,all_sources,balances,profiles = [],[],[],[],[],{}
    for r in rows(balance):
        key,law = r['case_id'],r['law']
        ref = 'L09'+law[0]+'-'+key
        x,xw,xt,W,L0,C = vector(r,'xcg_m xwing_m xtail_m weight_N wing_up_N couple_Nm')
        for tag,n in factors.items():
            cid = f'L11{law[0]}-{key}-{tag}'
            # Constant dynamic pressure and section Cm. Solve pitch balance afresh.
            wing = (n*W*(x-xt)-C)/(xw-xt)
            tail = n*W-wing
            loads,pack = [],[]
            for a in applied:
                if a['case_id']!=ref:
                    continue
                p,w = vector(a,xyz),vector(a,wrench)
                w[2] *= wing/L0 if a['y_start_m'] else n
                src = a['source']
                loads.append((a['station_id'],src,p,w))
                all_sources.append([cid,0,a['station_id'],'WB02',*p,*w,src,a['y_start_m'],a['y_end_m']])
                if src!='centre':
                    pack.append([cid,n,a['station_id'],src,*(1000*p),*w[:3],*(1000*w[3:])])
            save('cases/'+cid+'.csv','case_id n station_id source x_mm y_mm z_mm Fx_N Fy_N Fz_N Mx_Nmm My_Nmm Mz_Nmm',pack)
            aero = [(p,w) for _,src,p,w in loads if src in ('centre','exposed','tip')]
            err_f = -2*sum(w[2] for p,w in aero)+tail-n*W
            err_m = 2*sum(w[4]-(p[0]-x)*w[2] for p,w in aero)+(xt-x)*tail
            assert max(abs(err_f),abs(err_m))<1e-5
            balances.append([cid,key,law,n,W,wing,tail,C,wing/L0*float(r['CL_wing']),
                             tail/float(r['tail_up_N'])*float(r['CL_tail_freestream']),err_f,err_m])
            profiles[cid] = {}
            for cut,s in zip(cuts,local,strict=True):
                if cut['case_id']!=ref:
                    continue
                name = cut['station_id']
                assert name==s['WA'] and s['case_id']==ref
                p = vector(cut,xyz)
                axis = vector(s,'span_x span_y span_z')
                f = np.cross(axis,[0,0,1])
                f /= np.linalg.norm(f)
                w = resultant(loads,p,not name.endswith('_OUT'))
                v = project(w,(f,axis,np.cross(f,axis)))
                stations.append([cid,name,p[1],*v,*axis])
                global_cuts.append([cid,0,name,'WB02',*p,*w])
                profiles[cid][name] = [p[1],*v[:3]]
                if name=='WA01':
                    roots.append([cid,key,law,n,wing/1000,tail/1000,*v[:3]])
    save('balance.csv','case_id aircraft law n weight_N wing_up_N tail_up_N couple_Nm CL_wing CL_tail_freestream residual_N residual_Nm',balances)
    save('applied.csv',HEADER+' source y_start_m y_end_m',all_sources)
    save('cuts.csv',HEADER,global_cuts)
    save('stations.csv','case_id WA y_m '+metrics+' local_up_kN span_x span_y span_z',stations)
    save('root.csv','case_id aircraft law n wing_lift_kN tail_lift_kN '+metrics,roots)
    env = []
    for name,v in next(iter(profiles.values())).items():
        record = [name,v[0]]
        for j in (1,2,3):
            values = sorted((profile[name][j],cid) for cid,profile in profiles.items())
            record.extend([*values[0],*values[-1]])
        env.append(record)
    fields = [k for metric in metrics.split() for sign in ('min','max')
              for k in (sign+'_'+metric,sign+'_'+metric+'_case')]
    save('envelope.csv','WA y_m '+' '.join(fields),env)
    files = [balance,base/'cases.json',*[base/f for f in ('applied.csv','cuts.csv','stations.csv')],ROOT/'src/l11.py']
    (out/'cases.json').write_text(json.dumps(dict(factors=factors,flight=archived['flight'],
        sha256={p.relative_to(ROOT).as_posix():digest(p) for p in files}),indent=2))
    with ZipFile(out/'L11_loads.zip','w',ZIP_DEFLATED) as z:
        for name in ['README.md','root.csv','stations.csv','cuts.csv','envelope.csv','balance.csv','cases.json','applied.csv',
                     *['cases/'+cid+'.csv' for cid in profiles]]:
            z.write(out/name,name)


if __name__=='__main__':
    main()
