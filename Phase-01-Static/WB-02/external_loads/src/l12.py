"""Powered symmetric manoeuvre load pack; preserve the L11 zero-thrust baseline."""
import csv
import json
import tomllib
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import numpy as np
from generate import ROOT, HEADER, digest, resultant, verify_archive
from l09 import rows, vector

base = ROOT/'runs/L11'
out = ROOT/'runs/L12'
config = ROOT/'config/L12.toml'
ag_path = ROOT.parent/'aircraft/frozen/AG-01/geometry.toml'
cg_path = ROOT.parent/'aircraft/AM-02/cg.csv'
geom_path = ROOT/'config/L02.toml'
xyz = 'x_m y_m z_m'
wrench = 'Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm'
metrics = ('vertical_up_kN bending_up_kNm torsion_kNm local_up_kN '
           'forward_kN span_axial_kN edgewise_kNm')
aero_sources = ('centre', 'exposed', 'tip')


def save(name, header, data):
    with (out/name).open('w', newline='') as f:
        csv.writer(f).writerows([header.split(), *data])


def grouped(data):
    groups = defaultdict(list)
    for r in data:
        groups[r['case_id']].append(r)
    return groups


def drag_centroid(lo, hi, geom):
    """Area and area centroid of a projected strip; exact for each linear segment."""
    ys = np.array(geom['y_m'])
    chord = np.array(geom['chord_m'])
    xq = (chord[0]-chord)/4-np.array(geom['aft_m'])
    zq = -np.array(geom['rise_m'])
    edges = [lo, *[y for y in ys if lo < y < hi], hi]
    area, first = 0., np.zeros(3)
    for a,b in zip(edges, edges[1:]):
        y = (a+b)/2 + (b-a)/2*np.array([-1.,1.])/np.sqrt(3)
        da = (b-a)/2*np.interp(y,ys,chord)
        p = np.column_stack((np.interp(y,ys,xq),y,np.interp(y,ys,zq)))
        area += da.sum()
        first += da@p
    return area,first/area


def main():
    verify_archive()
    archived = json.loads((base/'cases.json').read_text())
    for name,h in archived['sha256'].items():
        if digest(ROOT/name)!=h:
            raise ValueError(f'Rebuild L11 first. Input changed: {name}')
    cfg,ag,geom = [tomllib.loads(p.read_text()) for p in (config,ag_path,geom_path)]
    T,fw = cfg['thrust_per_engine_N'],cfg['wing_drag_fraction']
    assert T>=0 and 0<=fw<=1 and ag['thrust']['direction']=='+X'
    cg = {r['case_id']:r for r in rows(cg_path)}
    balance = {(r['case_id'],r['law']):r for r in rows(ROOT/'runs/L08/balance.csv')}
    applied,cuts,station = [grouped(rows(base/f)) for f in ('applied.csv','cuts.csv','stations.csv')]
    out.mkdir(exist_ok=True,parents=True)
    (out/'cases').mkdir(exist_ok=True)
    all_sources,global_cuts,stations,roots,balances,drag_rows = [],[],[],[],[],[]
    profiles = {}
    for b in rows(base/'balance.csv'):
        old = b['case_id']
        cid = 'L12'+old[3:]
        key,law = b['aircraft'],b['law']
        n,W,Lold,Hold,C = vector(b,'n weight_N wing_up_N tail_up_N couple_Nm')
        x,xw,xt = vector(balance[key,law],'xcg_m xwing_m xtail_m')
        aircraft_cg = vector(cg[key],xyz)
        assert abs(aircraft_cg[0]-x)<1e-9
        source = applied[old]
        engine, = [a for a in source if a['source']=='engine_pylon']
        erp = vector(engine,xyz)
        # AG-01 currently places the thrust line through the ERP.
        tp = np.array([erp[0],ag['thrust']['abs_y_m'],ag['thrust']['z_m']])
        assert np.allclose(tp,erp,rtol=0,atol=1e-8)
        tf = np.array([T,0.,0.])
        body_p = np.array([x,0.,ag['body']['axis_z_m']])
        body_f = np.array([-T*(1-fw),0.,0.]) # half-aircraft ledger
        strips = {a['station_id']:drag_centroid(float(a['y_start_m']),float(a['y_end_m']),geom)
                  for a in source if a['source'] in aero_sources}
        area = sum(v[0] for v in strips.values())
        drag = {k:(p,np.array([-T*fw*A/area,0.,0.])) for k,(A,p) in strips.items()}
        mt = 2*np.cross(tp-aircraft_cg,tf)[1]
        md = 2*(sum(np.cross(p-aircraft_cg,F)[1] for p,F in drag.values())+
                np.cross(body_p-aircraft_cg,body_f)[1])
        L = (n*W*(x-xt)-C-mt-md)/(xw-xt)
        H = n*W-L
        loads,pack = [],[]
        for a in source:
            p,w = vector(a,xyz),vector(a,wrench)
            k,src = a['station_id'],a['source']
            if src in aero_sources:
                w[2] *= L/Lold
                dp,F = drag[k]
                w[:3] += F
                w[3:] += np.cross(dp-p,F)
                drag_rows.append([cid,k,src,*dp,*F,strips[k][0]])
            elif src=='engine_pylon':
                w[:3] += tf
                w[3:] += np.cross(tp-p,tf)
            loads.append((k,src,p,w))
            all_sources.append([cid,0,k,'WB02',*p,*w,src,a['y_start_m'],a['y_end_m']])
            if src!='centre':
                pack.append([cid,n,k,src,*(1000*p),*w[:3],*(1000*w[3:])])
        # Body/empennage drag is not an exposed-wing load. Keep a half share at
        # the centreline in the audit ledger; mirror for aircraft equilibrium.
        body_w = np.r_[body_f,np.zeros(3)]
        all_sources.append([cid,0,'BODY_DRAG','WB02',*body_p,*body_w,'nonwing_drag','',''])
        drag_rows.append([cid,'BODY_DRAG','nonwing_drag',*body_p,*body_f,0])
        save('cases/'+cid+'.csv','case_id n station_id source x_mm y_mm z_mm Fx_N Fy_N Fz_N Mx_Nmm My_Nmm Mz_Nmm',pack)
        # Whole-aircraft equilibrium: all aero, thrust, body drag, tail lift,
        # and total signed inertia at CG. Wing mass rows are excluded here to
        # avoid duplicating their share of aircraft inertia.
        external = [(p,w) for _,src,p,w in loads if src in aero_sources]
        external += [(tp,np.r_[tf,np.zeros(3)]),(body_p,body_w)]
        full = 2*sum((np.r_[w[:3],w[3:]+np.cross(p-aircraft_cg,w[:3])] for p,w in external),np.zeros(6))
        fxerr,fzerr,myerr = full[0],full[2]-H+n*W,full[4]+(xt-x)*H
        assert max(abs(fxerr),abs(fzerr),abs(myerr))<1e-5
        q = archived['flight']['rho_kg_m3']*archived['flight']['tas_m_s']**2/2
        balances.append([cid,key,law,n,W,L,H,C,2*T,2*T*fw,2*T*(1-fw),mt,md,mt+md,
                         L/(q*2*area),H/(q*ag['horizontal_tail']['gross_area_m2']),L-Lold,H-Hold,fxerr,fzerr,myerr])
        profiles[cid] = {}
        for cut,s in zip(cuts[old],station[old],strict=True):
            name,p = cut['station_id'],vector(cut,xyz)
            assert s['WA']==name
            axis = vector(s,'span_x span_y span_z')
            f = np.cross(axis,[0,0,1]); f /= np.linalg.norm(f)
            d = np.cross(f,axis)
            w = resultant(loads,p,not name.endswith('_OUT'))
            v = np.array([-w[2],-f@w[3:],axis@w[3:],-d@w[:3],f@w[:3],axis@w[:3],d@w[3:]])/1000
            global_cuts.append([cid,0,name,'WB02',*p,*w])
            stations.append([cid,name,p[1],*v,*axis])
            profiles[cid][name] = [p[1],*v]
            if name=='WA01': roots.append([cid,key,law,n,L/1000,H/1000,*v])
    save('balance.csv','case_id aircraft law n weight_N wing_up_N tail_up_N couple_Nm thrust_N wing_drag_N nonwing_drag_N thrust_My_Nm drag_My_Nm propulsion_drag_My_Nm CL_wing CL_tail_freestream delta_wing_N delta_tail_N residual_Fx_N residual_Fz_N residual_My_Nm',balances)
    save('drag.csv','case_id station_id source x_m y_m z_m Fx_N Fy_N Fz_N area_m2',drag_rows)
    save('applied.csv',HEADER+' source y_start_m y_end_m',all_sources)
    save('cuts.csv',HEADER,global_cuts)
    save('stations.csv','case_id WA y_m '+metrics+' span_x span_y span_z',stations)
    save('root.csv','case_id aircraft law n wing_lift_kN tail_lift_kN '+metrics,roots)
    env=[]
    for name,v in next(iter(profiles.values())).items():
        record=[name,v[0]]
        for j in range(1,len(v)):
            values=sorted((profile[name][j],cid) for cid,profile in profiles.items())
            record.extend([*values[0],*values[-1]])
        env.append(record)
    fields=[k for m in metrics.split() for s in ('min','max') for k in (s+'_'+m,s+'_'+m+'_case')]
    save('envelope.csv','WA y_m '+' '.join(fields),env)
    inputs=[config,ag_path,cg_path,geom_path,ROOT/'runs/L08/balance.csv',Path(__file__),ROOT/'src/generate.py',
            *[base/f for f in ('cases.json','applied.csv','cuts.csv','stations.csv','balance.csv')]]
    (out/'cases.json').write_text(json.dumps(dict(config=cfg,flight=archived['flight'],baseline='L11',
        sha256={p.relative_to(ROOT.parent).as_posix():digest(p) for p in inputs}),indent=2))
    with ZipFile(out/'L12_loads.zip','w',ZIP_DEFLATED) as z:
        for name in ['README.md','root.csv','stations.csv','cuts.csv','envelope.csv','balance.csv','drag.csv','cases.json','applied.csv',
                     *['cases/'+cid+'.csv' for cid in profiles]]:
            z.write(out/name,name)
    print(f'Generated {len(profiles)} cases and {len(global_cuts)} section cuts')


if __name__=='__main__':
    main()
