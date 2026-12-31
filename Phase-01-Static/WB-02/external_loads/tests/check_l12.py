"""Independent checks of the exported powered load pack and pylon equilibrium."""
import csv
import json
import hashlib
import sys
import tomllib
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
import numpy as np

root = Path(__file__).resolve().parents[1]
out = root/'runs/L12'
base = root/'runs/L11'
sys.path.insert(0,str(root.parent/'GFEM/src'))
import pylon


def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))


def group(rows):
    result=defaultdict(list)
    for r in rows: result[r['case_id']].append(r)
    return result


def v(r,fields): return np.array([float(r[k]) for k in fields.split()])


def check(a,b): np.testing.assert_allclose(a,b,rtol=1e-10,atol=2e-6)


def sum_wrench(p,w,ref):
    return np.r_[w[:,:3].sum(0),(w[:,3:]+np.cross(p-ref,w[:,:3])).sum(0)]


xyz='x_m y_m z_m'
forces='Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm'
fields='vertical_up_kN bending_up_kNm torsion_kNm local_up_kN forward_kN span_axial_kN edgewise_kNm'
cfg=tomllib.loads((root/'config/L12.toml').read_text())
T,fw=cfg['thrust_per_engine_N'],cfg['wing_drag_fraction']
ag=tomllib.loads((root.parent/'aircraft/frozen/AG-01/geometry.toml').read_text())
geom=tomllib.loads((root/'config/L02.toml').read_text())
cg={r['case_id']:r for r in read(root.parent/'aircraft/AM-02/cg.csv')}
old=group(read(base/'applied.csv'))
old_balance={r['case_id']:r for r in read(base/'balance.csv')}
trim={(r['case_id'],r['law']):r for r in read(root/'runs/L08/balance.csv')}
archive_meta=json.loads((out/'cases.json').read_text())
for path,h in archive_meta['sha256'].items():
    assert hashlib.sha256((root.parent/path).read_bytes()).hexdigest()==h,path
with ZipFile(out/'L12_loads.zip') as archive:
    assert archive.testzip() is None
    data={n:list(csv.DictReader(archive.read(n).decode().splitlines())) for n in archive.namelist() if n.endswith('.csv')}
    for name in archive.namelist(): assert archive.read(name)==(out/name).read_bytes(),name
sources,cuts,stations,drag=map(group,(data['applied.csv'],data['cuts.csv'],data['stations.csv'],data['drag.csv']))
assert len(data['balance.csv'])==len(data['root.csv'])==36
assert len(data['cuts.csv'])==len(data['stations.csv'])==1116
assert len([p for p in data if p.startswith('cases/')])==36
# Analytical area and first moments of a linearly tapered projected strip.
def strip_area(lo,hi):
    ys=np.array(geom['y_m']); cs=np.array(geom['chord_m'])
    z=-np.array(geom['rise_m']); x=(cs[0]-cs)/4-np.array(geom['aft_m'])
    area=0.; moment=np.zeros(3)
    for a,b in zip([lo,*[y for y in ys if lo<y<hi]],[*[y for y in ys if lo<y<hi],hi]):
        ca,cb=np.interp([a,b],ys,cs)
        pa,pb=[np.array([np.interp(y,ys,x),y,np.interp(y,ys,z)]) for y in (a,b)]
        A=(b-a)*(ca+cb)/2
        area+=A
        moment+=(b-a)/6*((2*ca+cb)*pa+(ca+2*cb)*pb)
    return area,moment/area

max_errors=np.zeros(3)
for b in data['balance.csv']:
    cid=b['case_id']; before='L11'+cid[3:]
    n,W,L,H,C=v(b,'n weight_N wing_up_N tail_up_N couple_Nm')
    point=v(cg[b['aircraft']],xyz)
    xt=float(trim[b['aircraft'],b['law']]['xtail_m'])
    xw=float(trim[b['aircraft'],b['law']]['xwing_m'])
    L0=float(old_balance[before]['wing_up_N'])
    ar=sources[cid]; dr=drag[cid]; pack=data['cases/'+cid+'.csv']
    aero={'centre','exposed','tip'}
    original=old[before]
    areas={r['station_id']:strip_area(float(r['y_start_m']),float(r['y_end_m'])) for r in original if r['source'] in aero}
    area=sum(A for A,p in areas.values())
    assert len(ar)==len(original)+1
    da={r['station_id']:r for r in dr}
    for a,o in zip(ar[:-1],original,strict=True):
        assert a['source']==o['source'] and a['station_id']==o['station_id']
        p=v(a,xyz); check(p,v(o,xyz)); w=v(o,forces)
        if a['source'] in aero:
            A,dp=areas[a['station_id']]; row=da[a['station_id']]
            F=np.array([-T*fw*A/area,0,0]); check(v(row,xyz),dp)
            check(v(row,'Fx_N Fy_N Fz_N area_m2'),[*F,A])
            w[2]*=L/L0; w[:3]+=F; w[3:]+=np.cross(dp-p,F)
        elif a['source']=='engine_pylon':
            w[0]+=T
            ep=p
            # The current pylon transfer must preserve the complete engine wrench.
            points,fit=pylon.resolve(1000*p,np.r_[w[:3],1000*w[3:]])
            check(fit.sum(0),w[:3]); check(np.cross(points/1000-p,fit).sum(0),w[3:])
        check(v(a,forces),w)
    body=ar[-1]; assert body['source']=='nonwing_drag'
    check(v(body,xyz),[point[0],0,ag['body']['axis_z_m']]); check(v(body,forces),[-T*(1-fw),0,0,0,0,0])
    check(v(da['BODY_DRAG'],xyz),v(body,xyz)); check(v(da['BODY_DRAG'],'Fx_N Fy_N Fz_N'),v(body,'Fx_N Fy_N Fz_N'))
    mt=2*T*(ep[2]-point[2]); md=2*sum(float(r['Fx_N'])*(float(r['z_m'])-point[2]) for r in dr)
    check(v(b,'thrust_N wing_drag_N nonwing_drag_N thrust_My_Nm drag_My_Nm propulsion_drag_My_Nm'),[2*T,2*T*fw,2*T*(1-fw),mt,md,mt+md])
    check([L,H],np.linalg.solve([[1,1],[xw,xt]],[n*W,n*W*point[0]-C-mt-md]))
    # Mirror the right aerodynamic half and thrust/body drag, add single total
    # inertia at CG and the tail. Verify all six aircraft equilibrium equations.
    ext=[(v(r,xyz),v(r,forces)) for r in ar if r['source'] in aero or r['source']=='nonwing_drag']
    ext.append((ep,np.array([T,0,0,0,0,0])))
    p=np.array([p for p,w in ext]); w=np.array([w for p,w in ext])
    pp=p*np.array([1,-1,1]); ww=w*np.array([1,-1,1,-1,1,-1])
    full=sum_wrench(np.vstack((p,pp)),np.vstack((w,ww)),point)
    full+=np.array([0,0,n*W-H,0,(xt-point[0])*H,0])
    check(full,np.zeros(6)); max_errors=np.maximum(max_errors,np.abs(full[[0,2,4]]))
    # Read the actual export in N/mm, compare every row and all six cut components.
    raw=[r for r in ar if r['source'] not in ('centre','nonwing_drag')]
    for a,r in zip(pack,raw,strict=True):
        assert a['case_id']==cid and a['station_id']==r['station_id'] and a['source']==r['source']
        check(v(a,'x_mm y_mm z_mm'),1000*v(r,xyz)); check(v(a,'Fx_N Fy_N Fz_N Mx_Nmm My_Nmm Mz_Nmm'),v(r,forces)*[1,1,1,1000,1000,1000])
    p=np.array([v(r,'x_mm y_mm z_mm') for r in pack])/1000
    w=np.array([v(r,'Fx_N Fy_N Fz_N Mx_Nmm My_Nmm Mz_Nmm') for r in pack])*[1,1,1,.001,.001,.001]
    assert len(cuts[cid])==len(stations[cid])==31
    for r,s in zip(cuts[cid],stations[cid],strict=True):
        ref=v(r,xyz); dy=p[:,1]-ref[1]
        use=dy>1e-9 if s['WA'].endswith('_OUT') else dy>=-1e-9
        wr=sum_wrench(p[use],w[use],ref); check(v(r,forces),wr)
        sx,sy,sz=v(s,'span_x span_y span_z'); f=np.array([sy,-sx,0])/np.hypot(sx,sy); d=np.cross(f,[sx,sy,sz])
        check(v(s,fields),np.array([-wr[2],-f@wr[3:],np.array([sx,sy,sz])@wr[3:],-d@wr[:3],f@wr[:3],np.array([sx,sy,sz])@wr[:3],d@wr[3:]])/1000)
        if s['WA']=='WA01':
            rr,=[x for x in data['root.csv'] if x['case_id']==cid]; check(v(rr,fields),v(s,fields))
for e in data['envelope.csv']:
    samples=[r for r in data['stations.csv'] if r['WA']==e['WA']]
    for m in fields.split():
        for label,op in [('min',min),('max',max)]:
            value=op(float(r[m]) for r in samples); check(float(e[label+'_'+m]),value)
            governing,=[r for r in samples if r['case_id']==e[label+'_'+m+'_case']]; check(float(governing[m]),value)
print('Checked 36 load files, 1116 six-component cuts, seven signed envelopes and 36 pylon wrenches.')
print('Maximum whole-aircraft Fx, Fz, My residuals (N, N, Nm):',max_errors)
