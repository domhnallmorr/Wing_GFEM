"""L11E AC06 P25 distributed external loads, N/mm/tonne/s, P04 cantilever."""
from pathlib import Path
import numpy as np
import pylon
import csv, sys, os, subprocess, hashlib, json
from collections import defaultdict

root=Path(__file__).resolve().parents[1]
mesh=root/'M01L'
job='L11E-AC06-P25'
out=root.parents[1]/'05_Analysis/static'/job
l11=root.parent/'external_loads/runs/L11'
source=l11/'cases'/(job+'.csv')
base=mesh/'P04/P04.inp'


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def write(name,header,rows,folder=out):
    with (folder/name).open('w',newline='') as f:
        csv.writer(f).writerows([header.split(),*rows])


def vec(r,names):
    return np.array([float(r[k]) for k in names.split()])


def parse(deck):
    xyz=np.zeros((31541,3))
    sets=defaultdict(set)
    for line in deck.splitlines():
        if line.startswith('*'):
            mode=line.split(',')[0]
            tag=line.split('=')[-1]
            if mode=='*MATERIAL': break
        elif mode=='*NODE':
            i,*p=line.split(',')
            xyz[int(i)]=p
        elif mode=='*ELEMENT' and tag.startswith(('FRONT','REAR','FALSESPAR','GEARRIB')):
            sets['spar'].update(map(int,line.split(',')[1:]))
        elif mode=='*NSET':
            sets[tag].update(map(int,line.split(',')))
    return xyz,sets


def distribute(q,F,M):
    # Weighted rigid-body operator dual. Coordinates about the source, in mm.
    # Average nodal field with exact force and moment constraints.
    c=q.mean(axis=0)
    d=q-c
    tensor=np.eye(3)*np.sum(d*d)-d.T@d
    assert np.linalg.cond(tensor)<1e5
    omega=np.linalg.solve(tensor,M-np.cross(c,F))
    forces=F/len(q)+np.cross(omega,d)
    return forces,np.r_[forces.sum(0)-F,np.cross(q,forces).sum(0)-M]


def main(use_pylon=False, solver=None):
    folder=out.with_name(job+'-pylon') if use_pylon else out
    folder.mkdir(exist_ok=True,parents=True)
    deck=base.read_text().split('*CLOAD')[0]
    xyz,sets=parse(deck)
    if use_pylon:
        supports=pylon.patches(deck,xyz)
        fittings=[]
    stations=[r for r in read(l11/'cuts.csv') if r['case_id']==job]
    wa=np.array([1000*float(r['y_m']) for r in stations if r['station_id'].startswith('WA')])
    cuts=np.unique([1000*float(r['y_m']) for r in stations])
    nodes=np.array(sorted(sets['spar']-sets['ROOT']))
    Y=xyz[nodes,1]
    nodal=np.zeros_like(xyz)
    audit=[]
    mapping=[]
    for i,r in enumerate(read(source),1):
        p=vec(r,'x_mm y_mm z_mm')
        F=vec(r,'Fx_N Fy_N Fz_N')
        M=vec(r,'Mx_Nmm My_Nmm Mz_Nmm')
        src=r['source']
        y=p[1]
        if use_pylon and src=='engine_pylon':
            parts=list(pylon.transfer(p,np.r_[F,M],xyz,supports,distribute))
            for name,point,force,patch,field in parts:
                fittings.append([i,name,*point,*force,len(patch)])
            ids,index=np.unique(np.concatenate([a[3] for a in parts]),return_inverse=True)
            f=np.zeros((len(ids),3))
            np.add.at(f,index,np.vstack([a[4] for a in parts]))
            err=np.r_[f.sum(0)-F,np.cross(xyz[ids]-p,f).sum(0)-M]
        else:
            if y>=wa[-1]:
                ids=np.array(sorted(sets['WA27']))
            else:
                edges=wa if src in ('engine_pylon','main_gear') else cuts
                j=np.searchsorted(edges,y)
                lo,hi=edges[j-1:j+1]
                ids=nodes[(Y>lo+1e-5)&(Y<hi-1e-5)]
                if len(ids)<8 or np.ptp(xyz[ids,0])<400:
                    ids=np.where((xyz[:,1]>lo+1e-5)&(xyz[:,1]<hi-1e-5))[0]
            f,err=distribute(xyz[ids]-p,F,M)
        assert len(ids)>2 and not sets['ROOT'].intersection(ids)
        assert np.max(abs(err[:3]))<1e-6 and np.max(abs(err[3:]))<1e-3
        nodal[ids]+=f
        audit.append([i,src,r['station_id'],len(ids),min(xyz[ids,1]),max(xyz[ids,1]),*err])
        mapping.extend([i,k,*v] for k,v in zip(ids,f))
    if use_pylon:
        assert len(fittings)==4
        write('fittings.csv','source_id fitting x_mm y_mm z_mm Fx_N Fy_N Fz_N nodes',fittings,folder)
    write('transfer.csv','source_id source station nodes ymin_mm ymax_mm dFx_N dFy_N dFz_N dMx_Nmm dMy_Nmm dMz_Nmm',audit,folder)
    write('mapping.csv','source_id node Fx_N Fy_N Fz_N',mapping,folder)
    lines=['*CLOAD']
    for k in np.flatnonzero(np.linalg.norm(nodal,axis=1)>1.e-10):
        for d,v in enumerate(nodal[k],1):
            if abs(v)>1.e-10: lines.append(f'{k},{d},{v:.12g}')
    lines+=['*NODE PRINT,NSET=ROOT,TOTALS=YES','RF','*NODE PRINT,NSET=ALLN','U',
            '*EL PRINT,ELSET=FRONT1','S','*NODE FILE,OUTPUT=3D','U,RF','*EL FILE','S','*END STEP']
    deck=deck.replace('WB02 M01L P04 caps upper I lower T',job+' WB02 P04')
    inp=folder/(job+'.inp')
    inp.write_text(deck+'\n'.join(lines)+'\n')
    print(len(audit),len(lines),nodal.sum(0),flush=True)
    if solver:
        exe=Path(solver).resolve()
        meta=dict(CCX=str(exe),sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (exe,base,source,inp,Path(__file__))})
        if use_pylon:
            for path in (Path(pylon.__file__),pylon.interfaces):
                meta['sha256'][path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
        (folder/'run.json').write_text(json.dumps(meta,indent=2))
        with (folder/'solver.log').open('w') as log:
            subprocess.run([str(exe),'-i',job],cwd=folder,env=dict(os.environ,OMP_NUM_THREADS='4'),
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        assert 'Job finished' in (folder/'solver.log').read_text()


if __name__=='__main__':
    import argparse
    import re
    parser=argparse.ArgumentParser()
    parser.add_argument('--pylon',action='store_true',help='Use four I02 fittings in a separate run')
    parser.add_argument('--case',default=job,help='Select an L11 or L12 case ID')
    parser.add_argument('solver',nargs='?')
    args=parser.parse_args()
    if not re.fullmatch(r'L1[12][ES]-AC0[1-6]-(P10|P25|N10)',args.case):
        parser.error('Expected an L11 or L12 case ID')
    job=args.case
    out=root.parents[1]/'05_Analysis/static'/job
    l11=root.parent/'external_loads/runs'/job[:3]
    source=l11/'cases'/(job+'.csv')
    if not source.is_file(): parser.error(f'Missing source load file: {source}')
    main(args.pylon,args.solver)
