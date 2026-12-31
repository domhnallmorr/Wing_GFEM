"""Run independent P04 triangular-fitting jobs for the complete L12 pack."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import os, sys, subprocess, json, hashlib
import l11_p04 as m

out=m.out.parent/'L12-fittings'
pack=m.root.parent/'external_loads/runs/L12'
template=m.out.parent/'P04-fittings/P25/P25.inp'
cuts=m.read(pack/'cuts.csv')
cases=[r['case_id'] for r in m.read(pack/'root.csv')]
xyz,sets=m.parse(m.base.read_text().split('*CLOAD')[0])
nodes=np.array(sorted(sets['spar']-sets['ROOT']))
Y=xyz[nodes,1]
ids=[r['element'] for r in m.read(m.mesh/'P04/mass/elements.csv')]+list(map(str,range(24665,24720)))
head=template.read_text().split('*Step\n')[0]
head+='*ELSET,ELSET=CHECKALL\n'+'\n'.join(','.join(ids[i:i+16]) for i in range(0,len(ids),16))+'\n'
head+='*STEP\n*STATIC,SOLVER=SPOOLES\n*BOUNDARY\nROOT,1,6\n*CLOAD,OP=NEW\n'
tail="""*NODE PRINT,NSET=ERP_Ref_31624
U
*NODE PRINT,NSET=ERP_Rot_31625
U
*NODE PRINT,NSET=ALLN
U
*EL PRINT,ELSET=CHECKALL,GLOBAL=YES
S
*NODE FILE,OUTPUT=3D
RF
*END STEP
"""
def prepare(cid):
    refs=[r for r in cuts if r['case_id']==cid]
    edges=np.unique([1000*float(r['y_m']) for r in refs])
    wa=np.array([1000*float(r['y_m']) for r in refs if r['station_id'].startswith('WA')])
    loads=np.zeros_like(xyz)
    engine=[]
    for r in m.read(pack/'cases'/(cid+'.csv')):
        p=m.vec(r,'x_mm y_mm z_mm')
        F=m.vec(r,'Fx_N Fy_N Fz_N')
        M=m.vec(r,'Mx_Nmm My_Nmm Mz_Nmm')
        if r['source']=='engine_pylon':
            engine.append((p,F,M))
            continue
        if p[1]>=wa[-1]:
            ix=np.array(sorted(sets['WA27']))
        else:
            e=wa if r['source']=='main_gear' else edges
            j=np.searchsorted(e,p[1])
            lo,hi=e[j-1:j+1]
            ix=nodes[(Y>lo+1e-5)&(Y<hi-1e-5)]
            if len(ix)<8 or np.ptp(xyz[ix,0])<400:
                ix=np.where((xyz[:,1]>lo+1e-5)&(xyz[:,1]<hi-1e-5))[0]
        f,err=m.distribute(xyz[ix]-p,F,M)
        assert not sets['ROOT'].intersection(ix) and max(abs(err[:3]))<1e-6 and max(abs(err[3:]))<1e-3
        loads[ix]+=f
    (p,F,M),=engine
    np.testing.assert_allclose(p,[-467.6695,5780.5,926.1565])
    assert not M.any()
    origin=1000*m.vec(refs[0],'x_m y_m z_m')
    total=np.r_[loads.sum(0)+F,(np.cross(xyz-origin,loads).sum(0)+np.cross(p-origin,F))/1000]
    np.testing.assert_allclose(total,m.vec(refs[0],'Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm'),atol=1e-5,rtol=0)
    lines=[f'31624,{j+1},{v:.14g}' for j,v in enumerate(F) if v]
    lines.extend(f'{i},{j+1},{loads[i,j]:.14g}' for i,j in zip(*np.nonzero(abs(loads)>1e-10)))
    return head+'\n'.join(lines)+'\n'+tail

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(cid):
    d=out/cid
    d.mkdir(parents=True,exist_ok=True)
    deck=d/(cid+'.inp')
    contents=prepare(cid)
    log=d/'solver.log'
    if deck.exists() and deck.read_text()==contents and log.exists() and 'Job finished' in log.read_text() and all((d/(cid+ext)).exists() for ext in ('.frd','.dat','.12d')):
        return
    deck.write_text(contents)
    print('Starting',cid,flush=True)
    with log.open('w') as stream:
        result=subprocess.run([str(exe),'-i',cid],cwd=d,stdout=stream,stderr=subprocess.STDOUT,env=dict(os.environ,OMP_NUM_THREADS='1',CCX_NPROC_EQUATION_SOLVER='1',CCX_NPROC_STIFFNESS='1',CCX_NPROC_RESULTS='1'))
    ok=result.returncode==0 and 'Job finished' in log.read_text()
    print('Finished' if ok else 'FAILED',cid,flush=True)
    if not ok: raise RuntimeError(log.read_text()[-800:])
    (d/'run.json').write_text(json.dumps({p.name:digest(p) for p in (exe,template,deck,pack/'cases'/(cid+'.csv'),Path(__file__))},indent=2))
if __name__=='__main__':
    exe=Path(os.environ.get('P04_CCX') or Path('ccx.local').read_text().strip()).resolve()
    assert len(set(cases))==36 and head.count('*EQUATION')==6
    with ThreadPoolExecutor(max_workers=int(sys.argv[1])) as pool:
        list(pool.map(run,sys.argv[2:] or cases))
