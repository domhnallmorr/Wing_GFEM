"""Check 27 cut equilibria per solution with the actual pin positions."""
import numpy as np
from l12_recover import cf,batch,wa,span,front,out,cases,sets,xyz,m
import sys,csv,time
from pathlib import Path
points=np.vstack((xyz,np.array([cf.new[i] for i in range(len(xyz),max(cf.new)+1)])))
ys=np.array([float(r['y_m'])*1000 for r in wa])
zones=np.searchsorted(ys,points[:,1]+1e-5,side='right')-1
zones[list(sets['ROOT'])]=-1
def integrate(p,f,owner,origin):
    bins=zones[owner]+1
    w=np.column_stack((f,np.cross(p-origin[0],f)/1000))
    sums=np.stack([np.bincount(bins,v,minlength=28)[1:] for v in w.T],axis=1)
    result=sums[::-1].cumsum(axis=0)[::-1]
    result[:,3:]+=np.cross(origin[0]-origin,result[:,:3])/1000
    return result
def local(w):
    return np.column_stack((-w[:,2],-np.sum(front*w[:,3:],axis=1),np.sum(span*w[:,3:],axis=1),
                            np.sum(np.cross(front,span)*w[:,3:],axis=1)))/1000
def check(cid):
    stem=out/cid/cid
    cuts=[r for r in batch.cuts if r['case_id']==cid and r['station_id'].startswith('WA')]
    origin=np.array([1000*m.vec(r,'x_m y_m z_m') for r in cuts])
    source=np.array([m.vec(r,'Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm') for r in cuts])
    deck=stem.with_suffix('.inp').read_text()
    loads=np.zeros((31626,3))
    for line in deck.split('*CLOAD,OP=NEW\n')[1].split('*')[0].strip().splitlines():
        k,j,val=line.split(',')
        loads[int(k),int(j)-1]+=float(val)
    loads[cf.pins]=cf.statics(loads[31624:].ravel())
    applied=integrate(points,loads[:len(points)],np.arange(len(points)),origin)
    # Front8 is 30 mm inboard of WA08. All four pins are between
    # WA07 (inclusive) and WA08, so the complete ERP is equivalent at every WA.
    np.testing.assert_allclose(applied-source,0,atol=1e-4)
    coords,forces=cf.fields(stem)
    parent=cf.mapping(stem)
    owner=np.array([parent[k] for k in coords[:,0]])
    recovered=integrate(coords[:,1:],forces[:,1:],owner,origin)
    error=recovered-applied
    print(cid,'max absolute errors N and Nm',np.abs(error).max(0).round(3),flush=True)
    # Use full-case characteristic force and moment for near-zero components.
    assert np.abs(error[:,:3]).max()<.0001*np.abs(applied[:,:3]).max()
    assert np.abs(error[:,3:]).max()<.0001*np.abs(applied[:,3:]).max()
    rows=[[cid,r['station_id'],*a,*b,*c,*e] for r,a,b,c,e in zip(cuts,local(source),local(applied),local(recovered),error)]
    header=['case_id','WA']+[tag+'_'+field for tag in ('source','pins','solver') for field in ('up_kN','bending_kNm','torsion_kNm','edgewise_kNm')]+['dFx_N','dFy_N','dFz_N','dMx_Nm','dMy_Nm','dMz_Nm']
    with (stem.parent/'cuts.csv').open('w',newline='') as f:csv.writer(f).writerows([header,*rows])
if __name__=='__main__':
    todo=set(cases if len(sys.argv)==1 or '--watch' in sys.argv else sys.argv[1:])
    while todo:
        for cid in sorted(todo):
            if '--watch' in sys.argv and not (out/cid/'run.json').exists():continue
            check(cid)
            todo.remove(cid)
        if todo:time.sleep(10)
    if all((out/c/'cuts.csv').exists() for c in cases):
        with (out/'sections.csv').open('w',newline='') as f:
            writer=csv.writer(f)
            for i,c in enumerate(cases):
                with (out/c/'cuts.csv').open() as src:
                    data=list(csv.reader(src))
                    writer.writerows(data if i==0 else data[1:])
