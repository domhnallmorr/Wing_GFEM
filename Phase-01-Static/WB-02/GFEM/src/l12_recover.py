"""Audit each direct L12 solution and recover global wing stress measures."""
from collections import defaultdict
import json,sys
import numpy as np
import l12_batch as batch
from l12_batch import m,out,pack,xyz,sets,cases
import check_fittings as cf

support=defaultdict(list)
for r in m.read(m.mesh/'support.csv'):
    support[r['WA']].append(int(r['node']))
H=np.load(m.mesh/'H.npz')
wa=[r for r in m.read(pack/'stations.csv') if r['case_id']==cases[0] and r['WA'].startswith('WA')]
span=np.array([m.vec(r,'span_x span_y span_z') for r in wa])
def unit(a):return a/np.linalg.norm(a,axis=-1,keepdims=True)
front=unit(np.cross(span,[0,0,1]))
def elements():
    els=cf.structure(batch.head)[0]
    assert len(els)==19585
    rows=m.read(m.mesh/'P04/mass/elements.csv')
    i=24665
    for r in m.read(cf.out/'mesh.csv'):
        for _ in range(int(r['triangles'])):
            rows.append(dict(element=i,component='Pylon fittings',group=r['group'],bay=7))
            i+=1
    index=[]; dirs=[]; shear=[]
    for r in rows:
        k=int(r['element']); b=int(r['bay']); name=r['component']; g=r['group']
        kind,conn=els[k]
        axis=unit(span[b-1]+span[b]); v=axis
        if kind=='B32R':
            axis=unit(xyz[conn[-1]]-xyz[conn[0]])
            v=axis
        if name in ('Front web','Rear web'):
            p=xyz[conn[:3]]
            normal=unit(np.cross(p[1]-p[0],p[2]-p[0]))
            axis=unit(axis-normal*(normal@axis))
            v=unit(np.cross(normal,axis))
        if name=='Spar caps':
            name={'CAP_01':'Rear upper cap','CAP_02':'Front upper cap','CAP_03':'Rear lower cap','CAP_04':'Front lower cap'}[g]
        if name in ('Main ribs','Gear webs','Gear covers','Pylon fittings'):
            metric='von_Mises'; location=g
        else:
            metric='abs_shear' if 'web' in name else 'axial'
            location='Bay%02d'%b
        index.append([k,name,location,g,b,metric]); dirs.append(axis); shear.append(v)
    return index,np.array(dirs),np.array(shear)
index,u,v=elements()
eid=np.array([r[0] for r in index])
assert set(eid)==set(map(int,batch.ids))
def values(stress):
    xx,yy,zz,xy,xz,yz=stress.T
    vm=np.sqrt(.5*((xx-yy)**2+(yy-zz)**2+(zz-xx)**2)+3*(xy**2+xz**2+yz**2))
    t=stress[:,[0,3,4,3,1,5,4,5,2]].reshape(-1,3,3)
    sig=np.einsum('ij,ijk,ik->i',u,t,v)
    metric=np.array([r[-1] for r in index])
    return np.where(metric=='von_Mises',vm,np.where(metric=='abs_shear',abs(sig),sig)),vm

def recover(cid):
    stem=out/cid/cid
    log=(stem.parent/'solver.log').read_text().upper()
    assert 'JOB FINISHED' in log and 'WARNING' not in log and 'ERROR' not in log and 'SPOOLES' in log
    deck=stem.with_suffix('.inp').read_text()
    assert deck==batch.prepare(cid)
    loads=np.zeros((31626,3))
    for line in deck.split('*CLOAD,OP=NEW\n')[1].split('*')[0].strip().splitlines():
        k,j,val=line.split(',')
        loads[int(k),int(j)-1]+=float(val)
    coords,forces=cf.fields(stem)
    np.testing.assert_array_equal(coords[:,0],forces[:,0])
    parent=cf.mapping(stem)
    owner=np.array([parent[k] for k in coords[:,0]])
    root=np.isin(owner,list(sets['ROOT']))
    f=forces[:,1:]
    node=np.zeros_like(loads)
    np.add.at(node,owner,f)
    pins=node[cf.pins]
    pin_error=abs(pins-cf.statics(loads[31624:].ravel())).max()
    err=node-loads
    err[list(sets['ROOT'])+cf.pins+[31624,31625]]=0
    peak=np.linalg.norm(err,axis=1).max()
    cut=next(r for r in batch.cuts if r['case_id']==cid and r['station_id']=='WA01')
    origin=m.vec(cut,'x_m y_m z_m')*1000
    reaction=np.r_[f[root].sum(0),np.cross(coords[root,1:]-origin,f[root]).sum(0)/1000]
    residual=reaction+m.vec(cut,'Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm')
    print(cid,'max free node / pin error N',peak,pin_error,'root N,Nm',residual,flush=True)
    assert peak<5 and pin_error<1 and max(abs(residual[:3]))<3 and max(abs(residual[3:]))<15
    del coords,forces,parent,owner,node,err,f
    data=stem.with_suffix('.dat').read_text()
    text=data.split('for set ALLN and time')[1].split('stresses (')[0].strip().split('\n',1)[1]
    disp=np.fromstring(text,sep=' ').reshape(-1,4)
    U=np.zeros_like(loads)
    U[disp[:,0].astype(int)]=disp[:,1:]
    assert set(disp[:,0])>=set(sum(support.values(),[]))
    motion=np.array([H[k]@U[ids].ravel() for k,ids in support.items()])
    a=np.fromstring(data.split('stresses (')[1].split('\n',1)[1],sep=' ').reshape(-1,8)
    ids=a[:,0].astype(int)
    count=np.bincount(ids)
    assert np.array_equal(np.flatnonzero(count),np.sort(eid)) and np.isfinite(a).all() and np.isfinite(U).all()
    stress=np.column_stack([np.bincount(ids,w)[eid]/count[eid] for w in a[:,2:].T])
    sig,vm=values(stress)
    print('WA27 up mm',-motion[-1,2],'elements',len(vm),'peak element mean VM',vm.max(),flush=True)
    np.savez(stem.parent/'response.npz',stress=stress,motion=motion,checks=np.r_[peak,pin_error,residual],pins=pins)
if __name__=='__main__':
    for cid in sys.argv[1:] or cases:
        recover(cid)
