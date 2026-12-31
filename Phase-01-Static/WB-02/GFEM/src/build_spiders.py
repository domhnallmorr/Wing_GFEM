"""Build the right-wing P04 shell display and exact beam/constraint cards for PrePoMax."""
import json,re
import numpy as np
import l11_p04 as model
import pylon

out=model.out.parent/'P04-spiders'
cases=['Fx','Fy','Fz','Mx','My','Mz']
refs=[31545,31546]
targets=[31541,31542,31543,31543,31544,31544]
dofs=[3,3,1,2,2,3]
def setup():
    deck=model.base.read_text()
    xyz,sets=model.parse(deck)
    row,=[r for r in model.read(model.source) if r['source']=='engine_pylon']
    erp=model.vec(row,'x_mm y_mm z_mm')
    pts,axes=pylon.geometry()
    patches=pylon.patches(deck,xyz)
    nodes=sorted(set.union(*map(set,patches)))
    # Map mesh translations to the six permitted scalar fitting displacements.
    H=np.zeros((6,3*len(nodes)))
    owner=[0,1,2,2,3,3]
    for i,k in enumerate(owner):
        ids=patches[k]
        f,_=model.distribute(xyz[ids]-pts[k],axes[i],np.zeros(3))
        H[i].reshape(-1,3)[np.searchsorted(nodes,ids)]=f
    B=np.column_stack((axes,np.cross(pts[owner]-erp,axes)))
    assert np.linalg.matrix_rank(B)==6
    return deck,xyz,erp,pts,patches,nodes,H,B

def equation(terms):
    lines=['*EQUATION',str(len(terms))]
    entries=[f'{n},{j},{v:.12e}' for n,j,v in terms]
    lines.extend(','.join(entries[k:k+3]) for k in range(0,len(entries),3))
    return '\n'.join(lines)+'\n'

def build():
    out.mkdir(exist_ok=True,parents=True)
    deck,xyz,erp,pts,patches,nodes,H,B=setup()
    # PrePoMax does not import B32R. Keep every original beam in the export.
    first=deck.index('*ELEMENT')
    beam=deck.index('*ELEMENT,TYPE=B')
    nset=deck.index('*NSET')
    section=deck.index('*BEAM SECTION')
    extra=''.join(str(i)+','+','.join(map(str,p))+'\n' for i,p in enumerate(pts,31541))
    # PrePoMax only draws spokes to nodes belonging to visible parts. This
    # display set is never referenced by a solver equation or load.
    markers=[int(ids[np.linalg.norm(xyz[ids]-pt,axis=1).argmin()]) for ids,pt in zip(patches,pts)]
    native=deck[:first]+extra+deck[first:beam]+deck[nset:section]+'*NSET,NSET=ERP_PATCH\n31541,31542,31543,31544\n'
    (out/'structure.inp').write_text(native)
    (out/'beams.inc').write_text(deck[beam:nset]+deck[section:deck.index('*BOUNDARY')])
    (out/'nodes.inc').write_text('*NODE\n'+deck[deck.index('*NODE'):first].split('\n',1)[1]+extra)
    info={'ERP':dict(xyz=erp.tolist(),ids=markers)}
    for name,p,ids in zip(pylon.names,pts,patches):
        info[name]=dict(xyz=p.tolist(),ids=ids.tolist())
    (out/'points.json').write_text(json.dumps(info,indent=2))
    # Keep the other 275 manoeuvre sources as one saved keyword, so only
    # the ERP force needs to be represented by an editable GUI load.
    rows=model.read(model.source)
    engine,=[i for i,r in enumerate(rows,1) if r['source']=='engine_pylon']
    assert np.array_equal(model.vec(rows[engine-1],'Fx_N Fy_N Mx_Nmm My_Nmm Mz_Nmm'),np.zeros(5))
    (out/'P25.json').write_text(json.dumps(float(rows[engine-1]['Fz_N'])))
    other=np.zeros_like(xyz)
    for r in model.read(model.out/'mapping.csv'):
        if int(r['source_id'])!=engine:
            other[int(r['node'])]+=model.vec(r,'Fx_N Fy_N Fz_N')
    (out/'other.inc').write_text('*CLOAD\n'+''.join(
        f'{n},{j+1},{other[n,j]:.12e}\n' for n,j in zip(*np.nonzero(abs(other)>1e-10))))
    # Restrict structural pivots to clean shell midsides, away from beam nodes.
    mids=set()
    blocked=set()
    for typ,body in re.findall(r'\*ELEMENT,TYPE=(\w+)[^\n]*\n([^*]+)',deck):
        for line in body.strip().splitlines():
            ids=list(map(int,line.split(',')[1:]))
            if typ=='B32R': blocked.update(ids)
            else:
                mids.update(ids[len(ids)//2:])
                blocked.update(ids[:len(ids)//2])
    pool=[3*i+j for i,n in enumerate(nodes) if n in mids-blocked for j in range(3)]
    A=np.column_stack((H,-np.eye(6)))
    pivots=[]
    for i in range(6):
        k=max(pool,key=lambda k:abs(A[i,k]))
        assert abs(A[i,k])>1e-6
        pool.remove(k)
        pivots.append(k)
        A[i]/=A[i,k]
        for j in range(6):
            if j!=i:A[j]-=A[j,k]*A[i]
    labels=[(n,j) for n in nodes for j in (1,2,3)]+list(zip(targets,dofs))
    cards={name:'' for name in pylon.names}
    for i,k in enumerate(pivots):
        order=[k]+[j for j,v in enumerate(A[i]) if j!=k and abs(v)>1e-13]
        cards[pylon.names[targets[i]-31541]]+=equation([(*labels[j],A[i,j]) for j in order])
    # Each fitting channel follows the corresponding component of ERP rigid motion.
    # B is square and full rank, so any six fitting motions remain admissible.
    cards['ERP']=''.join(equation([(n,j,1.)]+[(refs[k//3],k%3+1,-v) for k,v in enumerate(row) if v])
                         for n,j,row in zip(targets,dofs,B))
    for name,card in cards.items():(out/(name+'.inc')).write_text(card)

if __name__=='__main__':build()

