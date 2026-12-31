"""P04 right wing, S6 wing-side fittings, physical pins and six ERP channels."""
from pathlib import Path
import json,re,csv
import numpy as np
import l11_p04 as model
from build_spiders import equation,targets,dofs
import pylon

out=model.out.parent/'P04-fittings'
base=model.base.read_text()
xyz,sets=model.parse(base)
sources=model.read(model.source)
engine,=[i for i,r in enumerate(sources,1) if r['source']=='engine_pylon']
source=sources[engine-1]
erp=model.vec(source,'x_mm y_mm z_mm')
load=model.vec(source,'Fx_N Fy_N Fz_N Mx_Nmm My_Nmm Mz_Nmm')
pins=[31541,31542,31543,31544]
thickness={'FWD7':12.,'FWD8':12.,'SPIGOT_PLATE':12.,'AFT_LUG':12.,'AFT_WEB':6.}
front_drop=0.
spigot_drop=100.
aft_drop=125.
fraction=.50
names=pylon.names
def edge(i,j):return tuple(sorted((i,j)))

def geometry():
    # Physical corner and midside IDs from the versioned P04 topology.
    edges={}
    parts={}
    for typ,name,body in re.findall(r'\*ELEMENT,TYPE=(S\w+),ELSET=(\w+)\n([^*]+)',base):
        for line in body.strip().splitlines():
            ids=list(map(int,line.split(',')[1:])); k=len(ids)//2
            parts.setdefault(name,set()).update(ids)
            for i in range(k):
                key=edge(ids[i],ids[(i+1)%k])
                assert edges.setdefault(key,ids[k+i])==ids[k+i]
    pts,axes=pylon.geometry()
    params=json.loads((model.root/'frozen/B01/inboard.json').read_text())
    pts[:2]=xyz[[21232,21800]]+[params['bracket_projection_mm'],0,front_drop]
    pts[2,2]+=spigot_drop
    def spar(name):
        q=xyz[list(parts[name]&parts['LOWER_SKIN'])]
        q=q[q[:,1].argsort()]
        return np.interp(pts[3,1],q[:,1],q[:,0])
    xf,xr=spar('FRONT7'),spar('REAR7')
    pts[3,0]=xf+fraction*(xr-xf)
    # Interpolate Z on the neighbouring lower skin cell at the new X,Y.
    q=xyz[[18950,19887,20509,19707]]
    def basis(p):
        x,y=p[:2]-pts[3,:2]
        return [1,x,y,x*y]
    pts[3,2]=np.linalg.solve([basis(p) for p in q],q[:,2])[0]+aft_drop
    new=dict(zip(pins,pts))
    def point(n):return new[n] if n in new else xyz[n]
    def add(p):
        i=31541+len(new);new[i]=p
        return i
    def mid(a,b):
        key=edge(a,b)
        if key not in edges:edges[key]=add((point(a)+point(b))/2)
        return edges[key]
    elems={k:[] for k in thickness}
    def tri(group,a,b,c):
        assert np.linalg.norm(np.cross(point(b)-point(a),point(c)-point(a)))>500
        elems[group].append([a,b,c,mid(a,b),mid(b,c),mid(c,a)])
    def fan(group,tip,line):
        for a,b in zip(line,line[1:]):
            assert edge(a,b) in edges
            tri(group,tip,a,b)
    for group,tip,a,b,c,d in [('FWD7',31541,21232,22950,22904,22905),
                              ('FWD8',31542,21800,23025,22988,22989)]:
        m=add((point(tip)+point(d))/2)
        tri(group,tip,a,b)
        tri(group,tip,b,m)
        tri(group,m,b,c)
        tri(group,m,c,d)
    fan('SPIGOT_PLATE',31543,[21568,21565,21562,21054,21049,21059,21791,21797,21940,21568])
    foot=[18937,18940,18950,19707,19706]
    cap=[9083,9075,9074,10057,10064]
    fan('AFT_LUG',31544,foot)
    grid=[foot]
    for j,(left,right) in enumerate([(22967,23032),(22909,22997),(22907,22995)],1):
        grid.append([left]+[add((1-j/4)*xyz[a]+(j/4)*xyz[b]) for a,b in zip(foot[1:-1],cap[1:-1])]+[right])
    grid.append(cap)
    for lower,upper in zip(grid,grid[1:]):
        for i in range(4):
            a,b,c,d=lower[i],lower[i+1],upper[i+1],upper[i]
            # Follow the rib jogs with two shared edges. Do not put an
            # extra triangle on the existing rib face.
            if b==23032:
                tri('AFT_WEB',a,b,23035)
                tri('AFT_WEB',a,23035,c)
            else:tri('AFT_WEB',a,b,c)
            if a==22967:
                tri('AFT_WEB',a,c,22966)
                tri('AFT_WEB',22966,c,d)
            else:tri('AFT_WEB',a,c,d)
    for web in elems['AFT_WEB']:
        for rib in ('RIB7','RIB8'):
            assert not set(web[:3])<=parts[rib]
    B=np.column_stack((axes,np.cross(pts[[0,1,2,2,3,3]]-erp,axes)))
    assert np.linalg.matrix_rank(B)==6
    return new,elems,B,xf,xr

def build():
    out.mkdir(exist_ok=True,parents=True)
    (out/'P25').mkdir(exist_ok=True)
    new,elems,B,xf,xr=geometry()
    first=base.index('*ELEMENT')
    beam=base.index('*ELEMENT,TYPE=B')
    nset=base.index('*NSET')
    section=base.index('*BEAM SECTION')
    extra=''.join(str(i)+','+','.join(map(str,p))+'\n' for i,p in new.items())
    cards=props=''
    eid=24664
    for name,group in elems.items():
        cards+='*ELEMENT,TYPE=S6,ELSET='+name+'\n'
        for conn in group:
            eid+=1
            cards+=','.join(map(str,[eid]+conn))+'\n'
        props+=f'*SHELL SECTION,ELSET={name},MATERIAL=AL_GENERIC\n{thickness[name]}\n'
    native=base[:first]+extra+base[first:beam]+cards+base[nset:section]+props+'*NSET,NSET=PINS\n31541,31542,31543,31544\n'
    (out/'structure.inp').write_text(native)
    (out/'beams.inc').write_text(base[beam:nset]+base[section:base.index('*BOUNDARY')])
    (out/'nodes.inc').write_text('*NODE\n'+base[base.index('*NODE'):first].split('\n',1)[1]+extra)
    refs=[max(new)+1,max(new)+2]
    info=dict(erp=erp.tolist(),refs=refs,pins={name:[n,*new[n]] for name,n in zip(names,pins)},
              front_x=xf,rear_x=xr,thickness_mm=thickness,elements=11120+eid-24664,p25=load[2])
    (out/'geometry.json').write_text(json.dumps(info,indent=2))
    assert np.array_equal(load,np.eye(6)[2]*load[2])
    other=np.zeros_like(xyz)
    for r in model.read(model.out/'mapping.csv'):
        if int(r['source_id'])!=engine:
            other[int(r['node'])]+=model.vec(r,'Fx_N Fy_N Fz_N')
    (out/'other.inc').write_text('*CLOAD\n'+''.join(
        f'{n},{j+1},{other[n,j]:.12e}\n' for n,j in zip(*np.nonzero(abs(other)>1e-10))))
    (out/'ERP.inc').write_text(''.join(equation([(n,j,1.)]+[(refs[k//3],k%3+1,-v) for k,v in enumerate(row) if v])
                         for n,j,row in zip(targets,dofs,B)))
    print(info)
    print('P25 N',np.linalg.solve(B.T,load))
if __name__=='__main__':build()
