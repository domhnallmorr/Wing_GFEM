"""Audit exported P04 fitting decks and recover forces at physical pin nodes."""
from build_fittings import *
from fitting_sensitivity import variant
from check_spiders import disp
def mapping(stem):
    parent={}
    patterns={'S8R':[0,1,2,3]*2+[4,5,6,7]*2+[0,1,2,3],
              'S6':[0,1,2]*2+[3,4,5]*2+[0,1,2],
              'B32R':[0,2,2,0]*2+[1,2,1,0]*2+[0,2,2,0]}
    for part in (stem.with_suffix('.12d')).read_text().split(' ELEMENT ')[1:]:
        lines=part.splitlines()
        kind=lines[0].split('"')[1].split()[0]
        old=list(map(int,lines[1].split()))
        ids=list(map(int,(' '.join(lines[3:5])).split()))
        for i,k in zip(ids,patterns[kind],strict=True):
            assert parent.setdefault(i,old[k])==old[k]
    return parent

def fields(stem):
    with (stem.with_suffix('.frd')).open() as f:
        for line in f:
            if line.startswith(('    2C ',' -4  FORC',' -4  DISP')):
                data=[]
                for l in f:
                    if l.startswith(' -3'):break
                    if l.startswith(' -1'):
                        data.append((int(l[3:13]),float(l[13:25]),float(l[25:37]),float(l[37:49])))
                else:return
                yield np.array(data)

def structure(deck):
    s=deck.upper().replace(' ','')
    elements={}
    for kind,b in re.findall(r'^\*ELEMENT,TYPE=(\w+)[^\n]*\n([^*]+)',s,re.M):
        for line in b.strip().splitlines():
            n,*conn=map(int,line.split(','))
            assert n not in elements
            elements[n]=(kind,conn)
    def group(tag):
        return {key:set(map(int,filter(None,body.strip().replace('\n',',').split(','))))
                for key,body in re.findall(r'^\*'+tag+','+tag+r'=(\w+)\n([^*]+)',s,re.M)}
    sets=group('ELSET')
    shells={name:(float(t),sets[name]) for name,t in
            re.findall(r'^\*SHELLSECTION,ELSET=(\w+),MATERIAL=AL_GENERIC(?:,OFFSET=0)?\n([^\n]+)',s,re.M)}
    return elements,shells,group('NSET')['ROOT']

cases=['Fx','Fy','Fz','Mx','My','Mz']
labels=['Front7_Z','Front8_Z','Spigot_X','Spigot_Y','RearLug_Y','RearLug_Z']
new,elems,B,xf,xr=geometry()
refs=[max(new)+1,max(new)+2]
points=np.array([new[n] for n in pins])

def audit(stem):
    deck=stem.with_suffix('.inp').read_text()
    assert deck.split('*NODE\n')[1]==(stem.parent/(stem.name+'-built.inp')).read_text().split('*NODE\n')[1]
    assert (out/'beams.inc').read_text() in deck and (out/'nodes.inc').read_text() in deck
    orig,props,root=structure(base)
    el,sec,clamp=structure(deck)
    assert clamp==root and len(orig)==19530 and len(props)==25
    assert len(el)==19585 and len(sec)==30
    assert all(el[n]==v for n,v in orig.items())
    assert all(sec[n]==v for n,v in props.items())
    last=24664
    for name,group in elems.items():
        ids=set(range(last+1,last+len(group)+1))
        assert sec[name]==(thickness[name],ids)
        for n,conn in zip(sorted(ids),group):assert el[n]==('S6',conn)
        last+=len(group)
    for name,pin in zip(names,pins):
        assert f'*Nset, Nset=LEG_{name.upper()}\n{pin}\n' in deck
    assert '*RIGID BODY' not in deck.upper() and deck.count('*EQUATION')==6
    assert '*Elastic\n70000, 0.33\n*Density\n2.7E-09' in deck
    assert abs((xf-new[pins[-1]][0])/(xf-xr)-.5)<1e-12
    for row,n,j,block in zip(B,targets,dofs,deck.split('*EQUATION')[1:],strict=True):
        lines=block.split('*')[0].strip().splitlines()
        terms=np.fromstring(','.join(lines[1:]),sep=',').reshape(-1,3)
        assert len(terms)==int(lines[0])
        np.testing.assert_array_equal(terms[0],[n,j,1])
        values=np.zeros(6)
        for a,b,v in terms[1:]:values[3*refs.index(a)+int(b)-1]-=v
        np.testing.assert_allclose(values,row,atol=1e-8,rtol=0)
    steps=deck.upper().split('*STEP\n')[1:]
    for step,unit in zip(steps,np.eye(6) if stem.name=='Units' else [load],strict=True):
        assert '*CLOAD, OP=NEW' in step and 'ROOT, 1, 6' in step
        p=np.zeros(6)
        external=np.zeros(6)
        for block in step.split('*CLOAD\n')[1:]:
            for line in block.split('*')[0].strip().splitlines():
                n,j,v=line.split(',')
                n=int(n); j=int(j)-1; v=float(v)
                if n in refs:p[3*refs.index(n)+j]+=v
                else:
                    assert n<=31540 and n not in root and stem.name=='P25'
                    f=np.eye(3)[j]*v
                    external+=np.r_[f,np.cross(xyz[n]-erp,f)]
        np.testing.assert_array_equal(p,unit)
        if stem.name=='P25':np.testing.assert_allclose(external+p,ledger(),atol=1e-3,rtol=0)

def ledger():
    total=np.zeros(6)
    for r in sources:
        f=model.vec(r,'Fx_N Fy_N Fz_N')
        total+=np.r_[f,model.vec(r,'Mx_Nmm My_Nmm Mz_Nmm')+np.cross(model.vec(r,'x_mm y_mm z_mm')-erp,f)]
    return total

def tip(dat):
    u=disp(dat,'WA27')
    w=[u[int(r['node'])] for r in model.read(model.mesh/'support.csv') if r['WA']=='WA27']
    return np.load(model.mesh/'H.npz')['WA27']@np.ravel(w)

def read_forces(stem):
    parents=mapping(stem)
    blocks=fields(stem)
    coords=next(blocks)
    owner=np.array([parents[int(k)] for k in coords[:,0]])
    root=np.isin(owner,list(sets['ROOT']))
    nonengine=np.zeros((max(new)+1,3))
    if stem.name=='P25':
        for line in (out/'other.inc').read_text().strip().splitlines()[1:]:
            n,j,v=line.split(',')
            nonengine[int(n),int(j)-1]+=float(v)
    for moves in blocks:
        block=next(blocks)
        np.testing.assert_array_equal(coords[:,0],moves[:,0])
        np.testing.assert_array_equal(coords[:,0],block[:,0])
        f=block[:,1:]
        root_f=f[root]
        support=np.r_[root_f.sum(0),np.cross(coords[root,1:]-erp,root_f).sum(0)]
        pin_forces=np.array([f[owner==k].sum(0) for k in pins])
        # A global root check alone cannot detect cancelling interior errors.
        residual=-nonengine.copy()
        np.add.at(residual,owner,f)
        residual[list(sets['ROOT'])+pins]=0
        peak=np.linalg.norm(residual,axis=1).max()
        # A quadratic shell corner has two face nodes and a thickness
        # midside. Use opposite face pairs for the constrained translation.
        motion=[]
        for n in pins:
            ids=np.flatnonzero(owner==n)
            distance=np.linalg.norm(coords[ids,1:]-new[n],axis=1)
            faces=ids[distance>1.]
            assert len(faces)*3==len(ids)*2
            np.testing.assert_allclose(coords[faces,1:].mean(0),new[n],atol=.01)
            motion.append(moves[faces,1:].mean(0))
        yield pin_forces,support,active(np.array(motion)),peak

def statics(p):
    # Independent free body. Resolve XY forces from Fx, Fy and yaw,
    # then vertical forces from Fz, roll and pitch.
    x,y,z=(points-erp).T
    fx,fy,fz,mx,my,mz=p
    sy=(mz+y[2]*fx-x[3]*fy)/(x[2]-x[3])
    ay=fy-sy
    zz=np.linalg.solve([[1,1,1],y[[0,1,3]],-x[[0,1,3]]],
                       [fz,mx+z[2]*sy+z[3]*ay,my-z[2]*fx])
    return np.array([[0,0,zz[0]],[0,0,zz[1]],[fx,sy,0],[0,ay,zz[2]]])

def active(f):
    return np.r_[f[0,2],f[1,2],f[2,:2],f[3,1:]]

def save(name,header,rows):
    with (out/name).open('w',newline='') as f:
        csv.writer(f).writerows([header.split(),*rows])

def mesh_check():
    rows=[]
    existing={}
    original,_,_=structure(base)
    for typ,conn in original.values():
        if not typ.startswith('S'):continue
        k=len(conn)//2
        for i in range(k):
            existing[edge(conn[i],conn[(i+1)%k])]=conn[k+i]
    mids={}
    for group,triangles in elems.items():
        attached=set()
        angles=[]
        area=0.
        directions=set()
        for conn in triangles:
            p=np.array([new[n] if n in new else xyz[n] for n in conn[:3]])
            area+=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
            for j in range(3):
                a,b=conn[j],conn[(j+1)%3]
                assert (a,b) not in directions
                directions.add((a,b))
                key=edge(a,b)
                assert mids.setdefault(key,conn[j+3])==conn[j+3]
                if key in existing:
                    assert existing[key]==conn[j+3]
                    attached.add(key)
                v,w=p[(j+1)%3]-p[j],p[j-1]-p[j]
                angles.append(np.degrees(np.arccos(v@w/np.linalg.norm(v)/np.linalg.norm(w))))
        assert attached and min(angles)>15.
        rows.append([group,len(triangles),len(attached),min(angles),max(angles),area,
                     thickness[group],area*thickness[group]*2.7e-6])
    save('mesh.csv','group triangles shared_edges min_angle_deg max_angle_deg area_mm2 thickness_mm estimated_kg',rows)

def check():
    mesh_check()
    audit(out/'Units')
    audit(out/'P25/P25')
    old=np.loadtxt(out.parent/'P04-pylon/reactions.csv',delimiter=',',skiprows=1,usecols=range(1,7))
    reactions=[]; checks=[]; moves=[]; sensitivity=[]; details=[]
    for label,scale in [('P25',1.),('Half',.5),('Double-serial',2.),('P25-serial',1.),('Units',None)]:
        units=scale is None
        stem=out/'Units' if units else out/label/'P25'
        if scale in (.5,2.):assert stem.with_suffix('.inp').read_text()==variant(scale)
        if label=='P25-serial':assert stem.with_suffix('.inp').read_bytes()==(out/'P25/P25.inp').read_bytes()
        log=(stem.parent/'solver.log').read_text().upper()
        assert 'JOB FINISHED' in log and 'WARNING' not in log and 'ERROR' not in log
        dat=stem.with_suffix('.dat').read_text().split('S T E P')[1:]
        for i,(step,(f,support,channel,peak),p) in enumerate(zip(dat,read_forces(stem),np.eye(6) if units else [load],strict=True)):
            name=cases[i] if units else label
            ref=statics(p)
            error=abs(f-ref).max()
            intensity=abs(ref).max()
            residual=support+(p if units else ledger())
            q=np.r_[disp(step,'ERP_REF_'+str(refs[0]))[refs[0]],disp(step,'ERP_ROT_'+str(refs[1]))[refs[1]]]
            np.testing.assert_allclose(B@q,channel,atol=abs(channel).max()*1e-5,rtol=0)
            print(name,'peak component error N',error,'relative to peak',error/intensity,'root residual',residual)
            assert error/intensity<1e-4
            unit_factor=1 if i<3 else .001
            assert abs(residual[:3]).max()<(3e-6*unit_factor if units else 3.)
            assert abs(residual[3:]).max() < (.02*unit_factor if units else 15000.)
            assert peak<(1e-4*unit_factor if units else 5.),(name,peak)
            checks.append([name,error,error/intensity,peak,*residual])
            reactions.append([name,*active(f)])
            details.extend([name,k,'XYZ'[j],a,b,b-a] for k,r,v in zip(names,ref,f) for j,(a,b) in enumerate(zip(r,v)))
            if units:moves.append(q)
            else:sensitivity.append([label,scale,*q,*tip(step)])
    np.testing.assert_allclose(moves,np.transpose(moves),atol=1e-15,rtol=3e-5)
    np.testing.assert_allclose(sensitivity[0][2:],sensitivity[-1][2:],atol=.002,rtol=0)
    save('reactions.csv','case '+' '.join(labels),reactions)
    save('comparison.csv','case pin direction equilibrium_N solver_N error_N',details)
    save('checks.csv','case max_error_N error_over_peak max_internal_node_imbalance_N dFx_N dFy_N dFz_N dMx_Nmm dMy_Nmm dMz_Nmm',checks)
    save('sensitivity.csv','case thickness_factor ERP_Ux_mm ERP_Uy_mm ERP_Uz_mm ERP_Rx_rad ERP_Ry_rad ERP_Rz_rad WA27_Ux_mm WA27_Uy_mm WA27_Uz_mm WA27_Rx_mrad WA27_Ry_mrad WA27_Rz_mrad',sensitivity)
    save('compliance.csv','case Ux_mm Uy_mm Uz_mm Rx_rad Ry_rad Rz_rad',[[k,*q] for k,q in zip(cases,moves)])
    save('geometry_change.csv','case component previous_N revised_N difference_N',
         [[name,k,a,b,b-a] for name,p,r in zip(cases,np.eye(6),old) for k,a,b in zip(labels,r,active(statics(p)))])
    print('PASS')

if __name__=='__main__':check()
