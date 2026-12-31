"""Read expanded internal forces, group by original node, recover six fitting forces."""
from build_spiders import *
import csv

def mapping():
    parent={}
    patterns={'S8R':[0,1,2,3]*2+[4,5,6,7]*2+[0,1,2,3],
              'S6':[0,1,2]*2+[3,4,5]*2+[0,1,2],
              'B32R':[0,2,2,0]*2+[1,2,1,0]*2+[0,2,2,0]}
    for part in (out/'P04.12d').read_text().split(' ELEMENT ')[1:]:
        lines=part.splitlines()
        kind=lines[0].split('"')[1].split()[0]
        old=list(map(int,lines[1].split()))
        ids=list(map(int,(' '.join(lines[3:5])).split()))
        for i,k in zip(ids,patterns[kind],strict=True):
            assert parent.setdefault(i,old[k])==old[k]
    return parent

def fields():
    with (out/'P04.frd').open() as f:
        for line in f:
            if line.startswith(('    2C ',' -4  FORC')):
                data=[]
                for l in f:
                    if l.startswith(' -3'):break
                    if l.startswith(' -1'):
                        data.append((int(l[3:13]),float(l[13:25]),float(l[25:37]),float(l[37:49])))
                else:return
                yield np.array(data)

def recover():
    deck,xyz,erp,pts,patches,nodes,H,B=setup()
    parents=mapping()
    blocks=fields()
    coords=next(blocks)
    owner=np.array([parents[int(k)] for k in coords[:,0]])
    root=np.isin(owner,list(model.parse(deck)[1]['ROOT']))
    target=np.loadtxt(out.parent/'P04-pylon/reactions.csv',delimiter=',',skiprows=1,usecols=range(1,7))
    for i,field in enumerate(blocks):
        np.testing.assert_array_equal(field[:,0],coords[:,0])
        F=field[:,1:]
        nodal=np.zeros_like(xyz)
        np.add.at(nodal,owner,F)
        values=nodal[nodes].ravel()
        loads=np.linalg.lstsq(H.T,values,rcond=None)[0]
        error=loads-target[i]
        support=np.r_[F[root].sum(0),np.cross(coords[root,1:]-erp,F[root]).sum(0)]
        patch_error=abs(values-H.T@loads).max()
        assert patch_error < (1e-4 if i<3 else 1e-7)
        print(cases[i],'max fitting error (N)',abs(error).max(),'max node residual (N)',patch_error)
        yield loads,error,support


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
    assert len(elements)==19530 and len(shells)==25
    return elements,shells,group('NSET')['ROOT']

def exported():
    base,xyz,erp,pts,patches,nodes,H,B=setup()
    # Ignore project hash and unreferenced display groups in the solver comparison.
    def normalized(deck):
        return re.sub(r'^\*Nset, Nset=LEG_\w+\n\d+\n','',deck[deck.index('*NODE\n'):],flags=re.M)
    solved=(out/'P04.inp').read_text()
    deck=(out/'Units.inp').read_text()
    assert normalized(solved)==normalized(deck)
    p25=(out/'P25/P25.inp').read_text()
    label=[(n,j) for n in nodes for j in (1,2,3)]+list(zip(targets,dofs))+[(n,j) for n in refs for j in (1,2,3)]
    for s in (deck,p25):
        assert structure(s)==structure(base)
        assert (out/'beams.inc').read_text() in s and (out/'nodes.inc').read_text() in s
        assert '*RIGID BODY' not in s.upper() and s.count('*EQUATION')==12
        assert '*Elastic\n70000, 0.33\n*Density\n2.7E-09' in s
        A=np.zeros((12,len(label)))
        for i,chunk in enumerate(s.split('*EQUATION')[1:]):
            lines=chunk.split('*')[0].strip().splitlines()
            terms=np.fromstring(','.join(lines[1:]),sep=',').reshape(-1,3)
            assert len(terms)==int(lines[0])
            for n,j,c in terms:A[i,label.index((int(n),int(j)))]+=c
        # The 12 auxiliary channels must be uniquely determined for any
        # structural motion and impose no constraint on the wing alone.
        G=np.linalg.solve(-A[:,-12:],A[:,:-12])
        np.testing.assert_allclose(G[:6],H,atol=1e-12,rtol=0)
        np.testing.assert_allclose(B@G[6:],H,atol=1e-12,rtol=0)
    steps=deck.upper().split('*STEP\n')[1:]
    for step,unit in zip(steps,np.eye(6),strict=True):
        load=np.zeros(6)
        assert '*CLOAD, OP=NEW' in step and 'ROOT, 1, 6' in step
        for line in step.split('*CLOAD\n')[1].split('*')[0].strip().splitlines():
            n,j,v=line.split(',')
            load[3*refs.index(int(n))+int(j)-1]+=float(v)
        np.testing.assert_array_equal(load,unit)
    # Condense actual exported ERP loads by virtual work, then compare every
    # physical DOF against the direct-load benchmark, including other sources.
    def condensed(s):
        f=np.zeros((31555,3))
        for body in s.upper().split('*CLOAD\n')[1:]:
            for line in body.split('*')[0].strip().splitlines():
                n,j,v=line.split(',')
                f[int(n),int(j)-1]+=float(v)
        f[nodes]+=(G[6:].T@f[refs].ravel()).reshape(-1,3)
        return f[:len(xyz)]
    old=(model.out.with_name(model.job+'-pylon')/(model.job+'.inp')).read_text()
    delta=condensed(p25)-condensed(old)
    np.testing.assert_allclose(delta,0,atol=1e-6)
    print('P25 max condensed nodal difference (N)',abs(delta).max())
    return B

def disp(data,name):
    text=data.split('for set '+name+' and time')[1].split('\n\n')[1]
    return {int(l.split()[0]):list(map(float,l.split()[1:])) for l in text.strip().splitlines()}

def main():
    B=exported()
    for folder in (out,out/'P25'):
        log=(folder/'solver.log').read_text().upper()
        assert 'JOB FINISHED' in log and 'WARNING' not in log and 'ERROR' not in log
    dat=(out/'P04.dat').read_text().split('S T E P')[1:]
    rows=[]
    checks=[]
    motions=[]
    labels=['Front7_Z','Front8_Z','Spigot_X','Spigot_Y','RearLug_Y','RearLug_Z']
    for i,(name,step,(values,error,support)) in enumerate(zip(cases,dat,recover(),strict=True)):
        ref=values-error
        q=np.array(disp(step,'ERP_REF_31545')[31545]+disp(step,'ERP_ROT_31546')[31546])
        u=disp(step,'ERP_PATCH')
        actual=np.array([u[n][j-1] for n,j in zip(targets,dofs)])
        np.testing.assert_allclose(B@q,actual,atol=max(abs(actual))*2e-6,rtol=0)
        motions.append(q)
        residual=support+np.eye(6)[i]
        factor=1 if i<3 else .001
        assert max(abs(error))<1e-4*factor
        assert max(abs(residual[:3]))<2e-6*factor and max(abs(residual[3:]))<.01*factor
        checks.append([name,max(abs(error)),max(abs(error))/max(abs(ref)),*residual])
        rows.extend([name,k,a,b,c] for k,a,b,c in zip(labels,ref,values,error))
    np.testing.assert_allclose(motions,np.transpose(motions),rtol=2e-5,atol=1e-15)
    for file,hdr,body in [('comparison','unit component reference_N recovered_N error_N',rows),
                          ('checks','unit max_error_N error_over_peak dFx_N dFy_N dFz_N dMx_Nmm dMy_Nmm dMz_Nmm',checks),
                          ('compliance','Ux Uy Uz Rx Ry Rz',motions)]:
        with (out/(file+'.csv')).open('w',newline='') as f:csv.writer(f).writerows([hdr.split(),*body])
    p=(out/'P25/P25.dat').read_text()
    old=(model.out.with_name(model.job+'-pylon')/(model.job+'.dat')).read_text()
    tip=disp(p,'WA27')
    prior=disp(old,'ALLN')
    delta=np.array([np.subtract(v,prior[k]) for k,v in tip.items()])
    assert abs(delta).max()<.01
    print('WA27 max difference mm',abs(delta).max())
    forces=[np.fromstring(t.split('total force (')[1].splitlines()[2],sep=' ') for t in (p,old)]
    applied=sum(model.vec(r,'Fx_N Fy_N Fz_N') for r in model.read(model.source))
    for rf in forces:np.testing.assert_allclose(rf,-applied,atol=.1,rtol=0)
    print('P25 applied',applied)
    print('P25 root forces',forces)
    print('PASS')

if __name__=='__main__':main()

