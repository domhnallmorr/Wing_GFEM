"""M01 wing mass model. No force or solver deck generation."""
from pathlib import Path
from collections import defaultdict
import csv,json,re
import numpy as np

here=Path(__file__).resolve().parent
gfem=here.parent/'GFEM'
p04=gfem/'M01L/P04'
cfg=json.loads((here/'assumptions.json').read_text())
def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def save(name,head,rows):
    with (here/name).open('w',newline='') as f:
        csv.writer(f).writerows([head.split(),*rows])

def vec(r,unit='mm'):
    return np.array([float(r[k+'_'+unit]) for k in 'xyz'])

def geometry():
    records=read(p04/'mass/elements.csv')
    ledger={int(r['element']):r for r in records}
    xyz={}
    faces=defaultdict(list)
    for line in (p04/'P04.inp').read_text().split('*ELEMENT,TYPE=B32R')[0].splitlines():
        if line.startswith('*'):kind=line.split(',')[0]
        elif kind=='*NODE':
            i,*p=line.split(',')
            xyz[int(i)]=np.array(p,float)
        elif kind=='*ELEMENT':
            i,*nodes=map(int,line.split(','))
            r=ledger[i]
            k=len(nodes)//2
            ring=[j for pair in zip(nodes[:k],nodes[k:]) for j in pair]
            if r['component']=='Main ribs':
                n=int(r['group'][3:])
                for b in (n-1,n):faces[b].append(ring)
            elif r['component'] in ('Front web','Rear web','Upper skin','Lower skin'):
                faces[int(r['bay'])].append(ring)
    return records,xyz,faces

def cavity(rings,xyz):
    # Orient the closed surface consistently by traversing shared half-edges.
    edges=defaultdict(list)
    links=defaultdict(list)
    for i,ring in enumerate(rings):
        for a,b in zip(ring,ring[1:]+ring[:1]):
            edges[min(a,b),max(a,b)].append((i,1 if a<b else -1))
    for edge,adj in edges.items():
        assert len(adj)==2,(edge,adj)
        (i,s),(j,t)=adj
        links[i].append((j,-s*t))
        links[j].append((i,-s*t))
    sign={0:1}
    todo=[0]
    while todo:
        i=todo.pop()
        for j,k in links[i]:
            if j not in sign:todo.append(j)
            assert sign.setdefault(j,k*sign[i])==k*sign[i]
    assert len(sign)==len(rings)
    # Triangle fans use all midside nodes. Integrate volume and first/second
    # moments using signed tetrahedra about a nearby reference.
    pts=[]
    for i,ring in enumerate(rings):
        a=np.array([xyz[n] for n in ring[::sign[i]]])
        pts.extend([[a.mean(0),v,w] for v,w in zip(a,np.roll(a,-1,axis=0))])
    pts=np.array(pts)
    origin=pts.mean((0,1))
    p=(pts-origin)/1000
    v=np.linalg.det(p)/6
    if v.sum()<0:v=-v
    s=p.sum(1)
    mu=np.average(s/4,axis=0,weights=v)
    raw=np.einsum('n,nij->ij',v,p.transpose(0,2,1)@p+s[:,:,None]*s[:,None,:])/(20*v.sum())
    cov=raw-np.outer(mu,mu)
    assert np.linalg.eigvalsh(cov).min()>0
    return v.sum(),origin+1000*mu,np.eye(3)*np.trace(cov)-cov

records,xyz,faces=geometry()
cells={b:cavity(faces[b],xyz) for b in range(1,27)}
print(sum(v for v,_,_ in cells.values()),sum(cells[b][0] for b in range(2,24)))

def shift(kg,dr):
    d=np.asarray(dr)/1000
    return kg*(np.eye(3)*(d@d)-np.outer(d,d))

def combine(items):
    kg,pts,tensors=map(np.array,zip(*items))
    assert np.isfinite(kg).all() and (kg>=0).all() and np.isfinite(pts).all()
    cg=np.average(pts,weights=kg,axis=0)
    d=(pts-cg)/1000
    second=d.T@(kg[:,None]*d)
    I=tensors.sum(0)+np.eye(3)*np.trace(second)-second
    assert np.linalg.eigvalsh(I).min()>-1e-6
    return kg.sum(),cg,I

def fields(item):
    m,p,I=item
    return [m,*p,*np.diag(I),I[0,1],I[0,2],I[1,2]]

head='kg x_mm y_mm z_mm Ixx_kgm2 Iyy_kgm2 Izz_kgm2 Ixy_kgm2 Ixz_kgm2 Iyz_kgm2'
zero=np.zeros((3,3))
bays=range(1,27)
structure={b:combine([(float(r['kg']),vec(r),zero) for r in records if int(r['bay'])==b]) for b in bays}
actual=combine(list(structure.values()))
reference=read(p04/'mass/assembly.csv')[0]
np.testing.assert_allclose([actual[0],*actual[1]],[float(reference['kg']),*vec(reference)],rtol=1e-10)
ifaces={r['reference']:vec(r,'m')*1000 for r in read(gfem/'frozen/I02/interfaces.csv')}
fixed=[('structure',b,*structure[b]) for b in bays]
for name,anchors,key in [('engine_pylon',['Front7','Front8'],'offset_from_front_brackets_mm'),
                          ('main_gear',['Forward','Fork'],'offset_from_pintles_mm')]:
    r=cfg[name]
    if r['kg'] is None:continue
    assert r['kg']>0 and np.shape(r[key])==(3,)
    cg=np.mean([ifaces[k] for k in anchors],0)+r[key]
    fixed.append((name,'',r['kg'],cg,zero))
# WB-02 external sections in mm, interpolated as a ruled loft.
span=np.array([0,6340.3,16963.5])
chord=np.array([7051.8,3758.4,1495.8])
twist=np.deg2rad([0,-2.5,-2.5])
quarter=(chord[0]-chord)/4-[0,3300.6,8830.6]
def chord_point(y,f):
    dx=(.25-f)*chord
    return np.array([np.interp(y,span,quarter+dx*np.cos(twist)),y,
                     np.interp(y,span,-np.array([0,554.7,1484.1])-dx*np.sin(twist))])

wa=np.array([float(r['y_m'])*1000 for r in read(p04/'stations.csv')])
assert len(wa)==27 and np.all(np.diff(wa)>0) and wa[-1]<span[-1]
def strip(lo,hi,f):
    # Two Gauss points integrate chord-weighted moments through second order.
    cuts=[lo,*span[(span>lo)&(span<hi)],hi]
    samples=[]
    for a,b in zip(cuts,cuts[1:]):
        half=(b-a)/2
        for y in (a+half-half/np.sqrt(3),a+half+half/np.sqrt(3)):
            samples.append((half*np.interp(y,span,chord),chord_point(y,f),zero))
    return combine(samples)

groups=cfg['secondary_structure']
assert set(groups)=={'leading_edge','trailing_edge','wingtip'}
np.testing.assert_allclose(sum(r['kg'] for r in groups.values()),cfg['secondary_structure_kg_per_side'])
secondary=[]
for name,r in groups.items():
    f=r['chord_fraction']
    assert 0<=f<=1 and r['kg']>0
    limits={'tip':(wa[-1],span[-1])} if name=='wingtip' else {b:(wa[b-1],wa[b]) for b in bays}
    strips={b:strip(a,h,f) for b,(a,h) in limits.items()}
    scale=r['kg']/sum(s[0] for s in strips.values())
    items=[]
    for b,(area,p,I) in strips.items():
        items.append((area*scale,p,I*scale))
        fixed.append((name,b,*items[-1]))
    total=combine(items)
    np.testing.assert_allclose(total[0],r['kg'])
    secondary.append([name,f,*fields(total)])
def check_frozen(revision,names):
    baseline=read(here/'frozen'/revision/'distribution.csv')
    live=[r for r in fixed if r[0] in names]
    for row,(name,b,*item) in zip(baseline,live,strict=True):
        if (row['component'],row['bay'])!=(name,str(b)):
            raise ValueError(f'{revision} mismatch at {name} bay {b}')
        np.testing.assert_allclose(fields(item),[float(row[k]) for k in head.split()],
                                   rtol=1e-10,atol=1e-8,err_msg=f'{revision} {name} bay {b}')
check_frozen('S01',groups)
fuel=cfg['fuel']
assert 1<=fuel['first_rib']<fuel['last_rib']<=27
assert 0<fuel['usable_fraction']<=1 and fuel['density_kg_m3']>0
usable={b:cells[b][0]*fuel['usable_fraction'] if fuel['first_rib']<=b<fuel['last_rib'] else 0 for b in bays}
cap={b:usable[b]*fuel['density_kg_m3'] for b in bays}

# Use P04 web element centres as proxies for installation routes.
web=defaultdict(list)
for row in records:
    if row['component'] in ('Front web','Rear web'):
        key=row['component'].split()[0].lower(),int(row['bay'])
        web[key].append((float(row['kg']),vec(row),zero))
routes={k:combine(v) for k,v in web.items()}
routes.update({('tank',b):cells[b] for b in bays if cap[b]})
systems=cfg['systems']
for key,value in json.loads((here/'frozen/SYS01/assumptions.json').read_text()).items():
    if cfg[key]!=value:
        raise ValueError(f'{key} differs from frozen SYS01')
system_rows=[]
for name,runs in systems.items():
    parts=defaultdict(list)
    for kg,route,first,last,dx in runs:
        assert kg>0 and 1<=first<=last<=26
        for b in range(first,last+1):
            m=kg*(wa[b]-wa[b-1])/(wa[last]-wa[first-1])
            ref,p,I=routes[route,b]
            parts[b].append((m,p+[dx,0,0],I*m/ref))
    items=[]
    for b in sorted(parts):
        item=combine(parts[b])
        items.append(item)
        fixed.append((name,b,*item))
    total=combine(items)
    np.testing.assert_allclose(total[0],sum(run[0] for run in runs))
    system_rows.append([name,*fields(total)])
system_total=combine([r[2:] for r in fixed if r[0] in systems])
np.testing.assert_allclose(system_total[0],cfg['systems_kg_per_side'])
check_frozen('SYS01',systems)
save('secondary_right.csv','component chord_fraction '+head,secondary)
save('systems_right.csv','component '+head,system_rows+[['total',*fields(system_total)]])
save('tank_bays.csv','bay gross_m3 usable_m3 capacity_kg x_mm y_mm z_mm',
    [[b,cells[b][0],usable[b],cap[b],*cells[b][1]] for b in bays])
M=np.diag([1,-1,1])
summaries=[]
ledger=[]
by_bay=[]
dry=sum(r[2] for r in fixed)
for state,f in cfg['fill_fractions'].items():
    assert 0<=f<=1
    right=fixed+[('fuel',b,f*cap[b],cells[b][1],f*cap[b]*cells[b][2]) for b in bays if cap[b]]
    both=[]
    for label,T in [('right',np.eye(3)),('left',M)]:
        items=[]
        for name,b,kg,p,I in right:
            item=(kg,T@p,T@I@T.T)
            items.append(item)
            ledger.append([state,label,name,b,*fields(item)])
        both.extend(items)
        side=combine(items)
        np.testing.assert_allclose(side[0],dry+f*sum(cap.values()),rtol=1e-12)
        summaries.append([state,label,f,f*sum(cap.values()),*fields(side)])
        if label=='right':rhs=side
    pair=combine(both)
    np.testing.assert_allclose(pair[1],rhs[1]*[1,0,1],atol=1e-8)
    np.testing.assert_allclose(pair[2],rhs[2]+M@rhs[2]@M+2*shift(rhs[0],rhs[1]-pair[1]),atol=1e-6)
    summaries.append([state,'pair',f,2*f*sum(cap.values()),*fields(pair)])
    for b in [*bays,'tip']:
        items=[r[2:] for r in right if r[1]==b]
        by_bay.append([state,b,f*cap.get(b,0),*fields(combine(items))])
    print(state,rhs[0],rhs[1],pair[0])
save('states.csv','state scope fill_fraction fuel_kg '+head,summaries)
save('ledger.csv','state side component bay '+head,ledger)
save('right_bays.csv','state bay fuel_kg '+head,by_bay)
print('fuel',sum(cap.values()),'fixed points',[(r[0],r[3]) for r in fixed if not r[1]])

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull
fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
fig.suptitle('WB-02    /    M01     •     Right wing mass distribution',color='#17354b',weight='bold')
for b in bays:
    pts=np.array([xyz[n][[1,0]] for n in {i for ring in faces[b] for i in ring}])/1000
    ax.fill(*pts[ConvexHull(pts).vertices].T,facecolor='#8bd2c8' if cap[b] else '#d3dce4',edgecolor='white',lw=.8)
colors={'leading_edge':'#b07612','trailing_edge':'#ad4e32','wingtip':'#4854ae','systems':'#894877'}
for key,r in groups.items():
    ys=np.linspace(wa[-1],span[-1],10) if key=='wingtip' else np.r_[wa[0],span[1],wa[-1]]
    ax.plot(ys/1000,[chord_point(y,r['chord_fraction'])[0]/1000 for y in ys],color=colors[key],lw=2)
for name,b,kg,p,I in fixed:
    if name=='main_gear':
        ax.plot(p[1]/1000,p[0]/1000,'D',color='#894877',ms=5)
        ax.annotate('Main gear',p[[1,0]]/1000,xytext=(-10,-26),textcoords='offset points',fontsize=9)
    if name=='engine_pylon':
        ax.plot(p[1]/1000,p[0]/1000,'o',color='#c4612d')
        ax.annotate('Engine + pylon',p[[1,0]]/1000,xytext=(7,-2),textcoords='offset points',fontsize=9)
for i,r in enumerate([r for r in summaries if r[1]=='right' and r[2] in (0,1)]):
    pt=np.array(r[5:7])[::-1]/1000
    ax.plot(*pt,'o',color='#183e61',ms=4)
    ax.annotate(r[0]+' CG',pt,xytext=(56,3) if r[2]==0 else (-12,-76),textcoords='offset points',arrowprops=dict(arrowstyle='-',color='#183e61'),fontsize=9)
ax.set_aspect('equal')
ax.set(xlabel='Y starboard (m)',ylabel='X forward (m)',title='Assumed tank bays in teal')
idx=np.arange(1,28)
st=np.array([structure[b][0] for b in bays]+[0])
bx.bar(idx,st,color='#183e61',label='Box structure')
for key,color in colors.items():
    masses=defaultdict(float)
    for name,b,m,_,_ in fixed:
        if name==key or (key=='systems' and name in systems):
            masses[b]+=m
    if masses:
        layer=np.array([masses.get(b,0) for b in [*bays,'tip']])
        bx.bar(idx,layer,bottom=st,color=color,label=key.replace('_',' ').capitalize())
        st=st+layer
bx.bar(idx,[*cap.values(),0],bottom=st,color='#238c83',label='Fuel at full fill')
bx.set(xlabel='Bay number',ylabel='Mass (kg)',title='Distributed mass excluding point masses')
bx.set_xticks([1,5,10,15,20,25,27],['1','5','10','15','20','25','Tip'])
bx.legend(frameon=False)
for a in [ax,bx]:
    a.spines[['top','right']].set_visible(False)
    a.set_axisbelow(True)
    a.grid(alpha=.14)
fig.savefig(here/'overview.png',dpi=150)

fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
fig.suptitle('WB-02    /    M01     •     Right wing systems    /    300 kg',color='#17354b',weight='bold')
for route in ['front','rear']:
    line=np.array([routes[route,b][1] for b in bays])/1000
    ax.plot(line[:,1],line[:,0],color='#a0afbc',lw=2,zorder=0)
base=np.zeros(26)
for row,color in zip(system_rows,['#234d72','#c67828','#208577','#864d83','#bd4435'],strict=True):
    name,m,x,y,*_=row
    label=name.replace('_',' ').capitalize()
    ax.scatter(y/1000,x/1000,s=m,color=color)
    ax.annotate(label,(y/1000,x/1000),xytext=(-10,-6) if name=='hydraulics' else (8,0),
                ha='right' if name=='hydraulics' else 'left',textcoords='offset points',fontsize=8)
    layer=np.zeros(26)
    for k,b,mass,_,_ in fixed:
        if k==name:layer[b-1]+=mass
    bx.bar(list(bays),layer,bottom=base,color=color,label=label)
    base+=layer
ax.set(xlabel='Y starboard (m)',ylabel='X forward (m)',title='Group CGs and spar references',xlim=(1,17))
bx.set(xlabel='Bay number',ylabel='Mass (kg)',title='Installed mass by bay',xticks=[1,5,10,15,20,26])
bx.legend(frameon=False,fontsize=8)
for a in [ax,bx]:
    a.spines[['top','right']].set_visible(False)
    a.set_axisbelow(True)
    a.grid(alpha=.14)
fig.savefig(here/'systems.png',dpi=115)
