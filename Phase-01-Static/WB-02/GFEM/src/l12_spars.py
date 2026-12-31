"""L12 spar web envelopes in MPa, projected into the local web plane."""
import csv
import numpy as np
import l12_recover as r

sel=np.array([i for i,x in enumerate(r.index) if x[1] in ('Front web','Rear web')])
ids=r.eid[sel]
u,v=r.u[sel],r.v[sel]
dest=r.out/'spar_shear.csv'
def stresses(a,i):
    t=a[:,[0,3,4,3,1,5,4,5,2]].reshape(-1,3,3)
    basis=np.stack([u[i],v[i]],axis=1)
    w=basis@t@basis.transpose(0,2,1)
    shear=np.abs(w[:,0,1])
    maximum=np.hypot((w[:,0,0]-w[:,1,1])/2,shear)
    np.testing.assert_allclose(maximum,np.diff(np.linalg.eigvalsh(w),axis=1).ravel()/2,atol=1e-8)
    return np.array([maximum,shear])

def recover():
    assert len(set(r.cases))==36
    lookup=np.full(r.eid.max()+1,-1)
    lookup[ids]=np.arange(len(ids))
    best=np.full((2,2,len(ids)),-np.inf)
    case=np.zeros_like(best,int)
    ip=np.zeros_like(best[:,0],int)
    for j,c in enumerate(r.cases):
        path=r.out/c
        raw=(path/(c+'.dat')).read_bytes().split(b'stresses (')[1]
        assert b'sxx,syy,szz,sxy,sxz,syz' in raw[:120]
        a=np.asarray(raw.split(b'\n',1)[1].split(),dtype=float).reshape(-1,8)
        idx=lookup[a[:,0].astype(int)]
        a=a[idx>=0]
        idx=idx[idx>=0]
        count=np.bincount(idx)
        assert len(count)==len(ids) and count.min()>0
        mean=np.column_stack([np.bincount(idx,w)/count for w in a[:,2:].T])
        np.testing.assert_allclose(mean,np.load(path/'response.npz')['stress'][sel])
        local=stresses(a[:,2:],idx)
        for k,m in enumerate(stresses(mean,np.arange(len(ids)))):
            p=np.full(len(ids),-np.inf)
            np.maximum.at(p,idx,local[k])
            assert (p>=m-1e-6).all()
            hit=(local[k]==p[idx]) & (p[idx]>best[k,0,idx])
            ip[k,idx[hit]]=a[hit,1]
            for l,x in enumerate([p,m]):
                case[k,l,x>best[k,l]]=j
                np.maximum(best[k,l],x,out=best[k,l])
    assert ip.min()>0 and np.isfinite(best).all()
    ref={int(x['element']):x for x in r.m.read(r.out/'elements.csv')}
    np.testing.assert_allclose(best[1,1],[float(ref[e]['max_MPa']) for e in ids],atol=1e-6)
    with dest.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['element','group','bay']+[k+'_'+v for k in ['maxshear','direct'] for v in ['point_MPa','point_case','ip','mean_MPa','mean_case']])
        for i,e in enumerate(ids):
            row=[e,*r.index[sel[i]][3:5]]
            for k in range(2):
                row.extend([best[k,0,i],r.cases[case[k,0,i]],ip[k,i],best[k,1,i],r.cases[case[k,1,i]]])
            w.writerow(row)

if __name__=='__main__': recover()

def plot(metric,level):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Rectangle
    rows=r.m.read(dest)
    els=r.cf.structure(r.batch.head)[0]
    ink='#122e45'
    colors=['#dbeef9','#8ccce5','#409fc7','#20669b','#15406c','#e3b835','#ff8d24','#e00021']
    bounds=[0,25,50,75,100,125,140,150]
    key=metric+'_'+level
    title='Maximum in-plane shear' if metric=='maxshear' else 'Direct web shear magnitude'
    label='Peak at integration points' if level=='point' else 'From element-mean stress tensors'
    fig=plt.figure(figsize=(14,8))
    fig.text(.055,.923,title+'  /  Spar webs',fontsize=23,weight='bold',color=ink)
    fig.text(.055,.877,'L12    /    36-case envelope    /    '+label+'    /    Vertical scale exaggerated',fontsize=13,color=ink)
    for j,side in enumerate(['Front','Rear']):
        data=[x for x in rows if x['group'].startswith(side.upper())]
        polys=[]
        for x in data:
            kind,n=els[int(x['element'])]
            order=[0,3,1,4,2,5] if kind=='S6' else [0,4,1,5,2,6,3,7]
            polys.append(r.xyz[np.array(n)[order],1:]*[.001,-.001])
        vals=np.array([float(x[key+'_MPa']) for x in data])
        i=vals.argmax()
        row=data[i]
        col=np.array(colors)[np.searchsorted(bounds[1:],vals,side='left')]
        assert np.array_equal(col==colors[-1],vals>150)
        y=.563-.35*j
        ax=fig.add_axes([.065,y,.89,.23])
        ax.set(xlim=(1.82,16.38),ylim=(-.31,1.66))
        ax.axis('off')
        ax.add_collection(PolyCollection(polys,facecolors=col,edgecolors='#10233760',linewidths=.36))
        for b in range(1,27):
            x=np.concatenate([p[:,0] for p,d in zip(polys,data) if int(d['bay'])==b])
            ax.text((min(x)+max(x))/2,-.37,str(b),ha='center',va='top',fontsize=10,color=ink)
        ax.text(1.69,-.37,'Bay',va='top',ha='right',color=ink,fontsize=10)
        ax.scatter(*polys[i].mean(0),s=125,facecolors='none',edgecolors=ink,lw=3)
        ax.scatter(*polys[i].mean(0),s=125,facecolors='none',edgecolors='white',lw=1.4)
        fig.text(.067,y+.245,side+' spar',fontsize=17,color=ink,weight='bold')
        fig.text(.067,y+.198,f"Peak {vals[i]:.1f} MPa    /    Bay {row['bay']}    /    Element {row['element']}    /    {row[key+'_case']}",fontsize=12,color=ink)
    fig.text(.066,.107,'Shear stress (MPa)    /    Root at left, tip at right',color=ink,fontsize=12,weight='bold')
    for j,c in enumerate(colors):
        x=.066+j*.109
        fig.add_artist(Rectangle((x,.065),.108,.024,transform=fig.transFigure,color=c,lw=0))
        fig.text(x+.054,.036,f'{bounds[j]}-{bounds[j+1]}' if j<7 else '>150',ha='center',color=ink,fontsize=12)
    fig.savefig(r.out/('spar_'+key+'.png'),dpi=190)
    plt.close(fig)

if __name__=='__main__':
    for metric in ['maxshear','direct']:
        for level in ['mean','point']:
            plot(metric,level)
