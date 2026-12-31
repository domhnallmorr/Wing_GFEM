"""L12 lower skin. Recover the largest eigenvalue before and after averaging."""
import csv
import numpy as np
import l12_recover as r

sel=np.array([i for i,x in enumerate(r.index) if x[1]=='Lower skin'])
eid=r.eid[sel]
bay=np.array([r.index[k][4] for k in sel])
dest=r.out/'lower_principal.csv'

def principal(s):
    return np.linalg.eigvalsh(s[:,[0,3,4,3,1,5,4,5,2]].reshape(-1,3,3))[:,-1]

def recover():
    assert len(set(r.cases))==36
    results=[]
    lookup=np.full(r.eid.max()+1,-1)
    lookup[eid]=np.arange(len(sel))
    for c in r.cases:
        path=r.out/c
        raw=(path/(c+'.dat')).read_bytes().split(b'stresses (')[1]
        assert b'sxx,syy,szz,sxy,sxz,syz' in raw[:120]
        a=np.asarray(raw.split(b'\n',1)[1].split(),dtype=float).reshape(-1,8)
        idx=lookup[a[:,0].astype(int)]
        a=a[idx>=0]
        idx=idx[idx>=0]
        count=np.bincount(idx)
        assert len(count)==len(sel) and count.min()>0
        mean=np.column_stack([np.bincount(idx,w)/count for w in a[:,2:].T])
        np.testing.assert_allclose(mean,np.load(path/'response.npz')['stress'][sel])
        local=principal(a[:,2:])
        peak=np.full(len(sel),-np.inf)
        np.maximum.at(peak,idx,local)
        ip=np.zeros(len(sel),int)
        hit=local==peak[idx]
        ip[idx[hit]]=a[hit,1]
        assert ip.min()>0 and np.all(peak>=principal(mean)-1e-6)
        results.append([principal(mean),peak,ip])
    m,p,k=np.array(results).transpose(1,0,2)
    with dest.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('element bay mean_MPa mean_case point_MPa point_case ip'.split())
        for i,e in enumerate(eid):
            j,l=m[:,i].argmax(),p[:,i].argmax()
            w.writerow([e,bay[i],m[j,i],r.cases[j],p[l,i],r.cases[l],int(k[l,i])])
    print(p.max(),np.unique(bay[p.max(0)>300],return_counts=True))

if __name__=='__main__': recover()

def plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Rectangle
    rows=r.m.read(dest)
    assert np.array_equal(eid,[int(x['element']) for x in rows])
    els=r.cf.structure(r.batch.head)[0]
    polys=[]
    for e in eid:
        kind,n=els[e]
        order=[0,3,1,4,2,5] if kind=='S6' else [0,4,1,5,2,6,3,7]
        polys.append(r.xyz[np.array(n)[order],:2][:,::-1]/1000)
    ink='#122e45'
    plt.rcParams.update({'text.color':ink,'font.size':12,'xtick.color':ink,'axes.labelcolor':ink})
    for key,label in [('point','Peak tension at any integration point'),('mean','Principal stress of the element-mean tensor')]:
        v=np.array([float(x[key+'_MPa']) for x in rows])
        i=v.argmax()
        xy=polys[i].mean(0)
        fig=plt.figure(figsize=(13,8.6))
        ax=fig.add_axes([.055,.165,.89,.69])
        ax.set(xlim=(1.68,16.55),ylim=(-8.15,.22),aspect='equal',yticks=[],xticks=np.arange(2,17,2))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
        ax.set_xlabel('Aircraft Y (m)     /     Root to tip',labelpad=7)
        colors=['#dbeef9','#8ccce5','#409fc7','#20669b','#15406c','#e3b835','#ff8d24','#e00021']
        bounds=[0,50,100,150,200,250,275,300]
        col=np.array(colors)[np.searchsorted(bounds[1:],v,side='left')]
        assert np.array_equal(col==colors[-1],v>300)
        ax.add_collection(PolyCollection(polys,facecolors=col,edgecolors=col,linewidths=.32))
        ax.add_collection(PolyCollection(polys,facecolors='none',edgecolors='#10233736',linewidths=.26))
        ax.scatter(*xy,s=145,facecolors='none',edgecolors='white',linewidth=2,zorder=4)
        ax.scatter(*xy,s=185,facecolors='none',edgecolors=ink,linewidth=1,zorder=4)
        ax.annotate('',xy,xytext=(10.8,-.98),arrowprops=dict(arrowstyle='-',color=ink,lw=1.3,shrinkB=8))
        ax.text(10.85,-.91,f'{v[i]:.1f} MPa   /   Bay {bay[i]}',fontsize=17,weight='bold')
        ax.text(10.85,-1.4,f"Element {eid[i]}   |   {rows[i][key+'_case']}",fontsize=11)
        ax.text(2,-6.7,f'{sum(v > 300):,} of {len(v):,} elements',weight='bold',fontsize=17)
        ax.text(2,-7.22,'exceed 300 MPa in tension',fontsize=13)
        fig.text(.066,.926,'Lower skin  /  Maximum principal stress',fontsize=24,weight='bold')
        fig.text(.066,.877,'L12    /    36-case envelope    /    '+label+' per element',fontsize=14)
        for j,c in enumerate(colors):
            x=.066+j*.109
            fig.add_artist(Rectangle((x,.065),.108,.024,transform=fig.transFigure,color=c,lw=0))
            fig.text(x+.054,.036,str(bounds[j])+('–'+str(bounds[j+1]) if j<7 else '+') if j<7 else '>300',ha='center')
        fig.text(.066,.103,'Tensile stress (MPa)',weight='bold')
        fig.savefig(r.out/('lower_'+key+'.png'),dpi=200)
        plt.close(fig)
        print(rows[i])

if __name__=='__main__': plot()
