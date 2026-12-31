"""Upper and lower L12 stringer envelopes, signed MPa."""
import csv
import numpy as np
import l12_recover as r

sel=np.array([i for i,x in enumerate(r.index) if x[1] in ('Upper stringers','Lower stringers')])
ids=r.eid[sel]
sign=np.array([-1 if r.index[i][1]=='Upper stringers' else 1 for i in sel])
axis=r.u[sel]
dest=r.out/'stringer_stresses.csv'
def stresses(a,i):
    t=a[:,[0,3,4,3,1,5,4,5,2]].reshape(-1,3,3)
    v=axis[i]
    p=np.linalg.eigvalsh(t*sign[i,None,None])[:,-1]
    return np.array([p,sign[i]*np.einsum('ij,ijk,ik->i',v,t,v)])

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
    np.testing.assert_allclose(best[1,1]*sign,[float(ref[e]['min_MPa' if s<0 else 'max_MPa']) for e,s in zip(ids,sign)],atol=1e-6)
    with dest.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['element','group','bay']+[k+'_'+v for k in ['principal','axial'] for v in ['point_MPa','point_case','ip','mean_MPa','mean_case']])
        for i,e in enumerate(ids):
            row=[e,*r.index[sel[i]][3:5]]
            for k in range(2):
                row.extend([best[k,0,i]*sign[i],r.cases[case[k,0,i]],ip[k,i],best[k,1,i]*sign[i],r.cases[case[k,1,i]]])
            w.writerow(row)
if __name__=='__main__': recover()

def plot(side,metric,level):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        from matplotlib.patches import Rectangle
        s=-1 if side=='upper' else 1
        mode='compression' if s<0 else 'tension'
        title=('Minimum ' if s<0 else 'Maximum ')+metric+' stress'
        key=metric+'_'+level
        label='Peak at integration points' if level=='point' else 'From element-mean tensors'
        els=r.cf.structure(r.batch.head)[0]
        worst={}
        for row in r.m.read(dest):
            if not row['group'].startswith(side.upper()+'_'): continue
            kind,n=els[int(row['element'])]
            assert kind=='B32R'
            k=tuple(n)
            if k not in worst or s*float(row[key+'_MPa'])>s*float(worst[k][key+'_MPa']):
                worst[k]=row
        rows=list(worst.values())
        lines=r.xyz[np.array(list(worst)),:2][:,:,::-1]/1000
        v=np.array([float(x[key+'_MPa']) for x in rows])
        bays=np.array([int(x['bay']) for x in rows])
        i=(s*v).argmax()
        xy=lines[i,1]
        ink='#122e45'
        plt.rcParams.update({'text.color':ink,'font.size':12,'xtick.color':ink,'axes.labelcolor':ink})
        fig=plt.figure(figsize=(13,8.6))
        ax=fig.add_axes([.055,.165,.89,.69])
        ax.set(xlim=(1.68,16.55),ylim=(-8.15,.22),aspect='equal',yticks=[],xticks=np.arange(2,17,2))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
        ax.set_xlabel('Aircraft Y (m)     /     Root to tip',labelpad=7)
        colors=['#dbeef9','#8ccce5','#409fc7','#20669b','#15406c','#e3b835','#ff8d24','#e00021']
        bounds=[0,50,100,150,200,250,275,300]
        col=np.array(colors)[np.searchsorted(bounds[1:],s*v,side='left')]
        assert np.array_equal(col==colors[-1],s*v>300)
        ax.add_collection(LineCollection(lines,colors='#b8c7d2',linewidths=3.9))
        ax.add_collection(LineCollection(lines,colors=col,linewidths=3.25))
        ax.scatter(*xy,s=145,facecolors='none',edgecolors='white',linewidth=2,zorder=4)
        ax.scatter(*xy,s=185,facecolors='none',edgecolors=ink,linewidth=1,zorder=4)
        ax.annotate('',xy,xytext=(10.8,-.98),arrowprops=dict(arrowstyle='-',color=ink,lw=1.3,shrinkB=8))
        ax.text(10.85,-.91,f'{v[i]:.1f} MPa   /   Bay {bays[i]}',fontsize=17,weight='bold')
        ax.text(10.85,-1.4,f"{rows[i]['group'].split('_')[1]}   |   E{rows[i]['element']}   |   {rows[i][key+'_case']}",fontsize=11)
        ax.text(2,-6.7,f'{sum(s*v > 300):,} of {len(v):,} segments',weight='bold',fontsize=17)
        ax.text(2,-7.22,'exceed 300 MPa in '+mode,fontsize=13)
        fig.text(.066,.926,side.title()+' stringers  /  '+title,fontsize=24,weight='bold')
        fig.text(.066,.877,'L12    /    36-case envelope    /    '+label+ '   /   Worst section part per segment',fontsize=14)
        for j,c in enumerate(colors):
            x=.066+j*.109
            fig.add_artist(Rectangle((x,.065),.108,.024,transform=fig.transFigure,color=c,lw=0))
            fig.text(x+.054,.036,str(bounds[j])+('–'+str(bounds[j+1]) if j<7 else '+') if j<7 else '>300',ha='center')
        fig.text(.066,.103,mode.title()+' magnitude (MPa)',weight='bold')
        fig.savefig(r.out/(side+'_stringers_'+key+'.png'),dpi=200)
        plt.close(fig)
        print(side,key,v[i],rows[i]['group'],bays[i],rows[i][key+'_case'],sum(s*v>300),np.unique(bays[s*v>300],return_counts=True))


if __name__=='__main__':
    for side in ['upper','lower']:
        for metric in ['principal','axial']:
            for level in ['point','mean']:
                plot(side,metric,level)
