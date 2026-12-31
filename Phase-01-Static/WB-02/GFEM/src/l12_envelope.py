"""Compare complete L12 solutions by bay, member, station and element."""
import numpy as np
from collections import defaultdict, Counter
import csv,sys
import l12_recover as rec
from l12_recover import out,cases,pack,m,span,front,index,wa
from pathlib import Path

def write(file,header,rows):
    with (out/file).open('w',newline='') as stream:
        w=csv.writer(stream)
        w.writerow(header.split()); w.writerows(rows)

def project(motion):
    return np.column_stack((-motion[:,2],np.degrees(np.sum(motion[:,3:]*span,axis=1)*.001),
                             -np.degrees(np.sum(motion[:,3:]*front,axis=1)*.001),motion[:,:2]))

def compare(available,results,save=True):
    ids=np.array(available)
    stress=np.stack([r['stress'] for r in results])
    mv=np.stack([project(r['motion']) for r in results])
    samples,vm=map(np.stack,zip(*(rec.values(s) for s in stress)))
    groups=defaultdict(list)
    for i,(el,part,loc,g,b,metric) in enumerate(index):groups[part,loc,metric].append(i)
    bays=[];envelope=[]; components=defaultdict(list)
    for (part,loc,metric),ix in sorted(groups.items()):
        a=samples[:,ix]
        stats=np.percentile(a,[10,50,90],axis=1).T
        for cid,row in zip(ids,stats):
            bays.append([cid,part,loc,metric,len(ix),*row])
        lo=stats[:,1].argmin();hi=stats[:,1].argmax()
        envelope.append([part,loc,metric,len(ix),stats[lo,1],ids[lo],stats[hi,1],ids[hi],
                         stats[:,0].min(),ids[stats[:,0].argmin()],stats[:,2].max(),ids[stats[:,2].argmax()]])
        components[part].append((loc,metric,stats))
    extrema=[]
    for part,groupset in components.items():
        metric=groupset[0][1]
        a=np.stack([s for loc,met,s in groupset])
        for name,j,low in [('median_min',1,True),('median_max',1,False),('p10_min',0,True),('p90_max',2,False)]:
            if low and metric!='axial':continue
            val=a[:,:,j]
            i,k=np.unravel_index(val.argmin() if low else val.argmax(),val.shape)
            loc=groupset[i][0]
            vals=val[i].copy()
            runner=np.argsort(vals if low else -vals)[1]
            extrema.append([part,metric,name,loc,ids[k],val[i,k],ids[runner],vals[runner]])
            if name.startswith('median'):print(part,name,loc,ids[k],round(val[i,k],3),ids[runner],round(vals[runner],3))
    roots={r['case_id']:r for r in m.read(pack/'root.csv')}
    summary=[]; motions=[]; checks=[]; pins=[]
    for k,(cid,r) in enumerate(zip(ids,results)):
        row=roots[cid]
        summary.append([cid,*m.vec(row,'vertical_up_kN bending_up_kNm torsion_kNm edgewise_kNm'),*mv[k,-1],
                        vm[k].max(),rec.eid[vm[k].argmax()]])
        checks.append([cid,*r['checks']])
        for label,F in zip(rec.cf.names,r['pins']):pins.append([cid,label,*(F/1000)])
        for s,q in zip(wa,mv[k]):motions.append([cid,s['WA'],s['y_m'],*q])
    for j in [0,1]:
        a=mv[:,-1,j];print('WA27',j,ids[a.argmin()],a.min(),ids[a.argmax()],a.max())
    print('Checks',np.max(np.abs([r['checks'] for r in results]),axis=0))
    if not save:return
    assert len(available)==36 and len(set(available))==36
    write('cases.csv','case_id WA01_up_kN WA01_bending_kNm WA01_torsion_kNm WA01_edgewise_kNm WA27_up_mm WA27_twist_deg WA27_bend_deg WA27_ux_mm WA27_uy_mm max_element_mean_VM_MPa element',summary)
    write('checks.csv','case_id max_free_node_N max_pin_error_N root_dFx_N root_dFy_N root_dFz_N root_dMx_Nm root_dMy_Nm root_dMz_Nm',checks)
    write('pins.csv','case_id fitting Fx_kN Fy_kN Fz_kN',pins)
    write('motion.csv','case_id WA y_m up_mm twist_deg bend_deg ux_mm uy_mm',motions)
    write('bays.csv','case_id component location metric elements p10_MPa median_MPa p90_MPa',bays)
    write('bay_envelopes.csv','component location metric elements min_median_MPa min_case max_median_MPa max_case min_p10_MPa p10_case max_p90_MPa p90_case',envelope)
    write('governing.csv','component metric statistic location case_id MPa next_case_same_location next_MPa',extrema)
    lo=samples.argmin(0); hi=samples.argmax(0); peak=vm.argmax(0)
    write('elements.csv','element component location group bay metric min_MPa min_case max_MPa max_case max_VM_MPa VM_case',
          ([*r,samples[lo[i],i],ids[lo[i]],samples[hi[i],i],ids[hi[i]],vm[peak[i],i],ids[peak[i]]] for i,r in enumerate(index)))
    peak_rows=[]
    for part in components:
        ix=np.array([i for i,r in enumerate(index) if r[1]==part])
        metric=index[ix[0]][5]
        for label,values,op in [('min_axial',samples,np.argmin),('max_axial',samples,np.argmax),
                                ('max_abs_shear',samples,np.argmax),('max_VM',vm,np.argmax)]:
            if label!='max_VM' and not label.endswith('_'+metric):continue
            a=values[:,ix]
            i,j=np.unravel_index(op(a),a.shape)
            el,_,loc,g,_,_=index[ix[j]]
            per_case=op(a,axis=1)
            ranked=np.argsort(a[np.arange(len(ids)),per_case])
            if op==np.argmax:ranked=ranked[::-1]
            runner=next(k for k in ranked if k!=i)
            peak_rows.append([part,label,ids[i],loc,g,el,a[i,j],ids[runner],a[runner,per_case[runner]]])
    write('component_peaks.csv','component metric case_id location group element MPa next_case next_MPa',peak_rows)
    plot(ids,mv,components)

def plot(ids,mv,components):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    fig,axes=plt.subplots(3,2,figsize=(14,11))
    fig.subplots_adjust(left=.085,right=.97,bottom=.10,top=.855,hspace=.46,wspace=.21)
    ink='#173650'
    fig.text(.085,.948,'Right wing  |  L12 linear static response',fontsize=21,weight='bold',color=ink)
    fig.text(.085,.912,'36 direct solutions   /   P04 triangular fittings   /   108.4 kN per engine   /   150 m/s TAS',fontsize=11,color=ink)
    colors={'P25':'#006e7c','P10':'#876699','N10':'#c35227'}
    handles=[Line2D([0],[0],color=c,lw=2,label=l) for c,l in zip(colors.values(),['+2.5g','+1g','−1g'])]
    handles+=[Line2D([0],[0],color=ink,ls=ls,label=l) for ls,l in [('-','Elliptical'),('--','Schrenk')]]
    fig.legend(handles=handles,ncol=5,frameon=False,bbox_to_anchor=(.075,.901),loc='upper left',fontsize=10)
    for j,(ax,title) in enumerate(zip(axes.flat,['Vertical displacement (mm, up positive)','Twist about local span (degrees)','Upper skin axial stress (MPa)','Lower skin axial stress (MPa)','Front spar web |shear| (MPa)','Rear spar web |shear| (MPa)'])):
        if j<2:
            x=np.arange(1,28); lines=mv[:,:,j]
        else:
            part=['Upper skin','Lower skin','Front web','Rear web'][j-2]
            blocks=components[part]
            x=np.array([int(loc[3:])+.5 for loc,met,s in blocks])
            lines=np.array([s[:,1] for loc,met,s in blocks]).T
        ax.set_title(title,loc='left',fontsize=12,color=ink,weight='bold',pad=8)
        ax.axvspan(9,10,color='#f5ecd4')
        ax.axhline(0,color='#9ba9b3',lw=.8)
        for cid,line in zip(ids,lines):
            ax.plot(x,line,'-' if cid[3]=='E' else '--',lw=1,alpha=.6,color=colors[cid[-3:]])
        for op in ([np.argmin,np.argmax] if j<4 else [np.argmax]):
            i,k=np.unravel_index(op(lines),lines.shape)
            xx,yy=x[k],lines[i,k]
            ax.scatter(xx,yy,s=23,color=colors[ids[i][-3:]],zorder=5)
            ax.annotate(f'{ids[i][3:]}  {yy:.2f}',(xx,yy),xytext=(-4 if xx>16 else 5,7 if op==np.argmax else -14),
                        textcoords='offset points',ha='right' if xx>16 else 'left',fontsize=8.5,weight='bold',color=ink)
        ax.set_xlim(.7,27.3); ax.margins(y=.19); ax.set_xticks([1,4,7,9,12,15,18,21,24,27])
        ax.spines[:].set_visible(False); ax.tick_params(length=0,colors=ink); ax.grid(axis='y',alpha=.18)
        if j>=4:ax.set_xlabel('Wing station (WA)')
    fig.text(.085,.031,'Stress curves use bay medians of element-averaged tensors. Shading marks bay 9. AC02 is a zero-fuel boundary. Linear screening only.',color=ink,fontsize=10)
    fig.savefig(out/'response.png',dpi=150)
    plt.close(fig)

if __name__=='__main__':
    available=[cid for cid in cases if (out/cid/'response.npz').exists()]
    print('Available:',len(available))
    results=[dict(np.load(out/cid/'response.npz')) for cid in available]
    compare(available,results,save=len(available)==36)
