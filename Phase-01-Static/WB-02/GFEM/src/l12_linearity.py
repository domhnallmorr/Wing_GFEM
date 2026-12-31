"""Check 36 direct results against independent linear combinations of a basis of solves."""
import numpy as np
from scipy.linalg import qr
from l12_envelope import rec,cases,pack,out,m,write,compare

def main():
    # Use common nodal DOFs because Schrenk and elliptical centroids differ.
    loads=[]
    for cid in cases:
        inp=out/cid/(cid+'.inp')
        deck=inp.read_text() if (out/cid/'run.json').exists() else rec.batch.prepare(cid)
        a=np.zeros((31626,3))
        rows=np.fromstring(deck.split('*CLOAD,OP=NEW\n')[1].split('*')[0].replace(',',' '),sep=' ').reshape(-1,3)
        np.add.at(a,(rows[:,0].astype(int),rows[:,1].astype(int)-1),rows[:,2])
        loads.append(a.ravel())
    A=np.stack(loads)
    A=A[:,np.any(A!=0,axis=0)]
    rank=np.linalg.matrix_rank(A)
    ready=np.array([i for i,c in enumerate(cases) if (out/c/'response.npz').exists()])
    ix=ready[qr(A[ready].T,pivoting=True,mode='economic')[2][:rank]]
    print('Independent load cases:',np.array(cases)[ix])
    W=np.linalg.lstsq(A[ix].T,A.T,rcond=None)[0].T
    error=np.abs(W@A[ix]-A).max(1)
    assert error.max()<1e-6
    basis=[dict(np.load(out/cases[i]/'response.npz')) for i in ix]
    pred={k:np.tensordot(W,np.stack([b[k] for b in basis]),axes=1) for k in ('motion','stress','pins')}
    if not all((out/c/'response.npz').exists() for c in cases):
        print('Provisional linear predictions only')
        compare(cases,[{**{k:a[i] for k,a in pred.items()},'checks':np.zeros(8)} for i in range(len(cases))],False)
        return
    results=[]
    for i,c in enumerate(cases):
        with np.load(out/c/'response.npz') as direct:
            dm=np.abs(direct['motion']-pred['motion'][i])
            ds=np.abs(direct['stress']-pred['stress'][i]).max()
            df=np.abs(direct['pins']-pred['pins'][i]).max()
            results.append([c,error[i],dm[:,:3].max(),dm[:,3:].max(),ds,df])
    write('linearity.csv','case_id load_max_error_N_or_Nm displacement_mm rotation_mrad stress_MPa fitting_N',results)
    peak=np.array([r[1:] for r in results]).max(0)
    print('Maximum discrepancies',peak)
    assert np.all(peak<[1e-6,.01,.05,.01,2.])
if __name__=='__main__':main()
