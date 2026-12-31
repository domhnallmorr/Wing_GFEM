"""Independent M01 static-load handoff check using exported CSVs only."""
from pathlib import Path
import csv
import numpy as np

root = Path(__file__).resolve().parent
def read(name):
    with (root/name).open(newline='') as f:
        return list(csv.DictReader(f))

def xyz(r):
    return np.array([float(r[k+'_mm']) for k in 'xyz']) / 1000

def moments(rows):
    # Compare inertia about a common origin, independent of the model's CG sum.
    result = np.zeros(13)
    for r in rows:
        m = float(r['kg'])
        p = xyz(r)
        xx,yy,zz,xy,xz,yz = [float(r['I'+k+'_kgm2']) for k in 'xx yy zz xy xz yz'.split()]
        I = np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
        assert m >= 0 and np.linalg.eigvalsh(I).min() >= -1e-7
        I += m*((p@p)*np.eye(3)-np.outer(p,p))
        result += np.r_[m,m*p,I.ravel()]
    return result

def check(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-7)

ledger = read('ledger.csv')
states = {(r['state'],r['scope']):r for r in read('states.csv')}
bays = read('right_bays.csv')
tanks = {r['bay']:float(r['capacity_kg']) for r in read('tank_bays.csv')}
wa = read('../GFEM/frozen/I02/stations.csv')
ys = np.array([float(r['y_m']) for r in wa])
origin = np.array([float(wa[0][k+'_m']) for k in 'xyz'])
mirror = np.diag([1,-1,1])
dry = {}
for state,fill in [('dry',0),('low',.1),('mid',.5),('high',1)]:
    rows = [r for r in ledger if r['state']==state]
    right = [r for r in rows if r['side']=='right']
    left = [r for r in rows if r['side']=='left']
    for side,items in [('right',right),('left',left),('pair',rows)]:
        s = states[state,side]
        check(moments(items),moments([s]))
        check(float(s['fill_fraction']),fill)
        check(float(s['fuel_kg']),fill*sum(tanks.values())*(2 if side=='pair' else 1))
    for r,l in zip(right,left,strict=True):
        key = r['component'],r['bay']
        assert key == (l['component'],l['bay'])
        a,b = moments([r]),moments([l])
        check(b,np.r_[a[0],mirror@a[1:4],(mirror@a[4:].reshape(3,3)@mirror).ravel()])
        if key[0]=='fuel':
            check(a[0],fill*tanks[key[1]])
        elif state=='dry':
            assert key not in dry
            dry[key]=a
        else:
            check(a,dry[key])
    points = [r for r in right if not r['bay']]
    assert sorted(r['component'] for r in points)==['engine_pylon','main_gear']
    distributed = [r for r in bays if r['state']==state]
    assert len(distributed)==27
    for r in distributed:
        check(moments([r]),moments([v for v in right if v['bay']==r['bay']]))
    check(moments(distributed+points),moments(right))
    check(moments(right)[0],1622.04535702+3000+1200+1250+300+fill*sum(tanks.values()))
    if state=='dry':
        for r in right:
            if r['bay'].isdigit():
                i=int(r['bay'])
                y=xyz(r)[1]
                if not ys[i-1]<=y<=ys[i]:
                    print('WA interval exception',r['component'],i,round(1000*(y-np.clip(y,ys[i-1],ys[i])),2),'mm')
    # Downward 1g applied weight, no support reaction or aerodynamic force.
    w=sum(float(r['kg'])*9.80665/1000 for r in right)
    torque=sum(np.cross(xyz(r)-origin,[0,0,float(r['kg'])*9.80665/1000]) for r in right)
    s=states[state,'right']
    check(torque,np.cross(xyz(s)-origin,[0,0,w]))
    print(f'{state}: Fz {w:.4f} kN, WA01 Mx {torque[0]:.4f}, My {torque[1]:.4f} kN m')
