"""Right-side static free bodies. SI units, X forward, Y right, Z down."""
import csv
import hashlib
import json
import math
import platform
import tomllib
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT/'config/L01.toml'
CFG = tomllib.loads(CONFIG.read_text())
M01 = ROOT.parent/'mass_model/frozen'/CFG['mass_revision']
OUT = ROOT/'runs'/CFG['revision']
HEADER = 'case_id time_s station_id frame x_m y_m z_m Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm'

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verify_archive():
    manifest = json.loads((M01/'manifest.json').read_text())
    if manifest['revision'] != CFG['mass_revision']:
        raise ValueError('Mass revision mismatch')
    for path,expected in manifest['sha256'].items():
        if digest(M01/path) != expected:
            raise ValueError(f'Frozen input changed: {path}')

def read(path):
    with (M01/path).open(newline='') as f:
        return list(csv.DictReader(f))

def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        csv.writer(f).writerows([header.split(),*rows])

def ellipse(n):
    """Integrate strip force and first moment using y = semispan sin(theta)."""
    cfg = CFG['ellipse']
    a = cfg['span_m']/2
    W = cfg['mass_kg']*cfg['g_m_s2']
    nodes,weights = np.polynomial.legendre.leggauss(4)
    edges = np.linspace(0,a,n+1)
    loads = []
    for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
        u,v = math.asin(lo/a),math.asin(hi/a)
        t = (v+u)/2 + nodes*(v-u)/2
        dL = W/math.pi*(v-u)*weights*np.cos(t)**2
        y = np.average(a*np.sin(t),weights=dL)
        loads.append((f'S{i+1:03}','lift',np.array([0,y,0]),np.array([0,0,-sum(dL),0,0,0])))
    refs = [(f'B{i:03}',np.array([0,y,0])) for i,y in enumerate(edges)]
    return loads,refs

def weight(ledger,state,engine_only=False):
    loads = []
    for r in ledger:
        if r['side']!='right' or r['state']!=state:
            continue
        if engine_only and r['component']!='engine_pylon':
            continue
        p = np.array([float(r[k+'_mm']) for k in 'xyz'])/1000
        fz = float(r['kg'])*CFG['weight']['g_m_s2']
        loads.append((r['bay'] or r['component'],r['component'],p,np.array([0,0,fz,0,0,0])))
    if not loads:
        raise ValueError(state)
    return loads

def resultant(loads,ref,include_equal=True):
    """Sum applied outboard wrenches about ref. Translate each moment once."""
    total = np.zeros(6)
    for _,_,p,w in loads:
        if p[1]>ref[1] or (include_equal and p[1]==ref[1]):
            total += w
            total[3:] += np.cross(p-ref,w[:3])
    return total

def main():
    verify_archive()
    OUT.mkdir(exist_ok=True,parents=True)
    ledger = read('mass_model/ledger.csv')
    wa = [(r['WA'],np.array([float(r[k+'_m']) for k in 'xyz']))
          for r in read('GFEM/frozen/I02/stations.csv')]
    applied,cuts,cases = [],[],{}
    def case(name,frame,loads,refs,state=None):
        cases[name] = dict(frame=frame,mass_state=state,n=1,trim=False,time_s=0,
                           speed_m_s=None,altitude_m=None,gust_sign=None,H_m=None,solver=None)
        for station,source,p,w in loads:
            applied.append([name,0,station,frame,*p,*w,source])
        for station,p in refs:
            cuts.append([name,0,station,frame,*p,*resultant(loads,p)])
    case('ELLIPSE_1G','straight',*ellipse(CFG['ellipse']['strips']))
    for state in CFG['weight']['states']:
        case('WEIGHT_'+state,'WB02',weight(ledger,state),wa,state)
    engine = weight(ledger,'dry',True)
    case('ENGINE_1G','WB02',engine,wa,'engine_only')
    ref = np.array([np.interp(engine[0][2][1],[p[1] for _,p in wa],[p[k] for _,p in wa]) for k in range(3)])
    for label,include in [('ENGINE_IN',True),('ENGINE_OUT',False)]:
        cuts.append(['ENGINE_1G',0,label,'WB02',*ref,*resultant(engine,ref,include)])
    write('applied.csv',HEADER+' source',applied)
    write('cuts.csv',HEADER,cuts)
    cfg = CFG['ellipse']
    force = cfg['mass_kg']*cfg['g_m_s2']/2
    moment = 2*force*cfg['span_m']/(3*math.pi)
    convergence = []
    for n in [2,4,8,16,32,64]:
        r = resultant(ellipse(n)[0],np.zeros(3))
        convergence.append([n,-r[2],-r[3],abs(-r[2]/force-1),abs(-r[3]/moment-1)])
    write('convergence.csv','strips lift_N bending_Nm force_rel_error moment_rel_error',convergence)
    record = dict(config=CFG,cases=cases,python=platform.python_version(),numpy=np.__version__,
                  sha256={p.name:digest(p) for p in [CONFIG,Path(__file__),M01/'manifest.json']})
    (OUT/'cases.json').write_text(json.dumps(record,indent=2))

if __name__=='__main__':
    main()
