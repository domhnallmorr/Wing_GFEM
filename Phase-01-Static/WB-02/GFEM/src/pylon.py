"""Right wing P04 engine load transfer. Forces on wing, N and mm."""
from pathlib import Path
import csv
import numpy as np

interfaces = Path(__file__).resolve().parents[1]/'frozen/I02/interfaces.csv'
names = ('Front7', 'Front8', 'Spigot', 'RearLug')
# Positive link angle tips the local +Z axis toward +X.
def geometry(angles_deg=(0., 0.)):
    with interfaces.open(newline='') as f:
        rows = {r['reference']: r for r in csv.DictReader(f)}
    points = 1000*np.array([[float(rows[n][k+'_m']) for k in 'xyz'] for n in names])
    directions = np.eye(3)[[2,2,0,1,1,2]]
    a = np.radians(angles_deg)
    directions[:2,0], directions[:2,2] = np.sin(a), np.cos(a)
    return points, directions


def resolve(erp, load, angles_deg=(0., 0.)):
    points, axes = geometry(angles_deg)
    owner = [0,1,2,2,3,3]
    arms = points[owner]-erp
    # Scale moment equations by a characteristic length for conditioning.
    scale = np.linalg.norm(arms, axis=1).max()
    matrix = np.vstack((axes.T, np.cross(arms/scale, axes).T))
    if np.linalg.matrix_rank(matrix) != 6 or np.linalg.cond(matrix) > 1e6:
        raise ValueError('Degenerate pylon reaction geometry')
    magnitudes = np.linalg.solve(matrix, load/np.array([1,1,1,scale,scale,scale]))
    forces = np.zeros((4,3))
    np.add.at(forces, owner, axes*magnitudes[:,None])
    return points, forces


def patches(deck, xyz):
    # Local shell supports only. Keep the two front fittings on separate ribs.
    hosts = {'RIB7':set(), 'RIB8':set(), 'FRONT7':set(), 'LOWER_SKIN':set()}
    active = None
    for line in deck.splitlines():
        if line.startswith('*'):
            active = hosts.get(line.split('=')[-1]) if line.startswith('*ELEMENT,TYPE=S') else None
        elif active is not None:
            active.update(map(int,line.split(',')[1:]))
    points, _ = geometry()
    r7,r8,front,skin = hosts.values()
    result = []
    for p, pool, radius in zip(points, (r7,r8,front|skin,r7|r8|skin), (170,170,205,245)):
        ids = np.array(sorted(pool),dtype=int)
        ids = ids[np.linalg.norm(xyz[ids]-p,axis=1) <= radius]
        if len(ids)<3:
            raise ValueError(f'Insufficient shell nodes near {p}')
        result.append(ids)
    return result


def transfer(erp, load, xyz, supports, distribute, angles_deg=(0.,0.)):
    points, forces = resolve(erp, load, angles_deg)
    for name,p,f,ids in zip(names,points,forces,supports,strict=True):
        field, residual = distribute(xyz[ids]-p, f, np.zeros(3))
        if np.max(abs(residual[:3]))>1e-6 or np.max(abs(residual[3:]))>1e-3:
            raise ValueError(f'Unbalanced fitting {name}')
        yield name,p,f,ids,field
