"""Build AM-02 first moments in the WB-02 frame. SI units."""
import csv
import hashlib
import json
from pathlib import Path
import tomllib
import numpy as np

here = Path(__file__).resolve().parent
wb = here.parent
frozen = here/'frozen'
am = frozen/'AM-01'
out = here/'AM-02'


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def write(path, fields, rows):
    with path.open('w', newline='') as f:
        csv.writer(f).writerows([fields.split(), *rows])


def verify():
    # Publication checks the two AM-01 dependencies used in the mass calculation.
    # The release manifest also covers AC-01 and AG-01 inputs.
    original = json.loads((am/'manifest.json').read_text())
    for name in ('aircraft/frozen/AM-01/components.csv','mass_model/frozen/M01/manifest.json'):
        if hashlib.sha256((wb/name).read_bytes()).hexdigest() != original[name]:
            raise ValueError(f'AM-01 dependency changed: {name}')


def main():
    verify()
    ac = tomllib.loads((frozen/'AC-01/aircraft.toml').read_text())
    ag = tomllib.loads((frozen/'AG-01/geometry.toml').read_text())
    nose = ag['body']['nose_x_m']
    tail = ag['horizontal_tail']['quarter_mac_sta_m']
    states = read(wb/'mass_model/frozen/M01/mass_model/states.csv')
    dry, full = [r for r in states if r['scope']=='pair' and r['state'] in ('dry','high')]

    def moment(row):
        return float(row['kg'])*np.array([1, *[float(row[k+'_mm'])/1000 for k in 'xyz']])

    fuel = moment(full)-moment(dry)
    fuel /= fuel[0]
    empty = [moment(dry)]
    components = read(am/'components.csv')
    for r in components:
        assert abs(float(r['sta_m'])+float(r['x_m'])-nose)<1e-8
        empty.append(float(r['mass_kg'])*np.array([1,*[float(r[k+'_m']) for k in 'xyz']]))
    base = sum(empty)
    assert len(components)==15 and abs(base[0]-ac['mass_kg']['operating_empty'])<1e-6
    np.testing.assert_allclose(base[1:]/base[0], [-2.652230,0,-.721232],atol=1e-6)
    print('AM-01 static mass and first moments verified.')
    groups = read(out/'groups.csv')
    shares = [float(r['payload_share']) for r in groups]
    assert len(groups)==6 and min(shares)>=0 and abs(sum(shares)-1)<1e-9
    assert groups[-1]['group']=='centre_tank' and shares[-1]==0
    table, ledger = [], []
    for case in read(frozen/'AC-01/cases.csv'):
        key = case['case_id']
        parts = {'AM-01':base}
        for r,share in zip(groups,shares):
            m = float(case['centre_fuel_kg']) if r['group']=='centre_tank' else share*float(case['payload_kg'])
            parts[r['group']] = m*np.array([1,nose-float(r['sta_m']),0,float(r['z_m'])])
        parts['wing_fuel'] = fuel*float(case['wing_pair_fuel_kg'])
        ledger.extend([key,name,*v] for name,v in parts.items())
        mass,mx,my,mz = sum(parts.values())
        assert abs(mass-float(case['gross_kg']))<1e-6 and abs(my)<1e-7
        x = mx/mass
        sta = nose-x
        pct = 100*(-1.598612185-x)/4.323270438
        bounds = ac['cg']['study_percent_mac']
        table.append([key,round(mass),sta,x,0,mz/mass,pct,tail-sta,min(bounds)<=pct<=max(bounds)])
    write(out/'moments.csv','case_id group mass_kg mx_kg_m my_kg_m mz_kg_m',ledger)
    write(out/'cg.csv','case_id gross_kg sta_m x_m y_m z_m percent_mac tail_arm_m in_study_range',table)


if __name__ == '__main__':
    main()
