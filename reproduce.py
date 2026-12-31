"""Verify the frozen v0.1 baseline in a fresh, separate workspace."""
import argparse, csv, hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
phase = root/'Phase-01-Static'
example = 'L12E-AC06-P25'
def read(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', nargs='?', choices=['check','example','all'], default='check')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        sys.exit('Run with assertions enabled.')
    if args.jobs < 1:
        parser.error('jobs must be positive')
    if args.mode != 'check':
        exe = Path(os.getenv('P04_CCX',''))
        if not exe.is_file():
            sys.exit('Set P04_CCX to the CalculiX 2.22 executable.')
        os.environ['P04_CCX'] = str(exe.resolve())
    if not (root/'manifest.json').exists():
        sys.exit('Missing release manifest')
    else:
        for name,h in json.loads((root/'manifest.json').read_text()).items():
            if hashlib.sha256((root/name).read_bytes()).hexdigest()!=h:
                sys.exit('Baseline file changed: '+name)
    work = Path(tempfile.mkdtemp(prefix='wing-v01-',dir=root.parent))
    print('Run directory',work,flush=True)
    for name in ['WB-02','05_Analysis']:
        shutil.copytree(phase/name,work/name)
    # Restore a historical note under its manifest name only in the working copy.
    note=work/'WB-02/mass_model/frozen/M01/mass_model/frozen/S01/README.md.txt'
    note.rename(note.with_name('README.md'))
    os.chdir(work)
    def run(script,*args):
        subprocess.run([sys.executable,'-B',script,*args],check=True)
    loads=Path('WB-02/external_loads')
    gf=Path('WB-02/GFEM/src')
    for stage in ['l08','l09','l11','l12']:
        run(loads/'src'/(stage+'.py'))
    run(loads/'tests/check_l12.py')
    for name in ['cg.csv','moments.csv']:
        p=Path('WB-02/aircraft/AM-02')/name
        assert p.read_text()==(phase/p).read_text(),p
    for p in (loads/'runs/L12').rglob('*.csv'):
        assert p.read_text()==(phase/p).read_text(),p
    sys.path.insert(0,str(gf.resolve()))
    import l12_recover as rec
    import l12_envelope as env
    expected=json.loads((root/'decks.json').read_text())
    assert len(rec.cases)==36 and set(rec.cases)==set(expected)
    for cid in rec.cases:
        deck=rec.batch.prepare(cid)
        assert hashlib.sha256(deck.encode()).hexdigest()==expected[cid],cid
        if cid==example:
            assert deck==(phase/'example.inp').read_text()
    ref=phase/'results'
    cases={r['case_id']:r for r in read(ref/'cases.csv')}
    assert set(cases)==set(expected)
    cuts=read(ref/'sections.csv')
    assert {(r['case_id'],r['WA']) for r in cuts}=={(c,f'WA{i:02}') for c in cases for i in range(1,28)}
    assert len(cuts)==972 and len(read(ref/'elements.csv'))==19585
    print('Matched L12 source tables and all 36 original deck hashes.',flush=True)
    if args.mode=='check':
        return
    selected=[example] if args.mode=='example' else []
    run(gf/'l12_batch.py',str(args.jobs),*selected)
    for step in ['recover','sections']:
        run(gf/f'l12_{step}.py',*selected)
    for cid in selected or rec.cases:
        with np.load(rec.out/cid/'response.npz') as data:
            u=env.project(data['motion'])[-1,0]
            vm=rec.values(data['stress'])[1].max()
        r=cases[cid]
        np.testing.assert_allclose([u,vm],[float(r['WA27_up_mm']),float(r['max_element_mean_VM_MPa'])],rtol=0,atol=.01)
    if not selected:
        for step in ['envelope','map','linearity','upper','lower','stringers','spars']:
            run(gf/f'l12_{step}.py')
        for table in ['bays.csv','pins.csv']:
            a,b=read(ref/table),read(rec.out/table)
            for x,y in zip(a,b,strict=True):
                for key in x:
                    if key.endswith(('_MPa','_kN')):
                        assert abs(float(x[key])-float(y[key]))<.01,(table,key,x,y)
                    else:
                        assert x[key]==y[key],(table,key)
    print('Solver comparison passed.',rec.out)

if __name__=='__main__':
    main()
