"""P25 sensitivity. Scale the five added physical shell thicknesses only."""
from build_fittings import out,thickness
import re,sys,subprocess,os
from pathlib import Path
def variant(factor):
    deck=(out/'P25/P25.inp').read_text()
    for name,t in thickness.items():
        pattern=r'(^\*Shell section, Elset='+name+r',.*\n)([\d.]+)'
        assert float(re.search(pattern,deck,re.M)[2])==t
        deck,n=re.subn(pattern,lambda m:m[1]+str(t*factor),deck,flags=re.M)
        assert n==1
    return deck
if __name__=='__main__':
    exe=Path(sys.argv[1]).resolve()
    for label,scale in [('Half',.5),('Double-serial',2.),('P25-serial',1.)]:
        folder=out/label
        folder.mkdir(exist_ok=True)
        if scale==1.:
            (folder/'P25.inp').write_bytes((out/'P25/P25.inp').read_bytes())
        else:
            (folder/'P25.inp').write_text(variant(scale))
        with (folder/'solver.log').open('w') as log:
            subprocess.run([str(exe),'-i','P25'],cwd=folder,env=dict(os.environ,OMP_NUM_THREADS='1'),
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        assert 'Job finished' in (folder/'solver.log').read_text()
