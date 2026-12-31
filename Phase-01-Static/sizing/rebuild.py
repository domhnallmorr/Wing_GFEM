"""Rebuild all resized L12 inputs without a solver."""
import csv, re, sys, tempfile
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'WB-02/GFEM/src'))
import l12_batch as b

mass={int(x['element']):x for x in b.m.read(b.m.mesh/'P04/mass/elements.csv') if 9<=int(x['bay'])<=11}
members={int(x['element']):x for x in b.m.read(b.m.mesh/'P04/members.csv')}
skin={i for i,x in mass.items() if x['component']=='Lower skin'}
beams={i for i,x in mass.items() if x['component'] in ('Lower stringers','Spar caps') and not x['group'] in ('CAP_01','CAP_02')}
def build(out):
    text=b.template.read_text()
    match=re.search(r'(?m)^\*Elset, Elset=P01_Z3_LOWER\n([^*]+)',text)
    zone=set(map(int,re.findall(r'\d+',match[1])))
    assert skin<zone
    def group(name,ids):
        a=sorted(ids)
        return '*Elset, Elset='+name+'\n'+''.join(', '.join(map(str,a[i:i+16]))+'\n' for i in range(0,len(a),16))
    text=text[:match.start()]+group('P01_Z3_LOWER',zone-skin)+group('SIZED_LOWER',skin)+text[match.end():]
    tag='*Shell section, Elset=P01_Z3_LOWER'
    text=text.replace(tag,'*Shell section, Elset=SIZED_LOWER, Material=AL_GENERIC, Offset=0\n7.5\n'+tag)
    changes={}
    for name,block in re.findall(r'\*ELEMENT,TYPE=B32R,ELSET=(\w+)\n([^*]+)',text):
        ids={int(line.split(',')[0]) for line in block.strip().splitlines()}
        if not ids&beams:continue
        assert ids<=beams,(name,ids)
        part=members[min(ids)]['part']
        assert all(members[i]['part']==part and float(members[i]['down_mm'])<0 for i in ids)
        changes[name]=(ids,part)
    seen=set()
    def change(m):
        name=m[2]
        if name not in changes:return m[0]
        ids,part=changes[name]
        seen.update(ids)
        d,w,c={'FOOT':(3.5,40,5.5),'WEB':(70,3.5,42.25),'SPAR':(10,60,8.75)}[part]
        assert list(map(float,m[3].split(',')))=={'FOOT':[3,40],'WEB':[60,3],'SPAR':[10,60]}[part]
        return m[1]+f'{c/d:.10g},OFFSET2=0\n{d},{w}'
    text=re.sub(r'(\*BEAM SECTION,ELSET=(\w+),MATERIAL=AL_GENERIC,SECTION=RECT,OFFSET1=)[^\n]+\n([^\n]+)',change,text)
    assert seen==beams and len(beams)>100
    rows=[]
    for e in sorted(skin|beams):
        x=mass[e]
        if e in skin:
            part='skin'
            old,new=6.5,7.5
            delta=float(x['nominal_kg'])/6.5
        else:
            m=members[e]
            part=m['part']
            old=float(m['depth_mm'])*float(m['width_mm'])
            new={'FOOT':140,'WEB':245,'SPAR':600}[part]
            delta=float(m['length_mm'])*(new-old)*2.7e-6
        rows.append([e,x['bay'],x['group'],part,old,new,delta])
    with (out/'changes.csv').open('w',newline='') as f:
        csv.writer(f).writerows([['element','bay','group','part','old_mm_or_mm2','new_mm_or_mm2','delta_kg'],*rows])
    print('Nominal mass increase kg',sum(row[-1] for row in rows))

    b.head=text.split('*Step\n')[0]+'*ELSET,ELSET=CHECKALL'+b.head.split('*ELSET,ELSET=CHECKALL')[1]
    assert (out/'changes.csv').read_text()==(here/'changes.csv').read_text()
    loads={}
    for c in b.cases:
        deck=b.prepare(c)
        (out/(c+'.inp')).write_text(deck)
        if c=='L12E-AC06-P25':
            assert deck==(here/(c+'.inp')).read_text()
        lines=deck.split('*CLOAD,OP=NEW\n')[1].split('*')[0]
        i,j,v=np.asarray(lines.replace(',',' ').split(),float).reshape(-1,3).T
        a=np.zeros((31626,3))
        np.add.at(a,(i.astype(int),j.astype(int)-1),v)
        loads[c]=a.ravel()
    with (here/'weights.csv').open() as f:
        header,*rows=csv.reader(f)
    assert len(rows)==len(loads)==36 and {r[0] for r in rows}==set(loads)
    basis=np.stack([loads[c] for c in header[1:]])
    actual=np.stack([loads[r[0]] for r in rows])
    err=abs(np.array([r[1:] for r in rows],float)@basis-actual).max()
    assert err<1e-6
    print('Matched the revised example and 36 load vectors. Maximum residual',err)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    directory=Path(tempfile.mkdtemp(prefix='wing-sized-',dir=here.parents[2]))
    print('Revised decks',directory)
    build(directory)
