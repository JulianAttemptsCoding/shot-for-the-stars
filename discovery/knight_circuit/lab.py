"""Build an offline viewer from the original RLEs. No web dependencies."""
from pathlib import Path
import json
from network import ROOT
D=ROOT.parent
inputs={name:(D/'knight_collisions'/(name+'.rle')).read_text(encoding='utf8')
        for name in ('julian','six','coast','axial','and-00','and-01','and-10','and-11',
                     'nand-00','nand-01','nand-10','nand-11')}
inputs.update({p.stem:p.read_text(encoding='utf8') for p in ROOT.glob('in-*.rle')})
for name in ('fast10','fast12','minimum9','loop308','trail82'):
    inputs[name]=(D/'knight_isolation'/(name+'.rle')).read_text(encoding='utf8')
inputs['tick6']=(D/'knight_three/tick6.rle').read_text(encoding='utf8')
for name in ('copy','off','four','four-off','eight','sixteen'):
    inputs[name]=(D/'knight_fanout'/(name+'.rle')).read_text(encoding='utf8')
assert len(inputs)==40
template=(ROOT/'lab.template').read_text(encoding='utf8')
assert template.count('__RLE__')==1
(D/'Knight-Lab.html').write_text(template.replace('__RLE__',json.dumps(inputs)),encoding='utf8')
print('Built offline lab with',len(inputs),'witnesses')
