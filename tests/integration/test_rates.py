import xml.etree.ElementTree as ET
import re
import math
import os
import subprocess
from pathlib import Path
import pytest
from hyperflow.runtime.runner import binary

def side(s):
    tokens=re.findall(r'(\d*)(e-|N2\+?|O2\+?|NO\+?|N\+?|O\+?|M)(?:\+|$)',s)
    assert '+'.join(num+species for num,species in tokens)==s
    return [sp for num,sp in tokens for _ in range(int(num or 1))]

def elements(parts):
    return [sum(sp.rstrip('+').replace('N2','NN').replace('O2','OO').count(el)
                for sp in parts) for el in ['N','O']]+[sum(int(sp.endswith('+'))-int(sp=='e-') for sp in parts)]

@pytest.mark.skipif(not (binary.parent/'rates').exists(),reason='build with AIR_PROBE')
def test_rates():
    rates=subprocess.check_output([binary.parent/'rates'],text=True)
    rows=0
    for n in (5,11):
        mech=ET.parse(Path(os.environ['MPP_DATA_DIRECTORY'])/f'mechanisms/air{n}_Park.xml')
        assert mech.find('arrhenius_units').get('A')=='mol,cm,s,K'
        for ns,temp,idx,k in map(str.split,rates.splitlines()):
            if int(ns)!=n:
                continue
            reaction=mech.findall('reaction')[int(idx)]
            left,right=map(side,reaction.get('formula').split('='))
            assert elements(left)==elements(right)
            data=reaction.find('arrhenius')
            A,b,E=[float(data.get(key)) for key in ('A','n','T')]
            T=float(temp)
            ref=A*1e-6**(len(left)-1)*T**b*math.exp(-E/T)
            assert math.isclose(ref,float(k),rel_tol=1e-10),(n,idx,ref,k)
            rows+=1
    assert rows==81
