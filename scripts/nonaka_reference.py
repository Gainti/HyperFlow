"""Read the original plot coordinates from page 23 using Poppler."""
import hashlib
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

def extract(pdf, dest):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != '2fdcbfd9a7b6f0fbb4957be56e7721d001ad22ac47a65e459cfe9e2b910dcb7e':
        raise ValueError('Expected the 2024-07-03 tutorial PDF')
    with tempfile.TemporaryDirectory() as tmp:
        svg = Path(tmp)/'page.svg'
        subprocess.run(['pdftocairo','-svg','-f','23','-l','23',pdf,svg],check=True)
        paths = [p.get('d') for p in ET.parse(svg).iter('{http://www.w3.org/2000/svg}path')
                 if p.get('stroke') or 'stroke:rgb' in p.get('style','')]
    lines,upper,lower = [],[],[]
    for path in paths:
        xy = np.array(re.findall(r'-?\d+(?:\.\d+)?',path),float).reshape(-1,2)
        if len(xy)>25:
            lines.append(xy)
        elif 'C' in path and xy[0,1]>65:
            upper.append((xy[0]+xy[3])/2)
        elif 'Z' in path and xy[0,1]>65 and abs(np.ptp(xy[:,0])-6)<.1:
            lower.append((xy[0]+xy[2])/2)
    if (len(lines),len(upper),len(lower)) != (8,18,18):
        raise ValueError(('Unexpected PDF paths',len(lines),len(upper),len(lower)))
    # Local SVG plot frames. T ticks end at 6000 K below the top border.
    def shock(points):
        x,y = np.array(points).T
        return (x-202.82272)*90/354.014947,(371.17916-y)*.6/354.008164
    rows = []
    for name,points in zip(['Eilmer','upper','lower'],[lines[0],upper,lower]):
        rows.extend((name,a,b) for a,b in zip(*shock(points)))
    for i,(name,line) in enumerate(zip(['T','Tv','N2','O2','N','O','NO'],lines[1:])):
        x,y = line[::-1].T
        if i<2:
            x,y = (x-73.826059)*.12/261.668829,(159.515221-y)*6000/134.47888
        else:
            x,y = (x-97.830992)*.12/237.666274,10**((y-13.835977)*(-10/132.43624))
        if not np.all(np.diff(x)>0):
            raise ValueError(name)
        rows.extend((name,a,b) for a,b in zip(x,y))
    with dest.open('w') as out:
        print('curve,theta_deg_or_x_R,value',file=out)
        for name,x,y in rows:
            print(f'{name},{x:.8g},{y:.8g}',file=out)

if __name__=='__main__':
    extract(*map(Path,sys.argv[1:]))
