from pathlib import Path


def channel(path,n,m=1,length=1,height=1):
    def node(i,j):
        return j*(n+1)+i+1
    def cell(i,j):
        return j*n+i+1 if 0<=i<n and 0<=j<m else 0
    count=(n+1)*(m+1)
    zones={k:[] for k in ['interior','bottom','top','left','right']}
    for j in range(m):
        for i in range(n):
            a,b,c,d=node(i,j),node(i+1,j),node(i+1,j+1),node(i,j+1)
            k=cell(i,j)
            if not i:
                zones['left'].append((a,d,k,0))
            if not j:
                zones['bottom'].append((b,a,k,0))
            zones['right' if i==n-1 else 'interior'].append((c,b,k,cell(i+1,j)))
            zones['top' if j==m-1 else 'interior'].append((d,c,k,cell(i,j+1)))
    with Path(path).open('w') as out:
        print(f'(2 2)\n(10 (1 1 {count:x} 1 2)(',file=out)
        for j in range(m+1):
            for i in range(n+1):
                print(length*i/n,height*j/m,file=out)
        print(f'))\n(12 (1 1 {n*m:x} 1 3))',file=out)
        start=1
        for z,(name,edges) in enumerate(zones.items(),2):
            if not edges:
                continue
            print(f'(13 ({z} {start:x} {start+len(edges)-1:x} {2 if z==2 else 3} 2)(',file=out)
            for row in edges:
                print(*(f'{v:x}' for v in row),file=out)
            print(f'))\n(45 ({z} {"interior" if z==2 else "wall"} {name})())',file=out)
            start+=len(edges)
