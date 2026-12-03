from pathlib import Path
import sys, runpy
Graph=runpy.run_path(str(Path(__file__).resolve().with_name('exact_tail.py')))['Graph']
with open(sys.argv[1],encoding='ascii') as f:
    n,k=map(int,next(f).split())
    nz=[line.split() for line in (next(f) for _ in range(k))]
    graph=Graph(n,((int(i),int(j),float.fromhex(w)) for i,j,w in (l.split() for l in f)))
print(*graph.tail([int(i) for i,_ in nz],[float.fromhex(w) for _,w in nz]),sep='\t')
