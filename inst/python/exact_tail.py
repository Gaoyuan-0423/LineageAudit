"""Fixed-graph upper ranks for one/two exceptional values. Exact integers, no p-dependent selection."""
from fractions import Fraction as F
from collections import Counter
from math import lcm,isfinite
from bisect import bisect_left
def ints(v):
 f=[F(x) for x in v]
 den=1
 for i in f:den=lcm(den,i.denominator)
 return [a.numerator*(den//a.denominator) for a in f]
class Graph:
 def __init__(self,n,edges):
  if type(n)!=int or n<2: raise ValueError('at least two nodes')
  e=list(edges);weights=ints([w for i,j,w in e]);deg=[0]*n;diag=[0]*n;sym=Counter()
  for (i,j,_),w in zip(e,weights):
   if not 0<=i<n or not 0<=j<n or w<0:raise ValueError('invalid index/weight')
   if not w:continue
   deg[i]+=w;deg[j]+=w
   if i==j:diag[i]+=w
   else:sym[min(i,j),max(i,j)]+=w
  if not sum(weights):raise ValueError('zero total weight')
  self.n=n;self.s0=sum(weights);self.deg=deg;self.diag=diag;self.sym=sym
  self.types=[(diag[i],deg[i]) for i in range(n)];self.nt=Counter(self.types)
  self.edge_types=Counter((self.types[i],self.types[j],w) for (i,j),w in sym.items())
  self.one=[n*n*diag[i]-n*deg[i] for i in range(n)];self.one_sorted=sorted(self.one)
 def tail(self,idx,values):
  n=self.n;pos=tuple(idx);v=ints(values)
  if len(pos)!=len(v) or len(set(pos))!=len(pos) or any(type(i)!=int or i<0 or i>=n for i in pos) or any(x==0 for x in v):raise ValueError('invalid sparse vector')
  if not pos:return (1,1,'constant_unassessable')
  if len(pos)==1:
   z=self.one[pos[0]];return (n-bisect_left(self.one_sorted,z),n,'degenerate' if self.one_sorted[0]==self.one_sorted[-1] else 'exact_one')
  if len(pos)!=2:raise ValueError('use fixed-budget randomization for support >2')
  i,j=pos;a,b=v;t=a+b
  if n==2 and a==b:return (1,1,'constant_unassessable')
  A={u:n*n*a*a*u[0]-n*t*a*u[1] for u in self.nt};B={u:n*n*b*b*u[0]-n*t*b*u[1] for u in self.nt}
  c=n*n*a*b;th=A[self.types[i]]+B[self.types[j]]+c*self.sym.get((min(i,j),max(i,j)),0)
  bb=sorted((B[u],k) for u,k in self.nt.items());keys=[v for v,k in bb];pref=[0]
  for _,k in bb:pref.append(pref[-1]+k)
  tot=sum(k*(n-pref[bisect_left(keys,th-A[u])]-int(A[u]+B[u]>=th)) for u,k in self.nt.items())
  for (u,v,w),cnt in self.edge_types.items():
   for h in (A[u]+B[v],A[v]+B[u]):tot+=cnt*(int(h+c*w>=th)-int(h>=th))
  # Tied all positions iff graph-wide score variance is zero, independent of observed position.
  S=sum(k*val for u,k in self.nt.items() for val in [(n-1)*(A[u]+B[u])]);Sa=sum(A[u]*k for u,k in self.nt.items());Sb=sum(B[u]*k for u,k in self.nt.items())
  S2=(n-1)*sum(k*(A[u]**2+B[u]**2) for u,k in self.nt.items())+2*(Sa*Sb-sum(k*A[u]*B[u] for u,k in self.nt.items()))
  for (u,v,w),k in self.edge_types.items():
   dc=c*w;S+=2*k*dc;S2+=k*(2*dc*(A[u]+B[v]+A[v]+B[u])+2*dc**2)
  D=n*(n-1)
  return (tot,D,'degenerate' if D*S2==S*S else 'exact_two')
