#!/usr/bin/env python3
# Checks the key formula of the note on every connected graph with at most MAXN vertices (networkx atlas, MAXN <= 7)
# and every triple (a,b,c) with ab, bc edges, ac a non-edge, lying on a common cycle:
#   with a,b,c lowest, then the distance levels L_i = {v : dist_{G-b}(c,v) = i} placed in a chosen order of the
#   levels (vertices inside a level in random order), the coefficient of x^(n-k+1) in
#   E_abc - E_bac - E_cab + E_cba  equals  (t-1)^2 * N * (t^e + t^(k-2-e)),
# where k = 2 + dist_{G-b}(a,c), N = number of shortest a-c paths in G-b, and e = 1 + number of i in 1..k-4 such
# that level i is placed below level i+1.  Two level orders are tested: increasing (e = k-3) and the balanced
# order 2,1,4,3,... (e = floor((k-2)/2)).  Exact integer polynomials in t.
import sys,random,networkx as nx
from networkx.generators.atlas import graph_atlas_g
from exc import Ring,E,adjmasks
MAXN=int(sys.argv[1]) if len(sys.argv)>1 else 6
D=2*MAXN+4; R=Ring([0]*D+[1]); random.seed(7)
def polymul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): r[i+j]+=a*b
    return r
checked=0; graphs=0
for G in graph_atlas_g():
    n=G.number_of_nodes()
    if n<4 or n>MAXN or not nx.is_connected(G): continue
    edges=list(G.edges()); adj=adjmasks(n,edges); used=False
    for b in G.nodes():
        Gb=G.copy(); Gb.remove_node(b); nb=list(G.neighbors(b))
        for a in nb:
            for c in nb:
                if a==c or G.has_edge(a,c) or not nx.has_path(Gb,a,c): continue
                dist=nx.single_source_shortest_path_length(Gb,c); k=dist[a]+2
                N=len(list(nx.all_shortest_paths(Gb,c,a)))
                for mode in ('increasing','balanced'):
                    others=[v for v in G.nodes() if v not in (a,b,c)]; random.shuffle(others)
                    def lev(v):
                        i=dist.get(v,10**6)
                        if mode=='balanced' and i<10**6: i=i+1 if i%2==1 else i-1      # levels in the order 2,1,4,3,...
                        return i
                    others.sort(key=lev)                                               # ties in random order
                    ex=k-3 if mode=='increasing' else (k-2)//2
                    tot={}
                    for w,sgn in (((a,b,c),1),((b,a,c),-1),((c,a,b),-1),((c,b,a),1)):
                        rank=[0]*n
                        for i,v in enumerate(list(w)+others): rank[v]=i
                        for xp,co in E(n,adj,rank,R).items():
                            o=tot.get(xp,[0]*D); tot[xp]=[p+sgn*q for p,q in zip(o,co)]
                    top=max(xp for xp,co in tot.items() if any(co))
                    want=[0]*(k-1); want[ex]+=N; want[k-2-ex]+=N
                    want=polymul([1,-2,1],want); want=want+[0]*(D-len(want))
                    assert top==n-k+1 and tot[top]==want,(n,edges,a,b,c,mode,top,tot[top],want)
                    checked+=1; used=True
    graphs+=used
print('graphs with a non-complete block:',graphs,' (triple, level order) pairs checked:',checked,' ALL OK')
