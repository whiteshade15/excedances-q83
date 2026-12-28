import sys,itertools,random,networkx as nx
from networkx.generators.atlas import graph_atlas_g
from exc import *
random.seed(1)
def blocks_complete(G):
    return all(len(B)*(len(B)-1)//2==G.subgraph(B).number_of_edges() for B in nx.biconnected_components(G))
def blocks_complete_or_oddcycle(G):
    for B in nx.biconnected_components(G):
        H=G.subgraph(B); m=H.number_of_edges(); b=len(B)
        if m==b*(b-1)//2: continue
        if m==b and b%2==1 and all(d==2 for _,d in H.degree()): continue
        return False
    return True
polys={'t+1':[1,1],'A3':[1,4,1],'A4/(t+1)':[1,10,1],'A5':[1,26,66,26,1],'generic':[0]*12+[1]}
maxn=int(sys.argv[1])
for name,P in polys.items():
    R=Ring(P); found=[]; cnt=0
    for G in graph_atlas_g():
        n=G.number_of_nodes()
        if n<3 or n>maxn or not nx.is_connected(G): continue
        cnt+=1; edges=list(G.edges())
        rnd=[random.sample(range(n),n) for _ in range(12)]
        if not independent(n,edges,R,[list(range(n))]+rnd): continue
        if independent(n,edges,R,itertools.permutations(range(n))): found.append(G)
    nb=[G for G in found if not blocks_complete(G)]
    print(name,'connected graphs',cnt,'order-independent',len(found),'of which not block graphs',len(nb),
          '| all of them have blocks complete or odd cycles:',all(blocks_complete_or_oddcycle(G) for G in nb),
          '| by n:',{n:sum(1 for G in nb if G.number_of_nodes()==n) for n in range(3,maxn+1)},flush=True)
    for G in nb[:6]:
        if name!='t+1': print('   ',G.number_of_nodes(),sorted(G.edges()))
