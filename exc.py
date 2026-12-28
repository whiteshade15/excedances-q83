#!/usr/bin/env python3
# E_{G,<}(x,1,t) for an ordered graph, reduced modulo a polynomial P(t) (default A_3 = t^2+4t+1).
# Elements: dict {power of x: tuple of coefficients of 1, t, ..., t^(deg P - 1)}.
import sys,itertools,random
from functools import lru_cache
class Ring:
    def __init__(self,P):            # P monic, list of coefficients low to high, e.g. [1,4,1]
        self.P=P; self.d=len(P)-1
        self.pw=[self.reduce([0]*i+[1]) for i in range(64)]
    def reduce(self,c):
        c=list(c)
        while len(c)>self.d:
            top=c.pop()
            if top:
                for i in range(self.d): c[len(c)-self.d+i]-=top*self.P[i]
        return tuple(c+[0]*(self.d-len(c)))
def E(n,adj,rank,R):
    # adj: list of neighbour bitmasks; rank[v] = position in the order. Returns dict x-power -> coefficient tuple.
    d=R.d
    @lru_cache(None)
    def rec(S):
        if S==0: return {0:tuple([1]+[0]*(d-1))}
        v=(S&-S).bit_length()-1; out={}
        def add(rest,asc):
            sub=rec(rest); m=R.pw[asc]
            for xp,c in sub.items():
                # multiply c by t^asc
                prod=[0]*(2*d-1)
                for i,a in enumerate(c):
                    if a:
                        for j,b in enumerate(m):
                            if b: prod[i+j]+=a*b
                r=R.reduce(prod); o=out.get(xp+1)
                out[xp+1]=r if o is None else tuple(p+q for p,q in zip(o,r))
        add(S&~(1<<v),0)                       # fixed point
        def dfs(u,used,asc,length):
            nb=adj[u]
            if length>=2 and (nb>>v)&1: add(S&~used,asc+(1 if rank[u]<rank[v] else 0))
            cand=nb&S&~used
            while cand:
                w=(cand&-cand).bit_length()-1; cand&=cand-1
                dfs(w,used|(1<<w),asc+(1 if rank[u]<rank[w] else 0),length+1)
        dfs(v,1<<v,0,1)
        return {k:c for k,c in out.items()}
    return rec((1<<n)-1)
def adjmasks(n,edges):
    adj=[0]*n
    for a,b in edges: adj[a]|=1<<b; adj[b]|=1<<a
    return adj
def independent(n,edges,R,orders):
    adj=adjmasks(n,edges); ref=None
    for o in orders:
        rank=[0]*n
        for i,v in enumerate(o): rank[v]=i
        e=E(n,adj,rank,R); e={k:c for k,c in e.items() if any(c)}
        if ref is None: ref=e
        elif e!=ref: return False
    return True
if __name__=='__main__':
    # self-tests: K_n gives Eulerian numbers; C_4 example of the paper (generic t: use P = t^9)
    R=Ring([0]*9+[1])
    n=4; K=[(a,b) for a in range(n) for b in range(a+1,n)]
    e=E(n,adjmasks(n,K),list(range(n)),R); tot=[sum(c[i] for c in e.values()) for i in range(9)]; assert tot[:4]==[1,11,11,1],tot
    C4=[(0,1),(1,2),(2,3),(3,0)]
    e1=E(4,adjmasks(4,C4),[0,1,2,3],R); e2=E(4,adjmasks(4,C4),[0,2,1,3],R)
    assert e1[1]==(0,1,0,1,0,0,0,0,0) and e2[1]==(0,0,2,0,0,0,0,0,0) and e1[2]==e2[2]==(0,0,2,0,0,0,0,0,0) and e1[3][1]==4, (e1,e2)
    print('self-tests OK')
