#!/usr/bin/env python3
"""Same as dense_core_circle_probe, plus exact incidences per distinct circle.

For each circle key store one generating pair (p,q); the points of P on the circle
are exactly the common neighbours of p and q (|r-p|^2=|r-q|^2=N).
"""
import math, json, os

def gcd3(a,b,c): return math.gcd(math.gcd(abs(a),abs(b)),abs(c))

def key_and_pair(p,q):
    s=(p[0]+q[0],p[1]+q[1],p[2]+q[2])
    v=(p[0]-q[0],p[1]-q[1],p[2]-q[2])
    d2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2]
    g=gcd3(*v); vp=tuple(x//g for x in v)
    for x in vp:
        if x:
            if x<0: vp=tuple(-y for y in vp)
            break
    return (s,d2,vp),(p,q)

def run(B,N,D):
    pts=[(x,y,z) for x in range(B) for y in range(B) for z in range(B)]
    n=len(pts)
    idx={p:i for i,p in enumerate(pts)}
    nbr=[set() for _ in pts]
    for i,p in enumerate(pts):
        for j in range(i+1,n):
            q=pts[j]
            if (p[0]-q[0])**2+(p[1]-q[1])**2+(p[2]-q[2])**2==N:
                nbr[i].add(j); nbr[j].add(i)
    cells={}
    for p in pts:
        cells.setdefault((p[0]*D//B,p[1]*D//B,p[2]*D//B),[]).append(p)
    keypair={}; pairs=0; pair_bound=0
    for c,ps in cells.items():
        m=len(ps); pair_bound+=m*(m-1)//2
        for i in range(m):
            p=ps[i]
            for j in range(i+1,m):
                q=ps[j]
                d2=(p[0]-q[0])**2+(p[1]-q[1])**2+(p[2]-q[2])**2
                if 0<d2<N:
                    pairs+=1
                    k,_=key_and_pair(p,q)
                    if k not in keypair: keypair[k]=(p,q)
    I=0; hist={}
    for k,(p,q) in keypair.items():
        common=len(nbr[idx[p]] & nbr[idx[q]])
        I+=common; hist[common]=hist.get(common,0)+1
    dist=len(keypair)
    return dict(B=B,N=N,D=D,n=len(pts),pairs=pairs,pair_bound=pair_bound,
                distinct=dist,I=I,I_over_dist=I/dist if dist else 0,
                I_over_pair_bound=I/pair_bound if pair_bound else 0,
                hist={str(k):v for k,v in sorted(hist.items())})

if __name__=="__main__":
    rows=[]
    for B,N,D in [(8,11,3),(8,11,4),(12,19,3),(12,19,4),(16,27,4),(16,27,5),(20,43,4),(20,43,5),(20,43,6)]:
        r=run(B,N,D); rows.append(r)
        print("B=%2d D=%d n=%5d pairs=%7d dist=%7d I=%7d I/dist=%.2f I/pb=%.2f hist=%s"
              % (B,D,r["n"],r["pairs"],r["distinct"],r["I"],r["I_over_dist"],r["I_over_pair_bound"],r["hist"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"dense_core_incidence_evidence.json"),"w"),indent=1)
