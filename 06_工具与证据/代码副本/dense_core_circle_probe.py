#!/usr/bin/env python3
"""Dense-core probe: per-cell distinct circles C_{p,q}=S_p cap S_q in a cubic box.

Grid partition of [0,B)^3 into D^3 cells.  For each cell, take pairs p,q with
0<|p-q|^2<N (the scaled distance <1); count distinct circles.  A circle is keyed by
  (p+q, |p-q|^2, primitive direction of p-q)
(center=(p+q)/2, radius^2=N-|p-q|^2/4, normal=p-q).
"""
import math, json, os, sys

def gcd3(a,b,c):
    return math.gcd(math.gcd(abs(a),abs(b)),abs(c))

def circ_key(p,q):
    s=(p[0]+q[0],p[1]+q[1],p[2]+q[2])
    v=(p[0]-q[0],p[1]-q[1],p[2]-q[2])
    d2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2]
    g=gcd3(*v)
    vp=tuple(x//g for x in v)
    for x in vp:
        if x:
            if x<0: vp=tuple(-y for y in vp)
            break
    return (s,d2,vp)

def run(B,N,D):
    pts=[(x,y,z) for x in range(B) for y in range(B) for z in range(B)]
    cells={}
    for p in pts:
        c=(p[0]*D//B,p[1]*D//B,p[2]*D//B)
        cells.setdefault(c,[]).append(p)
    pair_bound=0; pairs=0
    keys=set()
    for c,ps in cells.items():
        m=len(ps); pair_bound+=m*(m-1)//2
        for i in range(m):
            p=ps[i]
            for j in range(i+1,m):
                q=ps[j]
                dx=p[0]-q[0]; dy=p[1]-q[1]; dz=p[2]-q[2]
                d2=dx*dx+dy*dy+dz*dz
                if 0<d2<N:
                    pairs+=1; keys.add(circ_key(p,q))
    n=len(pts); dist=len(keys)
    return dict(B=B,N=N,D=D,n=n,cells=len(cells),pair_bound=pair_bound,pairs=pairs,
                distinct=dist,rho=N/(B*B),
                distinct_over_pair_bound=dist/pair_bound if pair_bound else 0,
                distinct_over_pair_bound_n16=(dist/(pair_bound*n**(-1/6))) if pair_bound else 0,
                pair_bound_over_n2D3=pair_bound/(n*n/(D**3)))

if __name__=="__main__":
    rows=[]
    jobs=[(8,11,3),(8,11,4),(12,19,3),(12,19,4),(12,19,5),
          (16,27,4),(16,27,5),(16,27,6),(20,43,4),(20,43,5),(20,43,6),
          (24,59,5),(24,59,6),(24,59,7)]
    for B,N,D in jobs:
        r=run(B,N,D); rows.append(r)
        print("B=%2d N=%3d D=%d n=%5d pairs=%8d dist=%8d dist/pairs=%.3f dist/(pb*n^-1/6)=%.3f"
              % (B,N,D,r["n"],r["pairs"],r["distinct"],r["distinct_over_pair_bound"],
                 r["distinct_over_pair_bound_n16"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"dense_core_circle_evidence.json"),"w"),indent=1)
