#!/usr/bin/env python3
"""Count sum_omega |S_omega| for a grid partition: spheres of radius sqrt(N)
centred at P that intersect a cell.  Compare with n*D^2."""
import math, json, os

def dist2_to_box(p, lo, hi):
    s=0.0
    for i in range(3):
        if p[i]<lo[i]: s+=(lo[i]-p[i])**2
        elif p[i]>hi[i]: s+=(p[i]-hi[i])**2
    return s

def run(B,N,D):
    pts=[(x,y,z) for x in range(B) for y in range(B) for z in range(B)]
    n=len(pts); total=0
    # cell boundaries: [floor(k*B/D), floor((k+1)*B/D)) ; use real interval
    for cx in range(D):
        for cy in range(D):
            for cz in range(D):
                lo=(cx*B/D,cy*B/D,cz*B/D); hi=((cx+1)*B/D,(cy+1)*B/D,(cz+1)*B/D)
                for p in pts:
                    if dist2_to_box(p,lo,hi)<=N: total+=1
    return dict(B=B,N=N,D=D,n=n,S=total,nD2=n*D*D,ratio=total/(n*D*D),
                ratio_n_c=total/(n*D*D*n**(-0.291)))

if __name__=="__main__":
    rows=[]
    for B,N in [(8,11),(12,19),(16,27),(20,43),(24,59)]:
        for D in ([3,4] if B==8 else [4,5] if B==12 else [4,5,6] if B==16 else [5,6,7] if B==20 else [6,7,8]):
            r=run(B,N,D); rows.append(r)
            print("B=%2d D=%d n=%5d S=%10d nD2=%10d S/nD2=%.4f S/(nD2 n^-0.291)=%.4f"
                  % (B,D,r["n"],r["S"],r["nD2"],r["ratio"],r["ratio_n_c"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"boundary_term_evidence.json"),"w"),indent=1)
