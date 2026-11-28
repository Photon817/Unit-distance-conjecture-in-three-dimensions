#!/usr/bin/env python3
"""Direction-spread sphere family: integer points on x^2+y^2+z^2=R^2,
scaled to the unit sphere.  Unit distance <=> |u-v|^2 = R^2.
Measure U, D, e(v), D_high(tau), U_low."""
import json, math, os

def ll(n): return math.log(math.log(n)) if n>math.e else 1.0

def sphere(R):
    out=[]
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            z2=R*R-x*x-y*y
            if z2<0: continue
            z=math.isqrt(z2)
            if z*z==z2:
                out.append((x,y,z))
                if z: out.append((x,y,-z))
    return out

def prim(v):
    g=math.gcd(math.gcd(abs(v[0]),abs(v[1])),abs(v[2]))
    w=tuple(c//g for c in v)
    for c in w:
        if c: return tuple(-x for x in w) if c<0 else w
    return w

def run(R):
    pts=sphere(R); n=len(pts)
    e={}
    for i in range(n):
        p=pts[i]
        for j in range(i+1,n):
            q=pts[j]
            d=(p[0]-q[0],p[1]-q[1],p[2]-q[2])
            if d[0]*d[0]+d[1]*d[1]+d[2]*d[2]==R*R:
                k=prim(d); e[k]=e.get(k,0)+1
    U=sum(e.values()); D=len(e)
    tau=n**(1/3)*ll(n)
    D_high=sum(1 for v in e.values() if v>=tau)
    U_low=sum(v for v in e.values() if v<tau)
    return dict(R=R,n=n,U=U,D=D,tau=tau,D_high=D_high,U_low=U_low,
                U_over_n43ll=U/(n**(4/3)*ll(n)) if n else 0,
                Dhigh_over_n13ll=D_high/(n**(1/3)*ll(n)) if n else 0,
                maxmult=max(e.values()) if e else 0)

if __name__=="__main__":
    rows=[]
    for R in range(5,151,5):
        n=len(sphere(R))
        if n*n>60_000_000:
            print("skip R",R,"n",n); continue
        r=run(R); rows.append(r)
        if r["U"]:
            print("R=%3d n=%5d U=%6d D=%5d tau=%6.1f Dhigh=%4d U_low=%5d U/n4/3ll=%.3f Dhigh/n1/3ll=%.2f"
                  %(R,r["n"],r["U"],r["D"],r["tau"],r["D_high"],r["U_low"],r["U_over_n43ll"],r["Dhigh_over_n13ll"]))
        else:
            print("R=%3d n=%5d U=0"%(R,r["n"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"sphere_direction_evidence.json"),"w"),indent=1)
    print("wrote",os.path.join(OUT,"sphere_direction_evidence.json"))
