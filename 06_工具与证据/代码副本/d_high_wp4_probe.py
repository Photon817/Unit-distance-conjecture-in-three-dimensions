#!/usr/bin/env python3
"""D_high(tau) on WP4 families + sphere lattice + WP2 box.

tau = n^(1/3) loglog n.  D_high = #{directions with e(v)>=tau};
U_low = sum of e(v) over directions with e(v)<tau.
"""
import json, math, os

def ll(n): return math.log(math.log(n)) if n>math.e else 1.0

def prim(v):
    g=math.gcd(math.gcd(abs(v[0]),abs(v[1])),abs(v[2]))
    w=tuple(c//g for c in v)
    for c in w:
        if c: return tuple(-x for x in w) if c<0 else w
    return w

def measure(pts,N,label):
    n=len(pts); e={}
    for p in pts:
        for q in pts:
            d=(p[0]-q[0],p[1]-q[1],p[2]-q[2])
            if d[0]*d[0]+d[1]*d[1]+d[2]*d[2]==N:
                k=prim(d); e[k]=e.get(k,0)+1
    # e counts ordered edges; each unordered edge twice, same direction
    E={k:v//2 for k,v in e.items()}
    U=sum(E.values()); D=len(E)
    tau=n**(1/3)*ll(n)
    D_high=sum(1 for v in E.values() if v>=tau)
    U_low=sum(v for v in E.values() if v<tau)
    return dict(label=label,n=n,U=U,D=D,tau=tau,D_high=D_high,U_low=U_low,
                U_over_n43ll=U/(n**(4/3)*ll(n)),
                Dhigh_over_n13ll=D_high/(n**(1/3)*ll(n)),
                max_mult=max(E.values()) if E else 0)

def box(B): return [(x,y,z) for x in range(B) for y in range(B) for z in range(B)]
def layered(k,m): return [(2*i,2*j,2*l) for l in range(k) for i in range(m) for j in range(m)]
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

def main():
    rows=[]
    for k in (2,3,4):
        for m in (8,12,16):
            rows.append(measure(layered(k,m),4,"planes_k%d_m%d"%(k,m)))
    for B in (10,14,18):
        for N in (2,6,26,66,101):
            rows.append(measure(box(B),N,"cubic_B%d_N%d"%(B,N)))
    for R in (10,15,20,25,30,40):
        rows.append(measure(sphere(R),R*R,"sphere_R%d"%R))
    rows.append(measure(box(20),43,"WP2box_B20_N43"))
    for r in rows:
        print("%-16s n=%6d U=%8d D=%6d tau=%6.2f D_high=%5d U_low=%8d U/n4/3ll=%.3f Dhigh/n1/3ll=%.2f"
              %(r["label"],r["n"],r["U"],r["D"],r["tau"],r["D_high"],r["U_low"],r["U_over_n43ll"],r["Dhigh_over_n13ll"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"d_high_wp4_evidence.json"),"w"),indent=1)
    print("wrote",os.path.join(OUT,"d_high_wp4_evidence.json"))

if __name__=="__main__":
    main()
