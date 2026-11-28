#!/usr/bin/env python3
"""Direction multiplicity of unit edges: a lattice extremal has few directions,
each repeated ~n times.  A spread set would have ~U distinct directions."""
import json, math, os

def reps3(N):
    R=math.isqrt(N); out=[]
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            z2=N-x*x-y*y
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
        if c:
            return tuple(-x for x in w) if c<0 else w
    return w

def run(B,N):
    pts=[(x,y,z) for x in range(B) for y in range(B) for z in range(B)]
    dirs={}
    for p in pts:
        for v in reps3(N):
            q=(p[0]+v[0],p[1]+v[1],p[2]+v[2])
            if 0<=q[0]<B and 0<=q[1]<B and 0<=q[2]<B:
                d=prim(v); dirs[d]=dirs.get(d,0)+1
    U=sum(dirs.values())//2
    # dirs counts ordered edges per direction; each unordered edge counted twice, direction same
    nd=len(dirs)
    mult=[c//2 for c in dirs.values()]
    return dict(B=B,N=N,n=len(pts),U=U,n_directions=nd,
                U_over_dirs=U/nd if nd else 0,
                max_multiplicity=max(mult) if mult else 0,
                dirs_over_n13ll=nd/(len(pts)**(1/3)*math.log(math.log(len(pts)))),
                U_over_n43ll=U/(len(pts)**(4/3)*math.log(math.log(len(pts)))))

if __name__=="__main__":
    rows=[]
    for B,N in [(8,11),(10,19),(12,19),(16,27),(20,43)]:
        r=run(B,N); rows.append(r)
        print("B=%2d N=%2d n=%5d U=%6d #dir=%4d U/#dir=%6.1f maxmult=%4d #dir/(n^1/3ll)=%.2f"
              %(B,N,r["n"],r["U"],r["n_directions"],r["U_over_dirs"],r["max_multiplicity"],r["dirs_over_n13ll"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"direction_multiplicity_evidence.json"),"w"),indent=1)
    print("wrote",os.path.join(OUT,"direction_multiplicity_evidence.json"))
