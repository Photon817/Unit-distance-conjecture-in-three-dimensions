#!/usr/bin/env python3
"""Route B first lemma: additive energy / difference-set size vs U.

For integer configurations (unit distance sqrt(N)), compute
  |P-P| (distinct ordered differences), E = sum_v r(v)^2, U = unit edges.
Box vs random subset vs box+hub.
"""
import json, math, os, random

def ll(n): return math.log(math.log(n)) if n>math.e else 1.0

def stats(pts,N):
    n=len(pts); cnt={}
    for p in pts:
        for q in pts:
            v=(p[0]-q[0],p[1]-q[1],p[2]-q[2])
            cnt[v]=cnt.get(v,0)+1
    E=sum(c*c for c in cnt.values())
    d=len(cnt)
    U=sum(c for v,c in cnt.items() if v[0]*v[0]+v[1]*v[1]+v[2]*v[2]==N)//2
    return dict(n=n,U=U,diff=d,E=E,
                U_over_n43ll=U/(n**(4/3)*ll(n)),
                diff_over_n=d/n, E_over_n3=E/(n**3), E_over_U=(E/U if U else 0))

def box(B): return [(x,y,z) for x in range(B) for y in range(B) for z in range(B)]

def main():
    rows=[]
    # box
    for B,N in [(8,11),(10,19),(12,19)]:
        pts=box(B); r=stats(pts,N); r.update(label="box_B%d_N%d"%(B,N),N=N)
        rows.append(r); print(r["label"], r["n"], r["U"], "diff/n=%.2f E/n3=%.4f E/U=%.2f U/n4/3ll=%.3f"
              %(r["diff_over_n"],r["E_over_n3"],r["E_over_U"],r["U_over_n43ll"]))
    # random subset alpha=0.5 of B=10
    random.seed(0); pts=[p for p in box(10) if random.random()<0.5]
    r=stats(pts,19); r.update(label="box_B10_subset05",N=19)
    rows.append(r); print(r["label"], r["n"], r["U"], "diff/n=%.2f E/n3=%.4f E/U=%.2f U/n4/3ll=%.3f"
          %(r["diff_over_n"],r["E_over_n3"],r["E_over_U"],r["U_over_n43ll"]))
    # two translated boxes: global difference set is large, but each box is lattice-like
    B,N=8,11; T=1000
    pts=box(B)+[(T+x,y,z) for x,y,z in box(B)]
    r=stats(pts,N); r.update(label="two_boxes_B8",N=N)
    rows.append(r); print(r["label"], r["n"], r["U"], "diff/n=%.2f E/n3=%.4f E/U=%.2f U/n4/3ll=%.3f"
          %(r["diff_over_n"],r["E_over_n3"],r["E_over_U"],r["U_over_n43ll"]))
    # box + one hub (star at origin, box translated far)
    B,N=8,11
    reps=[]
    R=math.isqrt(N)
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            z2=N-x*x-y*y
            if z2<0: continue
            z=math.isqrt(z2)
            if z*z==z2:
                reps.append((x,y,z))
                if z: reps.append((x,y,-z))
    T=4*R+4*B+16
    pts=[(0,0,0)]+reps+[(T+x,y,z) for x,y,z in box(B)]
    r=stats(pts,N); r.update(label="box_B8_hub",N=N)
    rows.append(r); print(r["label"], r["n"], r["U"], "diff/n=%.2f E/n3=%.4f E/U=%.2f U/n4/3ll=%.3f"
          %(r["diff_over_n"],r["E_over_n3"],r["E_over_U"],r["U_over_n43ll"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"energy_doubling_evidence.json"),"w"),indent=1)
    print("wrote",os.path.join(OUT,"energy_doubling_evidence.json"))

if __name__=="__main__":
    main()
