#!/usr/bin/env python3
"""Route B: perturbation / deletion experiments on a near-extremal WP2-like box.

- random subset curve: U(alpha n)/U(n) vs alpha; compare alpha^2 (edge survival)
  and alpha^(4/3) (convexity/optimal-subset scaling).
- cluster law: partition into K spatial blocks; rotate/translate each block
  (intra-block distances preserved, cross-block edges generically destroyed);
  U_K = sum U(block) and compare K^(-1/3).
"""
import json, math, os, random
from itertools import product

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

def half_reps(N):
    out=[]
    for v in reps3(N):
        for c in v:
            if c:
                if c>0: out.append(v)
                break
    return out

def build(B,N):
    pts=[(x,y,z) for x in range(B) for y in range(B) for z in range(B)]
    idx={p:i for i,p in enumerate(pts)}
    edges=[]
    for v in half_reps(N):
        for p in pts:
            q=(p[0]+v[0],p[1]+v[1],p[2]+v[2])
            j=idx.get(q)
            if j is not None:
                edges.append((idx[p],j))
    return pts,edges

def ll(n): return math.log(math.log(n)) if n>math.e else 1.0

def main():
    B,N=20,43
    pts,edges=build(B,N); n=len(pts); U=len(edges)
    e0=[e[0] for e in edges]; e1=[e[1] for e in edges]
    print("B=%d N=%d n=%d U=%d U/n^4/3ll=%.4f"%(B,N,n,U,U/(n**(4/3)*ll(n))))
    rows=[]
    rng=random.Random(0)
    for alpha in [1.0,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1]:
        trials=40; tot=0
        for _ in range(trials):
            mask=[rng.random()<alpha for _ in range(n)]
            tot+=sum(1 for a,b in edges if mask[a] and mask[b])
        ua=tot/trials
        rows.append(dict(alpha=alpha,U=ua,ratio=ua/U,
                         pred_alpha2=alpha*alpha,
                         pred_alpha43=alpha**(4/3),
                         ratio_over_alpha2=(ua/U)/(alpha*alpha) if alpha else 0,
                         ratio_over_alpha43=(ua/U)/(alpha**(4/3)) if alpha else 0,
                         const_ratio=(ua/( (alpha*n)**(4/3)*ll(alpha*n) )) /
                                     (U/(n**(4/3)*ll(n))) if alpha*n>3 else 0))
        r=rows[-1]
        print("alpha=%.1f U=%8.1f ratio=%.4f a^2=%.4f a^4/3=%.4f const_ratio=%.4f"
              %(alpha,r["U"],r["ratio"],r["pred_alpha2"],r["pred_alpha43"],r["const_ratio"]))
    # cluster law
    clusters=[]
    for side in [1,2,3,4]:
        K=side**3
        # 3D block partition
        lab=[(p[0]*side//B,p[1]*side//B,p[2]*side//B) for p in pts]
        intra=sum(1 for a,b in edges if lab[a]==lab[b])
        clusters.append(dict(K=K,U_intra=intra,ratio=intra/U,K_pred=K**(-1/3),
                             ratio_over_Kpred=(intra/U)/(K**(-1/3))))
        print("K=%2d U_intra=%6d ratio=%.4f K^-1/3=%.4f ratio/Kpred=%.4f"
              %(K,intra,intra/U,K**(-1/3),(intra/U)/(K**(-1/3))))
    out=dict(scope="WP2-like box B=20 N=43; random subsets and spatial clusters",
             B=B,N=N,n=n,U=U,U_over_n43ll=U/(n**(4/3)*ll(n)),
             subsets=rows,clusters=clusters,
             isolated_junk="adding eta*n far-away points leaves U unchanged, so cardinality-based |R|=o(n) is the wrong stability criterion")
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(out,open(os.path.join(OUT,"stability_perturbation_evidence.json"),"w"),indent=1)
    print("wrote",os.path.join(OUT,"stability_perturbation_evidence.json"))

if __name__=="__main__":
    main()
