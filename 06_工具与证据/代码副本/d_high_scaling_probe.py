#!/usr/bin/env python3
"""D_high scaling with tuned N ~ B^2/16.

Sieve r3(N) up to Nmax; for each B choose N in [0.85,1.15]*B^2/16 maximizing r3.
Then D=r3/2, e(v)=prod(B-|v_i|), D_high(tau), U.
"""
import json, math, os

def ll(n): return math.log(math.log(n)) if n>math.e else 1.0

def sieve_r3(Nmax):
    r3=[0]*(Nmax+1)
    R=math.isqrt(Nmax)
    for x in range(-R,R+1):
        x2=x*x
        if x2>Nmax: continue
        for y in range(-R,R+1):
            s=x2+y*y
            if s>Nmax: continue
            zmax=math.isqrt(Nmax-s)
            for z in range(0,zmax+1):
                v=s+z*z
                r3[v]+= 1 if z==0 else 2
    return r3

def reps(N):
    out=[]; R=math.isqrt(N)
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            z2=N-x*x-y*y
            if z2<0: continue
            z=math.isqrt(z2)
            if z*z==z2:
                out.append((x,y,z))
                if z: out.append((x,y,-z))
    return out

def main():
    Bs=[100,200,400,800,1000]
    Nmax=int(1.2*(Bs[-1]**2/16))+10
    print("sieve up to",Nmax)
    r3=sieve_r3(Nmax)
    rows=[]
    for B in Bs:
        n0=B*B/16
        lo=int(0.85*n0); hi=min(Nmax,int(1.15*n0))
        N=max(range(max(3,lo),hi+1), key=lambda t:r3[t])
        r=r3[N]; D=r//2
        repsv=reps(N)
        tau=n0**(1/3)*ll(B**3)
        E=[]
        for v in repsv:
            # unordered pairs per +v; half of reps are -v
            if v > (0,0,0) or True:
                w=1
                for c in v: w*=max(0,B-abs(c))
                E.append(w)
        # each unordered edge counted once per direction; reps has +v and -v, each w pairs
        # sum over reps of w counts each unordered edge twice (v and -v)? For each v, w pairs at displacement v.
        U=sum(E)//2
        e_per_dir={}
        for v,w in zip(repsv,E):
            # primitive direction
            g=math.gcd(math.gcd(abs(v[0]),abs(v[1])),abs(v[2]))
            u=tuple(c//g for c in v)
            for c in u:
                if c:
                    if c<0: u=tuple(-x for x in u)
                    break
            e_per_dir[u]=e_per_dir.get(u,0)+w
        D_high=sum(1 for val in e_per_dir.values() if val>=tau)
        rows.append(dict(B=B,N=N,r3=r,n=B**3,D=D,D_high=D_high,tau=tau,U=U,
                         U_over_n43ll=U/((B**3)**(4/3)*ll(B**3)),
                         D_over_n13ll=D/(B*ll(B**3)),
                         Dhigh_over_n13ll=D_high/(B*ll(B**3))))
        print("B=%4d N=%6d r3=%5d n=%9d D=%5d Dhigh=%4d tau=%7.1f U=%9d U/n4/3ll=%.3f D/n1/3ll=%.3f Dhigh/n1/3ll=%.3f"
              %(B,N,r,B**3,D,D_high,tau,U,rows[-1]["U_over_n43ll"],rows[-1]["D_over_n13ll"],rows[-1]["Dhigh_over_n13ll"]))
    OUT="../feed副本" if os.path.isdir("../feed副本") else "."
    json.dump(rows,open(os.path.join(OUT,"d_high_scaling_evidence.json"),"w"),indent=1)
    print("wrote",os.path.join(OUT,"d_high_scaling_evidence.json"))

if __name__=="__main__":
    main()
