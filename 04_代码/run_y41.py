import json, time
from math import isqrt, log
from r3tools import primes_upto, r3_sieve, is_squarefree, build_P
from route1 import extremal_n, chi_minus4n

y=41
t0=time.time()
primes=primes_upto(10**7)
n,P,m=extremal_n(y,primes)
print("y",y,"n",n,"P",P,"m",m,"time",time.time()-t0, flush=True)
r3=r3_sieve(n)
g=r3/isqrt(n); ll=log(log(n))
L=3.141592653589793*g/24
print(json.dumps(dict(y=y,n=str(n),P=str(P),m=m,r3=r3,g=g,loglogn=ll,ratio=g/ll,L=L,h=r3//12,t_r3=time.time()-t0)))
