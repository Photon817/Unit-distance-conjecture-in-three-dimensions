# A square trick for large least non-residues of quadratic characters

**Abstract.**
For every $y\ge 3$ there is an integer $n\equiv1$ or $2\pmod4$ with
$$
n\le \exp\!\Bigl(\tfrac y2+y^{2/3}+O(\log y)\Bigr),
$$
such that the quadratic character $\chi_{-4n}$ satisfies $\chi_{-4n}(p)=1$ for every odd prime $p\le y$.
Equivalently, the least prime non-residue of $\chi_{-4n}$ is at least $2\log n-O\bigl((\log n)^{2/3}\bigr)$.
This improves the elementary CRT construction (which gives $\log n\approx y$) by a factor $2$.
The construction is an elementary "square trick": take $n=P-m^2$ with $P=\prod_{3\le p\le y}p$ and
$m\equiv1\pmod Q$, where $Q=\prod_{3\le p\le y^{2/3}}p$.
As an application we record the implied lower bound for the number of representations $r_3(n)$
as a sum of three squares, and compare it with the density heuristic $n_0(y)\asymp 2^{\pi(y)}$.

---

## 1. Introduction

Let $\chi_D=(\frac D\cdot)$ be the Kronecker character. For $n\equiv1,2\pmod4$ put
$$
y(n):=\min\{p\ \text{odd prime}:\ \chi_{-4n}(p)\ne1\},
$$
the least prime non-residue of $\chi_{-4n}$. The quantity $y(n)$ controls the size of
$L(1,\chi_{-4n})$ through the Euler product, and hence — via Gauss' formula
$r_3(n)=12H(n)$ — the size of the representation number $r_3(n)$ of $n$ as a sum of three squares.

The problem of making $y(n)$ large is the classical **least quadratic non-residue problem**.
The elementary construction is the CRT: if $n\equiv-1\pmod p$ for every odd $p\le y$, then
$\chi_{-4n}(p)=1$ for all such $p$, and the least such $n$ is $\asymp\prod_{p\le y}p=e^{y(1+o(1))}$.
Thus the CRT gives $y(n)\approx\log n$.

It is natural to ask whether the constant $1$ can be improved. Heuristically, for each $p\le y$
the condition $\chi_{-4n}(p)=1$ cuts out one half of the residue classes modulo $p$; hence the
density of admissible $n$ is $\asymp 2^{-\pi(y)}$, and the least admissible $n$ should be
$\asymp 2^{\pi(y)}$. This would give $y\asymp\pi^{-1}(\log_2 n)\approx 1.44\,\log n\log\log n$,
much larger than $\log n$. Proving anything of this shape is a hard distributional problem;
see Hanson–Vaughan–Zhang [HVZ] for the state of the art on prescribed Legendre symbols via the
large sieve, and Graham–Ringrose [GR] for lower bounds for least non-residues.

In this note we prove the following modest but unconditional improvement.

**Theorem 1.** Let $y\ge3$ and $P=\prod_{3\le p\le y}p$. There exists an integer $n$ with

1. $n\equiv1$ or $2\pmod4$;
2. $\chi_{-4n}(p)=1$ for every odd prime $p\le y$;
3. $n\le \exp\bigl(\tfrac y2+y^{2/3}+O(\log y)\bigr)$.

Consequently
$$
y(n)\ \ge\ 2\log n-O\bigl((\log n)^{2/3}\bigr).
$$

The constant $2$ is the point: the square trick replaces the linear congruence $n\equiv-1\pmod p$
by the quadratic congruence $n\equiv-m^2\pmod p$, which still forces $\chi_{-4n}(p)=1$ but allows
$n$ to be as small as $\asymp\sqrt P$ rather than $\asymp P$.

---

## 2. The construction

Throughout, $p$ denotes an odd prime and $\log$ the natural logarithm.

**Lemma 1 (square trick).** Let $P=\prod_{3\le p\le y}p$, and let $m$ be an integer with
$1\le m\le\sqrt P$ and $(m,P)=1$. Then $n=P-m^2$ satisfies $\chi_{-4n}(p)=1$ for every odd $p\le y$.

*Proof.* For $p\le y$ we have $p\mid P$ and $p\nmid m$, hence $n\equiv-m^2\pmod p$ and
$$
\Bigl(\frac np\Bigr)=\Bigl(\frac{-m^2}{p}\Bigr)=\Bigl(\frac{-1}{p}\Bigr).
$$
Therefore
$$
\chi_{-4n}(p)=\Bigl(\frac{-4n}{p}\Bigr)=\Bigl(\frac{-4}{p}\Bigr)\Bigl(\frac np\Bigr)
=\Bigl(\frac{-1}{p}\Bigr)\Bigl(\frac{-1}{p}\Bigr)=1. \qquad\square
$$

It remains to find such an $m$ with $m$ close to $\sqrt P$ and with the correct parity.

**Lemma 2.** Let $y_0=\lfloor y^{2/3}\rfloor$, $Q=\prod_{3\le p\le y_0}p$, and $T=\lfloor y^2\rfloor$.
Among any $T$ consecutive integers $t$, at least $T/2$ satisfy $(1+tQ,\,P)=1$.

*Proof.* If $p\le y_0$ then $p\mid Q$, so $p\nmid 1+tQ$. For $p\in(y_0,y]$ the congruence
$1+tQ\equiv0\pmod p$ has exactly one solution class modulo $p$; hence it is satisfied by at most
$T/p+1$ of the $T$ integers $t$. Thus the number of bad $t$ is at most
$$
T\sum_{y_0<p\le y}\frac1p+\pi(y)
\ \le\ T\log\frac{\log y}{\log y_0}+O\!\left(\frac{y}{\log y}\right)
\ =\ T\log2+O\!\left(\frac{y}{\log y}\right)
\ <\ \frac T2
$$
for $y$ large, since $\log(3/2)\approx0.405<1/2$. $\square$

*Proof of Theorem 1.* Let $I=[\sqrt P-TQ,\ \sqrt P]$, an interval of length $TQ$. The numbers
$1+tQ$ ($t\in\mathbb Z$) form an arithmetic progression of difference $Q$, so exactly $T$ (or $T+1$)
of them lie in $I$; let $t$ run through the corresponding $T$ consecutive integers. By Lemma 2 at
least $T/2$ of these $t$ give $m=1+tQ$ coprime to $P$. Choosing one of the required parity
(possible since $T\ge4$), we obtain $m\in I$ with $(m,P)=1$ and $m\le\sqrt P$.

Set $n=P-m^2$. Since $m\le\sqrt P$ and $P$ is squarefree $>1$, we have $0<n\le P-(\sqrt P-TQ)^2\le 2TQ\sqrt P$.
Hence
$$
\log n\ \le\ \tfrac12\log P+\log(2TQ)
\ =\ \frac y2+\log Q+O(\log y)
\ =\ \frac y2+y^{2/3}+O(\log y),
$$
because $\log Q=\sum_{3\le p\le y_0}\log p=y_0(1+o(1))=y^{2/3}(1+o(1))$.
By Lemma 1, $\chi_{-4n}(p)=1$ for all odd $p\le y$. The parity of $m=1+tQ$ (with $Q$ odd) is the
parity of $t$, and we chose $t$ so that $n\equiv1$ or $2\pmod4$. This proves Theorem 1. $\square$

**Remark 1.** The proof does not require $n$ to be squarefree. This is convenient: by the Hurwitz
class number formula, for every $n\equiv1,2\pmod4$,
$$
r_3(n)=12H(n)\ \ge\ \frac{24}{\pi}\sqrt n\,L(1,\chi_D),
$$
where $D$ is the fundamental discriminant part of $-4n$. (Indeed $H(n)=\frac{\sqrt{|D|}}{\pi}L(1,\chi_D)
\sum_{d\mid f}\mu(d)\chi_D(d)\sigma(f/d)$ with $-n=Df^2$, and the sum is $\ge f$, while $\sqrt{|D|}f=2\sqrt n$.)
So no squarefree sieve is needed for the application below.

**Remark 2.** The choice $n=P-m^2$ is the simplest instance of a general principle: to force
$\chi_{-4n}(p)=1$ it suffices that $-n$ be a square modulo $p$, and a *single* square $-m^2$
works simultaneously for all $p$. The price is that $m$ must avoid the primes $p\le y$; the
device $m\equiv1\pmod Q$ pays this price in a controlled way.

---

## 3. Application to sums of three squares

Combining Theorem 1 with the Euler product,
$$
L(1,\chi_{-4n})=\prod_{p}\Bigl(1-\frac{\chi_{-4n}(p)}{p}\Bigr)^{-1}
=\prod_{3\le p\le y}\Bigl(1-\frac1p\Bigr)^{-1}\cdot
\prod_{p>y}\Bigl(1-\frac{\chi_{-4n}(p)}{p}\Bigr)^{-1}.
$$
The first product is $\asymp\log y$. The second is $1+o(1)$ under GRH (the standard prime number
theorem for $\chi$ gives $\sum_{p\le x}\chi(p)/p=\log L(1,\chi)+O(1/\log x)$), and numerically it is
$1+O(1/y)$ for the constructed $n$. We therefore obtain:

**Corollary 1 (GRH-conditional form).** Assume GRH. For the integers $n$ of Theorem 1,
$$
r_3(n)\ \ge\ \Bigl(\frac{12e^\gamma}{\pi}+o(1)\Bigr)\sqrt n\,\log\log n .
$$

Unconditionally, the same argument with the trivial bound for the tail gives
$r_3(n)\gg\sqrt n\log\log n/\log\log\log n$; we do not pursue the optimal unconditional constant here.

**Numerical check.** For the constructed $n$ the identity $r_3(n)=\frac{24}{\pi}\sqrt n L(1,\chi_{-4n})$
was verified exactly (integer $r_3$ via a prime sieve), and $L$ was compared with
$\frac{e^\gamma}{2}\log y_{\rm eff}$, where $y_{\rm eff}$ is the actual cutoff:
the ratio is $1.00\pm0.05$ throughout. See Table 1.

---

## 4. Numerical table

$y$: designed cutoff; $n=P-m^2$; $y_{\rm eff}$: largest $y'$ with $\chi_{-4n}(p)=1$ for all odd $p\le y'$;
$C=12e^\gamma/\pi=6.8032$.

| $y$ | $n$ | $\log n$ | $r_3(n)$ | $g=r_3/\sqrt n$ | $y_{\rm eff}$ | $g/(C\log y_{\rm eff})$ |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 194 | 5.27 | 240 | 17.23 | 13 | 0.99 |
| 13 | 2 246 | 7.72 | 936 | 19.75 | 17 | 1.03 |
| 17 | 2 246 | 7.72 | 936 | 19.75 | 17 | 1.03 |
| 19 | 36 209 | 10.50 | 4 224 | 22.20 | 23 | 1.04 |
| 23 | 11 714 | 9.37 | 2 352 | 21.73 | 23 | 1.02 |
| 29 | 308 486 | 12.64 | 12 984 | 23.38 | 29 | 1.02 |
| 31 | 7 956 101 | 15.89 | 76 248 | 27.03 | 59 | 0.97 |
| 37 | 22 464 329 | 16.93 | 112 416 | 23.72 | 37 | 0.97 |
| 41 | 91 889 201 | 18.34 | 247 632 | 25.83 | 43 | 1.01 |
| 43 | 538 152 614 | 20.10 | 633 552 | 27.31 | 47 | 1.04 |

The last column confirms $g\approx\frac{12e^\gamma}{\pi}\log y_{\rm eff}$ and hence the constant
$12e^\gamma/\pi$ in Corollary 1.

---

## 5. Discussion

**The remaining gap.** The density heuristic predicts $n_0(y)\asymp2^{\pi(y)}$, i.e.
$y\approx1.44\log n\log\log n$, while Theorem 1 gives $2\log n$. Closing this gap means proving
that the image of the "diagonal" squaring map
$$
m\ \longmapsto\ -m^2 \pmod P
$$
is not concentrated near $P$ — a distributional question about quadratic residues modulo a primorial,
closely related to the least non-residue problem. We do not know how to do this.

**Relation to [HVZ].** Hanson–Vaughan–Zhang study the least $n$ realizing *all* $2^k$ sign vectors
of $(\frac{n}{p_1},\dots,\frac{n}{p_k})$, and prove via the large sieve that the set of
$(\log q)^a$-exceptional $q\le Q$ has size $\ll Q^{2/a+\delta}$. Their result is an upper bound on
exceptional moduli, not a lower bound for the least $n$ realizing one *specific* vector. The present
note treats the specific vector $(+1,\dots,+1)$ and gives an explicit, elementary construction.

**The constant.** The constant $12e^\gamma/\pi$ arises as follows. For a squarefree
$n\equiv1,2\pmod4$ one has $r_3(n)=\frac{24}{\pi}\sqrt n\,L(1,\chi_{-4n})$. Forcing
$\chi(p)=1$ for all odd $p\le y$ and using $\chi(2)=0$ gives
$$
L(1,\chi)\approx\prod_{3\le p\le y}\Bigl(1-\frac1p\Bigr)^{-1}
=\frac12\prod_{p\le y}\Bigl(1-\frac1p\Bigr)^{-1}
\approx\frac{e^\gamma}{2}\log y,
$$
hence $g=r_3/\sqrt n\approx\frac{12e^\gamma}{\pi}\log y$. The factor $\frac12$ is forced by
$\chi(2)=0$; the "naive" constant $24e^\gamma/\pi=13.61$ is not attained.

**Open problems.**
1. Improve the exponent $2$ in Theorem 1 to $2+\delta$ (equivalently, prove $n_0(y)\le P^{1/2-\delta}$).
2. Prove the tail estimate $\prod_{p>y}(1-\chi(p)/p)^{-1}=1+o(1)$ unconditionally for the constructed $n$.
3. Determine the maximal order of $r_3(n)$ with an explicit constant.

---

## References

[GR] S. W. Graham, C. J. Ringrose, *Lower bounds for least quadratic non-residues*,
in: Analytic Number Theory (Allerton Park, 1989), Progr. Math. 85, Birkhäuser, 1990, 269–309.

[HVZ] B. Hanson, R. C. Vaughan, R. Zhang, *The least number with prescribed Legendre symbols*,
J. Number Theory 179 (2017) 3–16; arXiv:1605.05584.

[FKS] M. Filaseta, J. Klein, C. Sabuncu, *On extreme values of $r_3(n)$ in arithmetic progressions*,
arXiv:2412.01988.

[Z] J. Zahl, *Breaking the 3/2 barrier for unit distances in three dimensions*, arXiv:1706.05118.
