# Effective length of a ruler measuring an initial interval exactly once

AI-assisted research note for Juan Sebastian Prieto · 24 December 2026

**Partial result for [Erdős #1194](https://erdosproblemaday.com/problem/1194).** Let $B$ be a finite set of $k$ integers, $D=\max B-\min B$ and $`r(d)=\#\{(x,y)\in B^2:x-y=d\}`$. Assume $r(d)=1$ for $1\le d\le N$, where $N\ge1$ is an integer. Put $J=N(N+1)(N+2)$ and $W=|\bigcup_{b\in B}[b,b+N+1]|$ (Lebesgue length). We show:

1. For every such set, with no restriction on longer differences,

```math
D+N+1\ge W>0.962991\,J^{2/5}.
```

2. For any sequence of such sets $B=B_N$ with $N\to\infty$ satisfying also $r(d)\le1$ for $`N\lt d\lt 195N/96`$,

$$
 \liminf D/N^{6/5}\ge 0.965571.
$$

In particular if every positive integer has exactly one representation as a difference of elements of a set of positive integers and $a_d$ is the larger endpoint, apply part 2 to the set of endpoints for $d\le N$. It has precisely one pair at each required distance and no repeated nonzero difference. Thus $`\max_{d\le N}a_d\ge (0.965571-o(1))N^{6/5}`$ at **every** sufficiently large cutoff, not a new best infinitely-often estimate. The [original question, p. 100, (11)](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=12) asks about the growth of $a_d/d$ and remains open. The known [infinitely-often bound](https://github.com/lechmazur/erdos_1194/tree/ea9819d2d7027d04481aa27fb7f7bf6322155ceb) has much larger order on its subsequence.

**Prior work.** [Bitmatico, steps 1–4 and remark 2](https://erdosproblemaday.com/submission/vg7uqx) obtains the constant 0.9616 for $D+N+1$ and explicitly predicts 0.9629 by numerical optimization, without claiming a proof of that number. In particular the function `rho` in Script 1 there already scans the cosine family below; the candidate extremizing profile is not new. [J. Johnson, *Long initial intervals in Sidon difference sets*](https://github.com/alchemist2014/left-to-solve-research/blob/a4791c86ce44ba723fb17c501622f55bb21dd598/additive/unique-sums-and-sidon-sets/differences/differences.pdf), Theorem 1, uses effective length and the same parabolic smoothing. Johnson's §3 and Appendix A supply the Fourier test for part 2, originally applied to cardinality. Johnson already notes that the additional Sidon assumption matters only where the exterior kernel is positive. Our steps are an exact solution of the one-dimensional variational problem and its use with both smoothings. We give details of the transfers so neither claim depends on accepting an unverified preprint. See [check1194.py](check1194.py) for the exact numerical certificates.

## 1. The sharp variational constant

Let $u$ be a nonzero nonnegative function in $H^1_0(0,T)$ (square-integrable weak derivative and zero boundary values), $E=\int |u'|^2$, $Q=\int u^2$ and $m=\int u$. Then

```math
\frac{ET^{5/2}}{m\sqrt Q}\ge C_*:=\max_{0\lt s\lt \pi^2}2\sqrt{s/S(s)},\qquad
 S(s)=\frac{\tan(\sqrt s/2)/(\sqrt s/2)-1}{s}. \qquad\text{(1)}
```

This constant is optimal. Scale to $T=1$: replacing $u$ by $u(Tx)$ gives energy $TE$, squared norm $Q/T$ and mass $m/T$. By the Dirichlet Poincaré inequality the bilinear form $B_s(v,w)=\int v'w'-s\int vw$ is positive definite. The function

$$
 v_s(x)=\frac1s\left(\frac{\cos(\sqrt s(x-1/2))}{\cos(\sqrt s/2)}-1\right)
$$

vanishes at both ends, is positive inside and solves $`-v_s''-sv_s=1`$. Thus $`B_s(v_s,u)=m`$ and $`B_s(v_s,v_s)=\int v_s=S(s)`$. Cauchy–Schwarz gives $E\ge sQ+m^2/S(s)\ge 2m\sqrt{sQ/S(s)}$.

At the two endpoints of the parameter interval $s/S(s)$ tends to zero: $S(0+)=1/12$ and $S(\pi^2-)=\infty$. At an interior maximizer $S=sS'$. Differentiating the boundary-value equation gives $`B_s(\partial_s v_s,v_s)=\int v_s^2`$, also equal to $`\int\partial_s v_s=S'`$. Taking $u=v_s$ now gives equality in both inequalities. The same bound applies to a finite union of intervals of total length $T$ if the function vanishes at their endpoints: concatenate the restrictions, which preserves all three integrals.

An exact rational lower bound is $`C_*>10.920367`$. Set $s=49527/10000$ and $z^2=s/4$. Bound $\sin(z)/z$ above by its alternating series through index 12 and $\cos z$ below through index 13 (indices start at zero). The tails decrease and the lower denominator is positive. The verifier clears the denominators using $`27!\,40000^{13}`$ and compares squares. No claim about decimal digits of the maximizer is needed.

## 2. The finite inequality

Put $w_i=i(N+1-i)/2$ for $0\le i\le N+1$, zero elsewhere, and $`S_0=\sum_iw_i=J/12`$. The identity $`2w_i-w_{i+1}-w_{i-1}=1`$ for $1\le i\le N$ gives $`\sum_i(w_i-w_{i-1})^2=S_0`$ by summation by parts. For any $v$ supported on $N+1$ consecutive integers,

```math
\sum_j\left(\sum_{b\in B}v_{j-b}\right)^2=(\sum v_i)^2+(k-1)\sum v_i^2. \qquad\text{(2)}
```

Indeed off the diagonal each nonzero displacement within the support occurs once, and displacement zero occurs $k$ times.

Interpolate $`u(j)=\sum_{b\in B}w_{j-b}/S_0`$ linearly. The function vanishes outside the intervals defining $W$ and at each component boundary. Equation (2) applied to $w$ and its first difference gives

```math
m=k,\quad E=(k-1)/S_0,\quad Q=1+(k-1)\left(\frac{\sum_i w_i^2}{S_0^2}-\frac1{6S_0}\right)\ge1.
```

Here the integral of the squared interpolant is the sum of the squares at the knots minus $E/6$, by integration on unit intervals. Each positive $w_i$ is at least $1/2$. By (1),

```math
W^{5/2}\ge C_*\,\frac{J}{12}\,\frac{k}{k-1}\sqrt Q.
```

This proves part 1, including for $N=1$.

## 3. The short extension of uniqueness

In this section assume the extra condition in part 2. It suffices to treat sequences with $D=O(N^{6/5})$. Then $k=O(N^{3/5})$: apply (2) to the indicator of $[0,N]$ divided by $N+1$ and use Cauchy–Schwarz on the support to obtain $k^2\le(D+N+1)(1+(k-1)/(N+1))$.

Here are the Fourier details from Johnson's test, using $`\widehat f(\xi)=\int f(x)e^{-2\pi i x\xi}\,dx`$. Let $M=96$, $\Lambda(x)=(1-|x|)_+$ and use the 195 integers $a_j$ of [Johnson's Appendix A](https://github.com/alchemist2014/left-to-solve-research/blob/a4791c86ce44ba723fb17c501622f55bb21dd598/additive/unique-sums-and-sidon-sets/fourier/weights.txt), transcribed as `A` in the verifier. Let $T_j(\cos v)=\cos(jv)$ and set

```math
K(x)=\sum_{j=-194}^{194} a_{|j|}\Lambda(Mx-j),\qquad
 P(y)=\sum_{j=1}^{194}a_j\frac{T_j(y)-1}{1-y}.
```

The quotients are polynomials, including at 1. The certificate verifies

```math
a_0=100009874,\quad a_0+2\sum_{j=1}^{194}a_j=0,\quad a_j\ge0\ (j\ge96),\quad
 P(1)=7423012801488,\quad P>0\ \text{on }[-1,1].
```

For the last test it forms $p(u)=2P(1-2u)$ via the Chebyshev recurrence. The coefficients of $(1+y)^{193}p(y/(1+y))$ divided by $\binom{193}{i}$ in position $i$ are its Bernstein coefficients. Multiply by $193!$ and bisect by successive adjacent averaging, clearing a common power of two on each half. This is the Bernstein subdivision identity, obtained by expanding the affine substitutions $u/2,(1+u)/2$ in the binomial basis. Positive ordinates imply positivity on a closed interval since the basis is nonnegative and sums to one. All 154 final intervals pass by depth 14.

In particular $K(0)=a_0$, $K(x)\ge0$ for $|x|\ge1$, $K$ vanishes for $|x|\ge195/96$, and $\int K=0$. With $p=\pi\xi$ and $`\mathrm{sinc}(p)=\sin(p)/p`$ (value 1 at zero), the triangle transform and $1-\cos(2z)=2\sin^2 z$ give

```math
\widehat K(\xi)=\frac{4p^2}{M^3}\mathrm{sinc}^4(p/M)P(\cos(2p/M))\ge0.
```

Put $`\mu=\sum_{b\in B}\delta_{b/N}`$. Fourier inversion (the original finite triangle sum has integrable transform) gives

```math
I=\int \widehat K|\widehat\mu|^2=\sum_{d\in\mathbb Z}r(d)K(d/N)\le (k-1)a_0+\sum_d K(d/N)=ka_0+O(1).
```

The inequality uses only the specified local multiplicities. In fact the extra condition beyond $N$ need only be imposed when $96d/N\in(99,101)\cup(191,195)$, since the only positive coefficients beyond index 96 have indices 100, 192, 193 and 194. The final estimate uses the Riemann sum for a compactly supported Lipschitz function of integral zero.

For $b>0$ put $\tau_b(x)=\Lambda(x/b)/b$, and set $`g_0=\mu*\tau_{1/M}`$, $`g=g_0*\tau_L`$ for a sufficiently large **fixed** $L$. The autocorrelation of $\tau_{1/M}$ has support inside $[-1,1]$, mass one and is Lipschitz, so summing against $r(d)$ gives $`\|g_0\|_2^2\ge N-O(1)`$. By Plancherel $`\|g_0\|_2^2-\|g\|_2^2=O_L(I)`$: the multiplier $`\mathrm{sinc}^4(p/M)(1-\mathrm{sinc}^4(Lp))`$ is bounded by a constant times $\widehat K$ since $\min P>0$ and $`1-\mathrm{sinc}^4(Lp)=O_L(p^2)`$.

We may fix $L$ so that $`\mathrm{sinc}^4(Lp)\le P(\cos(2p/M))/P(1)`$ everywhere. Indeed the right side is at least $1-Cp^2$ near zero and has a positive global lower bound. Also $`1-\mathrm{sinc}^4 u\ge c\min(u^2,1)`$ for some $c>0$ by Taylor expansion, strict inequality away from zero and decay. Take a neighborhood $|p|\le\epsilon$ with $C\epsilon^2\le c$, then choose $L$ with $cL^2\ge C$ and $(L\epsilon)^{-4}$ smaller than the global lower bound. This proves the assertion on both regions.

Consequently $g$ has integral $k$, support in an interval of length $D/N+2L+2/M$, and

```math
\|g\|_2^2\ge N-O_L(k+1),\qquad \|g'\|_2^2\le M^3 I/P(1)
```

by applying Plancherel also to the derivative. Apply (1), using $k\to\infty$ from $k(k-1)\ge2N$ and $k=o(N)$:

```math
(D/N+2L+2/M)^{5/2}\ge \left(\frac{C_*P(1)}{M^3a_0}-o(1)\right)\sqrt N.
```

Raising to the power $2/5$ gives part 2 since $`(10.920367\,P(1)/(M^3a_0))^{2/5}>0.965571`$. $\square$
