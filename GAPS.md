# A four-site test for the mean squared gap of Sidon sumsets

AI-assisted research note for Juan Sebastian Prieto · 24 December 2026

**Partial result for [Erdős #153](https://erdosproblemaday.com/problem/153).** Let $A$ be an integer Sidon set with $n$ elements: all its unordered two-term sums, including doubles, are distinct. Write $`S=A+A=\{s_1\lt \dots\lt s_t\}`$, $t=n(n+1)/2$. Then

```math
\liminf_{n\to\infty}\ \min_{|A|=n,\ A\ \mathrm{Sidon}} Q(A)\ \ge\ 30.14,
\qquad Q(A)=\frac1t\sum_{i\lt t}(s_{i+1}-s_i)^2.
```

[Erdős, Sárközy and Sós, Problem 2, p. 345](https://real.mtak.hu/110604/1/1-s2.0-S0022314X84710407-main.pdf#page=17) ask for divergence, not just a constant. We use the [weak profiles](https://github.com/1337isnot1337/solved-conjectures/blob/4cd55bbef810c29d2db17d790ceea617d0461156/research/erdos-153-sidon-gaps/PROFILES.md) and [lattice correlations](https://github.com/1337isnot1337/solved-conjectures/blob/4cd55bbef810c29d2db17d790ceea617d0461156/research/erdos-153-sidon-gaps/LATTICE-PROFILES.md) of C. Davis with Codex; their [two-endpoint argument](https://github.com/1337isnot1337/solved-conjectures/blob/4cd55bbef810c29d2db17d790ceea617d0461156/research/erdos-153-sidon-gaps/TWO-ENDPOINT-BUDGET.md) gives 22.13. The sum/difference correlation and the use of all three short shifts in a four-site argument already occur in [Tsoukalas et al., proof of #152, pp. 42–43](https://arxiv.org/pdf/2605.22763#page=42), for a different objective. The ingredients used below are proved here. Instead of charging only unit gaps we charge all pairs of sums at distances 1, 2 and 3, then use a single integral operator with a pointwise nonnegative kernel to enforce all three charges and the endpoint cost. [check153.py](check153.py) is part of the proof.

## 1. Four consecutive sites

Translate $A$ to have minimum zero and write $D=\max A$. For a finite integer set $B$, write $`P_B(h)=\#\{b\in B:b+h\in B\}`$. Let $E$ consist of the nonzero signed differences from $A$. Sidonicity makes these unique. For $h>0$,

```math
4P_S(h)\ \ge\ P_E(h).
```

Indeed, the correlation at lag $h$ of the ordered sum counts equals that of the ordered difference counts, by rearranging $c+d=a+b+h$ as $(c-a)-(b-d)=h$. The former counts are at most two on $S$, the latter at least one on $E$.

Put $Y_j=|E\cap[j,j+3]|$ and $e(d)=(4-d)(5-d)$ for integers $`1\le d\lt 4`$, zero for $d\ge4$. With $`d_i=s_{i+1}-s_i`$ we have

```math
\sum_i e(d_i)\ \ge\ 2\sum_{h=1}^3(4-h)P_S(h)
\ \ge\ \frac14\sum_{j\in\mathbb Z}Y_j(Y_j-1). \qquad\text{(1)}
```

For the first inequality charge each pair to its left endpoint $s_i$: at most one sum lies at each distance $h\ge d_i$, and $`2\sum_{h=d_i}^3(4-h)=e(d_i)`$ with empty sums zero. For the second, a pair of differences at distance $h$ belongs to $4-h$ windows if $1\le h\le3$, and each window counts both orders.

Fix radii $`(b_1,b_2,b_3)=(814,390,93)/1000`$. Since $Y_j$ is integral, its falling factorial is the sum of the positive parts of $2(Y_j-\ell)$ for $1\le\ell\le3$. In particular

```math
Y_j(Y_j-1)\ge 2\sum_{\ell=1}^3 (Y_j-\ell)\mathbf1_{|j|\le b_\ell D}. \qquad\text{(2)}
```

## 2. Passage to a density on the unit interval

It suffices to treat an arbitrary sequence with $n\to\infty$ and $Q(A)$ converging to a finite $Q$. Distinct positive differences imply $D\ge n(n-1)/2$. Cauchy–Schwarz gives $2D\le\sqrt{(t-1)t Q(A)}$. By compactness, pass to a subsequence with $D/n^2\to\kappa>0$ and $`\mu_n=n^{-1}\sum_{a\in A}\delta_{a/D}`$ converging weakly to a probability $\mu$ on $[0,1]$.

The limiting difference law $`\mu*\check\mu`$ is dominated by $`\kappa\,dx`$: the prelimit puts at most $1/n+(D|I|+1)/n^2$ on any bounded interval $I$, by uniqueness off the diagonal. Apply weak convergence on open intervals and use countable interval covers. Here $\check\mu$ denotes reflection. Thus $`\mu=f\,dx`$ with $\int f^2\le\kappa$. Indeed convolving $\mu$ with nonnegative smooth approximate identities $\eta$ of mass one gives squared norms $`\int(\eta*\check\eta)\,d(\mu*\check\mu)\le\kappa`$; take a weak limit in $L^2$ and identify it by testing continuous compactly supported functions.

For $`0\lt b\lt 1`$ put $`F(b)=\iint_{|x-y|\le b} f(x)f(y)\,dx\,dy`$. Then

```math
n^{-2}\sum_{|j|\le bD}Y_j\longrightarrow4F(b).
```

Each of the four fixed shifts of the interval sees the same limiting mass; the omitted zero differences cost $1/n$ per shift and the boundaries have zero limiting mass. Combining (1) and (2) divides the sum of the selected $Y_j-\ell$ by $2t$. There are $2\lfloor b_\ell D\rfloor+1$ selected indices for each $\ell$. Using $2t/n^2\to1$ yields

```math
\liminf\frac1t\sum_i e(d_i)\ \ge\ 4\sum_{\ell=1}^3 F(b_\ell)-2\kappa\sum_{\ell=1}^3\ell b_\ell. \qquad\text{(3)}
```

## 3. Dual inequality and Schur test

Take a continuous $H\ge9/2$ on $[0,2]$ and a continuous majorant $K$ of $\max_{j\in\mathbb Z}(2jH-j^2)$. For every positive integer $d$,

$$
d^2\ge 2H(z)d-K(z)+e(d).
$$

For $d\ge4$ use the term $j=d$. For $`d\lt 4`$ use $j=4$, leaving $(4-d)(2H-4-d)\ge e(d)$. Evaluate at $z=s_i/D$ and average. The first term tends to $4\kappa\int_0^2 H$ by Riemann summation, since $\max d_i/D\le\sqrt{tQ(A)}/D\to0$. The empirical sum distribution tends to $`\mu*\mu`$: ordered and unordered normalized counts differ by $O(1/n)$ in total variation, and omitting the last sum is negligible. With (3), this gives

```math
Q\ge R\kappa-\iint_{[0,1]^2}\left(K(x+y)-4\sum_{\ell=1}^3\mathbf1_{|x-y|\le b_\ell}\right)f(x)f(y)\,dx\,dy,
\qquad R=4\int_0^2H-2\sum_{\ell=1}^3\ell b_\ell. \qquad\text{(4)}
```

Set $C=30.14$. Add $C$ inside the parentheses in (4) to define the symmetric kernel $M(x,y)$. It is nonnegative since $K\ge20$. It suffices to find a continuous $W>0$ such that

```math
\int_0^1 M(x,y)W(y)\,dy\le R W(x) \qquad(0\le x\le1). \qquad\text{(5)}
```

Indeed $2f(x)f(y)\le f(x)^2 W(y)/W(x)+ f(y)^2 W(x)/W(y)$. Integration against $M$ gives $\iint Mff\le R\int f^2\le R\kappa$, since $R>0$. Substitute into (4) and use $\int f=1$ to get $Q\ge C$.

## 4. Finite certificate for (5)

Use knots $x_i=(i/64)^4/2$ for $0\le i\le64$, reflected about $1/2$ to cover $[0,1]$ (129 points). For $[0,2]$ reflect that entire grid about 1 (257 points). All functions are linearly interpolated. For $W$ use the integers `W_LEFT` and their reflection. For $H$ use `H_LEFT` divided by 100000 and its reflection. At the knots of $H$ take $K=2jH-j^2$ with $j=\lfloor H+1/2\rfloor$. This is the desired majorant between knots, since a maximum of affine functions of $H$ is convex. The verifier checks that $K$ is itself convex as a function of its argument, and that $W$ is positive, symmetric and nonincreasing on the left half. In the code `D` denotes the grid denominator $2000\cdot64^4$, not the set diameter. The coefficient in (4) is $R=44439307378739/838860800000$.

For a cell $[a,b]$ of $W$ put $`B_r(x)=\int_{[0,1]\cap[x-r,x+r]} W(y)\,dy`$. Its minimum on this cell is attained at an endpoint. On the left half the window first gains mass while clipped at zero. Once unclipped, it moves toward the middle and its mass is nonincreasing since $|x+r-1/2|\le|x-r-1/2|$ and therefore $W(x+r)\le W(x-r)$ when both are in range. If $r>1/2$ it instead becomes the entire interval. Use symmetry on the right; no cell straddles $1/2$.

In (5) replace each subtracted band integral on the cell by the smaller of its two endpoint values. The resulting left side is convex in $x$ by convexity of $K$ and positivity of $W$; the right side is affine there. Thus 256 endpoint checks suffice. All use integer arithmetic. At each endpoint refine the $y$ grid by the knots of $K(x+y)$; on each piece of length $l$ the integral of a product of affine functions with endpoint values $(a,b)$ and $(c,d)$ is $l((2a+b)c+(a+2b)d)/6$. Band integrals use the trapezoid formula. The verifier scales abscissas to integers and uses the least common multiple of mesh spacings to clear interpolation denominators. It verifies (5) with positive slack at all tested endpoints. Even after the conservative band replacement, the smallest endpoint slack divided by $\int W$ exceeds 0.000151. This is a sufficient certificate, not an optimization claim. This proves the stated bound. $\square$
