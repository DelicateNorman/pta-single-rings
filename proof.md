# Single rings for weak polarization in pulsar timing

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

We study [PC-91012](https://github.com/OpenRSI-Foundation/physics-commons/issues/9038). Place $N$ distinct equally precise pulsars at unit directions $p_j$. At a source direction $s$ different from all $p_j$, choose an orthonormal tangent frame $e_1,e_2$ and write the Earth-term responses as
$$
 F_j=\frac{[p_j\cdot(e_1+i e_2)]^2}{2(1-p_j\cdot s)},\quad
 u_j=(\Re F_j,\Im F_j)^\top,\quad G=N^{-1}\sum_j u_j u_j^\top.
$$
For the optimal loss of sensitivity in the weaker polarization in the worst direction,
$$
 \Delta_N=\tfrac16-\sup_{\{p_j\}}\inf_s\lambda_{\min}(G(s)),
$$
we prove the following estimate.

**Theorem.** There are arrays for every sufficiently large integer $N$ giving
$$
 \limsup_{N\to\infty}N\Delta_N\le\frac{9563}{6000}<1.594 .
$$

This improves the bound 2.227 in [Yue Ma, #12483](https://github.com/OpenRSI-Foundation/physics-commons/issues/12483). It remains open whether the scaled loss converges and what its sharp limiting extrema are. The [two-center calculations by Zequn Xie](https://github.com/zqxie77/physics-commons/blob/2d5668a8c72ea4c8e073055ce6430b51ff6a08ce/solutions/zqxie77/PC-91012/submission/proof.md) concern the lower endpoint.

## Why change the rings?

[Our original construction](https://github.com/DelicateNorman/pta-polarization-design/blob/65dcf39a23553ec7eb06e941509db288877ad14b/proof.tex) and [Ma's construction](https://github.com/yuema137/physics-commons-tasks/blob/d3c5a8703b5bef7d074bc24cdf7042d1e91913b0/results/pc-091012-pta-bands/pta.md) use pairs of rings to integrate quadratics exactly in each band. Here each band contains just one ring. This makes it possible to keep the local spacing nearly uniform in colatitude. It introduces a second-order error that survives in the scaled problem. A systematic shift of the nodes compensates the smooth part of that error and leaves a simple periodic residual at the source. Two modified rings near each pole control the remaining exceptional region.

\newpage

# 1. Design for all large sizes

Write $z$ for height, $w(z)=1-z^2$, and $P_2(z)=(3z^2-1)/2$. Set
$$
 J=\left\lfloor\frac{\pi\sqrt N}{8}\right\rfloor,\qquad
 \theta=\frac{\pi}{2J}.
$$
Build $J$ bands from each pole. In each hemisphere choose cumulative counts $b_0=0$, $b_1=5$ and for $2\le j<J$ take the nearest integer to
$$
 \frac N2 (1-\cos j\theta).
$$
Round ties down. Take $b_J=\lfloor N/2\rfloor$ in the north and $b_J=N-\lfloor N/2\rfloor$ in the south. Measure heights relative to the construction pole for each side. The $j$th band extends from $1-2b_{j-1}/N$ to $1-2b_j/N$ and has
$$
 m_j=b_j-b_{j-1},\qquad h_j=2m_j/N,\qquad
 z_j^0=1-(b_j+b_{j-1})/N
$$
as count, width and midpoint. These bands meet even for odd $N$. Put $m_j$ equally spaced pulsars, starting at longitude zero, on the single ring at height
$$
 z_j=z_j^0+\lambda(z_j^0)/N,\qquad
 \lambda(z)=4z/3+2z(1-z^2) .                                      \tag{1}
$$
Override this rule on each of the first two rings from each pole by setting
$$
 z_1=1-2(9/5)/N,\qquad z_2=1-2(101/10)/N.
$$
In global height the southern midpoints and nodes change sign. Formula (1) is unchanged because $\lambda$ is odd.

For every fixed $j\ge2$ we eventually have $b_j=4j^2$, since $N\theta^2\to16$. Thus the first two counts are 5 and 11 and both modified nodes are interior. For $j\ge3$ the count differs by at most one from $N\sin((j-1/2)\theta)\sin(\theta/2)$. The sine bound on $[0,\pi/2]$ gives $m_j\ge3j$ for large $N$, uniformly. Hence all unmodified nodes are also interior.

\newpage

# 2. Separating the two errors

In a meridional and azimuthal frame put
$$
 Z=\sum_j F_j^2,\qquad T=\sum_j(1+p_j\cdot s)^2/4-N/3 .
$$
Here the sum is over pulsars. The trace and eigenvalue difference give
$$
 2N(1/6-\lambda_{\min}G)=|Z|-T.
$$
Use $t$ for the source height. A ring of height $z$ integrates the trace exactly in longitude. The longitudinal mean for a single pulsar before subtracting $1/3$ is
$$
 B(z,t)=(1+zt)^2/4+w(z)w(t)/8.
$$
Write $J(z,t)$ for the longitudinal mean of $F^2$, using the letter $J$ with arguments to distinguish it from the number of bands per side. For $-1<t<1$ its two branches are
$$
\begin{aligned}
 J_-(z,t)&=\frac{(1-t)^2}{8(1+t)^2}
  [(3t^2+12t+15)z^2+4(t+4)z+3-4t-t^2],\quad z\le t,\\
 J_+(z,t)&=J_-(-z,-t),\qquad z\ge t .
\end{aligned}
$$
They agree at $z=t$ and satisfy
$$
 J_--J_+=4(z-t)/w(t)-12t(z-t)^2/w(t)^2.                           \tag{2}
$$
Their combined integral over $[-1,1]$ is zero. In fact also
$$
 \int_{-1}^1 P_2(z)J(z,t)\,dz=0                                   \tag{3}
$$
because in source-centered coordinates a polynomial of degree two has no fourth azimuthal mode, while $F^2$ is a fourth mode.

For any height function $f$, use all bands in global height to define
$$
 \mathcal Q_N f=\sum_j m_j f(z_j)-\tfrac N2\int_{-1}^1 f(z)\,dz .
$$
Then $T=\mathcal Q_N B$ and $Z=H_0+\sum E_j$ where $H_0=\mathcal Q_N J$ and $E_j$ is the error from replacing the continuous ring of mass $m_j$ by its finite set of longitudes.

\newpage

## The error disk of a ring

We use the Fourier identity of Sections 7–8 of the original note and Ma's displaced disk. Reflect $(z,t)$ to $(-z,-t)$ if necessary so $z\le t$, and use the transformed heights in this paragraph. Put
$$
 x=\operatorname{arctanh}t-\operatorname{arctanh}z,\quad
 s_0=mx,\quad q=e^{-s_0},\quad Q=q e^{i\psi}
$$
for the count $m$ and a real phase $\psi$. For $x>0$ the error is
$$
 E=4m\sinh^2 x\,\frac{w(z)}{w(t)}
       \frac{Q}{1-Q}\left(\frac{m}{1-Q}-\coth x-2t\right).           \tag{4}
$$
To recall the identity, set $a=\sqrt{(1-t)/(1+t)}$, $b=\sqrt{(1-z)/(1+z)}$. For longitude factor $\xi$ relative to the source the squared response is
$$
 \frac{(b\xi-a)^2(\xi+ab)^4}
 {\xi^2(b-a\xi)^2(1+b^2)^2(1+a^2)^2}.
$$
Expanding the inverse square gives constant coefficient $J_-$ and, for $l\ge4$, coefficient $4\sinh^2 x\,[w(z)/w(t)]e^{-lx}(l-\coth x-2t)$. Negative modes below $-2$ are absent. Summing over positive multiples of $m$ gives (4). At $x=0$ the factors cancel off coincidences and the error vanishes. At either source pole $Z=0$ because each count exceeds four.

With $\mathcal H(v)=\sinh(v)/v$, define
$$
 U=x\coth x+2tx,\qquad A=\frac{w(z)}{w(t)}
        \left(\frac{\mathcal H(x)}{\mathcal H(s_0)}\right)^2 .
$$
Use continuous values at zero throughout. For $x>0$, $v=(Q/q-q)/(1-Q)$ has unit modulus. Substituting $1/(1-Q)=(1+qv)/(1-q^2)$ gives
$$
 E=C+A[2(\cosh s_0-U\mathcal H(s_0))v+v^2],\qquad
 C=A[1-2U\mathcal H(s_0)e^{-s_0}].
$$
Thus $|E-C|\le L=A[1+2|\cosh s_0-U\mathcal H(s_0)|]$. At zero this closed disk contains zero. In bounding $|Z|$ we use $|H_0+\sum C|+\sum L$ for retained rings, plus absolute errors for the rest.

\newpage

# 3. The smooth correction

For a band with midpoint $b$, width $h$, count $m$ and ordinary shifted node $b+\lambda(b)/N$, its contribution to $\mathcal Q_N f$ for a quadratic is exactly
$$
 \frac h2\lambda(b) f'(b)-\frac{Nh^3}{48} f''
           +\frac{h\lambda(b)^2}{4N}f''.                           \tag{5}
$$
On a band of index $j$ from its own pole we have uniformly
$$
 h=O(j/N),\qquad Nh^2=16w(b)+O\big(w(b)/\sqrt N+j/N\big).            \tag{6}
$$
Indeed the unrounded width is $2\sin((j-1/2)\theta)\sin(\theta/2)$, the rounding changes it by $O(1/N)$, $N\theta^2=16+O(N^{-1/2})$ and $b$ differs from $\cos((j-1/2)\theta)$ by $O(1/N)$. The first two bands satisfy the same estimates. For fixed bounded quadratic coefficients the exceptional node shifts affect the sum by $O(1/N)$.

Consequently for quadratics with bounded coefficients we obtain, uniformly,
$$
 \mathcal Q_N f=\frac12\int\lambda f'-\frac13\int w f''+o(1)
               =\int zw(z) f'(z)\,dz+o(1),                       \tag{7}
$$
where integrals run from $-1$ to 1. This uses midpoint sums, (6) and integration by parts. The term $4z/3$ in (1) cancels the unshifted midpoint error for smooth functions. Applying (7) with $B_z=t/2+P_2(t)z/2$ gives
$$
 T=\frac{2}{15}P_2(t)+o(1),                                     \tag{8}
$$
including the polar directions. This is the role of the remaining shift.

It suffices now to analyze arbitrary sequences of source directions along subsequences. Choose the nearer pole as north by reflection so $0\le t<1$ for nonpolar sources. The count discrepancy at the equator is harmless. Put $Y=N(1-t)/2$. We consider $Y\to\infty$ and $Y$ tending to a finite limit separately.

\newpage

# 4. Growing indices

Suppose $Y\to\infty$. Let $j_*$ be the index of the source band from the nearer pole, counting the next band too if it lies across the equator. Then $j_*\asymp\sqrt Y\to\infty$, $w(t)\asymp j_*^2/N$ and $h_*/w(t)=O(1/j_*)$ for its width $h_*$. Extend $J_-$ across this one band. Use each actual branch on all other bands.

The combined smooth contributions from (5) are
$$
 \frac12\int\lambda J_z-\frac13\int w J_{zz}+o(1),                 \tag{9}
$$
where derivatives are ordinary derivatives on the two open pieces. Here are uniform estimates for this assertion.

* On $z\le t$, $J_-$ has bounded coefficients, including in the extended band, so (5)–(6) suffice.
* On $z\ge t$, put $d=1-t\asymp j_*^2/N$. From (2), the derivatives of $J_+$ satisfy $|J_z|=O(1/d)$ and $|J_{zz}|=O(1/d^2)$. The total length is $d$, the maximum width $O(j_*/N)$ and $w=O(d)$. Replacing $Nh^2$ via (6) in the second term costs $O(N^{-1/2}+1/j_*)$ after summation. Replacing midpoint values by integrals in the first two terms costs $O((j_*/N)/d)=O(1/j_*)$ by the derivative bounds. The last term costs $O(1/(Nd))$. The exceptional first two rings have bounded counts and their changed shifts cost $O(1/(Nd))$. These estimates also apply at the equator using bounded derivatives there.
* Changing the smooth integral back to its correct branch within the source band costs $O(h_*/d)$.

The jump in $J_z$ from left to right at $t$ is $-4/w(t)$. Thus $\int w J_{zz}=4+2\int zJ_z$. Expression (9) is
$$
 -4/3+\int zw J_z+o(1)=-4/3+o(1),
$$
using continuity of $J$ and (3). This contribution persists even when $t$ approaches one with $Y\to\infty$.

\newpage

## Residual at the source

Let $\xi$ be the fraction of the source band traversed from its north edge to the source in height. The node fraction tends to $1/2$ since $Nh_*\to\infty$. The correction to the extended polynomial on this band is, by (2),
$$
 -\frac{4m_* h_*}{w(t)}
       \big[(\xi-1/2)_+-\xi^2/2+o(1)\big].
$$
The quadratic part costs $O(m_* h_*^2/w(t)^2)=o(1)$. By (6), $m_*h_*/w(t)\to8$. Thus
$$
 H_0=-4/3+16\min(\xi,1-\xi)^2+o(1).
$$

Choose the ring at or immediately above the source as reference, continuing the indexing through the equator. Write $v$ for the limiting fraction of the distance down to the next ring measured in height, after further extraction. At an exact ring either adjacent interval can be used. All widths and counts at bounded offsets have ratios tending to one by the rounded sine formula. Hence $v$ is the limit of $\xi+1/2$ reduced modulo one, with either endpoint allowed. The limit of the height error becomes
$$
 H_{\rm bulk}=16(v-1/2)^2-4/3.                                    \tag{10}
$$
For a ring $k$ steps down from the reference, $x\to0$, $s_0\to8|k-v|$ by the mean value theorem, $U\to1$ and $w(z)/w(t)\to1$. Thus all parameters of the error disks have a common limiting prescription depending only on $v$ and $k$. We retain $-4\le k\le4$.

The bound (8) in this regime gives $T\ge-1/15+o(1)$. The comparison takes the worst possible trace over the full hemisphere, even though the longitude phases may be correlated between rings.


\newpage

# 5. Fixed polar limits

Now let $Y$ tend to a finite limit, also denoted $Y$. The trace tends to $2/15$. At fixed $j$ the limiting parameters are
$$
\begin{array}{c|ccc}
 j&1&2&j\ge3\\ \hline
 m_j&5&11&8j-4\\
 d_j=\lim N(1-z_j)/2&9/5&101/10&4(j^2-j+1/3).
\end{array}
$$
Indeed in the ordinary rule the shift decreases the scaled midpoint by $2/3$ at the pole.

Extend $J_-$ to the entire interval. Its coefficients are $O((1-t)^2)$, so its quadrature error tends to zero by (5)–(7). For $Y>0$ the correction $(J_+-J_-)\mathbf1_{\{z>t\}}$ in scaled height $d=N(1-z)/2$ tends, by (2), to
$$
 (1-d/Y)(1-3d/Y)\mathbf1_{\{d<Y\}}.
$$
Its limiting integral in $d$ is zero. These terms are uniformly bounded on an interval of bounded length, and only boundedly many nodes enter. Therefore for $d_n\le Y\le d_{n+1}$, with $d_0=0$,
$$
 H_{\rm pole}=\lim H_0=\sum_{j=1}^n m_j(1-d_j/Y)(1-3d_j/Y).        \tag{11}
$$
For $Y=0$ take zero since the interval length tends to zero and eventually contains no nodes.

For $Y>0$ define the signed quantity $X_j=\tfrac12\log(d_j/Y)$. In the limiting ring disk use
$$
 x=|X_j|,\qquad s_0=m_j|X_j|,\qquad
 U=X_j\coth X_j+2X_j,\qquad w(z)/w(t)\ \longrightarrow\ e^{2X_j}.
$$
This accounts for the reflection in Section 2 when a ring is closer to the pole than the source. For $Y=0$ every fixed ring error tends to zero by the decay bound below. For $0\le n\le15$ retain $1\le j\le n+4$. For $n\ge16$ retain $j=n+k$ with $-4\le k\le4$.

\newpage

## Compactifying the remaining polar intervals

For $n\ge16$ write $y=1/n$, $v=(Y-d_n)/(d_{n+1}-d_n)$ and
$$
 u=Y/(4n^2)=1+(2v-1)y+y^2/3 .
$$
Then (11) is
$$
 \frac{1}{u^2}\left[
 16(v-1/2)^2-\frac43+\frac{32v-16}{3}y-\frac{y^2}{10}
 +\frac{83(1-2v)}{30}y^3+\frac{218557}{14400}y^4\right].           \tag{12}
$$
One way to verify this identity is to difference the following three prefix sums in $n$ and check the initial value at 2:
$$
 \sum_{j=1}^n m_j=4n^2,\qquad
 \sum_{j=1}^n m_jd_j=\frac83n^2(3n^2-1)+\frac{83}{30},
$$
$$
 \sum_{j=1}^n m_jd_j^2=\frac{64}{9}n^2(3n^4-3n^2+1)+\frac{77279}{900}.
$$
For $k$ in the retained range let
$$
 W=2(k-v)+(k^2-k)y,\quad a=\frac{W}{2u+yW},\quad z_*=ya.
$$
Then the disk parameters can be evaluated without division by $y$:
$$
 X_{n+k}=\operatorname{arctanh}z_*,\qquad
 s_0=(8+(8k-4)y)|a|\,\frac{\operatorname{arctanh} z_*}{z_*}.
$$
Indeed $z_*=(d_{n+k}-Y)/(d_{n+k}+Y)$ and the sign of $a$ is nonnegative for $k\ge1$ and nonpositive otherwise. These formulas extend continuously to $y=0$ with the removable quotient set to one. At $y=0$ the height term and disk parameters agree exactly with (10) and its ring limits, including both interval endpoints.

\newpage

# 6. Controlling distant rings

For $s_0\ge3$ use
$$
 |E|\le g_\alpha(s_0),\qquad g_\alpha(r)=8r^2 e^{-\alpha r},
 \qquad\alpha=1-4/m.                                               \tag{13}
$$
If $w(z)/w(t)\le1$ one may take $\alpha=1-2/m$, and if this ratio is $e^{-2x}$ one may take $\alpha=1$. To see this, factor $4s_0^2\mathcal H(x)^2 w(z)Q/[w(t)(1-Q)^2]$ out of (4). The remaining factor has modulus at most $1+3|1-Q|/m$, since
$$
 |\coth x-1/x|\le1,\qquad
 |1-(1-Q)/s_0|\le1
$$
by $|1-Q|^2\le2(1-\Re Q)$. Use $\mathcal H(x)\le e^x$, $w(z)/w(t)\le e^{2x}$ and
$4(|1-Q|^{-2}+(3/m)|1-Q|^{-1})\le4(1+3/5)/(1-e^{-3})^2<8$. The same estimates apply in the limits. For bounded $s_0$ the continuous disk formula gives a uniform bound.

## Passing to the limits

The errors at large index offsets are uniformly summable. To see this, use the coordinate
$$
 u_*(z)=\begin{cases}
 J\sqrt{1-z},& z\ge0,\\
 2J-J\sqrt{1+z},& z<0.
 \end{cases}
$$
Its distance to the nearer end on a ring of index $j$ from its own pole is $p\le Cj$. At the nominal boundaries this distance is $\sqrt2 J\sin(j\theta/2)$. The derivative of this expression in $j$ is bounded above and away from zero on $[0,J]$, and rounding changes the coordinate by $O(J/\sqrt N)=O(1)$. Thus the coordinate separation $D$ between source and ring is at least $c|k|-O(1)$ for index offset $k$ along the full sequence of bands. One may count from the source band or the preceding ring in height order, since the indices differ by at most one.

\newpage

The absolute derivative of $\operatorname{arctanh}z$ in this coordinate is at least the reciprocal distance to the nearer end. Integrating from the ring towards the source gives $x\ge\log(1+D/p)$. For $j\ge2$ we have $m\ge3j$ and $m\ge9$, so
$$
 s_0\ge3j\log(1+D/(Cj))\ge6\log(1+D/(2C)).
$$
The second inequality follows by monotonicity in $j$. Equation (13) with $\alpha=1/2$ supplies a summable majorant of order $\log^2(2+|k|)/(1+|k|)^3$. The two rings with $j=1$ can be handled separately. If their offsets tend to infinity then $s_0\to\infty$, so their errors vanish even with $\alpha=1/5$. This justifies bounding omitted errors by sums of their limiting upper bounds, including when a bounded polar distance tends to zero.

## A numerical allowance in the limits

We claim a total omitted error below $1/1000$. The following estimates use $g_\alpha$ on its decreasing range.

* In the bulk, for $|k|=\ell\ge5$ we have $s_0\ge8(\ell-1)$. For the fixed polar upper-index tail $j=n+\ell$, $\ell\ge5$, one has $\sqrt{d_j}/2\ge j-1/2$ and $\sqrt{Y}/2\le n+1$. Thus $s_0\ge8(\ell-3/2)$ by $\log(A/B)\ge(A-B)/A$ for $A\ge B>0$. Since $m_j\ge36$, use $g_{4/5}$ in both cases. The ratio of successive bounds from 28 in steps of 8 is below $1/2$. Allow $4g_{4/5}(28)$ in total.
* A lower-index tail remains in the fixed polar regime only for $n\ge16$. The height ratio is $e^{-2x}$, so use $g_1$. For $j=1,2$, $\sqrt Y/2\ge n-1/2\ge15.5$, whence $s_0>15,24$ respectively. Allow $g_1(15)+g_1(24)$.

\newpage

* For the remaining $3\le j=n-\ell$, $\ell\ge5$, use $\sqrt{d_j}/2\le j$ and
$$
 s_0\ge8(j-1/2)\log(1+(\ell-1/2)/j)
      \ge20\log((\ell+5/2)/3)
$$
by monotonicity of $j\log(1+c/j)$ and $j-1/2\ge5j/6$. For $w=(\ell+5/2)/3$ we have $\log^2 w\le w^2/7$ by maximizing $\log w/w$. Consequently $g_1(s_0)\le (3200/7)w^{-18}$. With $w_0=5/2$ the sum is at most $(3200/7)w_0^{-18}(1+3w_0/17)$ by integral comparison.

The sum of these allowances is below $1/1000$, as checked in the certificate.

# 7. Interval certificate and conclusion

The accompanying [verify.py](verify.py) checks the retained bound $|H+\sum C|+\sum L$, using $H$ from (10) or (11). It uses 112-bit Arb interval arithmetic. Case $-1$ uses $y=0$, case 16 uses $0\le y\le1/16$, both with $0\le v\le1$. Cases 1–15 use (11) in the corresponding interval with linear interpolation in $Y$. In case 0 use $v=\tfrac12\log(d_1/Y)$, checking $0\le v\le20$. Above 20 each of the four retained rings has $s_0\ge100$, so use $4g_{1/5}(100)$ in place of the retained bound. The height term there is zero.

For the removable functions $\sinh x/x$, $x/\tanh x$, $\operatorname{arctanh}x/x$ the checker uses monotonicity in absolute value on their domains, directly by differentiation. Failed tests trigger bisection of the larger coordinate width. Inconclusive boxes at the depth limit cause failure. The retained bounds are below $78/25$ for the bulk and $83/25$ for fixed polar limits. Thus on either type of subsequence, using (8),
$$
 \limsup (|Z|-T)\le\max\{78/25+1/15,\ 83/25-2/15\}+1/1000 .
$$
The source poles themselves satisfy the bound by (8) and vanishing $Z$. Applying the argument to directions within $o(1)$ of the supremum, and dividing by two, proves the theorem.
