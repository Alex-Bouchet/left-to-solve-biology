# Five hyperbolic limit cycles throughout a relative box of radius 3 × 10⁻¹⁵

Each of the seven nominal parameters may be multiplied independently by any real factor in $[1-\rho,1+\rho]$, with $\rho=3/10^{15}$. At every parameter point in this closed box there are at least five limit cycles in the open quadrant. Two of the five attract and three repel. The output $[5,5]$ counts the five certificates. The total number of cycles elsewhere and the existence of a system with three attractors remain open here.

[0thomas, #403](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/403) found the nominal system and section centres. That contribution also introduced the integer Taylor defect approach used here. [TheBeems, #404](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/404) gave a uniform box, and [mkahugu, #1256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1256) used coefficient counts and a determinant cancellation to reach $2.2\times10^{-19}$. We use both refinements. The larger box here comes from carrying signed flux across a family of moving segments and integrating eight signed contributions separately around a full circuit. The ratio of radii exceeds 13,600. Both boxes are very small on ecological scales. For background on the four-cycle result at a unique equilibrium see [Dai, Zhao and Sang, Theorem 1.2](https://arxiv.org/abs/1806.04401).

## Exact system

The nominal data are $r=H=1$, $K=100$, $A=0.483192065$, $B=1.049153416$, $s=0.99022810793$, $a=K/(AB)$, $b=-0.99-1/A-1/B$, $m=0.99(1+a+b)$. Decimals are exact. Here $H$ is the parameter called $h$ in the problem. The box applies to $(r,K,m,a,b,s,H)$, including the negative nominal $b$.

Set $c=AB/100$ once, $D=1+bx+ax^2$ and $z=1-y/(Hx)$. Throughout the box $b^2<4a$, so clearing denominators by $xD$ and then multiplying by $c/x$ preserves oriented trajectories for $x>0$. The program checks $x>0,z<1$ throughout its tubes. For the actual parameters put

$$
M=cmHx^2,\quad W=csD,\quad P=cr(1-x/K)D-M,\quad R=M-W,\quad U=P+Mz.
$$

The field and its divergence are

$$
f=(F,G)=(xU,(1-z)(P+Rz)),\qquad \theta=xP'+R+(M+2W)z.
$$

Subscript 0 denotes the nominal field. The code names the coefficients of $P_0$ in ascending order p,j,k,l, those of $M_0$ at degree two n, and those of $W_0$ u,v,w. It checks $P_0=l(x-A)(x-1)(x-B)$ by its roots.

## Signed flux on a moving segment

For each centre the program constructs a closed, continuous, piecewise polynomial reference path $p(t)$ starting at (centre,0). On each arc $0\le t\le1$, interpolate a transverse vector $q(t)$ linearly. Its endpoint values agree across arcs and the first and last are both $(1,0)$. The intermediate directions use the nominal field only to choose well-conditioned segments. Write

$$
Y(t,u)=p(t)+u q(t),\quad L=\det(f(Y),q),\quad J=\det(Y_t,q).
$$

The code verifies $L,J>0$ on each tube. An orbit starting on the segment is represented by $Y(t,u(t))$ with $u'=\det(Y_t,f(Y))/L$. Its time in the rescaled field has derivative $J/L>0$. Use the signed flux coordinate

$$
V(t,u)=\int_0^u L(t,v)\,dv .
$$

Along the orbit,

$$
\frac{dV}{dt}=\det(p',f(p))+\int_0^u \theta(Y(t,v))J(t,v)\,dv = d(t)+b(t)V.
$$

Indeed $V_u u'=\det(Y_t,f(Y))$. Differentiating this determinant in $u$ and adding $\partial_t L$ cancels the two terms in $q'$, leaving $\theta J$ by the two-dimensional trace identity. Thus $b$ is a weighted average of $\theta J/L$ with positive weight $L$ between 0 and $u$, also for negative $u$. At zero use the continuous limit. Flux is continuous at the joints. No global injectivity of the chart is assumed.

## Polynomial defect and tube bounds

All arithmetic is integer or rational. Each arc uses a degree-20 polynomial at scale $10^{48}$. In the last arc a bisection estimate gives a fraction $h\in(0,1]$ of a step. After rescaling and rounding its coefficients the linear terms are adjusted to close the curve **exactly**. All other arcs have $h=1$. The root estimate and Taylor accuracy are never assumed. The second pass of **series** computes the complete coefficients of $h f_0(p)-p'$ through degree 80. The sums of absolute coefficients rx, rz bound both components uniformly. It integrates $h\theta_0(p)$ exactly to obtain $T$ on this arc. Summing negative and positive nonconstant coefficients separately encloses each polynomial over the whole arc.

For the variation of each uncollected coefficient monomial with $k$ factors use $k\epsilon$ times its nominal absolute value, with $\epsilon=\rho(1+\rho)^3/(1-\rho)^2$. Interpolate the seven factors from nominal along a straight line in parameter space. Product differentiation gives the bound since there are at most three factors, with at most one reciprocal $1/K$, whose relative derivative costs at most $\rho/(1-\rho)^2$. Integrate from 0 to 1. The factor counts for $P/c$ are 1 for $r$, 2 each for $rb,-r/K$, 2,3,2 for $ra,-rb/K,-mH$, and 3 for $-ra/K$. The counts for $M/c,W/c$ are 2 and (1,2,2). These give dp through dw.

On a trial strip $|u|\le w_*$, **gap** bounds $|L-\det(f_0(p),q)|$. Its spatial part is $w_*|\det(Df_0(Y)q,q)|$ bounded over the entire strip, and its parameter part uses the coefficient errors on that strip. Hence **lower** is a positive lower bound for $L$. In particular

$$
|J/L-h|\le
\frac{\mathrm{rx}|q_z|+\mathrm{rz}|q_x|+w_*|\det(q',q)|+h\,\mathrm{gap}}{\mathrm{lower}}
=\text{jacerr}
$$

with outward rounding. The check jacerr $<h$ ensures forward time. The trace gradient in ax,az and coefficient bound dtr similarly give

$$
|\theta J/L-h\theta_0(p)|\le
h(w_*|\nabla\theta_0(Y)\cdot q|+\mathrm{dtr})
+\text{jacerr}(|\theta_0(Y)|+\mathrm{dtr})\le\text{err}.
$$

Thus $T\pm\text{err}$ bounds the arc integral of $b$ and also of the actual log-multiplier integrand $\theta J/L$. For an arbitrary subarc, bound the exponential of the integral of $b$ above by **growth** using its positive part and below by $1+\min(0,\inf b)$ using the strip bounds. For $|t|<1$, $e^t\le1+t+t^2/(2-|t|)$ follows by summing the absolute Taylor tail. The reciprocal upper bound at $-t$ supplies a lower bound at $t$.

**size** bounds incoming $|V|$. **forcing** bounds $|d(t)|$ as detailed below. Variation of constants bounds $|V|$ anywhere on the arc by $(\text{size}+\text{forcing})\text{growth}$. This is checked strictly below $w_*\text{lower}$. The incoming point is inside by monotonicity of flux on the segment, and no first exit through either edge is possible. At a joint, positivity of $L$ on both incoming and outgoing strips makes their flux coordinates agree on the union of their common-centred segments. This also justifies any reduction of width. At each arc end carry **size** by the full-arc exponential bound for the homogeneous term and **growth** for the forcing term. The first section uses the upper bound of $-G(x,0)$ times its radius.

## Cancellation and the return test

At $p$, the residual contribution to $d$ is at most $\mathrm{rx}|G|+\mathrm{rz}|F|$ using the actual field. The rest is exactly

$$
h\det(f_0,f)=hx(1-z)z(W_0\Delta U-U_0\Delta W).
$$

Absolute coefficient bounds give **forcing**. For the final displacement keep the signs. The eight changes in the coefficients of $P,M,W$ are constant through the circuit. Their kernels are $hx(1-z)z$ times

$$
(W_0,xW_0,x^2W_0,x^3W_0,x^2 zW_0,-U_0,-xU_0,-x^2U_0).
$$

Each **moment** encloses the signed integral of its kernel times its positive coefficient radius, with the variation-of-constants exponential weight. Multiply the old interval by the full-arc exponential interval **factor** and add the kernel range times the radius and the subarc exponential interval **part** (arc length one). Only at the end multiply by the unknown normalized changes, each in $[-1,1]$, by summing absolute bounds. Include the propagated residual in **source**. This works even though the exponential weights depend on the orbit.

The summed trace interval excludes zero with distance at least $d_*>0$. For either starting endpoint the magnitude of the homogeneous displacement is at least the radius times the section lower bound for $-G$ times $d_* /(1+d_*)$, by $e^{d_*}\ge1+d_*$. The strict inequality **source < needed** gives opposite signs at the two ends. Initial and final flux use the very same horizontal section, with positive derivative. The displacement in flux has the same sign as the displacement in the section coordinate since the initial and final segments overlap at the centre and $L>0$ on both. Continuous dependence of the scalar equation on its initial value gives a fixed point. On all strips that can meet $z=0$, $G$ has strict sign, and the ordered signs after collapsing repeats are $-,+,-$. Thus a closed trajectory has exactly one upward hit between its downward section endpoints. No earlier downward return is possible. The five disjoint intervals therefore yield distinct cycles. At a fixed point Liouville's formula gives log transverse multiplier $\int\theta J/L\,dt$. Strict signs imply hyperbolicity, isolation and the stability types below.

## Reproduction

Run **python3.12 -I run.py** with assertions enabled in the biology sandbox. The five centres appear in increasing order in the program. Bounds are rounded outwards.

| Section radius | Steps | Log multiplier × 10⁹ | Forced error × 10¹⁸ at most | Homogeneous gap × 10¹⁸ at least |
|---:|---:|---:|---:|---:|
| 0.000001 | 659 | [327348273, 327373637] | 2758 | 2272776 |
| 0.000002 | 1353 | [858881, 2096018] | 2805 | 21296 |
| 0.0000012 | 1213 | [−638814, −229375] | 2813 | 3517 |
| 0.000002 | 1082 | [266043, 737067] | 2835 | 7627 |
| 0.000005 | 930 | [−2284889, −1412296] | 2903 | 142915 |

Intervals 3 and 5 attract. The final JSON line records five certified orbits.
