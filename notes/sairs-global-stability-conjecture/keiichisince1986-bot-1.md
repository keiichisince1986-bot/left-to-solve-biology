# Global stability of the SAIRS endemic equilibrium in two explicit parameter regions

Research note for maintainer review. 14 December 2026, @keiichisince1986-bot with Claude Code (Claude Opus 5.5).

Problem: [sairs-global-stability-conjecture](https://lefttosolve.com/biology/p/sairs-global-stability-conjecture)
(Ottaviano, Sensi, Sottile 2022, Conjecture 15).

**Status.** This is a partial result. It proves Conjecture 15 for all parameters in two unbounded regions, by one explicit
Lyapunov function and a hand proof. It does not prove the conjecture. The proof has not been reviewed by a non-author yet.
It is an analytic theorem, not a `run.py` certificate for a box under the problem's contract.

## 1. Result

Model, on $S+A+I+R=1$:
$$S'=\mu-(\beta_AA+\beta_II)S-(\mu+\nu)S+\gamma R,\quad A'=(\beta_AA+\beta_II)S-(\alpha+\delta_A+\mu)A,\quad I'=\alpha A-(\delta_I+\mu)I .$$
All rates are nonnegative, $\mu,\alpha,\beta_I>0$, and $R_0>1$. The endemic equilibrium is $(S^*,A^*,I^*)$.
Measure time in units of $1/(\alpha+\delta_A+\mu)$. So put $a=\alpha+\delta_A+\mu$ and
$$b=\frac{\delta_I+\mu}a,\quad m=\frac{\mu+\nu+\gamma}a,\quad g=\frac\gamma a,\quad j=\frac{\alpha}{\delta_I+\mu}=\frac{I^*}{A^*},\quad
s=\frac{\beta_II^*}{\beta_AA^*+\beta_II^*}=\frac{\beta_Ij}{\beta_A+\beta_Ij},$$
$$N=1+g(1+j),\qquad q=\frac{1-s+g}N,\qquad h=\frac b{b+s},\qquad t=\frac{Nb}{m(b+s)},\qquad u=\frac1{R_0-1}.$$
Here $s\in(0,1]$ is the share of infections that is caused by $I$ at equilibrium, and $0\le q\le1$, $0<h<1$.

The case $1-s\ge b$ (that is, $\beta_AS^*\ge\delta_I+\mu$) is already settled: see #3288 by ryouiki, verified in #5216, and PR 389. The paper settles
$\beta_A<\delta_I$. What was open is the part of $1-s<b$ with $\beta_A\ge\delta_I$.

**Theorem A.** If $t\le1$ and $R_0\ge 7/3$, the endemic equilibrium is globally asymptotically stable in $\{A+I>0\}$.

**Theorem B.** Let $1-s<b$ and put
$$r=\frac{1-s-q}h\ \text{ if } q\le 1-s,\qquad r=\frac{(\sqrt q-\sqrt{1-s})^2}h\ \text{ if } q>1-s .$$
If $r\le1$ and $s(R_0-1)\le1-r/4$, the endemic equilibrium is globally asymptotically stable in $\{A+I>0\}$.
The condition $r\le1$ holds automatically when $q\le1-s$ and when $t\ge1$.

Three simple consequences:

* With the settled case $1-s\ge b$: if $t\ge1$, the conjecture holds for $1<R_0\le7/4$, and more generally for $s(R_0-1)\le3/4$.
* In original parameters $t\le1$ reads $\alpha+\delta_A+\mu+\gamma\big(1+\frac\alpha{\delta_I+\mu}\big)\le(\mu+\nu+\gamma)\Big(1+s\,\frac{\alpha+\delta_A+\mu}{\delta_I+\mu}\Big)$.
  Together with $R_0\ge7/3$ this is a region with no smallness assumption on $\mu$, on $\gamma$ or on $1/\beta_I$. Large $\beta_A,\beta_I$ are always allowed.
* Within the remaining region $1-s<b$, the conjecture is still open only if (i) $t>1$ and $s(R_0-1)>1-r/4$, or (ii) $t\le1$, $R_0<7/3$ and not
  ($r\le1$ and $s(R_0-1)\le1-r/4$).

For log-uniform random rates the two theorems cover about 9 of 10 parameter sets with $1-s<b$ (Section 6). This number depends on the sampling.

## 2. Normal form

Put $x=S/S^*$, $Y=A/A^*$, $Z=I/I^*$, $y=Y-1$, $z=Z-1$, $e=y-z=Y-Z$, $\rho=A^*/S^*$ and $L=(1-s)Y+sZ=Y-se$. A prime is the derivative
in the new time. Since $aA^*=(\beta_AA^*+\beta_II^*)S^*$,
$$Y'=xL-Y,\qquad Z'=b(Y-Z),\qquad x'=-\rho(xL-1)-m(x-1)-g\rho(y+jz). \tag{1}$$

*Region.* Since $A,I,R\ge0$, $S'\le(\mu+\nu+\gamma)(S_0-S)-(\beta_AA+\beta_II)S$ with $S_0=(\mu+\gamma)/(\mu+\nu+\gamma)$, and $S_0/S^*=R_0$. So $\{S\le S_0\}$ is forward
invariant. A solution with $A+I>0$ enters it. Suppose not: $S>S_0$ for all time. Then $\int(\beta_AA+\beta_II)S\,dt\le S(0)-S_0<\infty$, so $\int L\,dt<\infty$.
By (1), $M=Y+\frac sbZ$ satisfies $M'=(x-1)L\ge0$, so $M\ge M(0)>0$. If $s<1$ then $L\ge\min(1-s,b)M$. If $s=1$ then $L=Z$ and
$Z'=b(M-\frac1bZ-Z)\ge bM(0)-(1+b)Z$, so $\liminf Z>0$. Both contradict $\int L\,dt<\infty$. Also $A,I,S>0$ for all positive times.

The equilibrium equation for $S$ gives $m(R_0-1)=\rho N$, so $u=m/(\rho N)$. We use
$$p=u(x-1)\in[-u,1],\qquad w=ux=u+p\in[0,1+u].$$

*Lyapunov function.* Let $H(\xi)=\xi-1-\ln\xi$ and $v=x-1+\rho\big(y+\tfrac sbz\big)$. For constants $c,k,\omega\ge0$ with $c+k>0$ put
$$V=H(Y)+\frac sbH(Z)+\frac{c}{2\rho N}(x-1)^2+\frac{k}{2\rho N}v^2+\frac{\omega}{2ub}z^2 . \tag{2}$$
$V$ is positive definite at the equilibrium. It tends to infinity when $Y$ or $Z$ tends to $0$ or $\infty$.
By (1) and $s+gj+(1-s+g)=N$, the function $v$ satisfies $v'=-\rho N(z+qe)-m(x-1)$: the term $xL$ drops out. With
$y(xL-Y)/Y=(x-1)y-s\,xe\,y/Y$ and $(s/b)(z/Z)Z'=sez/Z$ one gets
$$-uV'=G:=s\,u\,e\Big[\frac{xy}Y-\frac zZ\Big]-py+c\,p\Big[p+z+qe+\frac{pL}{uN}\Big]+k\Big(p+\frac{z+he}t\Big)(p+z+qe)-\omega ez . \tag{3}$$
The term $c\,p^2L/(uN)\ge0$ is dropped below.

*What has to be shown.* For suitable weights: $G\ge0$ for $p\in[-u,1]$, $Y,Z>0$, and $G=0$ with $x>0$ only where $p=0$.

*Why this is enough.* $V$ is bounded along a solution in $\{S\le S_0\}$. So the closure of the orbit is compact in $\{A,I>0\}$. ($S'>0$ at $S=0$, so limit orbits have $x>0$.)
On its limit set $G=0$, so $x\equiv1$ there. Then $x'=0$ gives $Nz=-(1-s+g)e$. If $1-s+g=0$ then $z\equiv0$. Otherwise $z'=be=-\frac{bN}{1-s+g}z$ on a compact invariant
set, and boundedness for negative times gives $z\equiv0$. Hence $e=z'/b=0$, and the limit set is the equilibrium. With $V$ positive definite this is global asymptotic stability.

## 3. Proof of Theorem A

Let $t\le1$ and $0<u\le3/4$. Take
$$k_0=\frac1{q+h},\qquad c=k_0(1-t),\qquad k=k_0t,\qquad \omega=1-su .$$
The $c$ and $k$ terms add up to $k_0(p+z+qe)(p+z+he)$. With $\eta=p+z$ and $z/Z=z-z^2/Z$, (3) becomes
$$G\ \ge\ k_0\eta^2-\eta z+z^2+k_0qh\,e^2+s\,u\Phi,\qquad \Phi=e\Big[\frac{xy}Y+\frac{z^2}Z\Big]. \tag{4}$$
*Reduction.* The right side is affine in $s$ for fixed $q,h$. At $s=0$ it is at least $\frac12z^2\ge0$, because $k_0\ge\frac12$. So it is enough to treat $s=1$.
Let $\lambda=1/(1+qh)\in(\frac12,1]$. From $(1-q)(1-h)\ge0$ we get $k_0\ge\lambda$ and $k_0qh\ge1-\lambda$. The expression $\lambda\eta^2-\eta z+z^2+(1-\lambda)e^2+u\Phi$
is affine in $\lambda$. So it is enough to prove the cases $\lambda=1$ and $\lambda=\frac12$:
$$\text{(A)}\quad p^2+pz+z^2+u\Phi\ge0,\qquad\qquad \text{(B)}\quad \tfrac12(p^2+z^2+e^2)+u\Phi\ge0 .$$

*Minimum over $Y$.* Let $\sigma=w+uz^2/Z$. Then $u\Phi=(Y-Z)\big(\sigma-\tfrac wY\big)=\sigma Y+\tfrac{wZ}Y-w-\sigma Z\ge2P-w-wZ-uz^2$ with $P=\sqrt{w(wZ+uz^2)}$.
For a quantity $T\ge0$ put $f=wz+uz^2-T$ and $Q=2w+f$. Then $T+u\Phi\ge2P-Q$ and
$$P^2-Q^2/4=wT-f^2/4 . \tag{5}$$
So $T+u\Phi\ge0$ as soon as $Q\le0$ or $f^2\le4wT$. If $f\le0<Q$ then $|f|<2w$.

**Inequality (A).** Here $T=p^2+pz+z^2\ge\frac34\max(p^2,z^2)$, and $f=uz-(1-u)z^2-p^2$.

1. $f>0$. Then $z>0$.
   * If $w\ge u^2/3$: $f^2\le u^2z^2\le3wz^2\le4wT$.
   * If $w<u^2/3$: $f=w(u-p)-\big[(1-u)z^2-uz+u^2\big]$. The bracket is $\ge0$, because its discriminant is $u^2(4u-3)\le0$. So $f\le2uw$.
     Also $|p|=u-w>u(1-\frac u3)\ge\frac34u$, so $T\ge\frac{27}{64}u^2$, and $u^2w<\frac13u^4\le\frac3{16}u^2\le T$. Hence $f^2\le4w\cdot u^2w\le4wT$.
2. $f\le0<Q$, $z\ge0$. Then $2T-|f|=(p+z)^2+uzZ\ge0$, so $f^2\le2w|f|\le4wT$.
3. $f\le0<Q$, $z=-\tau$ with $0<\tau<1$, $p\le0$. Let $a_0=p^2+(1-u)\tau^2$, so $|f|=a_0+u\tau$ and
   $f^2=2a_0|f|-a_0^2+u^2\tau^2\le4a_0w+u^2\tau^2$. Since $T-a_0=|p|\tau+u\tau^2$, it is enough that $u^2\tau\le4w(|p|+u\tau)$.
   This is clear if $4w\ge u$. If $4w<u$ then $|p|>\frac34u$ and $u\tau\le|f|<2w$, so $u^2\tau<2uw<3uw<4w|p|$.
4. $f\le0<Q$, $z=-\tau$, $0<\tau\le p$, $\varrho=\tau/p\le1$. Then $|f|=pC$ with $C=p(1+\varrho^2)+u\varrho(1-p\varrho)$, and $T=p^2(1-\varrho+\varrho^2)$.
   $C$ increases in $p\le1$, so $C\le1+\varrho^2+u\varrho(1-\varrho)\le1+\varrho\le2$. Hence
   $C^2\le2C\le2p(1+\varrho^2)+2u\varrho\le4(u+p)(1-\varrho+\varrho^2)$, which is $f^2\le4wT$.
5. $f\le0<Q$, $z=-\tau$, $0<p\le\tau<1$, $\varrho=p/\tau\le1$. Then $|f|=\tau C$ with $C=\tau(1+\varrho^2)+u(1-\tau)$, $T=\tau^2(1-\varrho+\varrho^2)$, $w=u+\varrho\tau$ and $\tau C<2w$.
   * If $u(1-\tau)\le\tau(1-\varrho)^2$: $C/\tau\le2(1-\varrho+\varrho^2)$, so $C^2=(\tau C)(C/\tau)\le4w(1-\varrho+\varrho^2)$.
   * Otherwise $C=\tau(1-\varrho)^2+2\varrho\tau+u(1-\tau)<2u+2\varrho\tau=2w$, and $C\le\max(1+\varrho^2,u)\le2(1-\varrho+\varrho^2)$. The product gives the same bound.

The constant $3/4$ is sharp for (A): at $p=-u$ (so $w=0$) and $Y\to0$ the left side of (A) tends to $u^2-uz+(1-u)z^2$.

**Inequality (B), $z<0$.** Let $z=-\tau$, $0<\tau<1$. Drop $\frac12e^2$ and use $T=\frac12(p^2+\tau^2)$. Then $f=-\big[\frac12(p+\tau)^2+u\tau(1-\tau)\big]\le0$.
We may assume $|f|<2w$ and need $f^2\le2w(p^2+\tau^2)$.

1. $0<\tau\le p$, $\varrho=\tau/p$. $|f|=pC$, $C=\frac12p(1+\varrho)^2+u\varrho(1-p\varrho)$. It increases in $p$, so
   $C\le\frac12(1+\varrho)^2+\varrho(1-\varrho)=\frac12+2\varrho-\frac12\varrho^2\le2$.
   Hence $C^2\le2C\le p(1+\varrho)^2+2u\varrho\le2(u+p)(1+\varrho^2)$.
2. $0\le p\le\tau$, $\varrho=p/\tau$. $|f|=\tau C$, $C=\frac12\tau(1+\varrho)^2+u(1-\tau)$, $w=u+\varrho\tau$, $\tau C<2w$.
   * If $u(1-\tau)\le\frac12\tau(1-\varrho)^2$: $C/\tau\le1+\varrho^2$ and $C^2\le2w(1+\varrho^2)$.
   * Otherwise $C=\frac12\tau(1-\varrho)^2+2\varrho\tau+u(1-\tau)<2w$ and $C\le\max(\frac12(1+\varrho)^2,u)\le1+\varrho^2$.
3. $p=-\pi<0$, $w=u-\pi$, $|f|=\frac12(\tau-\pi)^2+u\tau(1-\tau)$.
   If $u\tau(1-\tau)\le\frac12(\pi+\tau)^2$ then $|f|\le\pi^2+\tau^2$ and $f^2\le2w(\pi^2+\tau^2)$.
   Otherwise $2\pi\tau\le\frac12(\pi+\tau)^2<u\tau(1-\tau)$, so $\pi<u/2$.
   * $\pi\le\tau$, $\varrho=\pi/\tau$. $|f|=\tau C$ with $C=\frac12\tau(1-\varrho)^2+u(1-\tau)$. From $2\varrho\tau\le\frac12\tau(1+\varrho)^2<u(1-\tau)$ we get
     $w=u-\varrho\tau>\frac12u$, so it is enough that $C^2\le u(1+\varrho^2)$. If $u\ge\frac12$, then $C\le\max(\frac12(1-\varrho)^2,u)=u$ and $C^2\le u$.
     If $u<\frac12$: $C$ is affine in $\tau$ on $0\le\tau\le\tau^*$, where $\frac12\tau^*(1+\varrho)^2=u(1-\tau^*)$. So $C\le\max(u,C^*)$ with
     $C^*=\tau^*(1+\varrho^2)=\dfrac{u(1+\varrho^2)}{u+\frac12(1+\varrho)^2}$. Here $C^*\le2u(1+\varrho^2)$, and $C^*\le\frac12$ because
     $u(1+2\varrho^2)\le\frac12(1+\varrho)^2$. So ${C^*}^2\le u(1+\varrho^2)$, and also $u^2\le u$.
   * $\pi>\tau$, $\varrho=\tau/\pi$. Now $\frac12\pi(1+\varrho)^2<u\varrho$, so $|f|\le\pi\big[\frac12\pi(1-\varrho)^2+u\varrho\big]<2\pi u\varrho\,\frac{1+\varrho^2}{(1+\varrho)^2}$.
     With $2w>u$ it is enough that $4u\varrho^2(1+\varrho^2)\le(1+\varrho)^4$. This holds, since $(1+\varrho)^4\ge16\varrho^2$ and $u\le1$.

**Inequality (B), $z\ge0$.** If $e\ge0$ then $y\ge0$ and all terms are $\ge0$. Let $e=-\epsilon<0$.

1. $\epsilon\ge z$. Then $y\le0$, the term $ewy/Y$ is $\ge0$, and $u\epsilon z^2/Z\le\epsilon z\le\frac12(z^2+\epsilon^2)$.
2. $\epsilon<z$, $d=y=z-\epsilon>0$. The loss is $-u\Phi=\epsilon\big[(u+p)\frac d{1+d}+u\frac{z^2}{1+z}\big]$.
   * $p\le0$: the loss is at most $u\epsilon(d+z)=2u\epsilon z-u\epsilon^2$, and $\frac12z^2-2u\epsilon z+(\frac12+u)\epsilon^2\ge0$ because $4u^2\le1+2u$ for $u\le\frac34$.
   * $p>0$: the loss increases with $u$, so take $u=\frac34$. Put $\theta=\frac d{1+d}$ and $\kappa=\epsilon\theta$. Minimising $\frac12p^2-\kappa p$ over $p\in[0,1]$ gives
     $-\frac12\kappa^2$ if $\kappa\le1$ and $\frac12-\kappa$ if $\kappa\ge1$. The rest is
     $$\tfrac12(z^2+\epsilon^2)-\tfrac34\epsilon\Big[\frac{z^2}{1+z}+\theta\Big]=\tfrac14\epsilon^2+\tfrac14\epsilon d+\tfrac12d^2+\tfrac34\epsilon\Big[\frac z{1+z}-\theta\Big]\ \ge\ \tfrac14\epsilon^2+\tfrac12d^2 .$$
     If $\kappa\ge1$: $\frac14\epsilon^2-\epsilon\theta+\frac12+\frac12d^2\ge\frac12(1+d^2)-\theta^2\ge d-\theta^2\ge0$.
     If $\kappa\le1$ and $\theta^2\le\frac12$: $\frac12\kappa^2\le\frac14\epsilon^2$. If $\kappa\le1$ and $\theta^2>\frac12$: $d>2.4$ and $\frac12\kappa^2\le\frac12<\frac12d^2$.

So $G\ge0$.

*Equality.* Let $G=0$. If $s<1$, the part of (4) at $s=0$ vanishes: $k_0\eta^2-\eta z+z^2=0$ with $4k_0>1$, so $\eta=z=0$ and $p=0$.
If $s=1$, then $q=g/N<1$ and $h<1$, so $k_0>\lambda$ strictly and $\eta=0$. For $g>0$ also $k_0qh>1-\lambda$, hence $e=0$, then $\Phi=0$, $z=0$ and $p=0$.
For $s=1$, $g=0$ we only get $p+z=0$ on the limit set. Then $q=0$, $N=1$, and (1) reads $x'=-\rho(x-1)L-\rho N(p+z)=-\rho L(x-1)$. On a compact invariant set in $\{Y,Z>0\}$ the factor $L$ is bounded
below by a positive constant. So boundedness for negative times gives $x\equiv1$. $\square$

## 4. Proof of Theorem B

Take $c=1-rt$, $k=rt$. Then the $c$ and $k$ terms add up to $(p+z+qe)(p+rz+rhe)$.

*$c\ge0$, that is, $rt\le1$.* Since $t/h=N/m$, we need $N(rh)\le m$. We have $m\ge g$ and $N\ge1$.
If $q\le1-s$: $N(1-s-q)=g\big[(1-s)(1+j)-1\big]\le g$, because $(1-s)j\le(1-s)/b<1$ (as $j\le1/b$) and $1-s\le1$.
If $q>1-s$: $\sqrt{Nq}=\sqrt{1-s+g}\le\sqrt{N(1-s)}+\sqrt g$, so $N(\sqrt q-\sqrt{1-s})^2\le g$.
This also shows $rt\le g/m\le1$ in both cases, so $r\le1$ if $t\ge1$. For $q\le1-s$: $h-(1-s)=s\,\frac{b-(1-s)}{b+s}>0$, so $r\le(1-s)/h<1$.

*Identity.* With $\varphi=Z/Y$ one has $s\,u\,e\big[\frac{xy}Y-\frac zZ\big]=T_1+s\,pe$, where
$$T_1=s\,u\,(1-\varphi)\Big(\frac1\varphi-x\Big)\ \ge\ -s\,u(1-\sqrt x)^2=-\frac{s\,p^2}{u(1+\sqrt x)^2},$$
by $\frac1\varphi+\varphi x\ge2\sqrt x$. If $T_1<0$, then either $\varphi<1$ and $x>\frac1\varphi>1$, or $\varphi>1$ and $x<\frac1\varphi<1$. So $T_1<0$ only if $pe>0$. Now (3) gives:
$$\begin{aligned}
q\le1-s,\ \ \omega=r(q+h):&\quad G\ge T_1+\big(p+\tfrac r2z\big)^2+r\big(1-\tfrac r4\big)z^2+rqh\,e^2,\\
q>1-s,\ \ \omega=r(q+h)-r\gamma_0:&\quad G\ge T_1+\big(p+\gamma_0e+\tfrac r2z\big)^2+r\big(1-\tfrac r4\big)z^2,\qquad \gamma_0=\sqrt q\,(\sqrt q-\sqrt{1-s})=\sqrt{qrh}.
\end{aligned}\tag{6}$$
(The coefficient of $pe$ is $rh+q-(1-s)$. It is $0$ in the first case and $2\gamma_0$ in the second.) In the second case $\gamma_0\le\sqrt{qh}\le\frac12(q+h)$, so $\omega\ge0$ in both cases.

*Sign.* Let $pe>0$. Minimising over $z$, the squares are at least $(1-\frac r4)(p+\gamma_0e)^2\ge(1-\frac r4)p^2$ (with $\gamma_0=0$ in the first case). For $x>0$ we have $(1+\sqrt x)^2>1$, so
$$G\ >\ p^2\Big(1-\frac r4-\frac su\Big)\ \ge0 .$$
Let $pe\le0$. Then $T_1\ge0$ and $G\ge0$. If $p\ne0$ and $e\ne0$, then $T_1>0$. If $p\neq0$ and $e=0$, then $p^2+rpz+rz^2>0$ because $r\le1$. So $G=0$ only for $p=0$. $\square$

The constant can be improved a little for $p>0$, where $(1+\sqrt x)^2\ge4$. The binding case is $x\to0$.

## 5. Relation to earlier work

* The reduction to $S+A+I\le1$, $R_0$ and the conjecture are from Ottaviano, Sensi and Sottile ([arXiv:2109.05122](https://arxiv.org/abs/2109.05122)).
* #3288 (ryouiki) settles $1-s\ge b$ and gives a second quadratic-plus-entropy certificate on boxes with $1-s<b$. PR 201, PR 389, #3953 and #4486 (djinyus) give further boxes or
  regions, mostly by numerical weight search and interval certification. djinyus asked in #3953 for a uniform analytic choice of weights on the side $1-s<b$. The theorems above give one on two regions.
  The slow-demography corner that #4488 lists as open (small $m$) mostly has $t>1$. There Theorem B applies only for $s(R_0-1)\le1-r/4$.
* #6445 (147as001) proves local stability for all parameters.
* The combination $Y+\frac sbZ$ is proportional to the linear functional $A+\kappa I$ used in #3288. The square of $v$ and the split of the weights in Sections 3 and 4 are new as far as I can see.

## 6. Numerical evidence (not part of the proof)

The program below uses only the Python standard library. Its parts 1 and 2 check (3), (4), (5) and (6) exactly on random rational data. Part 1 computes $V'$ from the original
equations. Parts 3 and 4 search for violations in floating point. Part 5 estimates the covered share. Output (7 seconds):

```
1. exact identity -uV' = G from the ODE: 400 random rational cases
2. exact identities in the proofs: 400 random rational cases
3. smallest value of (A) and (B) divided by p^2+z^2 for u <= 3/4: 9.87e-08 2.15e-02
   (A) at u=3/4, p=-3/4, Z=5/2: 0.0e+00;  at u=0.76, p=-0.76, Z=2.5: -0.0079 (3/4 is sharp for this choice)
4. parameter sets tested {'A': 310, 'B': 459}  largest V'/(sum of the five |terms|) found: A -4.7e-02  B -1.7e-04
5. rates and R0-1 log-uniform in [e^-2, e^2]: covered 92.2 % of the sets with a(1-s)<b; 92.1 % of those with also beta_A >= delta_I
5. rates and R0-1 log-uniform in [e^-4, e^4]: covered 89.3 % of the sets with a(1-s)<b; 90.3 % of those with also beta_A >= delta_I
5. rates and R0-1 log-uniform in [e^-6, e^6]: covered 87.9 % of the sets with a(1-s)<b; 89.3 % of those with also beta_A >= delta_I
```

*The rest of the region.* Floating-point tests suggest that (2) also works there, with $\frac{c}{2}(x-1)^2$ replaced by $c\int_1^x\frac{2(\xi-1)}{1+\sqrt\xi}d\xi$ in the first line:

| case | weights |
|---|---|
| $t>1$ | $c=1-\frac{0.3}t$, $k=\frac{0.3}{\sqrt t}$, $\omega=\frac kt(q+h)$, with the modified $c$-term |
| $t>1$, $t$ near 1, $q,h$ small | $c=0$, $k=\frac1{q+h/t}$, $\omega=\frac kt(q+h)-0.8su$ |
| $t\le1$ | $k_0=\frac1{q+h}$, $c=k_0(1-t)$, $k=k_0t$, $\omega=1-0.8s\min(u,1)$ |
| $t\le1$, $u$ large | $r=\min\big(\frac1t,\max(1,\min(\frac qh,\sqrt u))\big)$, $k_0=\frac1{1+r}$, $c=k_0(1-rt)$, $k=k_0rt$, $\omega=k_0r(q+h)-0.4s$ |

In a test of 3000 random parameter sets with $1-s<b$ and rates log-uniform in $[e^{-4},e^4]$ or $[e^{-6},e^6]$, one of these choices or Theorem A or B always gave $G\ge0$ on a grid in $(p,Y,Z)$.
On $[e^{-8},e^8]$, 4 of 1500 sets failed, all with $t>1$ and $R_0>190$. A second test, which maximises $V'$ from the ODE, found one failure in 1500 sets ($t=2.0$, $R_0=98$).
So this table is a guide for a proof of the remaining cases. It is not a claim.

## Program

```python
"""Checks for the note on the SAIRS endemic equilibrium.  Python 3 standard library only.
1. exact: -u V' computed from the ODE equals the normal form (3), for random rational data
2. exact: the algebraic identities used in the proofs of Theorems A and B, for random rational data
3. float: the inequalities (A) and (B) on random and extremal points
4. float: V' < 0 from the ODE for random parameters in the two theorems (a search for a violation)
5. float: how much of the parameter space the theorems cover
Parts 3 to 5 are tests, not part of the proof."""
import random, sys
from fractions import Fraction as F
from math import exp, sqrt, log, inf

def equilibrium(d):
    al, dA, dI, mu, nu, ga, bA, bI = d
    a, bb, m = al + dA + mu, dI + mu, mu + nu + ga
    S = a * bb / (bA * bb + al * bI)
    A = (mu + ga - m * S) / (a + ga * (1 + al / bb))
    return S, A, al * A / bb, (mu + ga) / (m * S)

def normal(d):
    al, dA, dI, mu, nu, ga, bA, bI = d
    a = al + dA + mu
    b, m, g, j = (dI + mu) / a, (mu + nu + ga) / a, ga / a, al / (dI + mu)
    S, A, I, R0 = equilibrium(d)
    s = bI * I / (bA * A + bI * I)
    N = 1 + g * (1 + j)
    return dict(b=b, m=m, g=g, j=j, s=s, N=N, rho=A / S, q=(1 - s + g) / N, h=b / (b + s), t=N * b / (m * (b + s)), u=1 / (R0 - 1), R0=R0)

def Vdot(d, w, X):                      # derivative of (2) along the ODE, time unit 1/a
    c, k, om = w
    al, dA, dI, mu, nu, ga, bA, bI = d
    n = normal(d); S, A, I = X; Se, Ae, Ie, _ = equilibrium(d); a = al + dA + mu
    inc = (bA * A + bI * I) * S
    dx = (mu - inc - (mu + nu) * S + ga * (1 - S - A - I)) / (a * Se)
    dY = (inc - a * A) / (a * Ae); dZ = (al * A - (dI + mu) * I) / (a * Ie)
    x, Y, Z = S / Se, A / Ae, I / Ie; sb = n['s'] / n['b']; r = n['rho']; N = n['N']
    v = x - 1 + r * (Y - 1 + sb * (Z - 1)); dv = dx + r * (dY + sb * dZ)
    return [(1 - 1 / Y) * dY, sb * (1 - 1 / Z) * dZ, c / (r * N) * (x - 1) * dx, k / (r * N) * v * dv, om / (n['u'] * n['b']) * (Z - 1) * dZ]

def G(s, u, q, h, t, N, w, p, Y, Z):    # normal form (3)
    c, k, om = w; y, z = Y - 1, Z - 1; e = y - z; x = 1 + p / u
    return (s * u * e * (x * y / Y - z / Z) - p * y + c * p * (p + z + q * e + p * (Y - s * e) / (u * N))
            + k * (p + (z + h * e) / t) * (p + z + q * e) - om * e * z)

rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def rat(): return F(rnd.randint(1, 60), rnd.randint(1, 60))
def ratdata():
    while 1:
        d = [rat() for _ in range(8)]; d[6] *= 10; d[7] *= 10
        if equilibrium(d)[3] > 1: return d

cnt = 0
for _ in range(400):                    # part 1
    d = ratdata(); n = normal(d); Se, Ae, Ie, _r = equilibrium(d)
    w = (rat(), rat(), rat()); x, Y, Z = rat(), rat(), rat()
    lhs = -n['u'] * sum(Vdot(d, w, (x * Se, Y * Ae, Z * Ie)))
    assert lhs == G(n['s'], n['u'], n['q'], n['h'], n['t'], n['N'], w, n['u'] * (x - 1), Y, Z)
    assert n['R0'] - 1 == n['rho'] * n['N'] / n['m']; cnt += 1
print('1. exact identity -uV\' = G from the ODE:', cnt, 'random rational cases')

cnt = 0
for _ in range(400):                    # part 2
    s, u, q, h, t, N, Y, Z = (rat() for _ in range(8)); x = rat(); p = u * (x - 1); y, z = Y - 1, Z - 1; e = y - z; L = Y - s * e
    k = 1 / (q + h); H = p + z; Phi = e * (x * y / Y + z * z / Z)
    g = G(s, u, q, h, t, N, (k * (1 - t), k * t, 1 - s * u), p, Y, Z)
    assert g == k * (1 - t) * p * p * L / (u * N) + k * H * H - H * z + z * z + k * q * h * e * e + s * u * Phi
    W = u + p; sg = W + u * z * z / Z
    assert u * Phi == sg * Y + W * Z / Y - W - sg * Z
    Sx = p * p + p * z + z * z; T = (p * p + z * z) / 2
    for R in (Sx, T):                   # (5): R2 - (Q/2)^2 = W R - qq^2/4
        qq = W * z + u * z * z - R; Q = 2 * W + qq
        assert W * (W * Z + u * z * z) - Q * Q / 4 == W * R - qq * qq / 4
    assert W * z + u * z * z - Sx == u * z - (1 - u) * z * z - p * p == W * (u - p) - ((1 - u) * z * z - u * z + u * u)
    tt = -z
    assert W * z + u * z * z - T == -((p + tt) ** 2 / 2 + u * tt * (1 - tt))
    # Theorem B, both cases; q = f^2, 1-s = o^2
    f, o = rat(), rat(); q = f * f; sB = 1 - o * o; R = Z / Y
    T1 = sB * u * (1 - R) * (1 / R - x)
    r = (1 - sB - q) / h
    g = G(sB, u, q, h, t, N, (1 - r * t, r * t, r * (q + h)), p, Y, Z)
    LB = Y - sB * e
    assert g == (1 - r * t) * p * p * LB / (u * N) + T1 + (p + r * z / 2) ** 2 + r * (1 - r / 4) * z * z + r * q * h * e * e
    r = (f - o) ** 2 / h; gg = f * (f - o)
    g = G(sB, u, q, h, t, N, (1 - r * t, r * t, r * (q + h) - r * gg), p, Y, Z)
    assert g == (1 - r * t) * p * p * LB / (u * N) + T1 + (p + gg * e + r * z / 2) ** 2 + r * (1 - r / 4) * z * z
    cnt += 1
print('2. exact identities in the proofs:', cnt, 'random rational cases')

def mins(u, p, Z):                      # minima over Y>0 of (A) and of (B) without and with e^2
    z = Z - 1; w = u + p; a = w * Z + u * z * z; low = -(sqrt(a) - sqrt(w)) ** 2
    A = p * p + p * z + z * z + low
    B = inf
    Y0 = sqrt(w * Z / (w + u * z * z / Z)) if w > 0 else 0
    for Y in [Y0 * exp(i / 8) for i in range(-24, 25)] + [1e-9, Z]:
        if Y > 0:
            e = Y - Z; B = min(B, .5 * (p * p + z * z + e * e) + e * (w * (Y - 1) / Y + u * z * z / Z))
    return A / (p * p + z * z + 1e-300), B / (p * p + z * z + 1e-300)
mA = mB = inf
for i in range(60000):
    u = .75 if i % 2 else .75 * rnd.random() ** .5
    p = -u if i % 7 == 0 else (1. if i % 7 == 1 else rnd.uniform(-u, 1)); Z = exp(rnd.gauss(0, 1.5))
    A, B = mins(u, p, Z); mA = min(mA, A); mB = min(mB, B)
print('3. smallest value of (A) and (B) divided by p^2+z^2 for u <= 3/4: %.2e %.2e' % (mA, mB))
print('   (A) at u=3/4, p=-3/4, Z=5/2: %.1e;  at u=0.76, p=-0.76, Z=2.5: %.4f (3/4 is sharp for this choice)' % (mins(.75, -.75, 2.5)[0], mins(.76, -.76, 2.5)[0]))

def params(W):
    while 1:
        d = [exp(rnd.uniform(-W, W)) for _ in range(8)]
        for i in (1, 2, 4):
            if rnd.random() < .2: d[i] = 0.
        R0 = 1 + exp(rnd.uniform(-W, W)); f = R0 / equilibrium(d)[3]; d[6] *= f; d[7] *= f
        if d[1] + d[0] > 0: return d
def weights(n):
    s, u, q, h, t = n['s'], n['u'], n['q'], n['h'], n['t']; out = {}
    if t <= 1 and u <= .75: k = 1 / (q + h); out['A'] = (k * (1 - t), k * t, 1 - s * u)
    if 1 - s < n['b']:
        if q <= 1 - s: r = (1 - s - q) / h; gg = 0
        else: r = (sqrt(q) - sqrt(1 - s)) ** 2 / h; gg = sqrt(q) * (sqrt(q) - sqrt(1 - s))
        if r <= 1 and s <= u * (1 - r / 4):
            assert r * t <= 1 + 1e-9; out['B'] = (1 - r * t, r * t, r * (q + h) - r * gg)
        if t > 1: assert r <= 1 + 1e-9
    return out
worst = {'A': -inf, 'B': -inf}; num = {'A': 0, 'B': 0}
for i in range(1200):                   # part 4: random search followed by local improvement
    d = params((2, 4, 6)[i % 3]); n = normal(d); Se, Ae, Ie, R0 = equilibrium(d)
    for nm, w in weights(n).items():
        num[nm] += 1
        def f(v):
            X = (min(Se * exp(v[0]), Se * R0), Ae * exp(v[1]), Ie * exp(v[2])); T = Vdot(d, w, X)
            return sum(T) / (sum(map(abs, T)) + 1e-300)
        P = []
        for r in range(150):
            c = 2.5 if r % 2 else exp(rnd.uniform(-7, 0)); v = [rnd.gauss(0, c) for _ in range(3)]; P.append((f(v), v))
        P.sort(key=lambda a: -a[0]); P = P[:6]; hh = .6
        for r in range(120):
            fv, v = P[r % 6]; v2 = [a + hh * rnd.gauss(0, 1) for a in v]; f2 = f(v2)
            if f2 > fv: P[r % 6] = (f2, v2)
            hh *= .97
        worst[nm] = max(worst[nm], max(P)[0])
print('4. parameter sets tested', num, ' largest V\'/(sum of the five |terms|) found: A %.1e  B %.1e' % (worst['A'], worst['B']))
for W in (2, 4, 6):                     # part 5
    tot = op = cov = opB = covB = 0
    for i in range(20000):
        d = params(W); n = normal(d)
        if 1 - n['s'] < n['b']:
            op += 1; c = bool(weights(n)); cov += c
            if d[6] >= d[2] : opB += 1; covB += c
    print('5. rates and R0-1 log-uniform in [e^-%d, e^%d]: covered %.1f %% of the sets with a(1-s)<b; %.1f %% of those with also beta_A >= delta_I' % (W, W, 100 * cov / op, 100 * covB / opB))
```
