# Sharp small-noise design for calibrated mixed-field polarimetry

Zongzheng Zhang · Tsinghua University

Solution to [Jake Holl's proposal #728](https://github.com/OpenRSI-Foundation/physics-commons/issues/728), under the bounded analytic response model in its [pinned note](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/mixed-bias-polarimetry/baseline.md). The note supplies the optical reduction and fixed-design problem. Sections 2–6 below solve the placement problem. Section 7 gives linear reconstruction weights and a separate certificate. Section 8 records two consequences.

## 1. Result and normalization

Fix an integer $m\ge2$, $M>0$ and $0<a<b<R$. The response $f$ is holomorphic and bounded by $M$ on $|u|<R$ and real on the real axis. The target is $d_p=f(0)/12$, since differentiating $d_pP^4$ twice gives $12d_pP^2$. For up to $m$ nonadaptive observations at $u_i\in[a,b]$, allow arbitrary errors $|y_i-f(u_i)|\le\epsilon u_i^{-3/2}$. Denote the infimum over designs and estimators of the worst absolute error by $E_m(\epsilon)$. Put

$$
A=a/R,\qquad B=b/R,\qquad D=1-A^2,\qquad
h=\left(\frac{\epsilon}{M a^{3/2}}\right)^{1/m},\qquad C=2^{1-1/m}.
$$

**Theorem.** As $h\downarrow0$ with these other parameters fixed,

$$
\frac{12 E_m(\epsilon)}M
=A^m+A^{m-1}D\left[m C h+
 C^2\left(\frac{(2m^2-3m-3)D}{4A}-\frac{3mA}{2}\right)h^2+O(h^3)\right].
\tag{1}
$$

For all sufficiently small positive $h$ the sorted optimal design is unique. It uses $m$ distinct points, has $u_1=a$ exactly, and satisfies

$$
u_i=a+R D h\,s_i^*+O(Rh^2),\qquad
s_i^*= C\left(1-\cos\frac{(i-1)\pi}{m}\right),\qquad 1\le i\le m.
\tag{2}
$$

Taking just the displayed nodes without the remainder already achieves (1) through second order. Every family with normalized excess over optimum $o(h)$ has the same limiting scaled nodes. The constants need not be uniform in $m$, $A$ or $B$. No assertion is made about arbitrary finite noise or a joint limit with $a\to0$.

For **two biases** the formulas specialize to

$$
u_2-a=R D(\sqrt2\,h-2Ah^2+O(h^3)),\qquad
\frac{12 E_2}M=A^2+2\sqrt2 A D h-\tfrac12 D(1+11A^2) h^2+O(h^3).
\tag{3}
$$

Here $h$ is the square root of the dimensionless noise at $a$. For three biases the leading offsets in units of $R D h C$ are $0,1/2,3/2$. In general one uses the left endpoint and all the interior extrema of a degree-$m$ Chebyshev polynomial. The far endpoint is omitted.

### Fixed design and baseline checks

Write $x_i=u_i/R$, $g(z)=f(Rz)/M$ and $\rho_i=h^m(A/x_i)^{3/2}$. Then $g$ is a real-symmetric Schur function, meaning holomorphic on the unit disk, bounded in modulus by one, and real on its real diameter. The model takes the stated calibrated bound as its response class. At the level of the local parity-even Taylor series any such $g$ gives the required axis response by integrating $\mathcal L_{PP}(0,P)=\mathcal L_{PP}(0,0)+P^2 M g(P^2/R)$ twice with zero first derivative at zero and adding the Maxwell term $S$. No extra constitutive inequalities or calibration errors are imposed.

For a fixed list $X$ of distinct nodes let

$$
r(X)=\sup\{g(0): |g(x_i)|\le\delta_i,\ 1\le i\le k\},\qquad
\delta_i=\min(1,\rho_i).
$$

The fixed-design minimax error equals $M r(X)/12$. Indeed, $g,-g$ give indistinguishable zero observations. For any feasible observations, half the difference of two consistent functions is Schur and satisfies the displayed zero-data bounds, so the midpoint of the feasible target range attains the matching upper bound. Use the original radii $\rho_i$ for consistency at nonzero data. Repeated reads do not affect the lower bound, and discarding repeats gives the upper bound. With no nodes the radius is one.

Put $b_x(z)=(x-z)/(1-xz)$. Dividing out a zero at $x$ by $b_x$ preserves the Schur bound by Schwarz's lemma after a disk automorphism. Thus the noiseless radius is $\prod_i x_i$, attained by the product of the $b_{x_i}$. Its infimum is $A^m$ by coalescence of distinct nodes at $A$, unattained for $m>1$. At positive noise the product remains a lower bound.

At one node the exact radius is $(x+\delta)/(1+x\delta)$ by Schwarz–Pick, with extremizer $(\delta+b_x)/(1+\delta b_x)$. A saturated node gives one. In the unsaturated region the derivative of $\operatorname{atanh} r$ has the sign of

$$
\frac{x(1-\delta^2)}{1-x^2}-\frac32\delta .
$$

This expression increases strictly, since $\delta$ decreases. Use its unique zero if in the allowed interval, the left endpoint if already nonnegative there, and the right endpoint if still nonpositive there. If all points saturate every placement gives one. These fixed-node facts reproduce the proposer’s baseline.

## 2. Uniform local formula via real Schur interpolation

First restrict to $m$ nodes

$$
x_i=A+D h s_i,\qquad 0\le s_1<\cdots<s_m,
$$

with $s$ in any compact set of such strictly ordered tuples. Section 3 proves that this restriction loses no competitive design. For $t\in[-1,1]^m$ prescribe exact values $v_i^{(1)}=h^m(A/x_i)^{3/2}t_i$. Recursively set

$$
c_j=v_j^{(j)},\qquad
v_i^{(j+1)}
=\frac{v_i^{(j)}-c_j}{(1-c_j v_i^{(j)})\, b_{x_j}(x_i)}
\quad (i>j).
\tag{4}
$$

When $|c_j|<1$, subtracting $c_j$ by a disk automorphism and dividing by $b_{x_j}$ maps the remaining interpolation problem onto the next one. Conversely, from any final Schur tail, each step lifts $G$ to $(c_j+b_{x_j}G)/(1+c_j b_{x_j}G)$. At zero the lift is increasing in the tail value since $x_j>0$. Hence a constant final tail $+1$ gives the largest attainable $g(0)$ at the given values, namely

$$
H_{m+1}=1,\qquad H_j=\frac{c_j+x_jH_{j+1}}{1+c_jx_jH_{j+1}},\qquad g(0)_{\max}=H_1.
\tag{5}
$$

To justify feasibility and uniform remainders, put $v_i^{(j)}=h^{m-j+1}p_i^{(j)}$. Equation (4) becomes

$$
p_i^{(j+1)}
=\frac{p_i^{(j)}-p_j^{(j)}}{s_j-s_i}
\frac{1-x_i x_j}{D}
\frac1{1-h^{2(m-j+1)}p_j^{(j)}p_i^{(j)}},
\qquad p_i^{(1)}=(A/x_i)^{3/2}t_i .
$$

Induction gives real analyticity on a neighborhood of $h=0$ and the compact $(s,t)$ set. The denominators stay away from zero, all $c_j=O(h^{m-j+1})$ are strict, and every prescribed vector is feasible for small positive $h$. Taylor estimates are uniform, also after any fixed number of $s,t$ derivatives. At zero the recursion is the negative of the usual divided-difference step, so by the leading coefficient of Lagrange interpolation,

$$
p_m^{(m)}(0,s,t)=\sum_{i=1}^m\frac{t_i}{\prod_{k\ne i}(s_k-s_i)}.
$$

At $c=0$ the lift gives $\prod_i x_i$ and its derivative in $c_m$ is $(\prod_{j<m}x_j)(1-x_m^2)$. The other $c_j$ start at order $h^2$ or higher. Consequently

$$
H_1=A^m+A^{m-1}D h\left(\sum_i s_i+\sum_i\frac{t_i}{\prod_{k\ne i}(s_k-s_i)}\right)+O(h^2).
$$

Each leading derivative in $t_i$, after division by $h$, has strict sign $(-1)^{i-1}$ and magnitude bounded below on the compact set. The differentiated remainder therefore proves the **exact** maximizing corner $t_i=(-1)^{i-1}$ for small positive $h$. Write

$$
w_i=\frac1{\prod_{k\ne i}|s_k-s_i|},\qquad
S=\sum_i w_i,\qquad L=\sum_i s_i,\qquad F=L+S .
$$

We have proved on every such compact set

$$
r(X)=A^m+A^{m-1}D h\,[F(s)+O(h)].
\tag{6}
$$

## 3. Global localization, including collisions

A trial $s_i=i-1$ in (6) gives $r\le A^m+K h$ for some fixed $K$ with slack. Consider **any** design at or below this bound. Fewer than $m$ distinct nodes would have radius at least $A^{m-1}>A^m+K h$ for sufficiently small $h$. With $m$ distinct nodes,

$$
A^m+A^{m-1}\sum_i(x_i-A)\le \prod_i x_i\le r(X).
$$

In particular every node is within $O(h)$ of $A$. To force a lower gap bound as well, for each $i$ use

$$
Q_i=\prod_{j\ne i}|b_{x_j}(x_i)|,\quad
\lambda_i=\min(1,\delta_i/Q_i),\quad
g_i(z)=\left(\prod_{j\ne i}b_{x_j}(z)\right)
\frac{\lambda_i+b_{x_i}(z)}{1+\lambda_i b_{x_i}(z)} .
$$

This Schur function vanishes at every other node and has modulus at most $\delta_i$ at its remaining node. For $\lambda_i=1$ the last factor is constant one. Therefore

$$
K h\ \ge\ r(X)-\prod_j x_j
\ \ge\ \left(\prod_{j\ne i}x_j\right)
\frac{(1-x_i^2)\lambda_i}{1+x_i\lambda_i}
\ \ge\ A^{m-1}(1-B)\lambda_i.
\tag{7}
$$

For small $h$ this forces $\lambda_i<1$ and $Q_i\ge c h^{m-1}$ since $\delta_i\ge (A/B)^{3/2}h^m$. The denominators $1-x_i x_j$ are at least $1-B^2>0$, so $\prod_{j\ne i}|x_i-x_j|\ge c' h^{m-1}$. Each factor is at most a constant times $h$. Bounding the other $m-2$ factors from above gives $|x_i-x_j|\ge c''h$ for every pair. All constants are positive and independent of the candidate.

Thus **all** competitive scaled vectors belong to a common bounded, closed, separated set. One may enlarge its bounds slightly. It lies within $x_m<B$ for small $h$, and (4)–(6) give continuity there. Minimizing over this compact set attains the global infimum. Designs outside the trial sublevel cannot lower it. This argument also localizes any $o(h)$ near-optimal sequence, by the slack in $K$. No presumption about the number or scales of clusters entered (7).

## 4. Exact minimization of the first variation

Use coordinates $s_1$ and $d_j=s_{j+1}-s_j>0$. Translating all points by $v$ changes $F$ by $mv$, so $s_1=0$ at a minimum. In the gaps, each $w_i$ is the exponential of a sum of negative logarithms of positive linear forms. Its Hessian is positive semidefinite. For $w_1$ it is positive definite, since the cumulative forms $d_1,\ldots,d_1+\cdots+d_{m-1}$ have linearly independent gradients (the Hessian of $-\log \ell$ is $\nabla\ell\,\nabla\ell^\top/\ell^2$). Thus $F$ has positive definite gap Hessian throughout the cone.

Let $P(z)=\prod_i(z-s_i)$ and let $q$ have degree at most $m-1$ with $q(s_i)=\sigma_i=\operatorname{sign}P'(s_i)=(-1)^{m-i}$. Its coefficient of $z^{m-1}$ is $S$ by Lagrange interpolation. Differentiating the interpolation equations while preserving order gives

$$
\partial_{s_j}q(z)=-q'(s_j)\frac{P(z)}{(z-s_j)P'(s_j)},\qquad
\partial_{s_j}F=1-\frac{q'(s_j)}{P'(s_j)}.
$$

At the proposed points (2), let $H(z)=-T_m(z/C-1)$, where $T_m(\cos\theta)=\cos(m\theta)$. The leading coefficient of $T_m$ is $2^{m-1}=C^m$ by the cosine recurrence, hence $H$ has leading coefficient $-1$. At the nodes $H(s_i^*)=(-1)^{m-i}$, and $H'(s_j^*)=0$ for $2\le j\le m$. Thus **at this tuple** $q=P+H$ and all free partial derivatives of $F$ vanish. Positive definite gap Hessian proves unique global minimality. The $z^{m-1}$ coefficient of $H$ is $mC$ by parity, giving

$$
S=m C-L,\qquad F(s^*)=m C,\qquad L(s^*)=(m-1)C,\qquad S(s^*)=C .
\tag{8}
$$

Here the sum of the cosines in (2) is one by reflection. In particular (6)–(8) give both sides of (1) to first order, with $O(h^2)$ remainder. Compactness and strict uniqueness show that every $o(h)$ near-optimal family converges in scaled coordinates to $s^*$.

## 5. Small positive noise and uniqueness

At the alternating corner define

$$
J(h,s)=\frac{H_1-A^m}{A^{m-1}D h}.
$$

Section 2 gives a real analytic extension to $h=0$ with $J(0,s)=F(s)$. For small $h>0$, the derivative in $s_1$ with the gaps held fixed is $m+O(h)>0$ near $s^*$. Every optimizer is in that neighborhood by Section 4. If $s_1>0$ a small common shift to the left would improve it. Thus $s_1=0$ exactly. The other constraints are inactive. With $s_1=0$, the analytic implicit function theorem applied to $\nabla_d J=0$ gives a unique stationary branch $d(h)=d^*+O(h)$ near the limiting gaps, since $\nabla_d^2 F$ there is invertible. Every global optimizer must follow that branch. This proves (2) and the claimed uniqueness for all sufficiently small positive noise. Bounded second derivatives and stationarity at $d(h)$ imply $J(h,s^*)-\min J=O(h^2)$, hence normalized radius regret $O(h^3)$ for the explicit leading design.

## 6. Second order for both the radius and the nodes

Here is an explicit correction to (2), valid for every fixed $m$. Define

$$
\beta_i=-A(s_i^*)^2-\frac{3D}{2mA}s_i^*(s_i^*-C).
\tag{9}
$$

Then the exact optimum has $u_i=a+RD(hs_i^*+h^2\beta_i+O(h^3))$. Using both displayed terms gives normalized radius regret $O(h^5)$.

### Expanding the value

For fixed distinct $X$, let $U_X(v)$ be the maximal target in (5) at the prescribed values $v$. Its partial derivative at zero data is

$$
\ell_i=(1-x_i^2)\frac{\prod_{k\ne i} x_k}{\prod_{k\ne i} b_{x_k}(x_i)} .
$$

Indeed, for data zero except at $i$, divide out the other zero factors. The remaining exact datum is $v_i/\prod_{k\ne i} b_{x_k}(x_i)$ at $x_i$. Apply the one-node upper endpoint and differentiate. The sign of $\ell_i$ is $(-1)^{i-1}$.

To control nonlinear terms uniformly as the nodes approach one another, multiply the alternating data by a parameter $\tau\in[0,1]$. In the rescaled forward recursion every nonlinear denominator after the initial values is $1+O(h^4)$ because only steps $j\le m-1$ update a row. Thus through order $h^2$ each $c_j$ is linear in $\tau$. In (5) products of any two parameters except $c_m^2$ are $O(h^3)$. The coefficient of $c_m^2$ with the preceding parameters zero is $-(\prod_{j<m}x_j)x_m(1-x_m^2)$, and $c_m=\tau h S+O(h^2)$. The constant and exact linear terms in $\tau$ are the product and the derivatives just computed. At $\tau=1$ this gives

$$
r=\prod_i x_i+\sum_i|\ell_i|\delta_i-A^m D h^2 S^2+O(h^3).
$$

All expansions hold with derivatives on the separated compact sets of Section 2. Expanding $1-x_i^2$, the product of the other $x_k$, the factors $1-x_i x_k$ and the noise envelope gives

$$
\frac{|\ell_i|\delta_i}{A^{m-1}D h}
=w_i\left[1+h\left\{
-2A s_i+\frac DA(L-s_i)-A\big((m-2)s_i+L\big)-\frac{3D}{2A}s_i
\right\}+O(h^2)\right].
$$

Write $e_2=\sum_{i<j}s_i s_j$ and $W=\sum_i s_i w_i$. Hence $J=F+h G+O(h^2)$ with

$$
G=\frac DA e_2+\left(\frac DA-A\right)L S
-\left(m A+\frac{5D}{2A}\right) W-A S^2.
\tag{10}
$$

At $s^*$, reflection and the sum of the $m$th roots of unity give $\sum_i(s_i^*)^2=(3m/2-2)C^2$, so $e_2=(m^2-7m/2+3)C^2/2$. For any ordered nodes the interpolation formula gives $[z^{m-2}]q=W-L S$. At $s^*$ this coefficient is also $e_2-(\binom m2-m/4)C^2$ by $q=P+H$, since $[z^{m-2}]T_m=-m2^{m-3}$ from the Chebyshev recurrence. Thus $W=C^2/2$. Substitution in (10) gives the coefficient of $h^2$ inside the brackets of (1). Section 5 justifies evaluating it at the leading nodes.

### Expanding the optimizer

Hold $s_1=0$ and take derivatives in the free nodes $s_2,\ldots,s_m$. Set $V=q-P$, so $\partial_{s_j} F=-V'(s_j)/P'(s_j)$. At the optimum $\partial_{s_k} V$ vanishes **as a polynomial** for every $k\ge2$, by the derivative formula for $q$ and $q'(s_k)=P'(s_k)$. There $V=H$ and $H'=-mP/z$ since the roots of $H'$ are precisely $s_2^*,\ldots,s_m^*$. It follows that

$$
\partial_{s_k}\partial_{s_j}F(s^*)=
-\mathbf{1}_{j=k}H''(s_j^*)/P'(s_j^*)=\mathbf{1}_{j=k}\,m/s_j^*
\quad (j,k\ge2).
$$

At the same tuple $\partial_{s_j}S=-1$ and $\partial_{s_j}W=S-s_j^*$, the latter by differentiating $W=[z^{m-2}]q+LS$ and using $\partial_{s_j}q=-P/(z-s_j^*)$ there. With (8), (10) yields

$$
\partial_{s_j}G(s^*)=m A s_j^*+\frac{3D}{2A}(s_j^*-C).
$$

Differentiating $\nabla J=0$ in $h$ now gives (9). The scaled position error of the corrected rule is $O(h^2)$, so Taylor's theorem at the true stationary point gives $O(h^4)$ loss in $J$, or $O(h^5)$ in the radius. Taking $m=2$ proves (3).

## 7. Attaining the bound from measurements

The midpoint construction in Section 1 suffices. A linear rule is also available. Write $v_i^*=(-1)^{i-1}\delta_i$ and $\alpha_i=\partial_{v_i}U_X(v^*)$ for a design of Section 2 at sufficiently small noise. The Schur class is convex, so $U_X$ is concave on all feasible data. The strict parameters make $v^*$ an interior point of its domain. Its tangent gives, for any Schur function,

$$
g(0)-\sum_i\alpha_i g(x_i)\le r-\sum_i\alpha_i v_i^* .
$$

Apply the same bound to $-g$. Section 2 gives $\alpha_i v_i^*=|\alpha_i|\rho_i$, since the radii are unsaturated. Thus

$$
\widehat d_p=\frac1{12}\sum_i\alpha_i y_i
$$

has worst error $Mr/12$, attained at zero observations. The $y_i$ here are the original measured response values. This supplies a concrete optimal estimator at each of the proposed designs.

### Independent check by a Pick supporting plane

For $z=(0,x_1,\ldots,x_m)$ put $G_{ij}=1/(1-z_i z_j)$ and $K(w)_{ij}=G_{ij}(1-w_iw_j)$. By real Pick interpolation, feasibility is $K(w)\succeq0$. Real symmetry follows by averaging a holomorphic interpolant with its reflected conjugate. Suppose $w=(r,v^*)$ has positive definite sample block and a null vector $t$ with $t_0=1$. The zero Schur complement then proves feasibility. Write $D_t=\operatorname{diag}(t)$, $d=D_t G D_t w$. All feasible $\widetilde w$ obey

$$
\widetilde w^\top D_t G D_t\widetilde w\le t^\top Gt=w^\top D_t G D_t w,
\qquad d^\top(\widetilde w-w)\le 0 ,
$$

where the second inequality uses $G\succeq0$. When $d_0>0$ and $\alpha_i=-d_i/d_0$ has the prescribed alternating sign, this proves the same tangent bound on the entire box of allowed data and certifies the estimator. The [rational replay](exact_checks.py) checks these sufficient conditions without assuming small-noise optimality. The [high-precision replay](asymptotic_checks.py) checks the expansions independently of those finite examples. Neither computation is used to infer the continuum lower bound.

## 8. Two consequences

**Sequential deterministic choices.** Suppose each bias and the stopping decision may depend on previous observations, with at most $m$ measurements. Follow the path of all zero observations. It fixes a list $X$, possibly with repetitions. Every pair $g,-g$ from the zero-data problem for that list can be made to follow this very path by admissible errors. The worst error is at least $M r(X)/12$, hence at least the nonadaptive optimum. Fixed designs give the reverse inequality. This observation holds at every noise level for deterministic worst-case loss.

**Dependence on the error law.** Replace the normalized error envelope by $h^m\psi(x)$ where $\psi>0$ is continuous on $[A,B]$, real analytic near $A$ and $\psi(A)=1$. The same leading nodes and leading excess apply. Indeed, the lower bound (7) uses only the positive minimum of $\psi$ and the initial row at $h=0$ in Section 2 is unchanged. At the next order put $\gamma=-A\psi'(A)$. In (10) replace $5/2$ by $1+\gamma$ from the Taylor expansion of $\psi$. This adds $(3/2-\gamma)D W/A$ to $G$. Since $W(s^*)=C^2/2$ and $\partial_{s_j}W(s^*)=C-s_j^*$ for free nodes, the coefficient of $h^2$ in the brackets of (1) increases by $(3/2-\gamma)DC^2/(2A)$ and $3/2$ in the second term of (9) becomes $\gamma$. The specified polarimetry law has $\gamma=3/2$.

## Sources and scope

- [Jake Holl, problem and check requirements](https://github.com/OpenRSI-Foundation/physics-commons/issues/728) and [pinned baseline](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/mixed-bias-polarimetry/baseline.md). We take the calibrated observation law and the complex-disk bound as hypotheses.
- [NIST DLMF §18.5](https://dlmf.nist.gov/18.5) for the trigonometric form of $T_m$. The optimization argument above derives the specific one-sided set of extrema.
- [Davidson, Paulsen, Raghupathi and Singh](https://arxiv.org/abs/0711.2032) for background on Pick interpolation. Only the classical unconstrained disk criterion is needed in the independent check.
- [Osipenko and Stessin](https://www.sciencedirect.com/science/article/pii/0021904592900853) for related work on optimal recovery with inaccurate data. No priority claim is made here.

The design theorem concerns fixed $m$ in the specified analytic class. They neither identify a material's $M,R$ from data nor quantify model error in the optical inversion.
