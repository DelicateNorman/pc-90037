# A sharp noise threshold for Floquet winding at small positive sampling radii

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / Partial result for [Physics Commons PC-90037](https://github.com/OpenRSI-Foundation/physics-commons/issues/727)

Use the measurable two-band drives and winding in [#727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727)
on the flat torus of periods $2\pi$. Fix the physical parameters
except covering radius $\delta$ and noise $\varepsilon$. Let
$E(\delta)$ be the infimum noise permitting a pair of different
windings with a common record on **some finite** covering
$\delta$-net and admissible schedule. Write
$$
 A=LT,\quad B=\Omega T,\quad d=\min(1,\Delta/T),\quad
 S=\sin\gamma,\quad C=\cos\gamma,\quad a=A\delta .
$$

**Theorem.** Suppose $0<\gamma<\pi/2$, $A\ge\gamma$,
$B\ge\pi+\gamma$ and
$$
              2\gamma<\max\{\pi-Bd,\ \pi/2-Ad,\ \pi-2A\}.        \tag{1}
$$
For every sufficiently small fixed $\delta>0$,
$$
                       E(\delta)=S\cos(a/S).                   \tag{2}
$$
If $\tan\gamma\ge 7/3$, the infimum is **not attained**:
every finite covering net and admissible schedule identifies
the winding at equality. Thus for these gaps the exact
identifying interval is $[0,S\cos(a/S)]$.

The same claims hold for observations at **all times** on
a finite net, without (1). The examples work simultaneously
for every time; restrict continuous observations to a sufficiently
fine schedule for identification.

The lower bound is due to [Xiarui Zhan, #968](https://github.com/OpenRSI-Foundation/physics-commons/issues/968),
who matched it through fourth order. Our upper bound uses a
lift with exact speed along a single meridian and a transverse
correction. Nonattainment uses rigidity of simultaneous equality
on several rays at a topological obstruction. This is a partial
solution. We do not claim the constant $7/3$ is optimal or
resolve attainment at smaller gaps or the general parameter
boundary.

\newpage

## 1. Inputs and conventions

We use [#968's pinned proof](https://github.com/xiaruizhan/pc-90037-floquet-sampling/blob/48abb273e428cc91e7e7618b79b84a234bdbd4b3/research/proof.md),
Theorem 1 and Proposition 4. In brief, for noise
$\varepsilon<S\cos(a/S)$ and small $a$, the endpoint obstacle
is excluded by the length metric outside the forbidden cap.
To check the remaining sufficient tests:

* If $2\gamma<\pi-Bd$, then
  $\varepsilon^2+\sin^2a<\cos^2(Bd/2)$ for small $a$.
* Otherwise take $\beta=2\arcsin\varepsilon<2\gamma$.
  We have $\beta+2a<\pi$. By (1), at least one of
  $2A+\beta+2a<\pi$ and
  $2\beta+4a+2A(1-\delta)_+d<\pi$ holds for small $a$.

These tests apply uniformly to every allowed schedule and net.
Their background includes [#924](https://github.com/OpenRSI-Foundation/physics-commons/issues/924)
and [#925](https://github.com/OpenRSI-Foundation/physics-commons/issues/925).
We return to the equality case in Section 6.

Use time $\tau=t/T$ and identify $a_0+v\in S^3$ with
$a_0 I-i v\cdot\sigma$. The imaginary quaternion commutator
is twice the cross product; Euclidean quaternion distance is
matrix operator-norm distance. Denote the third coordinate
unit vector by $z$ and an equatorial unit vector by $e_\theta$.
Define
$$
 n_s(f,\theta)=s\cos f\,z+\sin f\,e_\theta,\quad
 Q_s=\exp(\gamma n_s)=C+S n_s,\qquad s\in\{+1,-1\}.
$$
We construct paths $g_s$ from 1 to $Q_s$, with generator
$w_s=(\partial_\tau g_s)g_s^{-1}$. The actual paths are
$$
                  U_s(\tau)=\exp(\pi\tau x)\, g_s(\tau),
                  \qquad x=e_0 .                             \tag{3}
$$
Here the same spin rotation as in #968, Eq. (12), provides
speed slack near the two poles. The actual dimensionless
Hamiltonian $TH_s/\hbar$ is
$(\pi x+\operatorname{Ad}_{\exp(\pi\tau x)}w_s)\cdot\sigma$.
Thus we need $|\pi x+w_s|\le B$ and spatial Lipschitz
constant at most $A$ for $w_s$. Use this Hamiltonian on
$0\le\tau<1$ and repeat periodically. The endpoint is $-Q_s$,
with angular gap exactly $\gamma$. We also use general unit
vectors $n_s$ in (3) away from the poles, always with
$Q_s=\exp(\gamma n_s)$.

\newpage

## 2. Exact meridional speed

For each sign and azimuth put
$$
 J=\tfrac{s}{2}z\times e_\theta,\quad q_0=\exp(s\gamma z),
 \quad D=\operatorname{Ad}_{q_0^{-1}}J-J,\quad M=J+\tau D .
$$
Both $J,D$ are horizontal and $|D|=\sin\gamma=S$ because
conjugation rotates by angle $2\gamma$ up to sign. Near
the pole use the lift
$$
                g_s=\exp(s\tau\gamma z)\exp(fM)\exp(-fJ).
                                                                  \tag{4}
$$
At $\tau=0$ it is 1. At $\tau=1$ it is
$\exp(fJ)q_0\exp(-fJ)=Q_s$, by rotation about $s z\times e_\theta$.
At $f=0$ the generator is $s\gamma z$.

The body derivative $g_s^{-1}\partial_f g_s$ is
$\tau\operatorname{Ad}_{\exp(fJ)}D$. Differentiating in time,
or commuting the two derivatives, gives
$$
      \partial_f w_s=
            \operatorname{Ad}_{\exp(s\tau\gamma z)\exp(fM)}D,
       \qquad |\partial_f w_s|=S .                             \tag{5}
$$

**Transverse correction.** Fix orthogonal horizontal unit
vectors $b_1,b_2$ and use (4) along $b_1$ with signed angle
$q$ in place of $f$. Denote this path by $g$, its generator
by $w$, and its endpoint by $Q=C+S m(q)$, where
$m(q)=s\cos q\,z+\sin q\,b_1$. Introduce a second coordinate
$p$ and put
$$
 \begin{aligned}
 n&=\cos p\,m(q)+\sin p\,b_2,\qquad
 u=\log\big(Q^{-1}(C+S n)\big),\\
 G&=g\exp(\tau u),\qquad W=(\partial_\tau G)G^{-1}
                         =w+\operatorname{Ad}_g u .
 \end{aligned}                                                  \tag{6}
$$
This logarithm is smooth near the identity; $G$ joins 1 to
$C+S n$. In the body frame write $V=Q^{-1}Q_q$ and
$P=Q^{-1}S b_2$. Then $|V|=|P|=S$, $V\cdot P=0$, by
isometry of left multiplication. Also $P_q=-VP$ is
perpendicular to $V$. At $p=0$, by (4)–(6),
$$
 W_q=\operatorname{Ad}_g V,\quad W_p=\operatorname{Ad}_g P,\quad
 W_{qp}=\operatorname{Ad}_g(P_q+[\tau V,P]).
$$
In particular $W_q\cdot W_{qp}=0$. Hence uniformly for
small $p,q$ and $0\le\tau\le1$, for either sign,
$$
 |W_q|^2\le S^2+H_1 p^2,\qquad |W_q\cdot W_p|\le H_2|p|.       \tag{7}
$$

\newpage

## 3. A thin ambiguity region

Use perpendicular planar coordinates $(Y,X)$ measured in
units of $S/A$ in momentum, oriented in the target by
$b_1,b_2$. In a fixed small disk set
$$
                 p=X/2,\qquad q=Y(1-D_0p^2),                 \tag{8}
$$
where $D_0$ is a large constant. We claim
$$
       \|D_{Y,X}W\|\le S,\qquad f:=\arccos(\cos p\cos q)\ge |Y|.
                                                                  \tag{9}
$$
The first inequality yields the required momentum bound $A$.
The second means that to hide the points of small polar angle
one need only hide a strip, however narrow the transverse gain.

Indeed, $W_Y=(1-D_0p^2)W_q$, $W_X=W_p/2-D_0Yp W_q$.
Use $D_0p^2\le1$, $D_0|Y|\le1$, and shrink the disk so that
$|W_q|^2\le2S^2$. Then
$$
 \begin{aligned}
 S^2-|W_Y|^2 &\ge (D_0 S^2-H_1)p^2,\\
 |W_Y\cdot W_X| &\le (H_2/2+2S^2)|p|,\qquad
 S^2-|W_X|^2\ge S^2/2 .
 \end{aligned}
$$
The last bound uses continuity and $|W_X|=S/2$ at the
origin. Choose $D_0$ so that
$(D_0 S^2-H_1)S^2/2>(H_2/2+2S^2)^2$, then take the disk
small enough for these estimates. The determinant test proves
the first claim, including $p=0$. For the other, on the same
disk after shrinking,
$$
 \cos Y-\cos p\cos q
 \ge (1-\cos p)\cos q-|Y|\,|Y-q|
 \ge (1/6-D_0Y^2)p^2\ge0.
$$
These are estimates on a fixed neighborhood independent of
the sampling radius. The pole is reached only at the center.

To switch from (6) to the ordinary path $G^{\rm st}=\exp(\tau\gamma n)$,
use
$$
 G^v=\frac{(1-v)G+vG^{\rm st}}{|(1-v)G+vG^{\rm st}|},
                     \qquad 0\le v\le1 .                        \tag{10}
$$
The two paths agree at the spatial origin and at both times
$\tau=0,1$. The interpolation is thus smooth locally, including
in $v$, and its generator is $s\gamma z+O(|p|+|q|)$.
This gives speed at most $\sqrt{\pi^2+\gamma^2}+O(|p|+|q|)<\pi+\gamma$
in (3). Ordinary paths obey the speed bound $\pi+\gamma$
everywhere by the triangle inequality.

\newpage

## 4. A patch with slack

We recall why the insertion can be made even at $A=\gamma$.
Use the degree $-1$, one-Lipschitz map $n$ of
[#968, §9](https://github.com/xiaruizhan/pc-90037-floquet-sampling/blob/48abb273e428cc91e7e7618b79b84a234bdbd4b3/research/proof.md).
We detail its properties for the patch needed here.

In the square $[-\pi,\pi]^2$ use polar coordinates $r,\varphi$.
Take the sphere map of azimuth $\varphi$ and polar angle
$$
 P=\max(0,\pi-r+bH),\quad
 b=\max(0,-\cos4\varphi)^2,\quad
 H=\frac{(r-3)_+}{2(1+20(r-3)_+)} .
$$
The protruding part fits strictly within the square since
$r\le\pi+1/40<\pi/\cos(\pi/8)$ there and it lies around the
diagonals. The boundary is north. Homotoping $b$ to zero gives
the degree $-1$ polar disk. In $r>3$ where $P>0$,
$$
        P_r^2+\frac{P_\varphi^2}{r^2-\sin^2 P}\le1,
$$
since $P_r^2\le1-bH'$, $|b'|^2\le64 b$ and
$H^2/H'=(r-3)^2/2$. The second term is at most
$4(r-3)^2 bH'$. This is precisely the differential Lipschitz
test $dP^2+\sin^2 P\,d\varphi^2\le dr^2+r^2d\varphi^2$.
Elsewhere the ordinary polar disk or constancy gives the bound.

At $(r,\varphi)=(3.01,\pi/4)$ the two singular values are
positive and strictly below one. Its image has no other preimage
by azimuth and strict radial decrease while positive.
Rotate the target to take this image to $-z$ and denote this
point of the torus by $k_*$. In Euclidean coordinates $y=k-k_*$
take $R>0$ sufficiently small and put
$u_0(y)=\log_{-z} n(k_*+y)$ in the tangent plane identified
with the horizontal plane. On $|y|\le R$,
$$
 |u_0|<\pi/2,\quad \|Du_0\|\le\lambda<1,\qquad
       (Oe)\cdot u_0(r e)\ge c r
$$
for all unit $e$ and $0\le r\le R$, with $O$ orthogonal and
$c>0$. Take $O$ from the polar decomposition of the invertible
derivative at zero, then shrink the disk. Outside this disk
$n$ stays a positive distance from the south pole.

The exterior negative texture is $n$, the positive one its
fold $(n_1,n_2,|n_3|)$. We will modify them only inside the
disk. The modified negative image there stays in the southern
hemisphere so the degree remains $-1$ by tangent-plane
interpolation. The fold always has degree zero.

\newpage

### Installing the local paths

Write $y=r e$. Take $b_1,b_2$ to be the columns of $O$ and
$(Y,X)=(A/S)y$. Use (6), (8) on $r\le h$, with $h>0$
a sufficiently small **fixed** radius. On $r=h$ write the
negative texture in normal coordinates at $-z$ as $v_h(e)$.
By (8) its differential at the center before restriction to
the circle is $(A/S)O\operatorname{diag}(1,1/2)$. Thus for
constants independent of $h$,
$$
 (Oe)\cdot v_h(e)\ge c_1 h,\qquad |v_h|+|\partial_\theta v_h|\le C_1 h
$$
where $\theta$ parametrizes the unit circle and $c_1>0$.

Freeze the arguments of (6) at $h e$ up to radius $Kh$, for
a large constant $K$. Radial projection to the disk does not
increase the Lipschitz constant. On $Kh\le r\le2Kh$ keep
those arguments and use (10) with $v=(r-Kh)/(Kh)$. The
generator's derivatives in $\theta$ and $v$ are both $O(h)$
by smoothness and independence of these variables at $h=0$.
Thus its spatial derivative is bounded by $C_2/K$, less than
$A$ for $K$ sufficiently large.

On $2Kh\le r\le R$ use the ordinary paths with negative
texture given by the exponential at $-z$ of
$$
 v_*(y)=(1-\chi)v_h(e)+\chi u_0(y),\qquad
 \chi=\min(1,\alpha\log(r/(2Kh))).
$$
Use its fold for the positive sign, as also holds in the core.
Take $0<\alpha<(1-\lambda)/3$, $K$ sufficiently large,
then $h$ sufficiently small to have $\chi=1$ before $R$.
The dot product with $Oe$ is positive, $|v_*|<\pi/2$ and
$$
 \|Dv_*\|\le \max(C_1/(2K),\lambda)
                     +\alpha(C_1/(2K)+\lambda)<1
$$
since $|u_0|\le\lambda r$. The spherical exponential here
is nonexpanding by the polar metric. So is the fold in
Euclidean chord distance. The ordinary generator $\gamma n_s$
therefore has derivative norm at most $\gamma\le A$, also
on the unmodified exterior. The continuous piecewise bounds
give the torus Lipschitz bound, e.g. integrate the weak
derivative after smoothing the periodic lift. All bounds are
uniform in time and the construction is jointly measurable.

\newpage

## 5. Winding and finite measurements

**Winding.** Homotope all paths (10), including $v=0$, to
the ordinary paths by moving $v$ to 1. No speed constraint is
needed in the homotopy, which has fixed endpoints and matches
the exterior. The modified negative
texture has degree $-1$ as noted in Section 4, and the positive
one is its fold. To check the sign, replace the common first
factor in (3) by $e^{-i\pi\tau}I$. This multiplies each
periodization on the left by a time-only loop and hence
does not change the winding. Indeed the cubic trace for a
product differs from the sum by an exact form, by the
Maurer–Cartan identity, and the time-only term vanishes.
These identities extend to continuous maps by approximation.

The resulting ordinary paths come from
$\pi I+\gamma n_s\cdot\sigma$ in dimensionless units.
The principal periodization is
$\exp(-2\pi i\tau (I+n_s\cdot\sigma)/2)$, of winding
$-\deg n_s$ as in the [static calculation](https://github.com/JHollenb/physics-commons-results/blob/034ad7f05e08ae1238e7477ee40d81170c9c3cb1/symbolic/floquet-flat-band/README.md).
Indeed after discarding the scalar differential in the trace
of a commutator, the integrand including normalization is
$-\sin^2(\pi\tau)n_s\cdot(\partial_1 n_s\times\partial_2 n_s)/(2\pi)$.
This gives windings $0,1$.

**All-time errors.** Use the argument of #968, Section 6,
with our different paths. In the modified core and frozen
annuli the squared half-distance of the two propagators in
operator norm is smooth in $(p,q,v,\tau)$ by (6), (10) and
the Euclidean quaternion distance. At $p=q=0$ it equals
$\sin^2(\gamma\tau)$ with derivative $\gamma\sin(2\gamma)>0$
at $\tau=1$. Thus it increases on a fixed terminal time
interval uniformly for small $p,q$ and all $v$. On the rest
of the period it stays strictly below the terminal value
by compactness and the strict slack at $p=q=0$. So choosing
$h$ small enough, at every such momentum the maximum
half-distance is $S\cos f$. Elsewhere the two ordinary paths
agree or have half-distance $\sin(\tau\gamma)\cos f$ with
$f$ the negative texture's angle from the south pole.
Outside the open core the negative texture stays a fixed
positive distance from that pole, by construction and
compactness.

Fix $\delta>0$ sufficiently small and take **any**
$0<b<a/S$. Exclude only the part of the open core with
$|Y|<b$. By (9) and the exterior separation, the half-distance
on the remaining set is at most $S\cos b$ at every time.
Moving normally out to $Y=b$ or $-b$, whichever is nearer,
or reaching the core boundary first, takes at most
$Sb/A<\delta$. Thus the open $\delta$-balls centered on the
remaining set cover the torus; take a finite subcover. On
its centers use the arithmetic midpoints as the record,
with any schedule, e.g. $\lceil T/\Delta\rceil$ equal steps.
Letting $b$ approach $a/S$ proves (2). The use of an open
cover here does not give attainment.

\newpage

## 6. Equality forces saturated rays

Suppose now that $\tan\gamma\ge7/3$, and take
$\varepsilon=S\cos(a/S)$ at a sufficiently small $\delta$.
Then $\gamma>\pi/4$, so (1) forces $Bd<\pi-2\gamma$.
Consequently the time interpolation test of #968,
Theorem 1, is still **strict**, and $\beta<2\gamma$.
We spell out the reduction we use from its Sections 2–4.

Remove the scalar phases by lifting each drive to its integrated
scalar generator and quaternion path. The metric on the lift
is absolute phase difference plus spherical distance. Each
path has speed at most $B$ in normalized time and spatial
Lipschitz constant at most $A$ at the endpoint. The admissible
endpoints are in balls of radius $\pi-\gamma$ around
$(m\pi,(-1)^m)$. The lifts at measured sites are within
$\beta$ of each other at every sampled time: the possible
center shifts cannot change since $\beta+Bd<\pi$, and
start at zero. Thus the terminal ball is the same for both
drives by $\beta<2\gamma$ and connectedness. Straighten
both scalar phases to $m\pi\tau$ by interpolation. This does
not cross the cut since it decreases the terminal scalar
distance to $m\pi$.

The two quaternion paths now have a homotopy starting at
identity whose terminal slice joins their final values by
the short arc. Indeed, #968, Section 3 interpolates by
normalized chords at sampled times and short arcs between
them using $\varepsilon^2+\sin^2 a<\cos^2(Bd/2)$, and deforms
the original paths to those time interpolants relative to
the samples. For equal winding it suffices to keep the terminal
slice away from $o=-(-1)^m$, the only remaining cut point.
We may replace that slice by a homotopic one relative to its
two ends: attach the deformation as a collar of the time
interval, adding only constant tails to the original paths.

Write $Z_1,Z_2$ for the endpoint quaternions, multiplied
by the common sign $o$ to move the forbidden point to 1.
They lie in $E=\{Z:\operatorname{dist}(Z,1)\ge\gamma\}$.
Call $k$ a hit if the short arc from $Z_1(k)$ to $Z_2(k)$
passes through 1. For any sampled momentum $q$ within
$\delta$ of a hit, #968's Section 4 gives, in intrinsic
length distance,
$$
 \pi S\le \rho_E(Z_1(k),Z_2(k))
 \le 2A\,d(k,q)+2S\arcsin(\varepsilon/S)\le\pi S.           \tag{11}
$$
Here $d(k,q)$ denotes torus distance. All inequalities
are equalities, so $d(k,q)=\delta$.


\newpage

The concatenation of the two endpoint images of $[k,q]$
and a minimizing connector at $q$ is therefore minimizing,
both images traveling at speed $A$ in momentum length.
Such a minimizer must run entirely on the boundary. Indeed,
its length is $\pi S<\pi$ so without interior contact it
would be the forbidden short geodesic. As in #968's
Section 4, a free geodesic incident at an interior contact
is tangent (rescale two adjacent equal sublengths there:
in flattened coordinates the limiting displacements are
opposite unit vectors in a half-space, hence tangent).
A geodesic from tangent contact has real part $C\cos l$
at length $l$. Thus its polar radius $r$ about 1 is in
$[\gamma,\pi-\gamma]$ on every free piece. In the metric
$dr^2+\sin^2 r\,dn^2$ the directions $n$ of the two ends
are antipodal, forcing length at least $\pi S$. Equality
forces $r$ constant and the angular curve a great semicircle.

Use local Euclidean coordinates at a hit, written as 0.
Let $u_i$ be all unit directions to the nearest centers of
the net. For some unit $z$ in the imaginary space, and
unit $e_i\perp z$, the preceding semicircles give
$$
 Z_{1,2}(r u_i)= C+S(\pm\cos f\, z+\sin f\, e_i),
             \qquad f=Ar/S,\quad 0\le r\le\delta.            \tag{12}
$$
The plus sign belongs to drive 1. These $u_i$ positively
span the plane. Otherwise some direction has nonpositive
dot product with all $u_i$, and a small step in that
direction has distance greater than $\delta$ from all
centers, using finiteness and $\delta$ below the injectivity
radius. Thus 0 is interior to their convex hull, and we
can choose **all** weights $\lambda_i>0$ summing to 1
with $\sum\lambda_i u_i=0$, by giving each point a small
mass first. There are only finitely many hits: each is a
circumcenter of three noncollinear sampled points, using
only finitely many possible local translates.

## 7. A hit that cannot be removed

Suppose the windings differ. We show that at some hit
the correspondence $u_i\mapsto e_i$ is an isometry.
Near a hit let $n_j$ be the unit imaginary direction
of $Z_j$ and $\Pi$ orthogonal projection onto $z^\perp$.
Set
$$
           F(y)=\frac S{2A}\Pi(n_1(y)+n_2(y)).
$$

Its zeros there are exactly hits: the directions are in
opposite hemispheres near $\pm z$, and the sum of polar
radii is below $\pi$. Also $F$ is one-Lipschitz locally.
The imaginary parts have length at least $S$ near the
hit by the gap, and normalization of such vectors costs
at most $1/S$ by the cosine rule. By (12)
$F(r u_i)=(r+O(r^3))e_i$, so
$e_i\cdot e_j\ge u_i\cdot u_j$ by comparison as $r\to0$.

For small $y$ compare $F(y)$ with $F(r u_i)$ at
$r=\sqrt{|y|}$. Squaring the Lipschitz inequality and
using $|F(y)|\le |y|$ gives
$$
   e_i\cdot F(y)\ge u_i\cdot y-
        O(|y|^2/r+r^3+r^2|y|)=u_i\cdot y-o(|y|).
$$
In particular $|F(y)|\ge c_2|y|$ for some $c_2>0$, by
positive spanning. If $b=\sum\lambda_i e_i\ne0$, then
$b\cdot F(y)\ge-o(|y|)$, so $F$ avoids the negative
$b$-ray in a punctured neighborhood.

In that case remove the hit as follows. Displace $F$ by a
small nonnegative bump times $b$, positive at the hit and
supported in this neighborhood. Realize this by changing
$\Pi n_1$ with the corresponding factor $2A/S$, completing
to a unit vector in the same hemisphere and leaving the
polar radius unchanged. This gives a nearby $Z'_1$.
Prepend the short arc $Z_1\to Z'_1$ to the new short arc
$Z'_1\to Z_2$. The first part avoids 1 by uniform smallness
and the second by the displaced $F$. Scaling the bump
from zero gives a homotopy of the terminal slice relative
to its ends (antipodal pairs stay excluded by compactness).
If every hit allowed this, disjoint bumps would give equal
winding by Section 6.

Thus some hit has $b=0$. Then the nonnegative differences
$e_i\cdot e_j-u_i\cdot u_j$ sum to zero with strictly
positive weights $\lambda_i\lambda_j$, so all vanish.
This proves the isometry assertion. In particular two rays
have the same source and target angle $0<\xi\le 2\pi/3$,
by choosing a closest angular pair among at least three.


\newpage

## 8. A two-ray obstruction for measurable drives

Take the first drive on these rays. Write $g$ for its
actual quaternion path with scalar removed, and $w$ for
its dimensionless imaginary generator. The spatial
Lipschitz bound of $w$ is at most $A$ for a.e. time.
Use the orthonormal frame with pole $z$ in (12).

Along each ray, a.e. in $r$, the endpoint variation satisfies
$$
 Z_1^{-1}\partial_r Z_1
     = \int_0^1 \operatorname{Ad}_{g(r u_i,\tau)^{-1}}
                      \partial_r w(r u_i,\tau)\,d\tau .
$$
Indeed the endpoint sign cancels. For two momenta the
time derivative of $g(r)^{-1}g(r+h)$ is
$g(r)^{-1}(w(r+h)-w(r))g(r+h)$ along the ray, suppressing
time and direction. Integrate and take difference quotients
by Fubini and dominated convergence using the one-dimensional
Lipschitz derivatives on this very ray.

The left side has norm $A$ by (12). Equality in averaging
vectors in the ball of radius $A$ forces the integrand to
equal the left side a.e. Thus for a.e. time this determines
the radial generator derivative a.e. on both rays. Integrate
from the center and take such times decreasing to zero.
Since $g\to1$ uniformly by bounded speed, the limiting
difference from the central generator, **divided by $S$**,
is
$$
 \begin{aligned}
 R_e(f)&=\frac1S\int_0^f Z^{-1}Z'\,dl\\
       &=C\sin f\,e-S f\, z\times e-C(1-\cos f) z,\\
 Z(l)&=C+S(\cos l\,z+\sin l\,e).
 \end{aligned}                                                 \tag{13}
$$
No pointwise time trace of the Hamiltonian is assumed. The
Lipschitz bound on differences survives the limit, giving
$$
 |R_e(f)-R_{e'}(g_*)|^2
       \le f^2+g_*^2-2f g_*\cos\xi                           \tag{14}
$$
for arbitrary sufficiently small positive $f,g_*$ on
the two rays, since their source and target angles agree.


\newpage

Order $e,e'$ so that $z\cdot(e\times e')=\sin\xi>0$.
Set $f=t g_*$ with fixed $t>1$ and $u=t+1/t$. Subtract
the right side in (14) from the left, divide by
$C^2 f^2 g_*^2/12$, and let $g_*\downarrow0$. The result is
$$
    -(u^2+4-4u\cos\xi)+4\tan\gamma\sqrt{u^2-4}\sin\xi .        \tag{15}
$$
Indeed $|R_e(f)|^2=f^2-C^2 f^4/12+O(f^6)$, and the
mixed sine term in the dot product is
$CS(g_*\sin f-f\sin g_*)\sin\xi$. Swapping the larger
and smaller radii would reverse this crucial term.

We show (15) is strictly positive for an available $u>2$.
Equivalently we need
$$
       H(u,\xi)=\frac{u^2+4-4u\cos\xi}
                    {4\sqrt{u^2-4}\sin\xi}<\tan\gamma .
$$

* For $\pi/3\le\xi\le2\pi/3$ take $u=4$. Here $H$ is
  strictly increasing in $\xi$ (the derivative has sign
  $16-20\cos\xi$), reaching $7/3$ at $2\pi/3$.
  At that endpoint decrease $u$ slightly: the derivative
  in $u$ has sign $u^3-12u+16\cos\xi$, positive there.
* For $0<\xi<\pi/3$ take $p=\sin(\xi/2)<1/2$ and $u=2+2p$.
  Substitution gives
  $$
          H(u,\xi)=\frac{(5+4p)\sqrt p}
                    {4\sqrt{2+p}\sqrt{1-p^2}}<2
  $$
  by bounding the numerator by $7/\sqrt2$ and the
  denominator from below by $4\sqrt{3/2}$.

This contradicts (14) even when $\tan\gamma=7/3$.
Thus no different windings can share a record at equality
in the asserted range. The use of finiteness is essential
to this proof: positive spanning at a hit came from the
actual nearest centers, not a limiting family of nets.
