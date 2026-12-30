# Lower bounds for the folded ribbonlength of nontrivial knots

**Theorem.** Let a flat folded ribbon of width $`w`$ and length $`\ell`$ have a nontrivial knot as its centreline.

* (a) If the ribbon is a Möbius band, then $`\ell>1.795\,w`$.
* (b) If the ribbon is an annulus, then $`\ell\ge A^*w`$, where $`A^*\in(2.0597,\,2.0598)`$ is the solution of $`A=4\cos(A/2)`$.

A folded ribbon is meant in the sense of Section 1. Hence $`C_{22g}\ge1.795`$.

**Where things are proved.** This file contains the definitions, the lift to space (Section 2), the rods (Section 3), the alternation property of knotted ribbons (Proposition 4), part (b), and the weaker bound $`\ell\ge\sqrt3\,w`$ for *every* folded Möbius band, knotted or not (Section 4). `MOEBIUS.md` starts from Section 3 and Proposition 4 and proves part (a). Section 4 is not needed for the theorem; it shows what the method gives without the knot.

**Known and new.** The common bound $`C_{22g}\ge\sqrt3`$ and the bound $`\ell\ge2w`$ for annuli follow from published papers: every folded ribbon knot is a limit of smooth embedded paper bands of the same knot type [DP, Lemma 3], and for smooth bands these bounds are theorems of Schwartz [Sch] and of Montgomery and Schwartz [MS]. A stronger bound for knotted Möbius ribbons, $`\ell\ge2.060\,w`$, would follow in the same way from an unrefereed, computer-assisted bound for the constant 22f [Sch2026-22f]. The details are in Section 8. New, as far as we know, are the hand proof of (a), the constant $`A^*`$ in place of $`2`$ for annuli, and the direct treatment of flat foldings.

By scaling we take $`w=1`$.

## 1. Definitions

These are the definitions of the 22g page, which uses Section 5 of [Yar2026-22g].

**Strip.** Let $`\ell>0`$ and let $`S`$ be the quotient of $`\mathbb R\times[-\frac12,\frac12]`$ by $`\gamma(s,t)=(s+\ell,t)`$ (annulus) or by $`\gamma(s,t)=(s+\ell,-t)`$ (Möbius band). The *core* is $`t=0`$; its length is $`\ell`$. The *edge* of the strip is $`|t|=\frac12`$.

**Folding.** The *folds* are finitely many pairwise disjoint closed straight segments in $`S`$, each running from $`t=-\frac12`$ to $`t=\frac12`$. They cut $`S`$ into *faces*. A face is a closed trapezoid with two opposite sides on the edge and two *fold sides*; all four sides have positive length. A *folding* is a continuous map $`F:S\to\mathbb R^2`$ that is an isometry on every face and maps the two faces at a fold to the same side of the line of the image of the fold. There are at least two faces: without folds $`F`$ would map the closed core isometrically into a straight line, and with one face $`F`$ would be injective on a trapezoid and still map its two fold sides to the same segment.

For a face $`f`$ let $`T_f=F(f)`$, a closed trapezoid. For a fold $`i`$ let $`\sigma_i`$ be its image, a segment, and let $`\Lambda_i`$ be the line of $`\sigma_i`$. Two sides of a trapezoid never lie on one line, so
(1) two different folds of the same face have images on different lines, and these images are disjoint.

**Layer order.** Faces $`f\ne g`$ *overlap* if $`\operatorname{int}T_f\cap\operatorname{int}T_g\ne\emptyset`$. For every pair of overlapping faces it is given which one is above the other, once for the whole overlap. We say that $`g`$ is *between* $`f`$ and $`f'`$ if it is above one of them and below the other. The rules are:

* (L1) For every $`x\in\mathbb R^2`$ the faces $`f`$ with $`x\in\operatorname{int}T_f`$ are totally ordered.
* (L2) If $`\operatorname{int}T_g`$ meets the relative interior of $`\sigma_i`$, then $`g`$ is not between the two faces at the fold $`i`$.
* (L3) If two folds lie on the same line, their images overlap in a segment, and their faces lie on the same side of the line, then the two pairs of faces do not interleave: either no face of either pair is between the faces of the other pair (the pairs are *separated*), or both faces of one pair are between the faces of the other pair (that pair is *nested*).

Nested folds on one line are allowed. If one forbids them, there are fewer ribbons, and the lower bound still holds.

**Knot.** $`D=F(\text{core})`$ is a closed polygon with its vertices at the folds. If $`D`$ is a regular diagram, then at a crossing the strand in the upper face goes over, and $`K`$ is the knot of this diagram. If $`D`$ is not regular, for example because edges overlap, $`K`$ is defined by the lift in Section 2; see the remark there. $`C_{22g}`$ is the infimum of $`\ell/w`$ over all folded ribbons, annular or Möbius, for which $`K`$ is nontrivial.

## 2. The lift

Fix $`\eta\in(0,\frac14)`$. Put $`\omega=1-2\eta`$ and $`S'=\{|t|\le\omega/2\}\subset S`$.

**Proposition 1.** There are a piecewise linear embedding $`\Psi=(\Phi,z):S'\to\mathbb R^2\times\mathbb R`$ and a decomposition of $`S'`$ into pairwise disjoint straight segments, called *rods*, such that:

* (i) $`\Phi`$ does not increase the length of curves.
* (ii) Every rod joins the two edge lines $`t=\pm\omega/2`$. The rods form a closed family $`R_u`$, $`u\in\mathbb R/P\mathbb Z`$, whose ends depend continuously and piecewise linearly on $`u`$. Different parameters modulo $`P`$ give different rods, and while $`u`$ runs through one period the ends of the rods run through the whole edge of $`S'`$ exactly once and never turn back. $`\Phi`$ maps every rod isometrically onto a segment.
* (iii) $`\Psi(\text{core})`$ is a knot of type $`K`$.

*Nested folds.* Write $`i\triangleleft j`$ if the folds $`i,j`$ are as in (L3) and both faces at $`i`$ are between the faces at $`j`$. **There is no cycle** $`i_1\triangleleft i_2\triangleleft\dots\triangleleft i_m\triangleleft i_1`$. Suppose there is one, and let $`m`$ be minimal. All its folds lie on one line $`\Lambda`$ with their faces on one side. Near a point of the relative interior of $`\sigma_i`$ each face at $`i`$ is a half-disc. So if the relative interiors of some of these $`\sigma_i`$ have a common point $`x`$, then all their faces contain in their interiors the points $`y`$ close to $`x`$ on this side of $`\Lambda`$, and by (L1) these faces are totally ordered. Clearly $`m\neq1`$. If $`m=2`$, take such $`y`$ for the two folds; the highest of the faces belongs to one of the folds, and then this fold is not nested in the other one, a contradiction. Let $`m\ge3`$. Identify $`\Lambda`$ with $`\mathbb R`$ and let the relative interiors of the $`\sigma`$'s be the intervals $`J_1,\dots,J_m`$. Let $`J_k`$ be one whose right end $`b`$ is smallest. $`J_{k-1}`$ and $`J_{k+1}`$ (cyclic indices) meet $`J_k`$ and do not end before $`b`$, so all three contain the points just to the left of $`b`$. For $`y`$ as above the six faces are totally ordered, so $`i_{k-1}\triangleleft i_k\triangleleft i_{k+1}`$ gives $`i_{k-1}\triangleleft i_{k+1}`$. This gives a cycle of length $`m-1`$, a contradiction.

So $`c_i=1+\max\{m: \text{there is a chain } i\triangleleft i_1\triangleleft\dots\triangleleft i_m\}`$ is finite, and $`i\triangleleft j`$ implies $`c_i>c_j`$. For $`\delta>0`$ put $`\delta_i=c_i\delta`$. *Inner folds get the larger $`\delta_i`$; they will turn back earlier.*

*Height functions.* For a face $`g`$ let $`\mu_g(x)`$ be the minimum of the signed distances of $`x`$ from the four side lines of $`T_g`$ (positive on the side of $`T_g`$) if this minimum is positive, and $`0`$ otherwise. This is a continuous piecewise linear function, positive exactly on $`\operatorname{int}T_g`$. Put
```math
z_f(x)=\sum_g\varepsilon(f,g)\,\mu_g(x),\qquad \varepsilon(f,g)=\begin{cases}1&f\text{ above }g\\-1&f\text{ below }g\\0&f=g\text{ or no overlap.}\end{cases}
```
(2) *If $`x\in\operatorname{int}T_f\cap\operatorname{int}T_g`$ and $`f`$ is above $`g`$, then $`z_f(x)>z_g(x)`$.* Indeed $`z_f(x)-z_g(x)=\sum_k(\varepsilon(f,k)-\varepsilon(g,k))\mu_k(x)`$. Only faces $`k`$ with $`x\in\operatorname{int}T_k`$ contribute. By (L1) these are totally ordered, so $`\varepsilon(f,k)\ge\varepsilon(g,k)`$ for each of them, and the terms for $`k=f`$ and $`k=g`$ are $`\mu_f(x)>0`$ and $`\mu_g(x)>0`$.

*Collars.* Near the fold $`i`$ use Cartesian coordinates $`(a,b)`$ in the strip, where $`a`$ is the signed distance from the line of the fold and $`b`$ runs along it, and coordinates in the plane such that $`F(a,b)=(|a|,b)`$; so $`\Lambda_i=\{a=0\}`$. The *collar* $`\kappa_i`$ is the set of points of $`S'`$ near the fold with $`|a|\le\delta_i`$. It is a parallelogram with two sides on the edge lines of $`S'`$. For small $`\delta`$ the collars are pairwise disjoint and $`\kappa_i`$ lies in the two faces at $`i`$. (If the fold is not perpendicular to the edge, this parallelogram is not a rectangle in $`(a,b)`$.) Define
```math
\Phi=F\ \text{ outside the collars},\qquad \Phi(a,b)=(\delta_i,b)\ \text{ on }\kappa_i.
```
So the ribbon turns back at the distance $`\delta_i`$ from the line $`\Lambda_i`$. $`\Phi`$ is continuous, and it is an isometry on faces without collars and a projection on collars, which gives (i).

Let $`P_f`$ be the image under $`F`$ of the part of $`f\cap S'`$ outside the open collars $`\{|a|<\delta_i\}`$. It is compact and lies in $`\operatorname{int}T_f`$. Let $`\tau_i=\Phi(\kappa_i)`$, a segment on the line at distance $`\delta_i`$ from $`\Lambda_i`$, and let $`\sigma_i'=F(\text{fold }i\cap S')`$, a compact part of the relative interior of $`\sigma_i`$. As $`\delta\to0`$, the segment $`\tau_i`$ tends to $`\sigma_i'`$. So for small $`\delta`$ it lies in the interiors of both faces at $`i`$.

*The third coordinate.* On the part of a face $`f`$ outside the open collars put $`z=z_f\circ F`$. On $`\kappa_i`$, with the face $`f`$ on the side $`a\le0`$ and $`f'`$ on the side $`a\ge0`$, we first define $`z`$ on the rectangle $`Q_i=[-\delta_i,\delta_i]\times B_i`$, where $`B_i`$ is the range of $`b`$ on $`\kappa_i`$, and then restrict it to $`\kappa_i\subset Q_i`$. On $`Q_i`$ let $`z`$ go for every fixed $`b`$ strictly monotonically from $`z_f(\delta_i,b)`$ at $`a=-\delta_i`$ to $`z_{f'}(\delta_i,b)`$ at $`a=\delta_i`$. Here $`\{\delta_i\}\times B_i=\tau_i`$, which lies in the interiors of both images, so by (2) these two numbers are different and their order does not depend on $`b`$. A piecewise linear choice is possible: divide the range of $`b`$ into intervals on which $`z_f(\delta_i,\cdot)`$ and $`z_{f'}(\delta_i,\cdot)`$ are affine, cut each rectangle $`[-\delta_i,\delta_i]\times[b_k,b_{k+1}]`$ by a diagonal, and interpolate on the triangles. (Each triangle has a side parallel to the $`a`$-axis, so the $`a`$-derivative of $`z`$ has the right sign on it.) So $`\Psi(\kappa_i)`$ is a vertical *wall* over $`\tau_i`$; over $`y\in\tau_i`$ it lies in the closed interval $`I_i(y)`$ between $`z_f(y)`$ and $`z_{f'}(y)`$.

**Claim.** For all sufficiently small $`\delta`$ the following holds.

* (A) If $`y\in\tau_i\cap P_g`$ and $`g`$ is not a face at the fold $`i`$, then $`z_g(y)\notin I_i(y)`$.
* (B) If $`i\ne j`$ and $`y\in\tau_i\cap\tau_j`$, then $`I_i(y)\cap I_j(y)=\emptyset`$.

*Proof.* Let $`f,f'`$ be the faces at $`i`$. Suppose that (A) fails for arbitrarily small $`\delta`$. There are finitely many pairs $`(i,g)`$, so there are a fixed pair, a sequence $`\delta\to0`$ and points $`y=y(\delta)\in\tau_i\cap P_g`$ with $`z_g(y)\in I_i(y)`$. All three faces contain $`y`$ in their interiors, so by (2) $`g`$ is between $`f`$ and $`f'`$. Pass to a subsequence with $`y\to y_0`$. Then:

1. $`y_0\in\sigma_i'`$, and $`y_0=F(x_0)`$ with $`x_0\in g\cap S'`$, because $`\tau_i\to\sigma_i'`$ and $`P_g\subset F(g\cap S')`$, which is compact.
2. By (L2) $`y_0\notin\operatorname{int}T_g`$. So $`x_0`$ is on a side of $`g`$. It is not on the edge of the strip, because $`x_0\in S'`$. So $`x_0`$ is a point of a fold $`j`$ of $`g`$ and not an end of this fold. Hence $`y_0`$ is in the relative interior of $`\sigma_j`$, and near $`y_0`$ the set $`T_g`$ is a half-disc bounded by $`\Lambda_j`$.
3. $`\Lambda_i=\Lambda_j`$. Otherwise $`\sigma_i`$ crosses $`\Lambda_j`$ at $`y_0`$, which is in the relative interior of $`\sigma_i`$, and so the relative interior of $`\sigma_i`$ meets $`\operatorname{int}T_g`$, against (L2).
4. The faces at $`i`$ and at $`j`$ lie on the same side of this line, because $`y\in\operatorname{int}T_f\cap\operatorname{int}T_g`$ is close to $`y_0`$ and not on the line. Also $`i\ne j`$, because $`g`$ is not a face at $`i`$, and by (1) the folds $`i`$ and $`j`$ have no common face. The images $`\sigma_i,\sigma_j`$ overlap in a segment, because $`y_0`$ is in both relative interiors.
5. So (L3) applies to $`i`$ and $`j`$. Since $`g`$ is between $`f`$ and $`f'`$, one pair is nested in the other. The pair at $`i`$ is not nested in the pair at $`j`$, because then $`g`$ would be above or below both $`f`$ and $`f'`$. So both faces at $`j`$ are between the faces at $`i`$, that is, $`j\triangleleft i`$ and $`\delta_j>\delta_i`$. But $`y\in P_g`$ has at least the distance $`\delta_j`$ from $`\Lambda_j`$, and $`y\in\tau_i`$ has the distance $`\delta_i`$ from $`\Lambda_i=\Lambda_j`$. This is a contradiction.

Now suppose that (B) fails for a fixed pair $`i\ne j`$, a sequence $`\delta\to0`$ and points $`y\in\tau_i\cap\tau_j`$, and let $`y\to y_0`$. Then $`y_0\in\sigma_i'\cap\sigma_j'`$, so by (1) the folds $`i,j`$ have no common face. The four faces at $`i`$ and $`j`$ contain $`y`$ in their interiors, so by (2) the four ends of the two intervals $`I_i(y),I_j(y)`$ are different, and since the intervals meet, an end of one lies in the other. After exchanging $`i`$ and $`j`$ if necessary, a face $`g`$ at $`j`$ is between $`f`$ and $`f'`$. Now $`y_0`$ is in the relative interior of $`\sigma_j`$, so $`T_g`$ is a half-disc near $`y_0`$. Steps 3 and 4 apply word for word, and (L3) gives $`j\triangleleft i`$, so $`\delta_j>\delta_i`$. But $`y`$ has the distance $`\delta_i`$ from $`\Lambda_i`$ and $`\delta_j`$ from $`\Lambda_j=\Lambda_i`$, a contradiction. $`\square`$

The steps show what happens in the special positions. A face on the other side of $`\Lambda_i`$, or a fold on $`\Lambda_i`$ with its faces on the other side, never meets the wall over $`\tau_i`$, because the wall is at a positive distance from $`\Lambda_i`$ on the side of its own faces. A face $`g`$ on the same side that touches $`\Lambda_i`$ only with its edge on the edge of the strip, or with a corner, may lie between the two faces at $`i`$; it is kept away from the wall because we work in $`S'`$ (step 2). Ends of folds play no role for the same reason.

*$`\Psi`$ is injective.* Let $`\Psi(x)=\Psi(x')`$ and $`y=\Phi(x)=\Phi(x')`$. If $`x`$ and $`x'`$ are outside the open collars, in faces $`f`$ and $`g`$, then $`y\in P_f\cap P_g`$ and $`z_f(y)=z_g(y)`$, so $`f=g`$ by (2), and $`x=x'`$ because $`F`$ is injective on a face. If $`x`$ is in the open collar of $`i`$ and $`x'`$ is outside the open collars, in a face $`g`$, then $`g`$ is not a face at $`i`$, because $`z(x)`$ lies strictly between the heights $`z_f(y),z_{f'}(y)`$ of these two faces; so (A) gives a contradiction. If $`x\in\kappa_i`$ and $`x'\in\kappa_j`$, then $`i=j`$ by (B); the points have the same coordinate $`b`$, and $`z`$ is strictly monotone in $`a`$, so $`x=x'`$. A continuous injective map of a compact space is an embedding.

*Rods.* In the collar $`\kappa_i`$ the rods are the segments $`a=\text{const}`$. Outside the open collars a face $`f\cap S'`$ is a trapezoid with parallel sides on the edge lines of $`S'`$, both of positive length for small $`\delta`$. Here the rods join the points that divide these two parallel sides in the same ratio $`\lambda:(1-\lambda)`$, $`0\le\lambda\le1`$. The rods are pairwise disjoint, except that the last rod of one piece is the first rod of the next, and they fill $`S'`$. Parametrise them by $`t`$ such that $`a`$, respectively $`\lambda`$, is an affine function of $`t`$ on each piece. $`\Phi`$ is isometric on each rod: in the collars it maps $`(a,b)`$ to $`(\delta_i,b)`$, and elsewhere it equals $`F`$. This is (ii).

*Knot.* The projection of $`\Psi(\text{core})`$ to the plane is $`D`$ with a small triangle cut off at each vertex. If $`D`$ is regular and $`\delta`$ is small, this is a diagram with the same crossings as $`D`$, and by (2) the strand in the upper face goes over. So $`\Psi(\text{core})`$ has type $`K`$. This proves Proposition 1. $`\square`$

*Remark (diagrams that are not regular).* The type of $`\Psi(\text{core})`$ does not depend on the choices, and we *define* $`K`$ as this type. The choices are $`\eta`$, $`\delta`$, the height functions and the interpolation in the collars. *Fixed $`\eta`$ and $`\delta`$.* The proofs of (A) and (B) use the heights only through (2), that is, through the layer order; so the bound for $`\delta`$ is the same for all systems of continuous height functions with (2). These systems form a convex set, and so do the functions on $`Q_i`$ that are strictly monotone in $`a`$ with given end values. So two lifts with the same $`\eta`$ and $`\delta`$ are joined by a path of lifts. With a common subdivision the images of the core along this path are embedded polygons with a bounded number of vertices that move continuously, and such a family is an isotopy of knots. *Fixed $`\eta`$, different $`\delta`$.* Let $`\delta_0`$ be below the bound. For $`\delta`$ close to $`\delta_0`$ there is a lift whose core is an embedded polygon with the same number of vertices, each close to the corresponding vertex for $`\delta_0`$. So the type is locally constant in $`\delta`$, hence constant on the interval of admissible $`\delta`$. *Different $`\eta`$.* A lift for the smaller $`\eta`$ restricts to a lift for the larger one, with the same core. This remark is needed only for diagrams that are not regular.

*Remark (folds that meet at the edge).* If one also allows triangular faces, that is, folds with a common end on the edge of the strip, the proof still works: in $`S'`$ the folds are disjoint, and (1) is used only for points in the relative interiors of the folds. So the bound also holds for the triangular stacks mentioned on the 22g page, if they satisfy (L1)–(L3).

## 3. The moving rod

From now on fix a lift with $`\eta`$ and $`\delta`$ as above. Let $`p(t),q(t)`$ be the ends of the segment $`\Phi(R_t)`$, chosen continuously for $`t\in\mathbb R`$. For an annulus $`p`$ and $`q`$ have period $`P`$. For a Möbius band $`p(t+P)=q(t)`$ and $`q(t+P)=p(t)`$. Put $`r=q-p`$. A segment in the strip that joins the lines $`t=\pm\omega/2`$ has length at least $`\omega`$, and the two edge lines of $`S'`$ have total length $`2\ell`$. So by (i) and (ii)
```math
|r(t)|\ge\omega,\qquad \int_0^P(|p'|+|q'|)\,dt\le2\ell.\tag{3}
```
Write $`r=|r|(\cos\beta,\sin\beta)`$ with $`\beta:\mathbb R\to\mathbb R`$ continuous. Then $`\beta(t+P)=\beta(t)+W\pi`$ with an integer $`W`$, which is even for an annulus and odd for a Möbius band.

## 4. All Möbius bands: $`\ell\ge\sqrt3`$

The two lemmas follow Schwartz [Sch]. He proved them for smooth embedded bands in space; here we give full proofs for flat foldings.

**Lemma 2.** If $`W`$ is odd, there are two rods whose images $`\Phi(R_u),\Phi(R_v)`$ lie on perpendicular lines and are disjoint.

*Proof.* Let $`E=\{(u,v)\in\mathbb R^2:u\le v\le u+P\}`$, $`G(u,v)=\beta(v)-\beta(u)-W\pi/2`$ and $`s(u,v)=(v,u+P)`$. Then $`s`$ maps $`E`$ to itself, and
```math
G\circ s=\beta(u)+W\pi-\beta(v)-W\pi/2=-G .
```
Let $`Z=\{G=0\}`$. For $`(u,v)\in Z`$ the images of the two rods lie on perpendicular lines, since $`W`$ is odd; in particular $`R_u\ne R_v`$. Suppose that the lemma is false. Then for every $`(u,v)\in Z`$ the images meet, in exactly one point $`x(u,v)`$, which depends continuously on $`(u,v)`$. Let $`e(u,v)=\pm1`$ be the sign of the difference of the heights $`z`$ of the points of $`R_u`$ and of $`R_v`$ over $`x(u,v)`$. The difference is not $`0`$, because $`\Psi`$ is injective, and it depends continuously on $`(u,v)\in Z`$. So $`e`$ is continuous on $`Z`$. The rod $`R_{u+P}`$ is the same segment as $`R_u`$, so $`s`$ exchanges the two rods, and $`e\circ s=-e`$ on $`Z`$. In particular $`e\circ s^2=e`$.

$`s^2`$ is the translation by $`(P,P)`$, and $`E/s^2`$ is a closed annulus. By Tietze's theorem $`e`$ extends to a continuous function $`e_1:E\to\mathbb R`$ with $`e_1\circ s^2=e_1`$. Put $`e_2=\frac12(e_1-e_1\circ s)`$. Then $`e_2=e`$ on $`Z`$ and $`e_2\circ s=-e_2`$ on $`E`$. The map $`H=(G,e_2):E\to\mathbb R^2`$ has no zero, and $`H\circ s=-H`$. Since $`E`$ is simply connected, $`H`$ has a continuous argument $`\varphi:E\to\mathbb R`$. The function $`\varphi\circ s-\varphi`$ is continuous with values in $`\pi+2\pi\mathbb Z`$, so it is a constant $`(2k+1)\pi`$, and $`\varphi\circ s^2=\varphi+2(2k+1)\pi`$. But on the line $`u=v`$ we have $`G=-W\pi/2\ne0`$, so there $`H`$ stays in an open half-plane and $`\varphi`$ varies by less than $`\pi`$. The points $`(0,0)`$ and $`s^2(0,0)=(P,P)`$ lie on this line, a contradiction. $`\square`$

**Lemma 3.** If a Möbius band has two rods as in Lemma 2, then $`\ell\ge\sqrt3\,\omega`$.

*Proof.* Let $`T,B`$ be the two rods and $`T',B'`$ their images. The perpendicular lines of $`T'`$ and $`B'`$ meet in one point, and it is not in both segments. After exchanging the names if necessary, it is not in $`B'`$. So $`B'`$ lies strictly on one side of the line $`\Lambda`$ of $`T'`$, and one end of $`B'`$ has a distance $`h>|B'|\ge\omega`$ from $`\Lambda`$.

Cut $`S'`$ along $`T`$. In the universal cover $`\mathbb R\times[-\frac\omega2,\frac\omega2]`$ let $`T`$ run from $`(0,-\frac\omega2)`$ to $`(c,\frac\omega2)`$. The next copy of $`T`$ runs from $`(\ell,\frac\omega2)`$ to $`(\ell+c,-\frac\omega2)`$. So the cut band is a trapezoid with parallel sides of lengths $`\ell+c`$ and $`\ell-c`$, and $`|T'|=|T|=\sqrt{\omega^2+c^2}`$. Each of the two parallel sides runs from one end of $`T`$ to the other, and $`B`$ has one end on each of them. Choose the sign of $`c`$ (by a reflection of the strip) such that the end of $`B`$ with the distance $`h`$ is on the side of length $`\ell+c`$; here $`c`$ may be negative.

By (i) the image of the other side is a curve of length at most $`\ell-c`$ that joins the ends of $`T'`$. The image of the first side is a curve of length at most $`\ell+c`$ that joins the ends $`e_1,e_2`$ of $`T'`$ and passes through a point $`x`$ at the distance $`h`$ from $`\Lambda`$. Let $`e_2'`$ be the mirror image of $`e_2`$ in the parallel to $`\Lambda`$ through $`x`$. Then $`|e_1-x|+|x-e_2|=|e_1-x|+|x-e_2'|\ge|e_1-e_2'|=\sqrt{|T'|^2+4h^2}`$. Hence
```math
\ell-c\ge\sqrt{\omega^2+c^2},\qquad \ell+c\ge\sqrt{\omega^2+c^2+4h^2}\ge\sqrt{5\omega^2+c^2}.
```
If $`c\ge\omega/\sqrt3`$, the first inequality gives $`\ell\ge c+\sqrt{\omega^2+c^2}\ge\frac{\omega}{\sqrt3}+\frac{2\omega}{\sqrt3}=\sqrt3\,\omega`$. If $`c\le\omega/\sqrt3`$, the second one gives $`\ell\ge\sqrt{5\omega^2+c^2}-c`$. This function of $`c\in\mathbb R`$ is decreasing, so $`\ell\ge\frac{4\omega}{\sqrt3}-\frac{\omega}{\sqrt3}=\sqrt3\,\omega`$. $`\square`$

## 5. A knotted ribbon must alternate

For a unit vector $`v\in\mathbb R^2`$ let $`x(t)=v\cdot p(t)`$, $`y(t)=v\cdot q(t)`$, $`a=\min(x,y)`$ and $`b=\max(x,y)`$. These are continuous and piecewise linear, and $`a,b`$ have period $`P`$, also for a Möbius band. On the rod $`R_t`$ the function $`v\cdot\Phi`$ is affine and takes exactly the values in $`[a(t),b(t)]`$.

**Proposition 4.** Let $`K`$ be nontrivial. Then for every unit vector $`v\in\mathbb R^2`$ there are $`t_1<t_2<t_3<t_4<t_1+P`$ and $`c\in\mathbb R`$ with
```math
a(t_1)>c,\quad b(t_2)<c,\quad a(t_3)>c,\quad b(t_4)<c .
```

*Proof.* Let $`a`$ have its maximum $`c_1`$ at $`T_1`$ and $`b`$ its minimum $`c_2`$ at $`T_2`$. We define a function $`g`$ with period $`P`$.

*If* $`c_1\le c_2`$, let $`g=c_1`$. Then $`a\le g\le b`$.

*If* $`c_1>c_2`$, then $`b(T_1)\ge c_1>c_2=b(T_2)`$, so $`T_1\ne T_2`$, and we may assume $`T_2<T_1<T_2+P`$. Put
```math
g(t)=\max\bigl(c_2,\max_{[T_2,t]}a\bigr)\ \text{ on }[T_2,T_1],\qquad g(t)=\max\bigl(c_2,\max_{[t,T_2+P]}a\bigr)\ \text{ on }[T_1,T_2+P].
```
Both formulas give $`c_1`$ at $`T_1`$, and $`g=c_2`$ at $`T_2`$ and $`T_2+P`$. So $`g`$ is continuous and piecewise linear, it increases weakly on the first interval and decreases weakly on the second one, and $`g\ge a`$.

Suppose first that $`g(t)>b(t)`$ for some $`t\in[T_2,T_1]`$. Since $`b(t)\ge c_2`$, there is $`s\in[T_2,t]`$ with $`a(s)>b(t)`$. Here $`s\ne t`$ because $`a(t)\le b(t)`$; $`s\ne T_2`$ because $`a(T_2)\le c_2\le b(t)`$; and $`t\ne T_1`$ because $`b(T_1)\ge c_1\ge a(s)>b(t)`$. So $`T_2<s<t<T_1`$. Choose $`c`$ with $`b(t)<c<a(s)`$. Then $`b(T_2)=c_2\le b(t)<c`$, $`a(s)>c`$, $`b(t)<c`$ and $`a(T_1)=c_1\ge a(s)>c`$. The four parameters $`T_2,s,t,T_1`$ alternate, and after a cyclic shift this is the assertion. If $`g(t)>b(t)`$ for some $`t\in[T_1,T_2+P]`$, the same argument applies with the direction of $`t`$ reversed.

*It remains to exclude that $`a\le g\le b`$ everywhere.* In this case we construct a closed polygon $`C\subset S'`$ on which $`v\cdot\Phi`$ is given by $`g`$. Divide a period into finitely many intervals $`I_1,\dots,I_n`$ such that on each of them the rods belong to one collar or to one trapezoid, $`x`$, $`y`$ and $`g`$ are affine, $`g`$ is constant or equal to $`x`$ or equal to $`y`$, and $`y-x`$ is identically zero or has no zero inside. If $`y-x`$ is not identically zero on $`I_k`$, put $`\lambda_k=(g-x)/(y-x)\in[0,1]`$ inside $`I_k`$. It has limits at the ends of $`I_k`$: at a zero of $`y-x`$ also $`g-x`$ vanishes, since $`|g-x|\le|y-x|`$, and then the quotient of the two affine functions is constant. If $`y-x=0`$ on $`I_k`$, put $`\lambda_k=\frac12`$. Let $`C`$ be the union of the points that divide the rod $`R_t`$, $`t\in I_k`$, in the ratio $`\lambda_k(t):(1-\lambda_k(t))`$, counted from the end with the height $`x(t)`$, and, at each common end $`t`$ of two (cyclically) consecutive intervals, of the segment of $`R_t`$ between the two limits. If the two limits at $`t`$ differ, then $`x(t)=y(t)`$, and $`v\cdot\Phi=g(t)`$ on the whole rod. So $`v\cdot\Phi=g(t)`$ on $`C\cap R_t`$ for all $`t`$.

$`C`$ is a simple closed curve that meets every rod in a point or in a segment. It is a polygon: on the part of the strip that belongs to $`I_k`$ the function $`v\cdot\Phi`$ is affine; if $`g`$ is constant and $`y-x\not\equiv0`$, then $`C`$ runs there along a level line of this function; if $`g=x`$ or $`g=y`$, it runs along an edge line of $`S'`$; and if $`y-x\equiv 0`$, it runs through the midpoints of the rods, which lie on a straight segment. For a Möbius band the ends of the rods change their names after one period, but the point on the rod does not change.

$`C`$ is isotopic to the core in $`S'`$: first tilt the finitely many segments that lie in rods a little, so that $`C`$ meets every rod in one point; then move this point along its rod, in a straight line and with constant speed, to the point of the core on the same rod. The second motion does not depend on the names of the ends of a rod, so it is also defined for a Möbius band. All curves in this isotopy are simple. $`\Psi(S')`$ is a piecewise linear surface in $`\mathbb R^3`$ (extend it a little beyond its edge, since $`C`$ may touch the edge), so $`\Psi(C)`$ and $`\Psi(\text{core})`$ are isotopic in $`\mathbb R^3`$, and $`\Psi(C)`$ has type $`K`$. The height $`(v,0)\cdot\Psi=v\cdot\Phi`$ on the closed polygon $`\Psi(C)`$ equals $`g`$.

If $`g`$ is constant, $`\Psi(C)`$ is a simple closed polygon in a plane, so it is unknotted. Otherwise $`\Psi(C)`$ consists of one arc on which the height increases weakly and one on which it decreases weakly. Move the vertices by small amounts in the direction $`(v,0)`$ such that the height becomes strictly monotone on both arcs; a sufficiently small motion of the vertices does not change the knot type. Now every plane strictly between the lowest and the highest vertex on which the height is constant meets the polygon in exactly two points. The segments that join these pairs of points form an embedded disc bounded by the polygon. So the polygon is unknotted. In both cases $`K`$ is trivial, a contradiction. $`\square`$

## 6. Annuli: $`\ell\ge A^*`$

Let the ribbon be an annulus and $`K`$ nontrivial. Then $`W`$ is even. By (3), and since $`|r'|\le|p'|+|q'|`$ and $`|r'|\ge|r||\beta'|\ge\omega|\beta'|`$,
```math
2\ell\ \ge\ \int_0^P|r'|\,dt\ \ge\ \omega\int_0^P|\beta'|\,dt.\tag{4}
```

**Case $`W\ne0`$.** Then $`|W|\ge2`$, the last integral is at least $`|W|\pi\ge2\pi`$, and $`\ell\ge\pi\omega`$.

**Case $`W=0`$.** Then $`\beta`$ has period $`P`$. Let $`[\beta_0-\frac A2,\beta_0+\frac A2]`$ be the set of its values. In one period $`\beta`$ goes from its minimum to its maximum and back, so (4) gives
```math
2\ell\ge2A\,\omega.\tag{5}
```
If $`A\ge\pi`$, then $`\ell\ge\pi\omega`$. Let $`A<\pi`$ and $`v=(\cos\beta_0,\sin\beta_0)`$. For every $`t`$
```math
v\cdot q(t)-v\cdot p(t)=|r(t)|\cos(\beta(t)-\beta_0)\ge k:=\omega\cos(A/2)>0 .
```
Take $`t_1,\dots,t_4`$ and $`c`$ from Proposition 4 for this $`v`$. For $`i=1,3`$ we get $`v\cdot p(t_i)>c`$ and $`v\cdot q(t_i)>c+k`$. For $`i=2,4`$ we get $`v\cdot q(t_i)<c`$ and $`v\cdot p(t_i)<c-k`$. So between two consecutive ones of the times $`t_1,t_2,t_3,t_4,t_1+P`$ each of the points $`p`$ and $`q`$ moves by more than $`k`$. These are four intervals and two points, so
```math
2\ell>8k=8\,\omega\cos(A/2).\tag{6}
```
By (5) and (6) $`\ell\ge\omega\max(A,4\cos(A/2))`$. The first function increases in $`A`$ and the second one decreases on $`[0,\pi]`$. So the maximum is at least $`A^*`$, the value where they are equal, and $`\ell\ge A^*\omega`$. The alternating series of the cosine gives, in exact rational arithmetic, $`4\cos(A/2)-A>0`$ for $`A=2.0597`$ and $`<0`$ for $`A=2.0598`$. So $`2.0597<A^*<2.0598`$, and $`A^*<\pi`$.

In all cases $`\ell\ge A^*\omega`$.

## 7. End of the proof

Let a folded ribbon of width $`1`$ and length $`\ell`$ have a nontrivial knot $`K`$. For every $`\eta\in(0,\frac14)`$ Proposition 1 gives a lift with $`\omega=1-2\eta`$. If the ribbon is a Möbius band, the Theorem of `MOEBIUS.md`, applied to the rods of Section 3 divided by $`1-2\eta`$, gives $`2\ell\ge(\pi+0.4489)(1-2\eta)`$; the property (ALT) that it needs is Proposition 4. If it is an annulus, Section 6 gives $`\ell\ge A^*(1-2\eta)`$. The ribbon does not depend on $`\eta`$, so we can let $`\eta\to0`$. This proves the theorem, since $`(\pi+0.4489)/2=1.79524\ldots>1.795`$. So $`C_{22g}\ge\min(1.795,A^*)=1.795`$. $`\blacksquare`$

(For an unknotted Möbius band Lemmas 2 and 3 still give $`\ell\ge\sqrt3`$.)

## 8. What is known, what is new, what is not proved

**Known before.** The following three results give the bound $`\ell\ge\sqrt3\,w`$ for Möbius bands, a weaker form of part (b), and the common bound $`C_{22g}\ge\sqrt3`$.

* [DP, Lemma 3]: for every folded ribbon knot there is a sequence of smooth embedded paper bands in space that converges to it pointwise, whose aspect ratios converge to its folded ribbonlength, and whose centre lines have the same knot type. (The paper gives an outline of the proof.)
* [Sch]: a smooth embedded paper Möbius band has aspect ratio greater than $`\sqrt3`$.
* [MS, Theorem 1.1]: a smooth embedded paper cylinder whose two boundary curves form a nonsplit link has aspect ratio greater than $`2`$.

The first two give $`\ell\ge\sqrt3\,w`$ for all Möbius bands. For annuli we need that *the boundary curves of an embedded annulus with a knotted core form a nonsplit link*. This is standard: suppose that a sphere separates the two curves and is transverse to the annulus. Every arc in the annulus from one boundary curve to the other crosses the sphere, so the intersection contains circles that are essential in the annulus. Take an intersection circle that is innermost on the sphere. If it is inessential in the annulus, exchanging discs removes it, and the number of circles drops. So we may assume that it is essential. Then it is isotopic to the core in the annulus and bounds a disc on the sphere, so the core is unknotted, a contradiction. Hence the first and the third result give $`\ell\ge2w`$ for annuli with a knotted core. On 30 December 2026 the page of the constant did not mention this corollary; its lower bound was $`5/22`$ (starred).

**Known without a number.** Brown and Schwartz [BS] point out that the Triangular Limit Theorem of [Sch] implies that some $`\eta>0`$ exists such that every paper Möbius band with knotted boundary has aspect ratio at least $`\sqrt3+\eta`$. They did not compute an $`\eta`$, and they conjecture the bound $`3`$. So it was known that $`\sqrt3`$ is not sharp for knotted Möbius ribbons.

**New here** (as far as we know):

* part (a): an explicit constant, $`1.795`$, for knotted Möbius ribbons, with a proof by hand (`MOEBIUS.md`). $`\sqrt3`$ is best possible for unknotted Möbius bands, so the proof has to use the knot. It does this through Proposition 4: while the rod turns once, both of its ends also have to move back.
* the constant $`A^*=2.0597\ldots`$ for annuli. The bound $`2`$ is best possible for annuli with linked boundary curves [MS], and the limit there has an unknotted core. So an improvement must use the knot. Section 6 does this by combining the turning of the rod with the four alternations of Proposition 4.
* Proposition 4: in every direction a knotted ribbon needs four rods that alternate above and below one level. Bridge numbers were used for ribbonlength before, in [Yar2026-22g]; there the curve is counted by averaging over directions and over short pieces, which loses most of the constant. We use the whole ribbon at once and only one well-chosen direction.
* a complete proof that works directly with flat foldings and does not use smooth bands: the lift in Section 2 is proved in full, and in Lemma 2 the layer order alone gives the sign.

**Borrowed, refereed.** The idea to look for two disjoint perpendicular rods, the topological argument in Lemma 2 (Borsuk–Ulam type) and the length estimate in Lemma 3 are from Schwartz [Sch]. His theorem is about smooth embedded bands. We do not quote it; Section 4 proves what is needed for flat foldings.

**Borrowed, not refereed.** The model (L1)–(L3) and the plan of the lift (heights as sums over the order, vertical walls, inner folds turn back earlier) are in [Yar2026-22g], Section 5; see also [Epp], Section 2. Section 2 above is a complete proof, so the theorem does not rest on that preprint.

**Standard facts used without proof:** Tietze's extension theorem; a continuous map from a simply connected plane region to $`\mathbb R^2\setminus\{0\}`$ has a continuous argument; an isotopy of simple closed curves in a piecewise linear surface in $`\mathbb R^3`$ gives an isotopy in $`\mathbb R^3`$; a small motion of the vertices does not change the type of a polygonal knot; a simple closed polygon in a plane is unknotted.

**Related claim, not used here.** The list has the starred lower bound $`2.060`$ for the neighbouring constant $`C_{22f}`$ [Sch2026-22f] (merged on 30 December 2026; computer-assisted; it awaits independent verification): the aspect ratio of a smooth embedded paper Möbius band with a *knotted boundary* is at least $`2.060`$. The boundary of a Möbius band with a knotted core is knotted. So if that bound holds, then with [DP, Lemma 3] knotted Möbius ribbons satisfy $`\ell\ge2.060\,w`$. This is stronger than (a). The common bound for $`C_{22g}`$ is then decided by annuli: it is $`2`$ with [MS] and $`A^*=2.0597\ldots`$ with part (b). Our theorem does not depend on that computation.

**Not proved:**

* that $`1.795`$ or $`A^*`$ is the true value for knotted ribbons. The losses of the estimate for Möbius ribbons are discussed in Section 11 of `MOEBIUS.md`; the best rod motion with the property of Proposition 4 that we found numerically would give $`\ell=3.469`$.

**What a checker can verify by computer.** In this file the only number that is computed is $`A^*`$: check $`4\cos(A/2)-A>0`$ at $`A=2.0597`$ and $`<0`$ at $`A=2.0598`$ with rational bounds of the cosine. Two independent programs do this in exact arithmetic. The constants of `MOEBIUS.md` are checked with rational intervals by two more programs. Everything else is an argument.

## References

* [BS] B. E. Brown, R. E. Schwartz, *The crisscross and the cup: two short 3-twist paper Moebius bands*, arXiv:2310.10000.
* [DP] E. Denne, T. Patterson, *Bounded ribbonlength for knot families and multi-twist Möbius bands*, arXiv:2509.18370.
* [Epp] D. Eppstein, *Computational complexities of folding*, arXiv:2410.07666.
* [MS] N. Montgomery, R. E. Schwartz, *The optimal twisted paper cylinder*, arXiv:2309.14033.
* [Sch2026-22f] Pull request 1665 of the list of constants (andrewaschoen), *22f: proposed bounds*, 29 Dec 2026, merged 30 Dec 2026, https://github.com/teorth/optimizationproblems/pull/1665.
* [Sch] R. E. Schwartz, *The optimal paper Moebius band*, Ann. of Math. (2) 201 (2025), 291–305, arXiv:2308.12641.
* [Yar2026-22g] M. Yaromych, *Bridge number bounds ribbonlength from below*, 28 Dec 2026, preprint, hexagon:2612.10171.
