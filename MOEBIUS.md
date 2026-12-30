# Knotted Möbius ribbons are longer than $`\sqrt3`$ times their width

## 0. Result

**Theorem.** Let $`P>0`$ and let $`p,q:\mathbb R\to\mathbb R^2`$ be continuous and piecewise linear, with finitely many pieces in every bounded interval, such that
```math
p(t+P)=q(t),\qquad q(t+P)=p(t),\qquad |q(t)-p(t)|\ge1 .
```
Suppose that

* (ALT) for every unit vector $`n\in\mathbb R^2`$ there are $`c\in\mathbb R`$ and $`t_1<t_2<t_3<t_4<t_1+P`$ such that $`n\cdot p(t_i)>c`$ and $`n\cdot q(t_i)>c`$ for $`i=1,3`$, and $`n\cdot p(t_i)<c`$ and $`n\cdot q(t_i)<c`$ for $`i=2,4`$.

Then
```math
C:=\int_0^P(|p'|+|q'|)\,dt\ \ge\ \pi+0.4489\ >\ 3.59\ >\ 2\sqrt3=3.4641\ldots
```

Sections 1–8 prove the weaker bound $`C\ge\pi+0.3938`$ with constants that can be checked by hand. Section 9 changes only one function and its constants and gives $`\pi+0.4489`$.

**Corollary.** A folded Möbius ribbon of width $`w`$ whose knot is nontrivial has length $`\ell>1.795\,w`$. (With Sections 1–8 only: $`\ell>1.7676\,w`$.)

*Proof of the corollary.* Let $`w=1`$, take the rods $`p,q`$ of Section 3 of `PROOF.md`, and put $`\omega=1-2\eta`$. By (3) there, $`|q-p|\ge\omega`$ and $`\int_0^P(|p'|+|q'|)\le2\ell`$. (ALT) is Proposition 4 there. The Theorem for $`p/\omega,q/\omega`$ gives $`2\ell\ge(\pi+0.4489)(1-2\eta)`$. Let $`\eta\to0`$: $`\ell\ge(\pi+0.4489)/2>1.795`$. $`\square`$

With the bound $`2.0597`$ for annuli this gives $`C_{22g}\ge1.795`$ instead of $`\sqrt3=1.7320\ldots`$.

**Idea.** While the rod turns by $`\pi`$, the turning alone costs $`\pi`$. We show that (ALT) forces the ends to move backwards as well, and that this costs at least $`0.4489`$ more. For a direction $`\psi`$ look at the first time $`T(\psi)`$ at which the rod has this direction. By (ALT) two of the other three rods are on the same side of $`T(\psi)`$, both later or both earlier, and this forces both ends to come back to the level that they had at $`T(\psi)`$, one of them possibly with an error that the other one makes up for. If both ends come back soon, the time of the return can be charged directly (Section 6). If one end does not come back soon, then all of its forward motion near $`T(\psi)`$ has to be undone later or earlier, and this is charged to the direction $`\psi`$ (Section 7). The two estimates together are strong enough (Section 8).

**Constants (Sections 1–8).** $`K=\frac35`$, $`k(s)=1-\frac53s^2`$ for $`|s|\le K`$ and $`k(s)=0`$ for $`|s|>K`$, $`k_0=\int k=\frac{24}{25}`$, $`\gamma=\frac{13}{100}`$, $`\kappa=\frac{61}{100}`$,
```math
g=\tfrac12\cos K-1+\sqrt{1-\tfrac14\sin^2K}=0.37198\ldots,\qquad \sin K=0.56464\ldots
```

**Notation.** $`u_a=(\cos a,\sin a)`$, $`n_a=(-\sin a,\cos a)`$, so $`n_{a+\pi}=-n_a`$ and $`n_a'=-u_a`$. $`x^+=\max(x,0)`$, $`x^-=\max(-x,0)`$. $`|\cdot|`$ is also the Lebesgue measure. The letters $`w`$ and $`\omega`$ are used for the width and for $`1-2\eta`$ only in the Corollary and its proof; from Section 1 on they denote a cost and a function of the direction. A few other letters have a second, local meaning, which is given where it is used ($`\eta`$, $`s`$, $`n`$, $`C`$, $`S`$, $`J`$).

## 1. The running maximum

Let $`r=q-p`$. Then $`r(t+P)=-r(t)`$. Write $`r=|r|u_\beta`$ with $`\beta`$ continuous. So $`\beta(t+P)=\beta(t)+W\pi`$ with an odd integer $`W`$.

If $`|W|\ge3`$, then $`C\ge\int_0^P|r'|\ge\int_0^P|r||\beta'|\ge3\pi`$ and the Theorem holds. If $`W=-1`$, reflect the plane; this changes the sign of $`\beta`$ and keeps all assumptions. *From now on $`W=1`$.*

On a linear piece $`r=a+tb`$, so $`\det(r,r')=\det(a,b)`$ is constant and $`\beta'=\det(r,r')/|r|^2`$. Hence on each piece $`\beta`$ is constant or $`\beta'\ne0`$ everywhere.

Let $`M(t)=\max_{s\le t}\beta(s)`$. It exists because $`\beta(s-kP)=\beta(s)-k\pi`$. $`M`$ is continuous and nondecreasing, $`M\ge\beta`$, and $`M(t+P)=M(t)+\pi`$. A period consists of finitely many intervals on each of which either $`M`$ is constant, or $`M=\beta`$ and $`M'=\beta'>0`$. The interior points of the intervals of the second kind are the *record times*.

For $`x\in\mathbb R`$ let $`T(x)=\min\{t:M(t)=x\}`$. Then $`\beta(T(x))=x`$, $`T`$ is strictly increasing and $`T(x+\pi)=T(x)+P`$. Let $`Z`$ be the set of all $`x`$ such that $`M=x`$ on an interval of positive length. $`Z`$ is finite modulo $`\pi`$. If $`x\notin Z`$, then $`T`$ is continuous at $`x`$, $`M(t)<x`$ for $`t<T(x)`$ and $`M(t)>x`$ for $`t>T(x)`$.

Put
```math
\kappa_q=|q'|-q'\cdot n_M\ge0,\qquad \kappa_p=|p'|+p'\cdot n_M\ge0,\qquad w=\int_0^P(\kappa_q+\kappa_p)\,dt .
```

**Lemma 1.** $`C\ge\pi+w`$. Moreover $`\kappa_p(t)=\kappa_q(t+P)`$, so $`w=\int_0^{2P}\kappa_q\,dt`$.

*Proof.* $`|p'|+|q'|=\kappa_q+\kappa_p+r'\cdot n_M`$. The function $`r\cdot n_M`$ is continuous, piecewise smooth and has period $`P`$, because $`r`$ and $`n_M`$ both change sign after $`P`$. So $`0=\int_0^P(r\cdot n_M)'dt=\int_0^Pr'\cdot n_M\,dt-\int_0^PM'\,r\cdot u_M\,dt`$. Where $`M'\ne0`$ we have $`M=\beta`$ and $`r\cdot u_M=|r|`$. Hence $`\int_0^Pr'\cdot n_M=\int_0^P|r|M'\ge\int_0^PM'=\pi`$. The second statement follows from $`q'(t+P)=p'(t)`$ and $`n_{M(t+P)}=-n_{M(t)}`$. $`\square`$

So we have to prove a lower bound for $`w`$.

## 2. Motion in one direction

For a direction $`\psi\in\mathbb R`$ a motion of $`q`$ is *wrong* where $`q'\cdot n_\psi<0`$ and *free* where $`q'\cdot n_\psi>0`$; a motion of $`p`$ is *wrong* where $`p'\cdot n_\psi>0`$ and *free* where $`p'\cdot n_\psi<0`$. Let
```math
\omega(\psi)=\int_{|M(t)-\psi|<\pi/2}\bigl((q'\cdot n_\psi)^-+(p'\cdot n_\psi)^+\bigr)dt .
```

**Symmetry.** The substitution $`(\psi,t,p,q)\to(\psi+\pi,t+P,q,p)`$ keeps everything: the end $`p`$ in the direction $`\psi`$ at the time $`t`$ is the end $`q`$ in the direction $`\psi+\pi`$ at the time $`t+P`$, and wrong and free motions correspond to each other. In particular $`\omega(\psi+\pi)=\omega(\psi)`$.

**Lemma 2.** $`w=\int_0^\pi\omega(\psi)\,d\psi`$.

*Proof.* For $`a\in\mathbb R^2`$ and an angle $`m`$ we have $`\int_{m-\pi/2}^{m+\pi/2}a\cdot n_\psi\,d\psi=2a\cdot n_m`$ and $`\int_{m-\pi/2}^{m+\pi/2}|a\cdot n_\psi|\,d\psi=2|a|`$. So $`\int_{m-\pi/2}^{m+\pi/2}(a\cdot n_\psi)^\mp d\psi=|a|\mp a\cdot n_m`$. Hence $`w`$ is the integral of $`(q'\cdot n_\psi)^-+(p'\cdot n_\psi)^+`$ over $`\{(t,\psi):0\le t<P,\ |M(t)-\psi|<\pi/2\}`$. The integrand and the set $`\{|M(t)-\psi|<\pi/2\}`$ are invariant under $`(t,\psi)\to(t+P,\psi+\pi)`$, so we may integrate over $`0\le\psi<\pi`$, $`t\in\mathbb R`$ instead. $`\square`$

Call $`\psi`$ *generic* if $`\psi`$ and $`\psi\pm\pi/2`$ are not in $`Z`$. All but finitely many $`\psi`$ modulo $`\pi`$ are generic. For generic $`\psi`$ the *window* $`\{t:|M(t)-\psi|<\pi/2\}`$ is the open interval $`(T(\psi-\frac\pi2),T(\psi+\frac\pi2))`$ of length $`P`$; it contains $`T(\psi)`$. For $`t`$ in the window let $`d(t)=|M(t)-\psi|\in[0,\frac\pi2)`$. It is zero only at $`T(\psi)`$ and does not decrease when $`t`$ moves away from $`T(\psi)`$.

**Lemma 3.** Let $`\psi`$ be generic. There is $`c\in\mathbb R`$ such that the following holds. Call a time $`t`$ *high* if $`n_\psi\cdot p(t)>c`$ and $`n_\psi\cdot q(t)>c`$, and *low* if both numbers are $`<c`$. Then $`T(\psi)`$ is high or low, and there are three other times in the window such that the four times, in their order, are alternately high and low.

*Proof.* Take $`c`$ and $`t_1,\dots,t_4`$ from (ALT) for $`n=n_\psi`$. All inequalities are strict, so we may change $`c`$ a little. At $`T(\psi)`$ the rod is orthogonal to $`n_\psi`$, so $`n_\psi\cdot p=n_\psi\cdot q=:h`$ there, and we choose $`c\ne h`$. Then $`T(\psi)`$ is high or low. The property of being high or low has period $`P`$, since the ends only exchange their names. So we can move each $`t_i`$ by a multiple of $`P`$ into $`[T(\psi-\frac\pi2),T(\psi+\frac\pi2))`$, and then a little to the right, into the window. An alternating cyclic sequence of length 4 stays alternating. So we have $`s_1<s_2<s_3<s_4`$ in the window, alternately high and low. If $`T(\psi)`$ is one of them, we are done. If $`s_i<T(\psi)<s_{i+1}`$, replace the one of $`s_i,s_{i+1}`$ that has the same type as $`T(\psi)`$. If $`T(\psi)<s_1`$, replace $`s_1`$ if it has the same type as $`T(\psi)`$, and otherwise take $`T(\psi),s_1,s_2,s_3`$. The case $`T(\psi)>s_4`$ is similar. $`\square`$

For every generic $`\psi`$ fix $`c`$ and the three times. At least two of them are on the same side of $`T(\psi)`$, that is, both later or both earlier. This side is unique; it is the *main side*. Let $`t_2,t_3`$ be the two of these times on the main side that are closest to $`T(\psi)`$, $`t_2`$ closer than $`t_3`$. So $`t_2`$ has the type opposite to $`T(\psi)`$ and $`t_3`$ has the type of $`T(\psi)`$. For the remaining time there are two cases:

* $`\psi`$ is *one-sided*: the remaining time $`t_4`$ is also on the main side, beyond $`t_3`$. Its type is opposite to that of $`t_3`$.
* $`\psi`$ is *two-sided*: the remaining time $`t_*`$ is on the other side of $`T(\psi)`$. Its type is opposite to that of $`T(\psi)`$.

**Lemma 4.** Let $`\psi`$ be generic, $`0<\lambda<\frac\pi2`$, and let $`s,s'`$ be a high and a low time in the window (with respect to $`c`$), on the same side of $`T(\psi)`$, with $`d(s)\ge\lambda`$ and $`d(s')\ge\lambda`$. Then $`\omega(\psi)\ge\sin\lambda`$.

*Proof.* Let $`s,s'`$ be later than $`T(\psi)`$. Put $`t'=T(\psi+\lambda)`$. Since $`M(s),M(s')\ge\psi+\lambda`$, we have $`T(\psi)<t'\le s,s'`$. As $`\beta(t')=\psi+\lambda`$, $`n_\psi\cdot r(t')=|r(t')|\sin\lambda\ge\sin\lambda`$. Let $`y_q=n_\psi\cdot q(t')-c`$ and $`y_p=n_\psi\cdot p(t')-c`$, so $`y_q-y_p\ge\sin\lambda`$. Between $`t'`$ and the low time $`q`$ goes from the height $`y_q`$ to a negative height, so its wrong motion is at least $`y_q^+`$. Between $`t'`$ and the high time $`p`$ goes from $`y_p`$ to a positive height, so its wrong motion is at least $`y_p^-`$. Hence $`\omega(\psi)\ge y_q^++y_p^-\ge y_q-y_p\ge\sin\lambda`$.

Let $`s,s'`$ be earlier than $`T(\psi)`$. Let $`t'`$ be the last time with $`M(t')=\psi-\lambda`$. Then $`s,s'\le t'<T(\psi)`$. Also $`\beta(t')=M(t')`$, because otherwise $`M`$ would be constant near $`t'`$. So $`n_\psi\cdot r(t')\le-\sin\lambda`$, and with $`y_q,y_p`$ as before $`y_p-y_q\ge\sin\lambda`$. Between the low time and $`t'`$ $`p`$ goes from a negative height to $`y_p`$: wrong motion at least $`y_p^+`$. Between the high time and $`t'`$ $`q`$ goes from a positive height to $`y_q`$: wrong motion at least $`y_q^-`$. The sum is at least $`y_p-y_q\ge\sin\lambda`$. $`\square`$

## 3. The ends return

For times $`a<b`$ let $`D_q[a,b]=-n_\psi\cdot(q(b)-q(a))`$ and $`D_p[a,b]=n_\psi\cdot(p(b)-p(a))`$. This is the wrong motion minus the free motion of the end during $`[a,b]`$. If $`a>b`$, we write $`D_e[a,b]`$ for $`D_e[b,a]`$. Let $`z=h-c\neq0`$ be the height of the rod at $`T(\psi)`$ above the level $`c`$. One of the two ends is called $`s=s(\psi)`$ and the other one $`l=l(\psi)`$:

| main side | $`T(\psi)`$ | $`s`$ | $`l`$ |
|---|---|---|---|
| later | high | $`q`$ | $`p`$ |
| later | low | $`p`$ | $`q`$ |
| earlier | high | $`p`$ | $`q`$ |
| earlier | low | $`q`$ | $`p`$ |

**Lemma 5.** (i) $`D_s[T(\psi),t_2]\ge|z|`$. (ii) $`D_l[T(\psi),t_3]\ge-|z|`$. If $`\psi`$ is two-sided, then (iii) $`D_l[t_*,T(\psi)]\ge|z|`$ and (iv) $`D_l[t_*,t_3]\ge0`$.

*Proof.* We use heights above $`c`$. At $`T=T(\psi)`$ both ends have the height $`z`$; at a high time both heights are positive, at a low time both are negative.

*Later, high* ($`z>0`$; $`t_2,t_*`$ low, $`t_3`$ high; $`t_*<T<t_2<t_3`$; $`s=q`$, $`l=p`$): (i) $`q`$ goes from $`z`$ to a negative height, down by more than $`z`$. (ii) $`p`$ goes from $`z`$ to a positive height, so up by more than $`-z`$. (iii) $`p`$ goes from a negative height to $`z`$, up by more than $`z`$. (iv) $`p`$ goes from a negative to a positive height, up.

*Later, low* ($`z<0`$; $`t_2,t_*`$ high, $`t_3`$ low; $`t_*<T<t_2<t_3`$; $`s=p`$, $`l=q`$): (i) $`p`$ goes from $`-|z|`$ to a positive height, up by more than $`|z|`$. (ii) $`q`$ goes from $`-|z|`$ to a negative height, down by more than $`-|z|`$. (iii) $`q`$ goes from a positive height to $`-|z|`$, down by more than $`|z|`$. (iv) $`q`$ goes from a positive to a negative height, down.

*Earlier, high* ($`z>0`$; $`t_2,t_*`$ low, $`t_3`$ high; $`t_3<t_2<T<t_*`$; $`s=p`$, $`l=q`$): (i) $`p`$ goes from a negative height to $`z`$, up by more than $`z`$. (ii) $`q`$ goes from a positive height to $`z`$, down by more than $`-z`$. (iii) $`q`$ goes from $`z`$ to a negative height, down by more than $`z`$. (iv) $`q`$ goes from a positive to a negative height, down.

*Earlier, low* ($`z<0`$; $`t_2,t_*`$ high, $`t_3`$ low; $`t_3<t_2<T<t_*`$; $`s=q`$, $`l=p`$): (i) $`q`$ goes from a positive height to $`-|z|`$, down by more than $`|z|`$. (ii) $`p`$ goes from a negative height to $`-|z|`$, up by more than $`-|z|`$. (iii) $`p`$ goes from $`-|z|`$ to a positive height, up by more than $`|z|`$. (iv) $`p`$ goes from a negative to a positive height, up.

Down is the wrong direction for $`q`$ and up is the wrong direction for $`p`$. $`\square`$

**Classes.** A generic $`\psi`$ belongs to

* $`\mathcal A`$ if $`d(t_2)\ge K`$, or if $`\psi`$ is one-sided and $`d(t_3)\ge K`$;
* $`\mathcal B`$ if it is not in $`\mathcal A`$ and at least one of the following holds: $`d(t_3)<K`$; or $`\psi`$ is two-sided and $`d(t_*)<K`$;
* $`\mathcal E`$ otherwise. Then $`\psi`$ is two-sided, $`d(t_2)<K`$, $`d(t_3)\ge K`$ and $`d(t_*)\ge K`$.

**Lemma 6.** (i) If $`\psi\in\mathcal A`$, then $`\omega(\psi)\ge\sin K`$. (ii) If $`\psi\in\mathcal E`$, then $`\omega(\psi)`$ is at least the total free motion of the end $`l(\psi)`$ in the direction $`n_\psi`$ during $`\{t:|M(t)-\psi|<K\}`$.

*Proof.* (i) If $`d(t_2)\ge K`$, then also $`d(t_3)\ge K`$, and Lemma 4 applies to $`t_2,t_3`$ with $`\lambda=K`$. If $`\psi`$ is one-sided and $`d(t_3)\ge K`$, it applies to $`t_3,t_4`$. (ii) By Lemma 5 (iv) the wrong motion of $`l`$ between $`t_*`$ and $`t_3`$ is at least its free motion between these times. The times $`t_*,t_3`$ are on different sides of $`T(\psi)`$ and $`d(t_*),d(t_3)\ge K`$, so $`\{|M-\psi|<K\}`$ lies between them. $`\square`$

**Short returns.** Let $`\psi\in\mathcal B\cup\mathcal E`$. The end $`s`$ has the *short return* $`J=[T(\psi),t_2]`$ (or $`[t_2,T(\psi)]`$). It is *strict*: $`D_s(J)\ge|z|`$. If $`\psi\in\mathcal B`$, the end $`l`$ also has a short return $`J`$: if $`d(t_3)<K`$, let $`J`$ be the interval between $`T(\psi)`$ and $`t_3`$; this return is *approximate*, $`D_l(J)\ge-|z|`$, and it contains the strict return of the other end $`s`$, which has $`D_s\ge|z|`$ with the same $`z`$. Otherwise $`d(t_*)<K`$, and $`J`$ is the interval between $`T(\psi)`$ and $`t_*`$, which is strict. In all cases one end point of $`J`$ is $`T(\psi)`$, and $`|M-\psi|<K`$ on $`J`$.

**Finiteness.** Fix $`\varepsilon>0`$. Let $`\psi_0`$ be generic. $`T`$ is continuous at $`\psi_0`$ and at $`\psi_0\pm\frac\pi2`$, and the conditions on $`c`$ and on the three times are strict inequalities. So the same numbers $`c,t_2,t_3`$ and $`t_4`$ or $`t_*`$ can be used for all $`\psi`$ in a neighbourhood of $`\psi_0`$ that consists of generic directions (they form an open set), with the same main side, the same type of $`T(\psi)`$ and the same names $`s,l`$. Modulo $`\pi`$ the generic directions form an open set with a finite complement. Take a compact subset of this open set of measure at least $`\pi-\frac\varepsilon2`$. Finitely many of the neighbourhoods just described cover it. Cut them so that they do not overlap, and shorten them a little. This gives finitely many disjoint closed intervals in $`[0,\pi)`$ that consist of generic directions, have total length at least $`\pi-\varepsilon`$ and have constant data $`c,t_2,t_3,t_4`$ or $`t_*`$. On such an interval each condition $`d(t_i)\ge K`$ holds on a subinterval, since $`M(t_i)`$ is a constant. So after cutting and shortening the intervals a little we may assume that the class of $`\psi`$ and the kind of its short returns are also constant on each interval. The directions outside these intervals form the class $`\mathcal O`$, $`|\mathcal O|\le\varepsilon`$. The data for the directions $`\psi+k\pi`$ are defined by the symmetry $`(\psi,t,p,q)\to(\psi+\pi,t+P,q,p)`$ of Section 2, with $`-c`$ in place of $`c`$. The table for $`s`$ and $`l`$ is compatible with it: the main side stays the same, high and low are exchanged because $`n_{\psi+\pi}=-n_\psi`$, and the names $`q`$ and $`p`$ are exchanged. For example, the row later/high with $`s=q`$ goes to the row later/low with $`s=p`$, and earlier/high with $`s=p`$ goes to earlier/low with $`s=q`$. So Lemma 5, the classes and the short returns are also correct for the transported data.

## 4. The circle of directions of the end $`q`$

By the symmetry it is enough to look at the end $`q`$ if we let the direction run through $`\Gamma=\mathbb R/2\pi\mathbb Z`$: the end $`p`$ in the direction $`\psi`$ is the end $`q`$ in the direction $`\psi+\pi`$.

For almost every $`x\in\mathbb R`$ the time $`T(x)`$ is a record time. Then put
```math
X(x)=\frac{q'\cdot n_x}{M'}(T(x)),\quad Y(x)=\frac{-p'\cdot n_x}{M'}(T(x)),\qquad X+Y=\frac{r'\cdot n_x}{M'}(T(x))=|r(T(x))|\ge1,
```
because $`r'\cdot n_\beta=|r|\beta'`$. Let
```math
v(x)=\min\bigl(1,\max(0,X/(X+Y))\bigr)\in[0,1].
```
So $`v\le X^+`$. By the symmetry $`X(x+\pi)=Y(x)`$, and therefore $`v(x+\pi)=1-v(x)`$.

Let $`E_q\subset\Gamma`$ be the set of the directions $`x`$ of class $`\mathcal E`$ with $`l(x)=q`$. If $`\psi\in\mathcal E`$, then exactly one of $`\psi,\psi+\pi`$ is in $`E_q`$. Let $`|\mathcal A|,|\mathcal B|,|\mathcal O|`$ be the measures of the classes in $`[0,\pi)`$, and
```math
\Delta=|\mathcal B|+\int_{E_q}(1-v)\,dx .
```

## 5. Two facts about vectors

**Lemma 7.** Let $`a\in\mathbb R^2`$ and $`x=m+s`$ with $`|s|\le K`$. Then $`a\cdot n_x\ge k(s)\,a\cdot n_m-\frac35\bigl(|a|-a\cdot n_m\bigr)`$.

*Proof.* We have to show $`a\cdot(\lambda n_m-n_x)\le\frac35|a|`$ with $`\lambda=k(s)+\frac35=\frac85-\frac53s^2`$. Put $`y=s^2\le\frac9{25}`$. Then $`\lambda\geq1`$, and by $`\cos s\ge1-\frac{s^2}2`$
```math
|\lambda n_m-n_x|^2=\lambda^2-2\lambda\cos s+1\le(\lambda-1)^2+\lambda y=\bigl(\tfrac35-\tfrac53y\bigr)^2+\bigl(\tfrac85-\tfrac53y\bigr)y=\tfrac9{25}-\tfrac{10}9\,y\bigl(\tfrac9{25}-y\bigr)\le\tfrac9{25}.\ \square
```

**Lemma 8.** Let $`0\le i,j\le2`$, let $`s_1,\dots,s_i,s_1',\dots,s_j'\in[0,K]`$, and
```math
N=\tfrac12\sum_a(\cos s_a,\sin s_a)+\tfrac12\sum_b(\cos s_b',-\sin s_b')=(N_1,N_2),\qquad e=(1,0).
```
Then (i) $`|e-N|\le1`$. (ii) If $`i+j\ge1`$, then $`|N_2|\leq1`$ and $`N_1-1+\sqrt{1-N_2^2}\ge g`$.

*Proof.* (i) Let $`S`$ be the convex hull of $`0`$ and the arc $`\{(\cos s,\sin s):0\le s\le K\}`$, and let $`S'`$ be its mirror image in the first axis. The first half-sum is in $`S`$ and the second one in $`S'`$. The convex function $`(A,A')\mapsto|e-A-A'|`$ on the compact convex set $`S\times S'`$ takes its maximum at an extreme point, so we may assume that $`A`$ is $`0`$ or on the arc, and the same for $`A'`$. If $`A=A'=0`$, the value is $`1`$. If only one of them is $`0`$, the value is $`2\sin\frac s2\le1`$ with $`s\le K<\frac\pi3`$. Let $`A=(\cos s,\sin s)`$, $`A'=(\cos s',-\sin s')`$, $`m=\frac{s+s'}2`$, $`\delta=\frac{s-s'}2`$. Then $`A+A'=2\cos m\,(\cos\delta,\sin\delta)`$ and $`|e-A-A'|^2=1-4\cos m(\cos\delta-\cos m)\le1`$, because $`|\delta|\le m`$.

(ii) $`N_1\ge\frac{i+j}2\cos K`$ and $`|N_2|\le\frac{\max(i,j)}2\sin K`$, because the two sums contribute to $`N_2`$ with different signs. If $`\max(i,j)=1`$, the expression is at least $`\frac12\cos K-1+\sqrt{1-\frac14\sin^2K}=g`$. If $`\max(i,j)=2`$, it is at least $`\cos K-1+\cos K=0.6506\ldots>g`$. $`\square`$

## 6. First estimate: returns that come soon

**Proposition 9.** $`w\ge g\,\Delta`$.

*Proof.* Let $`D\subset\mathbb R`$ be the set of the directions $`x`$ for which the end $`q`$ has a short return $`J(x)`$; that is, $`x\in\mathcal B`$, or $`x\in\mathcal E`$ and $`s(x)=q`$. Let $`D_+`$ be the set of those with $`J(x)=[T(x),\hat t(x)]`$ and $`D_-`$ the set of those with $`J(x)=[\hat t(x),T(x)]`$. Both sets have period $`2\pi`$ and consist in every period of finitely many closed intervals on which $`\hat t`$ is constant.

*Selection.* Let $`n`$ be a positive integer. (If $`D_+`$ or $`D_-`$ is empty, nothing is selected for it.) There are $`x_1<x_2<\dots<x_m`$ in $`D_+\cap[0,2\pi n]`$ such that the intervals $`J(x_i)`$ have disjoint interiors and their union contains $`T(x)`$ for every $`x\in D_+\cap[0,2\pi n]`$. To see this, let $`x_1`$ be the smallest element of $`D_+\cap[0,2\pi n]`$, and let $`x_{i+1}`$ be the smallest element with $`x_{i+1}\ge M(\hat t(x_i))`$, as long as there is one. Here $`M(\hat t(x))-x`$ is continuous and positive on $`D_+`$ (generic directions are not in $`Z`$), so it has a positive minimum, and the process is finite. If $`x_{i+1}>M(\hat t(x_i))`$, then $`T(x_{i+1})>\hat t(x_i)`$. If $`x_{i+1}=M(\hat t(x_i))`$, then $`T(x_{i+1})=\hat t(x_i)`$, because $`x_{i+1}\notin Z`$. So the intervals have disjoint interiors. If $`x\in D_+`$ and $`x_i\le x<x_{i+1}`$ (or $`i=m`$), then $`x<M(\hat t(x_i))`$ by the choice of $`x_{i+1}`$, so $`T(x_i)\le T(x)<\hat t(x_i)`$. In the same way, from right to left and with the largest element $`x_{i+1}\le M(\hat t(x_i))`$, we select directions in $`D_-\cap[0,2\pi n]`$; here $`x_{i+1}\le M(\hat t(x_i))`$ gives $`T(x_{i+1})\le\hat t(x_i)`$ at once.

*Atoms.* An atom $`(y,J)`$ is a direction $`y`$ with a time interval $`J=[a,b]`$. For every selected $`x_i`$, in both families, we take the *own* atom $`(x_i,J(x_i))`$. If the return $`J(x_i)`$ of $`q`$ is approximate, we also take its *companion*: the end $`p`$ has a strict return $`J'\subset J(x_i)`$ in the direction $`x_i`$, and by the symmetry this is a return of $`q`$ in the direction $`x_i+\pi`$ during $`J'+P`$. The companion is the atom $`(x_i+\pi,J'+P)`$. By Section 3
```math
\sum_{\text{atoms}}n_y\cdot(q(b)-q(a))\le0,\tag{4}
```
because a strict return contributes at most $`-|z|\le0`$, and an approximate one and its companion together at most $`|z|-|z|=0`$. If $`t\in J`$, then $`|M(t)-y|<K`$; for an atom that comes from $`D_+`$ we have $`y\le M(t)`$, and for one from $`D_-`$ we have $`y\ge M(t)`$. Atoms are counted with multiplicity: a companion $`(x_i+\pi,J'+P)`$ may coincide with the own atom of $`x_i+\pi`$ if this direction is selected too, and then both are counted. This does not matter for (4), which is a sum over all own atoms and all companions. In each of the two families the own atoms have disjoint interiors, and so have the companions, because $`J'+P\subset J(x_i)+P`$. So, apart from finitely many times, every $`t`$ lies in at most four atoms: one own atom and one companion from $`D_+`$, and one own atom and one companion from $`D_-`$.

*Sum.* Put $`N(t)=\frac12\sum n_y`$, where the sum is over the atoms $`(y,J)`$ with $`t\in J`$. By (4) $`\int q'\cdot N\,dt\le0`$. All atoms lie in $`[T(-\pi),T(2\pi n+2\pi)]\subset\Theta:=[T(-2\pi),T(2\pi n+2\pi)]`$, which consists of $`n+2`$ intervals of length $`2P`$. So by Lemma 1
```math
(n+2)\,w=\int_\Theta\kappa_q\,dt\ge\int_\Theta(\kappa_q+q'\cdot N)\,dt=\int_\Theta\bigl(|q'|-q'\cdot(n_M-N)\bigr)dt .
```
In the orthonormal basis $`n_M,u_M`$ we have $`n_{M-s}=(\cos s,\sin s)`$. So $`N(t)`$ has the form of Lemma 8, with $`i\le2`$ atoms from $`D_+`$ and $`j\le2`$ atoms from $`D_-`$. By (i) the integrand is $`\ge0`$ everywhere. Let $`t`$ be a record time in an own atom, and $`q'=\xi n_M+\eta u_M`$ with $`\xi>0`$. By the Cauchy–Schwarz inequality and (ii) the integrand is
```math
\sqrt{\xi^2+\eta^2}+\eta N_2-\xi(1-N_1)\ge\xi\sqrt{1-N_2^2}-\xi(1-N_1)\ge g\,\xi .
```
With $`t=T(x)`$, $`dt=dx/M'`$, and since $`T(x)`$ is in an own atom for all $`x\in D\cap[0,2\pi n]`$,
```math
(n+2)\,w\ge g\int_{D\cap[0,2\pi n]}X^+dx\ge g\int_{D\cap[0,2\pi n]}v\,dx=n\,g\int_{D\cap[0,2\pi)}v\,dx .
```
Let $`n\to\infty`$. Finally $`\int_{D\cap[0,2\pi)}v\,dx=\Delta`$: for $`\psi\in\mathcal B`$ both $`\psi`$ and $`\psi+\pi`$ are in $`D`$ and $`v(\psi)+v(\psi+\pi)=1`$; for $`x\in E_q`$ the direction $`x+\pi`$ is in $`D`$, $`x`$ is not, and $`v(x+\pi)=1-v(x)`$. $`\square`$

## 7. Second estimate: ends that stay open

Let $`(k*v)(x)=\int_{-K}^Kk(s)v(x+s)\,ds`$.

**Proposition 10.** $`\displaystyle\int_{\mathcal E}\omega\,d\psi\ \ge\ \int_{E_q}(k*v)\,dx-\tfrac{18}{25}\,w .`$

*Proof.* Let $`x\in E_q`$. By Lemma 6 (ii) and the symmetry $`\omega(x)\ge\int_{|M(t)-x|<K}(q'\cdot n_x)^+dt`$. For a record time $`t`$ with $`M(t)=m`$, $`|m-x|<K`$, Lemma 7 gives
```math
(q'\cdot n_x)^+\ge k(m-x)\,(q'\cdot n_m)^+-\tfrac35\kappa_q ;
```
if $`q'\cdot n_m<0`$ this is trivial, since the right side is negative. At other times $`(q'\cdot n_x)^+\ge0\ge-\frac35\kappa_q`$. With $`t=T(m)`$, $`dt=dm/M'`$ and $`X^+\ge v`$ we get
```math
\omega(x)\ge\int_{|m-x|<K}k(m-x)v(m)\,dm-\tfrac35\int_{|M(t)-x|<K}\kappa_q(t)\,dt .
```
Integrate over $`x\in E_q`$. On the left we get $`\int_{\mathcal E}\omega\,d\psi`$ over $`\mathcal E\cap[0,\pi)`$, since $`\omega`$ has period $`\pi`$. In the last term every $`t`$ of a double period is counted for a set of directions $`x`$ of measure at most $`2K`$, and $`\int_0^{2P}\kappa_q=w`$. So this term is at most $`\frac35\cdot2K\,w=\frac{18}{25}w`$. $`\square`$

## 8. End of the proof

Put $`V=(k*v)/k_0`$. Then $`0\le V\le1`$ and $`V(x)+V(x+\pi)=1`$.

**Lemma 11.** $`\displaystyle\int_{E_q}V\,dx+\kappa\bigl(|\mathcal A|+|\mathcal O|+\Delta\bigr)\ \ge\ \int_\Gamma v\min(V,\kappa)\,dx .`$

*Proof.* We compare the contributions of $`\psi`$ and $`\psi+\pi`$ for $`\psi\in[0,\pi)`$. The right side is $`\rho=v(\psi)\min(V(\psi),\kappa)+v(\psi+\pi)\min(V(\psi+\pi),\kappa)\le\kappa`$, because $`v(\psi)+v(\psi+\pi)=1`$. For $`\psi\in\mathcal A\cup\mathcal B\cup\mathcal O`$ the left side is $`\kappa`$. For $`\psi\in\mathcal E`$ let $`x\in\{\psi,\psi+\pi\}`$ be the direction in $`E_q`$. The left side is $`V(x)+\kappa(1-v(x))`$, and $`V(x)\ge v(x)\min(V(x),\kappa)`$, $`\kappa(1-v(x))\ge v(x+\pi)\min(V(x+\pi),\kappa)`$. $`\square`$

**Lemma 12.** $`\displaystyle\int_\Gamma v\min(V,\kappa)\,dx\ge\frac\pi2(1-\gamma)`$.

*Proof.* Let $`h=v-\frac12`$ and $`H=V-\frac12=(k*h)/k_0`$. Then $`|h|\le\frac12`$, $`h(x+\pi)=-h(x)`$, $`H(x+\pi)=-H(x)`$. So only odd frequencies $`j`$ occur in the Fourier series of $`h`$ and $`H`$, and $`\hat H_j=k_j\hat h_j`$ with
```math
k_j=\frac1{k_0}\int_{-K}^Kk(s)\cos(js)\,ds=\frac2{k_0}\Bigl(\frac{2\sin jK}{5j}-\frac{2\cos jK}{j^2}+\frac{10\sin jK}{3j^3}\Bigr).
```
*Claim:* $`-0.112\le k_j\le0.96`$ for all odd $`j\geq1`$ (note $`k_{-j}=k_j`$). For $`j\ge13`$ we have $`|k_j|\le\frac2{k_0}(\frac2{5\cdot13}+\frac2{13^2}+\frac{10}{3\cdot13^3})<0.092`$. The other values are

| $`j`$ | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---|---|---|---|---|---|
| $`k_j`$ | $`0.95277`$ | $`0.62617`$ | $`0.19636`$ | $`-0.07972`$ | $`-0.11156`$ | $`-0.00749`$ |

Let $`\bar c=\frac{25}{22}`$. The function $`k+\gamma-\bar ck^2`$ is concave in $`k`$ and positive at $`k=-0.112`$ (value $`0.0037\ldots`$) and at $`k=0.96`$ (value $`0.0427\ldots`$). (The script `checks/moebius_constants.py` encloses $`k_1,\dots,k_{11}`$ and all other constants of Sections 0–8 in exact rational intervals and prints one line `PASS` for each of them.) So $`k_j\ge\bar ck_j^2-\gamma`$ for all odd $`j`$, and by Parseval's formula
```math
\int_\Gamma hH=2\pi\sum_jk_j|\hat h_j|^2\ge\bar c\int_\Gamma H^2-\gamma\int_\Gamma h^2\ge\bar c\int_\Gamma H^2-\gamma\frac\pi2 .
```
Since $`\int_\Gamma h=\int_\Gamma H=0`$, $`\int_\Gamma vV=\frac\pi2+\int_\Gamma hH`$. Put $`\kappa'=\kappa-\frac12=\frac{11}{100}`$. Then $`v(V-\kappa)^+\le(H-\kappa')^+`$, and $`\int_\Gamma H^2=2\int_{\{H>0\}}H^2`$ because $`H(x+\pi)=-H(x)`$. So
```math
\int_\Gamma v\min(V,\kappa)=\int_\Gamma vV-\int_\Gamma v(V-\kappa)^+\ge\frac\pi2(1-\gamma)+\int_{\{H>0\}}\bigl(2\bar cH^2-(H-\kappa')^+\bigr)dx .
```
The last integrand is $`\ge0`$: $`2\bar cH^2-H+\kappa'\ge\kappa'-\frac1{8\bar c}=\frac{11}{100}-\frac{22}{200}=0`$. $`\square`$

**Conclusion.** By Lemma 2 and Lemma 6 (i)
```math
w\ge\int_{\mathcal E}\omega+\int_{\mathcal A}\omega\ge\int_{\mathcal E}\omega+\sin K\,|\mathcal A| .\tag{5}
```
Multiply Lemma 11 by $`k_0`$ and use Lemma 12, Proposition 10, Proposition 9 and $`|\mathcal O|\le\varepsilon`$:
```math
k_0\frac\pi2(1-\gamma)\le\int_{E_q}(k*v)+\kappa k_0(|\mathcal A|+\varepsilon+\Delta)\le\int_{\mathcal E}\omega+\tfrac{18}{25}w+\kappa k_0|\mathcal A|+\kappa k_0\varepsilon+\frac{\kappa k_0}g\,w .
```
Here $`\kappa k_0=0.5856>\sin K`$. By (5) $`\int_{\mathcal E}\omega+\kappa k_0|\mathcal A|\le\frac{\kappa k_0}{\sin K}\bigl(\int_{\mathcal E}\omega+\sin K|\mathcal A|\bigr)\le\frac{\kappa k_0}{\sin K}w`$. Let $`\varepsilon\to0`$ (the number $`w`$ does not depend on $`\varepsilon`$):
```math
w\ \ge\ \frac{k_0\frac\pi2(1-\gamma)}{\dfrac{\kappa k_0}{\sin K}+\dfrac{18}{25}+\dfrac{\kappa k_0}g}=\frac{1.31192\ldots}{1.03711\ldots+0.72+1.57424\ldots}=0.39381\ldots>0.3938 .
```
With Lemma 1 this proves $`C\ge\pi+0.3938`$. $`\blacksquare`$

## 9. A better kernel

Only the kernel $`k`$ and the constants change. Now let
```math
K=\tfrac{11}{20},\quad\mu=\tfrac7{25},\quad k(s)=1-\tfrac{19}4s^2+\tfrac{15}2s^4\ (|s|\le K),\quad\gamma=\tfrac{13}{400},\quad\kappa=\tfrac{309}{500},
```
$`k(s)=0`$ for $`|s|>K`$. Then $`k_0=\int k=0.72413\ldots`$, $`g=\frac12\cos K-1+\sqrt{1-\frac14\sin^2K}=0.39150\ldots`$ and $`\sin K=0.52268\ldots`$. On $`[0,K]`$ the function $`k`$ is decreasing, since $`k'(s)=s(-\frac{19}2+30s^2)<0`$, and $`k(K)=0.2494\ldots>0`$.

Sections 1–4 and 6 and Lemma 8 hold for every $`K\in(0,\frac\pi3]`$ with $`2\cos K-1\ge g`$, where $`g`$ is computed from this $`K`$; here $`2\cos K-1=0.7050\ldots>g`$. Lemma 7 is replaced by the following statement; it is all that Section 7 needs.

**Lemma 7'.** Let $`a\in\mathbb R^2`$ and $`x=m+s`$ with $`|s|\le K`$. Then $`(a\cdot n_x)^+\ge k(s)\,a\cdot n_m-\mu\,(|a|-a\cdot n_m)`$.

*Proof.* We may assume $`s\ge0`$ (reflection). Let $`\lambda=k(s)+\mu>0`$. It is enough to find $`\theta\in[0,1]`$ with $`|\lambda n_m-\theta n_x|\le\mu`$, because then $`\lambda\,a\cdot n_m\le\theta\,a\cdot n_x+\mu|a|\le(a\cdot n_x)^++\mu|a|`$. We have $`|\lambda n_m-\theta n_x|^2=\lambda^2-2\theta\lambda\cos s+\theta^2`$.

*Let* $`0\le s\le\frac14`$ and take $`\theta=1`$. With $`y=s^2\le\frac1{16}`$ and $`\cos s\ge1-\frac y2`$ we get
```math
\lambda^2-2\lambda\cos s+1-\mu^2\le(\lambda-1)^2+\lambda y-\mu^2=y\,(-1.38+22.0125\,y-63.75\,y^2+56.25\,y^3)\le y\,(-1.38+22.0125\,y)\le0 .
```

*Let $`\frac14\le s\le K`$.* Here $`\lambda\cos s`$ is decreasing and at $`s=\frac14`$ it is $`0.9809\ldots<1`$. So we may take $`\theta=\lambda\cos s\in(0,1)`$, and then $`|\lambda n_m-\theta n_x|=\lambda\sin s`$. It remains to check the inequality in one variable
```math
\bigl(\tfrac{32}{25}-\tfrac{19}4s^2+\tfrac{15}2s^4\bigr)\sin s\le\tfrac7{25}\qquad(\tfrac14\le s\le\tfrac{11}{20}).
```
The maximum of the left side is $`0.27855`$ at $`s\approx0.37`$. The script `checks/moebius_constants2.py` proves the inequality with exact rational intervals on 4000 subintervals; it uses that the first factor is decreasing and $`\sin s`$ is increasing, and prints a line that begins with `PASS  Lemma 7': lambda sin s <= 0.27865 < 7/25`. $`\square`$

*Proposition 10* now reads $`\int_{\mathcal E}\omega\ge\int_{E_q}(k*v)-2K\mu\,w`$ with $`2K\mu=0.308`$; the proof is the same.

*Lemma 12.* Integration by parts gives, with $`S=\sin jK`$, $`C=\cos jK`$ and $`f(s)=1-\frac{19}4s^2+\frac{15}2s^4`$,
```math
k_j=\frac2{k_0}\Bigl(\frac{f(K)S}j+\frac{f'(K)C}{j^2}-\frac{f''(K)S}{j^3}-\frac{f'''(K)C}{j^4}+\frac{180\,S}{j^5}\Bigr),
```
$`f(K)=0.249421875`$, $`f'(K)=-0.23375`$, $`f''(K)=17.725`$, $`f'''(K)=99`$. The values are

| $`j`$ | 1 | 3 | 5 | 7 | 9 | 11 | 13 | 15 |
|---|---|---|---|---|---|---|---|---|
| $`k_j`$ | 0.96732 | 0.73366 | 0.39207 | 0.10607 | $`-`$0.02899 | $`-`$0.03005 | 0.01576 | 0.03278 |

| $`j`$ | 17 | 19 | 21 | 23 | 25 | 27 | 29 | $`\ge31`$ |
|---|---|---|---|---|---|---|---|---|
| $`k_j`$ | 0.00780 | $`-`$0.02305 | $`-`$0.02501 | $`-`$0.00002 | 0.02201 | 0.01836 | $`-`$0.00410 | $`\lvert k_j\rvert<0.0249`$ |

(`checks/moebius_constants2.py` encloses each of these numbers in an exact rational interval and prints a line `PASS` for each value, for the bound for $`j\ge31`$, and for all other constants of this section.) With $`\bar c=\frac{125}{118}`$ we have $`k_j+\gamma\ge\bar ck_j^2`$ for all odd $`j`$: the function $`k+\gamma-\bar ck^2`$ is concave and positive at $`k=-0.0301`$ and at $`k=0.968`$. And $`\kappa-\frac12=\frac{59}{500}=\frac1{8\bar c}`$. So Lemma 12 holds with the new constants.

*Conclusion.* Now $`\kappa k_0=0.44751\ldots<\sin K`$, so (5) gives $`\int_{\mathcal E}\omega+\kappa k_0|\mathcal A|\le w`$, and as in Section 8
```math
w\ \ge\ \frac{k_0\frac\pi2(1-\gamma)}{1+2K\mu+\dfrac{\kappa k_0}g}=\frac{1.10049\ldots}{1+0.308+1.14304\ldots}=0.44898\ldots>0.4489 .
```
With Lemma 1 this proves the Theorem. $`\blacksquare`$

## 10. Standard facts used

* The angle of a vector that moves linearly is constant or strictly monotone.
* Fubini's theorem and a change of variables on finitely many intervals.
* A convex continuous function on a compact convex set in $`\mathbb R^n`$ takes its maximum at an extreme point.
* Parseval's formula for Fourier series on a circle.
* Numerical values of $`\sin`$ and $`\cos`$: in Sections 1–8 at the points $`\frac35j`$, $`j=1,3,\dots,11`$, smallest margin $`0.0004`$ at $`k_9`$; in Section 9 at $`\frac{11}{20}j`$, $`j=1,3,\dots,29`$, and the inequality in one variable in Lemma 7'. All of them were checked with exact rational enclosures (`checks/moebius_constants.py`, `checks/moebius_constants2.py`).

## 11. Weak points

1. The proof is new. AI referees have read it (see `reviews/`), no human has.
2. It uses the rods only through $`|q-p|\ge1`$, the exchange of the ends after one period, and (ALT). So it inherits every weakness of Proposition 4 of `PROOF.md`.
3. The place that needs the most care is Section 6: the selection of the intervals, the companions, and the number (at most four) of atoms at one time. The second one is Lemma 5 with its four rows of signs.
4. Directions for which $`M`$ is constant on an interval, and directions where the chosen quadruple changes, are treated by leaving out a set of measure $`\varepsilon`$. The number $`w`$ and the constants do not depend on $`\varepsilon`$.
5. The constant is not sharp. The best motion that is known numerically has $`C\approx6.94`$. The main losses are: the weights $`\frac12`$ in Section 6 (the smallest ratio $`w/\Delta`$ found by a numerical search is about $`2.1`$, Proposition 9 gives $`0.39`$), the two estimates are used one after the other although they do not use the same part of the cost, and the factor $`2K`$ in Proposition 10.
6. The method cannot give $`C\ge4.1194`$ (which would make the annuli the worst case) without new ideas: even without any short returns ($`\Delta=0`$) Section 9 gives only $`w\ge\frac{1.1004}{1.308}=0.841`$, and $`0.978`$ is needed.
