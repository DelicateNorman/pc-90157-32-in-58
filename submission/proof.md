---
title: "Sharp Yang pairing for 32 fermions in 58 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
geometry: margin=22mm
fontsize: 11pt
---

# The result and its input

Let $Z$ be a unit 32-form on $\mathbb C^{58}$. Increasing determinants are orthonormal, inner products are linear in the second slot and products are exterior products. Write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ with $|I|=h$, $|I|+|J|=\deg Z$ and $R_h(Z)=Z[h]Z[h]^*$. The trace convention is $\binom{32}h$.

**Theorem.** For $1\le r\le15$ the maximum over all such complex states is
$$
 \max_Z\lambda_{\max}(R_{2r}(Z))=
 \binom{16}r\binom{13+r}r\bigg/\binom{29}r.
$$
The maximizers are exactly the unit pairing powers $P_{16}$ up to phase and orbital unitaries, where
$$
 \omega=\sum_{i=1}^{29}e_{2i-1}e_{2i},\qquad
 P_j=\frac{\omega^j}{j!\sqrt{\binom{29}j}}.
$$
For $r=1,\ldots,8$ the values are, in order,
$$
 \frac{224}{29},\quad \frac{900}{29},\quad\frac{22400}{261},\quad
 \frac{47600}{261},\quad\frac{45696}{145},\quad\frac{198968}{435},\quad
 \frac{1136960}{2001},\quad\frac{406980}{667}.
$$
Transposition supplies the other seven.

This is a unified proof of the dependency identified in [the request on #8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646#issuecomment-8096030749). The only earlier Yang result assumed is the **through-30 theorem** in the main statement of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), at this same orbital dimension. We give all new certificate rows and their derivations here. No result at 32 or more particles is required. The earlier calculation in the comments can be replayed separately in the legacy folder.

# Order of proof

Put $m=29,N=58$. Let $[\,]$ extract the volume coefficient and define signed conjugate complementation by $\langle *A,B\rangle=[AB]$. For half-degrees $j_i>0$ with sum $m$, let
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f(j)=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!},
$$
where $A_i$ have degrees $b_i=2j_i$ and norm one. The singular-value variational principle gives the maximum in the theorem as $F_{(r,16-r,13)}$, with $A_2=*Z$. Every maximizing state extends to a maximizing triple. Maximizing over any one slot first gives the squared norm of the product of the other two. Common pairing powers give $f(j)$ by counting, and complementation exchanges paired powers in one frame up to phase. For $r\le2$, sorting gives two entries of sum at most 15. Apply the through-30 theorem at that sum. The paired-slot argument below then forces simultaneous pairing.

Proceed in order $r=3,\ldots,8$, writing $j=(r,16-r,13)$, $F=F_j$, $f=f(j)$. A destination is allowed if, after sorting, its first two entries sum to less than 16, or sum to 16 with first entry at most $r$. In the last case equality of the first entry gives precisely the current triple up to permutation. In all cases $F_{j'}/F\le f(j')/f$. The equal-triple comparison uses ratio one.

Suppose a maximizing triple is not simultaneously paired. Choose phases for positive volume. For distinct $i,s,t$ we have
$$
 A_s A_t=\sqrt F\, *A_i,\qquad
 \sum_i\rho_i=I,\quad \rho_i=R_1(A_i).
$$
The first is equality in norming each slot. For the second apply the derivation $\Gamma(B)$, the sum of the actions of an arbitrary one-body matrix $B$, to the product. Its volume action is $\operatorname{Tr} B$, and the three terms divided by $\sqrt F$ give $\operatorname{Tr}(B\rho_i)$ by norming.

For any allowed move $j'=j+q(e_c-e_a)$, $q=1,2,3$ (only $1,2$ at $r=3$), use
$$
 R_{2q}(A_a)\preceq [f(j')/f] R_{2q}(*A_c).
$$
In fact $F\|\iota_g A_a\|^2=\|g A_c A_t\|^2\le F_{j'}\|g A_c\|^2$ for a $2q$-form $g$ and the remaining index $t$. Here $\iota_g$ is adjoint multiplication. The squared norm of $g A_c$ equals that of $\iota_g(*A_c)$.

# Paired amplitudes

There are six arrays in **certificate.json**, in increasing order of $r$. Read each as $[v,\mathcal T,\mathcal B,W,D,I,Y]$. Divide $v$ by $10^9$ to get $\sigma,\eta_0,\eta_1,\eta_2$. Our first aim is an absolute paired coefficient below $\eta_i$ in every frame.

Put $o_i=j_i/(m-j_i)$, $p_i=\binom{j_i}2/\binom{m-j_i}2$. Check
$$
 \tfrac12<\sigma<1,\quad \sigma^2-\sigma+2\prod_i o_i>0,\quad
 \sigma^2>p_0p_1,\quad \sigma^3>\sigma\sum_{s<t}p_sp_t+2\prod_i p_i .
$$
With $y=3\sigma/(2-\sigma)$ and $t_a=(y-\eta_a)^2$ check
$$
 0<\eta_a<\min(1,y),\qquad 4\eta_a-t_a>\sqrt{o_s o_t}(4-t_a)>0
$$
for each $a$ with remaining positions $s,t$, checking signs before squaring.

With $L_\omega$ denoting exterior multiplication, the commutator $[\iota_\omega,L_\omega]=m-\deg$ gives the orthogonal primitive levels at half-degree $i$. The level $l$ is the isometric copy
$$
 z\mapsto\omega^{i-l}z/\left((i-l)!\sqrt{\binom{m-2l}{i-l}}\right),
 \quad \deg z=2l,\quad\iota_\omega z=0,\quad 0\le l\le\min(i,m-i).
$$
With one slot paired, the volume pairing divided by $\sqrt f$ pairs only equal levels. By substitution and the isometry to the top of the primitive string, the pairing is the unitary symmetric bracket $[zw\,\omega^{m-2l}/(m-2l)!]$ times
$$
 r_{ij,l}=\sqrt{p_{i,l}p_{j,l}},\qquad
 p_{i,l}=\binom il/\binom{m-i}l .
$$
These factors decrease from one on common levels since $i+j<m$.

Indeed for a primitive of degree $b$, the squared multiplier of the divided lift $\omega^a/a!$ is $\binom{m-b}a$, by commuting one removal at a time. The spaces are orthogonal by moving lifts to the other side and exhaust by splitting off the kernel of removal at each degree. At the opposite end of the string the divided lift is an isometry onto the kernel of raising, which is the conjugate complement of the primitive space. This proves the bracket assertion. A unitary symmetric bracket can be written as a dot product in orthonormal coordinates by taking an orthonormal real basis fixed by its associated antiunitary involution.

In particular one paired slot forces both others onto the paired lines, since $F\ge f$ and the positive-level factors are strictly less than one. Thus no slot in the hypothesized triple is paired. At $r=3,8$ we can make the two equal-degree inputs identical while fixing the third. Indeed apply $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law to the symmetric bilinear form given by the fixed slot. Some unit diagonal input attains the same maximum, and the fixed slot remains nonpaired.

Write $R=F/f$. Write $a$ for the position under consideration, with overlap cap $\eta_a$. In the next argument $i$ as a weight denotes the half-degree of a position, including both occurrences of a repeated degree.

Maximize the sum of real paired coefficients over fixed-volume bases and phases of product one, allowing different phases on repeated positions. In the positive real eigenspace of the first primitive bracket, the level-one components have weighted sum zero with weights $\sqrt{i(m-i)}$. Indeed the tangent to the special unitary orbit of $\omega$ fills that space: twice differentiating the norm and top power gives the positive sign, and the orbit dimension is $4m^2-1-m(2m+1)=\binom{2m}2-1$, half the real primitive dimension. Differentiating the paired powers gives the weights.

Let $K_l$ have zero diagonal and off-diagonal entries $r_{ij,l}$ on positions. The weights give eigenvalue one for $K_1$. Its two other eigenvalues have sum $-1$, product $2\prod_i p_{i,1}$ and lie in $[-\sigma,0)$ by $\sigma^2-\sigma+2\prod_i p_{i,1}\ge0$ with $\sigma>1/2$. The leading minors of $\sigma I-K_2$ are positive. Thus the sum of real pairings at positive levels is at most $\sigma/2$ times the total squared norm there: use the tangent constraint and the lower bound on $K_1$ for the two real eigenspaces at level one, then $K_2$ on lists of norms thereafter.

The imaginary parts of the three coefficients agree by phase variation. Consequently if $\mu$ is the maximal mean real coefficient, the sum of the real constant-level products is at most $3\mu^2$. Testing the three functionals at their paired powers gives
$$
 3\sqrt R\,\mu\le 3\mu^2+(3\sigma/2)(1-\mu^2).
$$
Thus $\mu\le\sigma/(2-\sigma)$ since $\mu=1$ was excluded (negative means already satisfy the bound). In any fixed-volume basis, choose allowed phases making one coefficient real $x\ge0$ and denote the others by $y,z$. Testing that slot gives $x\le s_1+(1-s_1)\operatorname{Re}(yz)$ with $s_1$ the level-one factor for the other two positions, using $\sqrt{(1-|y|^2)(1-|z|^2)}\le1-\operatorname{Re}(yz)$. If $x\ge\eta_a$, opposite phase changes on those two give a sum at least
$$
 \eta_a+2\sqrt{(\eta_a-s_1)/(1-s_1)}>3\sigma/(2-\sigma),
$$
by $|y+\bar z|\ge2\sqrt{\operatorname{Re}(yz)}$, a contradiction. Fixing volume does not affect absolute overlaps.

For detail on the tangent sign, along a special unitary curve through $\omega$ with derivative $v$ the first derivative of the volume of the divided top power gives $\iota_\omega v=0$. The second derivatives of the volume and the squared norm give $\operatorname{Re}[v^2\omega^{m-2}/(m-2)!]=\|v\|^2$. Thus the tangent is real in the dot-product coordinates. The stabilizer has real dimension $m(2m+1)$, since its skew-Hermitian infinitesimal matrices in the two halves of the paired basis have one free skew-Hermitian $m$-block and one complex symmetric $m$-block, the others fixed by symplectic symmetry.

## The three amplitudes together

For the six rows respectively set $1000P=910,770,650,550,470,417$. We prove
$$
 \sum_i|\langle P_{j_i},A_i\rangle|^2<P. \tag{1}
$$

Choose a basis maximizing the left side by compactness, adjusting its volume by a common phase. Rephase each input to have nonnegative paired coefficient $x_i$. Write the volume coefficient divided by $\sqrt f$ as $\lambda(u+iv)$ with $\lambda=\sqrt{F/f}\ge1$, $u^2+v^2=1$, $v\ge0$ (conjugate the inputs in this basis if necessary). In the orthogonal primitive decomposition take the level $l$ component to be
$$
 \frac{\omega^{j_i-l} Z_{il}}{(j_i-l)!\sqrt{\binom{m-2l}{j_i-l}}},
 \quad \deg Z_{il}=2l,\quad\iota_\omega Z_{il}=0.
$$
For $1\le l\le\min(j_i,m-j_i)$ put
$$
 p_{il}=\binom{j_i}l/\binom{m-j_i}l,\qquad Y_{il}=\sqrt{p_{il}}Z_{il}.
$$
Use zero vectors outside this range. At each level, take orthonormal coordinates making the unitary symmetric bracket $[ZW\omega^{m-2l}/(m-2l)!]$ the bilinear dot product. For $i,s,t$ distinct we have
$$
 \sum_{l>0}\|Z_{il}\|^2=1-x_i^2,\qquad
 \sum_{l>0}Y_{sl}\cdot Y_{tl}=\lambda(u+iv)x_i-x_s x_t .
$$
The second identity tests the norming functional at $P_{j_i}$: the bracket pairs only equal levels, with factors $\sqrt{p_{sl}p_{tl}}$ by the paired-slot calculation. The real tangent constraint is
$$
 \sum_i (m-j_i)x_i\operatorname{Re}Y_{i1}=0 .
$$
Indeed the special unitary variations of $\omega$ fill the real first primitive space. Differentiating $P_{j_i}$ gives the level-one lift times $\sqrt{j_i(m-j_i)/(m(m-1))}$. Differentiating the objective now gives the identity, even at zero overlaps.

## Joint level comparison

Use a leaf of $\mathcal T$ with real coefficients $(a_i,b_i,c_i,q,\beta)$ as specified below, $a_i>0$, $\beta\ge0$, $q\in\mathbb R^6$. For three complex numbers $z_i$ write $y=(\operatorname{Re}z,\operatorname{Im}z)$. Check positivity at $l=1,2$ of
$$
 \sum_i\left(\frac{a_i}{p_{il}}|z_i|^2+
 b_i\operatorname{Re}(z_s z_t)+c_i\operatorname{Im}(z_s z_t)\right)
 +{\bf1}_{l=1}(q\cdot y)\sum_i\frac{(m-j_i)x_i} {18}\operatorname{Re} z_i . \tag{2}
$$
The divisor 18 just normalizes the free multiplier. Use all eight corners of the $x$ box for $l=1$, sufficient by affinity.

For $l\ge3$, restrict to present positions. Substitute $z_i=\sqrt{p_{il}}\,w_i$ in (2). In these $w$ coordinates the diagonal blocks are unchanged from level two, while each off-diagonal block on $i,j$ is multiplied by
$$
 h_{ij}=\sqrt{p_{il}p_{jl}/(p_{i2}p_{j2})}.
$$
For $g_i=(j_i-2)/(m-j_i-2)$ we have $h_{ij}^2\le g_i g_j$, since the factor at the next step after level $a$ is
$$
 \frac{(j_i-a)(j_j-a)}{(m-j_i-a)(m-j_j-a)}<1
$$
in the squared product, by $j_i+j_j<m$. Check $\sum_{i<j}g_i g_j<1$. Thus the matrix with diagonal one and off-diagonals $h_{ij}$ is positive definite: in size three its determinant is $1-\sum h_{ij}^2+2h_{01}h_{02}h_{12}>0$, and smaller sizes are immediate. Take real unit vectors with this Gram matrix. The new form is the sum, over their coordinates, of the restricted level-two form in $w$ coordinates with each $w_i$ multiplied by the corresponding coordinate of vector $i$. This proves positivity on every level without any comparison of $p_{2l}$ alone.

Sum (2) with the coordinates of $Y_{il}$ for $z_i$. The tangent term vanishes. If (1) fails, add the nonnegative $\beta(\sum x_i^2-P)$ to obtain
$$
 0\le C+\lambda L,\qquad
 C=\sum_i(a_i(1-x_i^2)-b_i x_s x_t)+\beta(\textstyle\sum x_i^2-P),
 \quad L=\sum_i(b_i u+c_i v)x_i .
$$

## Rational boxes

Write $(u,v)=(2t,1-t^2)/(1+t^2)$, $-1\le t\le1$ (here $t$ is a phase parameter). Start with $x_i\in[0,\lceil1000\eta_i\rceil/1000]$. Read the tree in preorder. An integer $0,1,2,3$ means bisect the designated coordinate of $(x_0,x_1,x_2,t)$, using both closed halves, lower first. At a null leaf check that the squared upper endpoints sum to less than $P$ for the first three coordinates. Every other leaf gives 16 integers in groups $a,b,c,q,\beta$ with lengths $3,3,3,6,1$. Check (2) and the stated signs. At both endpoints of the phase interval check $L<0$ by linear maximization, and $C+L<0$ using all 27 combinations replacing $(x_i,x_i^2)$ over $[A,B]$ by
$$
 (A,A^2),\qquad ((A+B)/2,AB),\qquad (B,B^2).
$$
This works by separate affinity in the pairs: at $x_i=A+h(B-A)$ the coefficients are $(1-h)^2,2h(1-h),h^2$. The phase intervals tested have length at most one, so the arcs are shorter than a semicircle (angular speed at most two). Each phase on an arc is a nonnegative combination of the endpoints with coefficients summing to at least one by the triangle inequality. Thus $L$ is at most the larger negative endpoint value at each $x$, contradicting $0\le C+\lambda L$. This proves (1).

# Two-body caps

The six numerator-denominator pairs of $W$ give the three creation caps then the three removal caps in slot order.

For $q=j_a$ use $V=A_a$ and for $q=m-j_a$ use $V=*A_a$. A proposed bound $d$ on $\max_{\|g\|=1}\|gV\|^2$ over two-forms therefore bounds $R_2(*A_a)$ and $R_2(A_a)$ respectively in the two applications. Denote the two caps by $d_a,u_a$. Write
$$
 n'=m-q,\quad D=(q+1)n'/m,\quad Z=m(D-1+\eta_a^2),\quad L=Z/d.
$$
Require $1<d\le D$. All six caps in every row are strictly below $D$. Require at least one of
$$
\begin{array}{ll}
 \mathrm{I}: &4(q+1)d(d-1)\ge qZ,\\
 \mathrm{II}: &J=q(1-d/(q+1)),\qquad 4(q+1)^2J\le q^2L,\quad LJ<q^2,\\
 \mathrm{III}: &J=n'(n'-d)/(n'-1),\qquad 4J\le L,\quad LJ<(n')^2 .
\end{array} \tag{3}
$$

For clarity, let $d'>d$ be a putative maximum. Put the maximizing two-form in canonical coordinates, with nonnegative pair coefficients $w_i$ and sum $S$. Retain this eigenvector in the test at $\omega/\sqrt m$. The top squared raising factor is $D$, the next is $D-1$, so $d'S^2\le Z$ and $S\le\sqrt L$. For a form of half-degree $b$ let $x,z$ denote the means of the occupied pair weight and squared-weight sums, counting singles by halves and sampling determinants with probabilities equal to squared moduli. Then the following counting argument gives
$$
 x^2\le b z,\qquad \|gV\|^2\le 1+Sx-x^2-z,\qquad \|gV\|^2\le (b+1)(1-z)
$$
for $b=q$. In particular $d'\le 1+\sqrt L\,x-(1+1/q)x^2$. Maximizing on the whole line gives the contradiction in I. In II, $x^2\le J$ by the last bound and the parabola is increasing through $\sqrt J$. Its value there is $d-q+\sqrt{LJ}<d$.

For III use the same three inequalities on $*V$ at $b=n'>1$ with its own $x,z$. Here the squared removal norm equals $d'$, and $\|g(*V)\|^2=d'+1-2z$ by the pair commutator. Consequently
$$
 d'\le n'-(n'-1)z,\qquad d'\le Sx-x^2+z .
$$
So $z\le J/n'$ and $x^2\le J$. The upper bound $\sqrt L\,x-x^2+J/n'$ is increasing through $\sqrt J$ and there equals $d-n'+\sqrt{LJ}<d$. This proves all the cap tests.

For the canonical pair coordinates one can take a unit vector maximizing the norm of single removal from the two-form. Its normalized partner is orthogonal and contraction by that partner returns the original vector up to scalar, by the singular-vector equation and skew symmetry. Split off this pair and repeat. For the three inequalities above, on an input determinant let $O,L_0,E$ denote sums of weights on whole, singly occupied and empty pairs. Set $J_0=O+L_0/2$ and form $Q_0$ likewise from squared weights. Then $J_0^2\le b Q_0$. In the creation sum use Cauchy with weights of the possible added pairs for each output. The input cost is $OE$ plus the sum of squares on empty pairs, at most $J_0(S-J_0)+1-Q_0$. Taking means proves the second inequality. Unweighted Cauchy uses at most $b+1$ choices and proves the third. Finally $[\iota_g,g\wedge]=I-\Gamma(R_1(g))$ for a unit two-form by anticommutation.

# Mean spectrum

Put $U_i=R_2(A_i)$, $D_i=R_2(*A_i)$, $U=\sum_i U_i/3$. For its eigenvalues $y_a$ we prove
$$
 \max y_a<H,\quad \sum_a(y_a-x)_+\le H-x,\quad
 H=\sum_i j_i(30-j_i)/87-b_* .
$$
In row order take $(1000b_*,100x)$ equal to $(235,140),(235,121),(305,112),(375,108),(410,105),(563,117)$.

## A direction bound with occupations

Here the symbols for pair coordinates are local to the mean spectrum calculation.

Let $u\ge1/3$ be any eigenvalue of $U$. Put a unit eigenvector $g$ in paired coordinates, with nonnegative coefficients in decreasing order. Focus on a single coordinate, writing $g=aP_0+v$ with $P_0$ the corresponding unit pair and $v$ using neither of its orbitals. For each slot write
$$
 A_i=P_0 Z_i+S_i+Y_i,
$$
where $S_i$ uses one of the two orbitals in each term, and $Z_i,Y_i$ avoid both. Put
$$
 z_i=\|Z_i\|^2,\quad p_i=z_i+\|S_i\|^2/2,\quad
 c_i=\operatorname{Re}\langle Z_i,\iota_g A_i\rangle,\quad u_i'=\|\iota_g A_i\|^2.
$$
Thus $p_i$ is the average of the two diagonal entries of $\rho_i$, and
$$
 \sum_i p_i=1,\qquad \sum_i c_i=3ua,\qquad \sum_i u_i'=3u .
$$
The middle equality uses the real part of the $P_0$ coordinate of $Ug=ug$.

Let $\tau=1-2/(m+1-r)$. We have
$$
 \|vZ_i\|^2\le(1-a^2)z_i+\tau\|\iota_v Z_i\|^2 .
$$
Indeed after removing a pair from $Z_i$, at most $m+1-j_i\le m+1-r$ pairs are eligible on the remaining $m-1$ pairs. Cauchy--Schwarz at each output thus bounds $\|\iota_v Z_i\|^2$ by $(m+1-r)/2$ times the expectation of the one-body action of $R_1(v)$ in $Z_i$, counting both orbitals of each occupied pair. Apply the commutator of adjoint multiplication and multiplication by $v$.

We have $c_i-az_i=\operatorname{Re}\langle vZ_i,Y_i\rangle$ and $\|Y_i\|^2=1-2p_i+z_i\le1-p_i$. The components of $\iota_g A_i$ using both and neither of the distinguished orbitals have squared norms $\|\iota_v Z_i\|^2$ and at least $c_i^2/p_i$, respectively. For $t_i=c_i-ap_i$ this gives
$$
 \frac{(t_i)_+^2}{1-p_i}+\tau\frac{c_i^2}{p_i}
 \le (1-a^2)p_i+\tau u_i'. \tag{4}
$$
Indeed $(t_i)_+\le |c_i-az_i|$. At $p_i=0$ we have $c_i=t_i=0$. At $p_i=1$ we have $c_i=a,\ t_i=0$. Interpret $0/0$ terms as zero.

Sum over $i$ using Cauchy on the two left terms separately. This gives
$$
 a^2[(3u-1)^2/2+9\tau u^2]\le 1-a^2+3\tau u,\qquad
 R_1(g)\preceq G(u)I,\quad
 G(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Both $G(u)$ and $uG(u)$ decrease on $[x,\infty)$, by expanding the denominator and the negative derivative numerators in powers of $u-x$.

## The leading eigenvalue

Suppose the largest eigenvalue $u$ is at least $H$. Multiply the decreasing canonical coefficients by $\sqrt u$ and denote this list by $a'_k$. Its entries are bounded by $\sqrt{HG(H)}$. For $d=0,\ldots,6$ set $n=m-d$, and let $\omega_n$ sum the first $n$ canonical pairs. The spectral theorem gives
$$
 (\sum_{k\le n}a'_k)^2\le \langle\omega_n,U\omega_n\rangle .
$$
Use the following scalar computation of an upper bound on the right. Decompose each $A_i$ by outside particle count $w=0,\ldots,2d$ and by active primitive degree $l$ of parity $w$, between zero and $\min(2j_i-w,2n-2j_i+w)$. Put $z=(2j_i-w-l)/2,\ t=n-l-z$. Use the squared norms as masses. Each slot has mass one, and the total first moment of $w$ is $2d$ by the one-body equation. The lowering gain for $\omega_n$ is $z(t+1)$. For the unit divided $q$th power of $\omega_n$ the squared lowering and raising factors are
$$
 L_q=\frac{\binom zq\binom{t+q}q}{\binom nq},\qquad
 C_q=\frac{\binom tq\binom{z+q}q}{\binom nq},
$$
by iterating the commutator. Consequently for each allowed move from $a$ to $c$ the sum over masses of $\mathbf1_{i=a}L_q-\mathbf1_{i=c}(f(j')/f)C_q$ is nonpositive.

For $l=0$ write $\beta=\binom nz/\binom m{j_i}$. For any chosen slot $s$, charge $\beta$ against its individual bound $\eta_s^2$ on that slot at $w\in\{0,2,2d\}$. Separately, against the joint bound $P$ charge $\beta$ on all slots at $w=0,2d$ and on slot $s$ at $w=2$. Count any repeated sector just once per bound.

Indeed project onto the active paired line, leaving an outside $w$-form. Expand the full paired power and average independent phases on the outside pairs. Each subset of outside pairs gives a squared coefficient weighted by $\beta$, with no interference between subsets. The endpoints capture the full projected mass. For $w=2$ choose an outside canonical basis for the projected two-form of slot $s$, so its full mass is also captured. Discard other nonnegative terms. The bounds for different choices of $s$ can use different outside bases since the retained masses are invariant.

Except for the three trees described below, divide row $d$ of $\mathcal B$ by $10^9$. Use three mass prices $a_i$, a price $b$ for outside count, three pairs of joint and individual prices $(Z_i,W_i')$, then move prices for $q=1,2$ in lexicographic $(q,a,c)$ order. All except the first four are nonnegative. Check on every component that $a_i+bw$ plus prices times the corresponding charges and move expressions dominates $z(t+1)$. The squared prefix sum is therefore at most
$$
 (\sum_i a_i+2db+P\sum_i Z_i+\sum_i\eta_i^2 W_i')/3 .
$$
## Three short prefix checks at the middle cut

Only at $r=8$ and $d=1,2,3$ replace the basic price record by a tree. The respective bounds for $\langle\omega_n,U\omega_n\rangle$ are $163.91,160.04,153.60$. For these trees, when $s=0$ or $1$ the joint charge takes both slots $0,1$ at $w=2$, since the two inputs are identical up to phase. Their projections use the same outside canonical basis. At $d=1$ this is already an endpoint, charged once.

Write $y_{iwl}$ for the nonnegative square root of a component mass. For each test component $(i,w,l)$ take $l=0$ and also $l=1$ if $d=1$. Let $a$ be its raising index $z$. The other two slots $s,t$ have outside counts $v,h$, primitive degrees $p,q$ and raising indices $b,c$. Use the terms with $w+v+h=2d$ and $|p-q|=l$, and put $M=\max(p,q)$. Then $a+b+c=n-M$ and
$$
 y_{iwl}\le\sum K\,y_{svp} y_{thq},\qquad
 K=\frac{(n-M)!}{a!b!c!}
 \sqrt{\frac{\gamma B}{f\binom{n-l}a\binom{n-p}b\binom{n-q}c}} .
$$
Here $B=4/3$ for $(w,v,h)=(2,2,2)$ and $B=1$ otherwise. Put $\gamma=1$ for $l=0$. For $l=1$ use $\gamma=M$, reduced to one if $M=2$ and the degree-two primitive has outside count zero.

To see this, test the norming functional at a unit vector in the indicated component, taking the supremum. Its norm is $\sqrt F\,y_{iwl}$. Collecting the three normalized divided lifts gives the factorial and binomial factors above. For $l=0$ the active bracket matches equal primitive degrees isometrically, as in the paired-slot argument, now also for odd degree (only the isometry is used). Choose dual orthonormal bases, apply the outside volume bound to each matched pair and sum by Cauchy. For outside counts with minimum zero or one the bound is one, by duality and the norm of multiplication by a unit vector. The only other possibility is three two-forms in six orbitals. Its squared bound is $4/3$ by the two-particle case. Directly, put one in canonical pairs with weights $a_i$ of squared sum one. On paired two-forms the squared output for coefficients $b_i$ is $\sum_{i<j}|a_i b_j+a_j b_i|^2$. This is at most $\sum|b_i|^2+|\sum\bar a_i b_i|^2-2\sum|a_i b_i|^2\le(4/3)\sum|b_i|^2$. Inputs across distinct pairs have orthogonal outputs of norm at most one.

For $l=1$, outside counts are $1,1,0$. Expand the two one-orbital outside tensors in complementary orthonormal bases. It suffices by Cauchy to bound each resulting active trilinear form. Multiplication by an active one-form sends a primitive of degree $p$ into the primitive spaces of degrees $p+1,p-1$ after lifting. Indeed commuting one removal past this multiplication gives a single contraction, which commutes with the even removal. A second removal gives zero. Thus only adjacent degrees pair. Wedge the one-form into the smaller primitive degree and project onto degree $M$ before using the isometric bracket. This costs at most one, so the stated $\sqrt\gamma\ge1$ suffices. Finally divide by $\sqrt F\ge\sqrt f$. These arguments hold for arbitrary tensors in the component spaces.

For a test norm $y$ an initial interval is $[0,1]$ for $l=1$ and $[0,\max K]$ for $l=0$, rounding the latter endpoint up at scale $10^4$ by integer square root plus one. Indeed for $l=0$ the terms match components one-to-one and both slots have total mass one. For an interval $[L,R]$ impose
$$
 y^2\le R^2,\quad -y^2\le-L^2,\quad
 y^2-(L+R)\sum K\,y_{svp}y_{thq}\le-LR .
$$
The last inequality follows from $(y-L)(y-R)\le0$. Round $K$ upward likewise at scale $10^{14}$.

Read each tree in preorder. A pair of integers specifies the test number starting at zero and an interior cut divided by $10^4$, with lower child first. A leaf gives prices divided by $10^{11}$ and a positive integer vector. Component order is lexicographic in $(i,w,l)$, retaining this order for tests. Start with the basic prices in the same order as before and append three nonnegative prices per test in displayed order. The total right side must be less than three times the proposed bound. The combined left side minus the lowering objective $\sum z(t+1)y_{iwl}^2$ is a quadratic form with symmetric matrix $A$ and nonpositive off-diagonals. The first check proves $Au>0$ for the supplied positive vector $u$, hence strict diagonal dominance after congruence by $\operatorname{diag}(u)$. The second rounds entries down at scale $10^{25}$ and also checks positive pivots by elimination, rounding subtracted nonnegative updates up. Each Schur complement thus has entries bounded below by those computed, by the off-diagonal signs and positive pivots. Both checks prove the required bound.

## Combining all prefix bounds

Take upward square roots (integer square root at scale $10^8$ or $10^{10}$, then one unit added), and also use $n\sqrt{HG(H)}$ for every prefix. Replace each bound by the minimum over itself and longer prefixes. The slopes $c_k$ of the upper concave hull from zero are nonnegative and decreasing, with partial sums at least those of $a'_k$. Both checkers find $\sum c_k^2<H$ in all six rows. But summation by parts against $a'_k$ gives $u=\sum (a'_k)^2\le\sum a'_k c_k$, contradicting Cauchy.

# An orbital estimate for the rest of the spectrum

Take $s$ orthonormal eigenvectors $g_a$ of **the mean** $U$. Put $G_a=g_a[1]$, $E_a=G_aG_a^*$, $E=\sum E_a$, $P'=\sum y_a E_a$, $T=\sum y_a$, $V=T+s/3$. We claim
$$
 \frac{3T^2}{m}+\frac{3V^2}{2m}
 \le T+\frac{s}{9}+\frac{s(T+V)}m+
 \frac18\operatorname{Tr}(E-sI/m)^2 .\tag{5}
$$

Here are details of the mixed-state step. Average with equal weights over $Z=A_i$, so $\overline{R_1(Z)}=I/3$. Denote the adjoint of multiplication by $g$ by $L_g$, and summed orbital action by $\Gamma$. Use the lists below
$$
 X=Z[1],\qquad M_p=\sum_a (L_{e_p}g_a)\wedge L_{g_a}Z ,
$$
and $X',M'$ formed with $*Z$. Matrices have one row per orbital, with each row written in its own exterior degree. All matrix products below are taken before averaging. The cross terms are
$$
 \overline{MX^*}=P',\qquad \overline{M'X'^*}=P'+E/3.
$$
Indeed the first product is linear in the two-body matrix, with summands $G_a(U_i g_a)[1]^*$ for input $i$. For the second use $D_i=I+U_i-\Gamma(\rho_i)$ on two-forms, hence the average is $U+I/3$.

Use the commutator expansion given below before substituting eigenvalues. This gives
$$
 \frac12\overline{\|M\|^2+\|M'\|^2}
 =T+s/9+\operatorname{Tr}(P'E+E^2/6)-\mathcal R,
$$
where the norms are Hilbert--Schmidt and
$$
 \mathcal R=\frac12\sum_{a,b}
 \overline{\|\Gamma(G_bG_a^*)Z-(2/3)\delta_{ab}Z\|^2}\ge0 .
$$
To verify the substitution, the normally ordered pair terms for indices $a,b$ are linear expectations of a pair creation followed by a pair removal. Averaging first replaces $U_i$ by $U$ in each such expectation, giving $(y_a+y_b)\operatorname{Tr}(E_a E_b)$ in their sum for that pair. The one-body term uses $\overline{\rho}=I/3$ and $\operatorname{Tr}\sum G_a E^t G_a^*=\operatorname{Tr}E^2$. Finally the mean of the orbital action in the squared term is $(2/3)\delta_{ab}$ since $\operatorname{Tr}(G_bG_a^*)=2\delta_{ab}$. These substitutions give the displayed identity even though the degrees of $Z$ differ.

Put $B=(E-sI/m)/2$. Compare $M,M'$ to $(3T I/m+B)X,(3V I/(2m)+B)X'$ respectively. Subtracting half the mean sum of squared errors from the left side of the identity gives
$$
 3T^2/m+3V^2/(2m)+\operatorname{Tr} B(2P'+E/3)-\operatorname{Tr} B^2/2.
$$
This uses $\operatorname{Tr}B=0$ and the mean split Grams $I/3,2I/3$. Cancel the common terms to obtain (5).

For the expansion, use $A=G_jG_i^*$ and $t_{ij}=\operatorname{Tr}(E_i E_j)$. Moving the one-body creators and annihilators past each other in the list norm gives $2T$ minus the mean sum of
$C_{ij}=\langle L_{g_i} Z,\Gamma(A)L_{g_j}Z\rangle$, since $\sum_p(L_{e_p}g_j)(L_{e_p}g_i)^*=A$. For the complementary list the leading term is $2V$ and the summed cross terms use
$C'_{ij}=\langle g_i Z,(2\delta_{ij}I-\Gamma(A^*))g_j Z\rangle$
after reversing the indices, by the action of conjugate complementation on one-body matrix units. The pair commutator and the derivation rule give
$$
\begin{aligned}
 L_{g_i}\Gamma(A^*)L_{g_j}^*
 &= L_{g_j}^*\Gamma(A^*)L_{g_i}
 +L_{\Gamma(A^*)g_j}^*L_{g_i}\\
 &\quad+\Gamma(A^*)(\delta_{ij}I-\Gamma(A))
 +L_{\Gamma(A)g_i}L_{g_j}^* .
\end{aligned}
$$
The first term cancels $C_{ji}$ in the sum. Commute the final pair once more, using $\langle g_j,\Gamma(A)g_i\rangle=t_{ij}$ by skew matrix multiplication. With bars denoting the slot mean this gives
$$
 \overline{C_{ji}+C'_{ij}}=
 \delta_{ij}(2(y_i+1/3)-2/3)+\overline{\|\Gamma(A)Z\|^2}
 -(1+y_i+y_j)t_{ij}+\tfrac23 t_{ij}.
$$
Here the last term is the trace of $(G_jG_i^*G_iG_j^*+E_jE_i)/3$. Summing and subtracting the squared mean orbital action gives the identity used above.

If $s\ge2$ eigenvalues exceed $x$ with $T\ge H+(s-1)x$, then $\operatorname{Tr}E^2/2$ is bounded by
$$
 (2s-1)G((H+(s-1)x)/s)+(s-1)^2G(x).
$$
Indeed the largest selected eigenvalue is at least $T/s$, and each $E_i$ has trace two. Insert this in (5). Left minus right is positive at the threshold and increasing thereafter, checked by exact substitution for $s=2,\ldots,1653$. The first verifier instead uses $s^2G(x)$ for $s\ge3$ and checks positivity of all six coefficients through degree two in $s-3,T-H-(s-1)x$. This proves the excess estimate by choosing all modes above $x$, with zero or one handled by the leading bound.

# Building the exact certificate

All indices start at zero. Use the real trace variables
$$
 T_h(s,t)=\operatorname{Tr}(R_h(A_s)R_h(A_t)),\qquad
 S_q(s,t)=\sum_i(-1)^i\binom{b_t-i}q T_i(s,t).
$$
Use $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$ by transposition and zero beyond the smaller degree. Out-of-range binomials vanish. Then $S_q(s,t)=\sum_{|I|=q}\|A_s\iota_{e_I}A_t\|^2$. Indeed the norm of an exterior product has the alternating sum of split trace products, obtained by expanding its inner product by the two sets of determinant columns. Choosing $i$ columns exchanged in each direction gives the two split matrices and their conjugates, with sign $(-1)^i$ after sorting in each set. Summing over the removed $I$ gives $\binom{b_t-i}q$ choices in the remaining common indices. In particular $F=S_0(0,1)$. Also $S_{b_t-h}(s,t)=\operatorname{Tr}(R_h(*A_s)R_h(A_t))$ since creation against $A_s$ equals removal against its complement in squared norm.

## Scalar and projection rows

Start with the five zero rows $\sum_tT_1(s,t)-b_s$ in slot order, then $S_0(0,2)-F,S_0(1,2)-F$. Next take $F-f$ and the constant one. If two positions $s<t$ have the same degree append $T_{b_s}(s,t)-1$, zero by the diagonal choice.

For each mixed pair $01,02,12$ in order use $w_i,Q_i$ alternating at $i=0,\dots,b_s$. They are determined by
$$
\begin{aligned}
 S_i(s,t)&=\sum_{h=0}^i\binom{b_t-h}{i-h}\binom{b_s+b_t-i-h}{b_s-h}w_h(s,t),\\
 T_i(s,t)&=\sum_{h=i}^{b_s}\binom hi^2 Q_h(s,t)/\binom{N-b_s-b_t+2h}{h-i}.
\end{aligned}
$$
Both are nonnegative. For $w_h$, on two copies take $J=\sum L_{e_p}\otimes\iota_{e_p}$ with $L$ now denoting creation. Its commutator $[J^*,J]$ is second degree minus first degree. Decompose $A_s\otimes A_t$ into orthogonal strings starting in $\ker J^*$ at bidegrees $(h,b_s+b_t-h)$. Their squared masses are $w_h$. This uses the same kernel/range decomposition as for $\omega$. In $J^{b_t-i}/(b_t-i)!$ the two sorting signs cancel, giving squared norm $S_i$. The string multiplier is the product of binomials above by the commutator. For a self-pair only even $h$ occur. Indeed inversion gives
$$
 T_i(s,t)=\sum_h w_h\sum_p(-1)^p\binom{b_s-h}p\binom{b_t-h}p\binom h{i-p}.
$$
To see this, sum the $S_i$ identity against $z^i$ over $0\le i\le b_t$ (the same string formula applies for $i>b_s$ with $w_h=0$ for $h>b_s$), and write the right hand coefficient of $w_h$ as the constant Laurent coefficient of $z^h(1+u)^{b_s-h}(1+z+u^{-1})^{b_t-h}$. This is also the generating function obtained by substituting the displayed $T_i$ in $S_i$. At the full self degree $T_{b_s}=1$ has coefficients $(-1)^h$ while the masses sum to one.


Write $T_s(a,b)=\operatorname{Tr}(R_s(A)R_s(B))$ for forms $A,B$ of degrees $a,b$ in this projection argument. We use Hilbert–Schmidt geometry on maps from exterior degree $q$ to degree $p$. The common-index contraction and its adjoint lift are
$$
 \mathcal C Y=\sum_t\iota_{e_t}Y L_{e_t},\qquad
 \mathcal D Y=\sum_t L_{e_t}Y\iota_{e_t}.
$$
Anticommutation gives $[\mathcal C,\mathcal D]=N-p-q$ on that space. Denote divided powers by square brackets and orthogonal projection onto $\ker\mathcal C$ by $\Pi$ in each bidegree. For $p+q\le N$,
$$
 \|Y\|^2=\sum_{h=0}^{\min(p,q)}
 \frac{\|\Pi\mathcal C^{[h]}Y\|^2}{\binom{N-p-q+2h}{h}} .
 \tag{6}
$$
Indeed split off the kernel and the range of the lift, then iterate. At distance $h$ from a starting vector $Z$ in the kernel, the commutator gives
$\mathcal C\mathcal D^t Z=t(N-p-q+2h-t+1)\mathcal D^{t-1}Z$.
Thus the divided lift multiplies squared norm by the indicated binomial. Moving lifts across the inner product gives orthogonality of different starting levels. The projected divided contraction recovers the starting component multiplied by that same binomial, proving (6).

For square reductions, (6) and polarization give positive semidefinite matrices $M_r$. Use degrees $a,b$ satisfying $r\le\min(a,b,N-a,N-b)$:
$$
 M_r(a,b)=T_r(a,b)-\sum_{l<r}
 \frac{\binom{a-l}{r-l}\binom{b-l}{r-l}}{\binom{N-2l}{r-l}}M_l(a,b),
 \qquad M_0=T_0 .
$$
These are Gram matrices of $\Pi R_r(A)$ since $\mathcal C^{[r-l]}R_r(A)=\binom{a-l}{r-l}R_l(A)$ by counting. Here $r$ denotes a projection order.

**Rectangular rows.** For $a\le b$ and $A_s=A[s], B_s=B[s]$, define
$$
 Y_s=A_s^*B_s:\ \wedge^{b-s}\longrightarrow\wedge^{a-s},\qquad 0\le s\le a.
$$
Then $\|Y_s\|^2_{\rm HS}=T_s(a,b)$ by cyclicity. But now contraction raises the split index:
$$
 \mathcal C Y_s=(s+1)Y_{s+1}\quad (s<a).
$$
In a matrix entry with remaining indices $J,K$, the summands are
$\overline{\langle e_I e_t e_J,A\rangle}\langle e_I e_t e_K,B\rangle$
for $|I|=s$. Sorting $I,t$ produces the same sign twice. Each $(s+1)$-set occurs $s+1$ times. Therefore $\mathcal C^{[h]}Y_s=\binom{s+h}h Y_{s+h}$. Since $a+b\le N$, (6) applies all the way down. The new scalar row **trans** $a,b,s$ is
$$
 Q_s(a,b)=T_s(a,b)-\sum_{l=s+1}^a
 \frac{\binom ls^2}{\binom{N-a-b+2l}{l-s}}Q_l(a,b)
 =\|\Pi Y_s\|^2_{\rm HS}\ge0.
 \tag{7}
$$
For example $T_{a-1}(a,b)\ge a^2 T_a(a,b)/(N+a-b)$. This relates the top two overlaps of two *different* degrees even where the ordinary square projection of a reduction is no longer available at order $a$.

An alternative formula, used to check the recursion, is
$$
 Q_s(a,b)=\sum_{j=0}^{a-s}
 \frac{(-1)^j\binom{s+j}j^2}{\binom{N-a-b+2s+j+1}j} T_{s+j}(a,b).
$$
In fact the projector in bidegree $(p,q)$ is the sum of
$(-1)^j\mathcal D^{[j]}\mathcal C^{[j]}/\binom{N-p-q+j+1}j$.
Applying $\mathcal C$ telescopes by the commutator, while all terms after the first lie in the range of $\mathcal D$.

For ordered pairs $(a,c)$ in lexicographic order, then $q=2,3$ (only $q=2$ at $r=3$), use each allowed move. At $h=2q$ append
$[f(j')/f]S_{b_i-h}(c,i)-T_h(a,i)$ for $i=0,1,2$ by tracing the move inequality. Next for $i=0,1$ with $2j_i\le15$ append $f(j_i,j_i,m-2j_i)-S_0(i,i)$ by the through-30 theorem. In particular neither such row is used at the middle cut.

For each slot in order append the even self weights from zero through $b_i$, then after all slots append $M_h(2,2)$ for $b_1<h\le b_2$. Use square projection Grams in increasing order, on slots $0,1$ at order one, on all three at $2\le h\le b_0$, then on $1,2$ at $b_0<h\le b_1$.

## Removal matrices

For each omitted slot $a$ and remaining $s<t$, use $h=2,4,6$ in order, omitting $6$ at $r=3$. Set $p=m-j_a$ and $\lambda_2=d_a$. For $h=4,6$ put $\lambda_h=f(h/2,j_a,p-h/2)$. These are bounds for $R_h(*A_a)$, by the through-30 theorem if $h/2+j_a\le15$ for $h=4,6$. The only exception is $h=6,j_a=13$, used from $r=4$ onward. Its triple is $(3,13,13)$, already proved in the first row. In this paragraph use $x$ for a cross term and $G$ for a matrix.

Define $v=(\binom{b_s}h,\binom{b_t}h)^t,\ d=\binom{2p}h$, and
$$
 x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),\qquad
 G=\begin{pmatrix}S_h(t,s)&x\\ x&S_h(s,t)\end{pmatrix},
 \qquad B=\frac{G-(F-f)vv^t/d}{f}.
$$
Let $P$ be the order-$h$ trace matrix on $(A_s,A_t,*A_a)$, using
$$
 \begin{aligned}
 H_i(y)&=\operatorname{Tr}R_i(A_y)R_i(*A_a)
     =\sum_{l=0}^i(-1)^l\binom{b_y-l}{i-l}T_l(y,a),\\
 \operatorname{Tr}R_h(*A_a)^2&=\sum_{i=0}^h(-1)^i\binom{2p-i}{h-i}H_i(a).
 \end{aligned}
$$
Use the matrix
$$
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda_h\succeq0 . \tag{8}
$$

Here $H_i(y)$ follows by the complementary trace formula above and applying it again gives the last entry. To prove (8), on $h$-forms set

$$
 Wg=g A_a,\qquad
 N_s g=*((\iota_g A_s)A_t)/\sqrt F,\qquad
 N_t g=*(A_s(\iota_g A_t))/\sqrt F .
$$

The real Hilbert–Schmidt Gram of $N_s,N_t,W$ has upper block $G/F$. The diagonal uses the product norm expansion. For the off-diagonal inner product fix a removed determinant $I$ of size $h$. Of the remaining indices in the product, choose those moving between the two factors on expanding the inner product. If $i-h$ move from the first to the second and $i$ from the second to the first, the two common lists have lengths $b_s-i,b_t-i$. Append $I$ to the shorter moving list. The resulting two lists of length $i$ are exactly the row indices in the two split products in $T_i$. Conversely one marks $h$ of the $i$ entries of that list, accounting for $\binom ih$. Sorting the marked entries gives the same sign twice, passing a common group across $I$ costs even parity and exchanging the other blocks gives $(-1)^{i(i-h)}=(-1)^i$. This also applies with repeated orbitals between the outputs of the two splits, since a repeated index inside one alternating column gives zero.

For further detail on this expansion one may antisymmetrize the two remaining blocks before contracting. The signed permutation expansion of the antisymmetrizer modulo permutations internal to each block is a sum over shuffles. In each split the column factorials cancel the corresponding internal permutations, so each pair of sorted lists enters once. In particular one must sum all exchanges, including those whose cancellation implements the exclusion of coincident indices.

Norming gives $W^*N_i=R_h(A_i)$ for $i=s,t$ by testing against $g$ and moving the adjoint multiplication onto $A_i$. Also $W^*W=R_h(*A_a)$. Thus the last Gram column is $(v^t,d)^t$ and applying $W^*$ to the three maps gives Gram $P$. Since $\|W\|^2\le\lambda_h$, subtracting $P/\lambda_h$ leaves a positive semidefinite matrix. The original Gram gives $G/F\succeq vv^t/d$ by its Schur complement, so
$B-G/F=(F/f-1)(G/F-vv^t/d)\succeq0$.
For the included orders $h=4,6$ append (8) itself. At $h=2$ append its congruence by the two rows of $(I_2\mid -c)$, where $c_i=\binom{j_i}2/\binom p2$ for $i=s,t$.

## Shared third moments

On two-forms set $U_a=R_2(A_a)$, let $L_a$ be half the sum of the actions of $R_1(A_a)$ on the two orbitals and put $D_a=I-2L_a+U_a=R_2(*A_a)$. Use
$$
 E=(I,U_0,U_1,U_2,L_0,L_1),\quad L_2=I-L_0-L_1,\qquad
 \mathcal L(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i Z E_j).
$$
In particular $\mathcal L(I)$ is the trace Gram. Use
$$
\begin{aligned}
 \operatorname{Tr}I&=\binom N2,&\operatorname{Tr}U_a&=\binom{b_a}2,&
 \operatorname{Tr}L_a&=(N-1)b_a/2,\\
 \operatorname{Tr}U_s U_t&=T_2(s,t),&
 \operatorname{Tr}U_s L_t&=(b_s-1)T_1(s,t)/2,&
 \operatorname{Tr}L_s L_t&=((N-2)T_1(s,t)+b_sb_t)/4 .
\end{aligned}
$$
Use one formal coordinate for each unordered triple of indices $1,\ldots,5$ with repetitions. Symmetry holds by cyclicity and conjugation.

For each $a=0,1,2$, take $s<t$ as before. First use the eight-by-eight matrix
$$
 \begin{pmatrix} B&Y\\Y^t&\mathcal L(D_a)\end{pmatrix}
$$
with $B$ at $h=2$ and $Y$ the rows of $\mathcal L(I)$ corresponding to $U_s,U_t$. This is the Gram of $N_s,N_t$ followed by the six $W E_i$, with upper block increased as in (8).

Then use $\mathcal L$ of each operator in the following order, writing $q=j_a$:
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a .
$$
For each $i=s,t$ in turn, move one unit from $j_i$ to $j_a$. If the resulting $j'$ is allowed append $\mathcal L((f_{j'}/f) D_a-U_i)$.

All are positive semidefinite: the first three operators use positivity and the caps, the last moves use the transfer inequality. For the fourth, in canonical coordinates of the test two-form each output of removal allows at most $m+1-q$ choices. Cauchy–Schwarz and the bound of joint occupation by average occupation give the stated coefficient of $L_a$. Apply this also to the complement for the fifth. Finally $\operatorname{Tr}(P Z P)\ge0$ for Hermitian $P$ and $Z\succeq0$.

These formulas use $\mathcal C U_s=(b_s-1)\rho_s$ and $\mathcal C\Gamma(\rho_s)=(N-2)\rho_s+b_sI$ on two-forms by counting. In all matrices of this subsection replace $U_i$ in the list $E$ by $U_i-I\binom{j_i}2/\binom m2$ and $L_i$ by $L_i-Ij_i/m$. For the eight-dimensional Gram also replace $N_s,N_t$ by $N_i-c_i W$ with the preceding $c_i$. These are congruences after the indicated upper-block correction. The middle operators in $\mathcal L$ are unchanged.

Finally, on the original uncentered list append $\mathcal L(HI-U)$, then the scalar
$$
 (H-\mu)^2(H-x)+\operatorname{Tr}[(U-\mu I)^2(x I-U)],\qquad
 \mu=\frac{\sum_i\binom{j_i}2}{3\binom m2}.
$$
These use the mean-spectrum theorem. In the scalar only eigenvalues above $x>\mu$ can cost anything, and their total excess is at most $H-x$.

# Exact contradiction

The machine-readable coefficients and the proof use the same order. Use the integers $Y$ in the row order just given. Multiply each by $D$ unless its zero-based index lies in $I$. The first five coefficients are unrestricted. For each subsequent matrix, including one-dimensional scalar rows, read its multiplier in lower triangular order by rows and reflect across the diagonal. Test positive definiteness by exact elimination and pair with the constraint by trace, counting off-diagonals twice.

The resulting linear combination vanishes identically in the constant, split traces and real cubic coordinates. The table lists the numbers of stored entries, positive pivots and canceled coordinates. The first implementation keeps the raw traces, while the second uses the transfer weights with the zeroth weights eliminated by normalization.

| $r$ | Entries | Pivots | Coordinates |
|---:|---:|---:|---:|
|3|784|347|103|
|4|819|371|105|
|5|804|369|107|
|6|807|370|109|
|7|816|377|111|
|8|843|387|113|

Every term in the combination is nonnegative on the proposed maximizing triple, and the constant-one row has strictly positive coefficient. This contradiction excludes even a nonpaired tie. It proves the six rows in sequence, including the middle cut without using any self-product estimate at 32 particles. Together with the smaller cases and transposition this proves the theorem.

## Verification and provenance

Run **python3 verify.py** and **python3 replay.py** from this folder with assertions enabled. Both use only the standard library. They include the paired-amplitude tests, prefix inequalities and eigenvalue estimates before testing the integer identities. **controls.py** gives additional checks. No floating-point solver output is taken as proof.

The statement follows [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/). The lower-order input is the [through-30 result](https://github.com/DelicateNorman/pc-90157/blob/e9deefd837fe6e41baadc28aeecc2773b0eb010f/complete30.pdf) of Zhang and Cui. We have adapted our [56-orbital proof](https://github.com/DelicateNorman/pc-90157-32-in-56/blob/77825ba7f0e9d30a72d6039e75245e51bbb4e4c4/submission/proof.md) and arguments and text from our earlier [proof collection](https://github.com/DelicateNorman/pc-90157/tree/f84daf0c56c30aec411811be0de987cb54ec3262), especially cross42, six231, inner30, complete30, eighteen, dual64, mean56, sharp56 and all68. The orbital calculation uses local algebra on the three inputs. It does not invoke the higher-particle conclusions of those papers. The previous 32-particle calculations are indexed in the accompanying legacy folder.
