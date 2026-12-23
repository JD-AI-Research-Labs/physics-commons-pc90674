# Removing the logarithm in the zero sector

This appendix strengthens (S1) of [sector.md](sector.md). We retain
the notation there and in [proof.md](proof.md).

**Theorem.** For every fixed nonzero integer frequency $h\in\mathbb Z^3$,
$k=2\pi h/L$, and every sufficiently large even $L$ depending on $h$,

$$
 S^0(k)\succeq c\left(I-\frac{p(k)p(k)^T}{|p(k)|^2}\right) \tag{L1}
$$

with a numerical $c>0$. Thus the lower side of **milestone 1** holds,
by finite-mode exhaustion. The contribution at zero frequency is
identically zero here.

The main new idea is to impose all three fluxes at fixed seams even
in the presence of monomers. The second derivative in a suitable
source is small in one transfer direction because it inserts
skew-Hermitian generators with a nonnegative envelope. In another
direction it controls the slow part of a high-mode monomer operator.
A comparison of adjacent charge sectors bounds the slow part of a
product.

## 1. Fixed seams and profile estimates

Fix the cut in each direction between $-1,0$. With holes allowed,
test the actual signed dimer sums on those cuts, without completion.
In the doubled transfer of §1 of [sector.md](sector.md) put the horizontal
twists entirely on their cuts. That is, multiply a horizontal edge from
$x$ crossing the cut in direction $j$ by $\exp(i\eta_x\theta_j)$,
using unit weight elsewhere. Denote the resulting transfer by $W_c$.
As before it is Hermitian invertible and conjugation by fixed powers
preserves locality. Denote the expectations with $W_c$ by brackets
with subscript $c$. They use $P=1_{\{N_1=0\}}$ and denominator $2Z_0$
as in that note. Thus for an arbitrary real source $g$ identical on
each time layer the partial matching polynomial $Z_c(g)$ counting
all three cut sums zero satisfies
$$
 Z_c(g)=\tfrac12\int \operatorname{Tr}P(e^{M_g} W_c)^L\,d\theta,\qquad
 M_g=\sum_x g_x b_x .
$$
For a varying source use the ordered product, with the time cut at
$P$. Both identities follow by expansion, including the case of
multiple deletions in the same layer.

We also need the adjacent-sector functional, replacing $P$ by
$P'=1_{\{|N_1|=1\}}/2$ with the same denominator. Its mass is at most
one by reflection perpendicular to a horizontal coordinate. With
identical seam patterns and all other transverse records equal, a
difference of one between the two time records has count bounded by
the count for equal records by Cauchy-Schwarz, in either sign. Denote
this functional by $\langle\cdot\rangle_{c,1}$. The functionals in
the distributed gauge of [sector.md](sector.md) are denoted by
$\langle\cdot\rangle_0,\langle\cdot\rangle_1$.

All are positive integrated traces. Use the seminorm
$$
 \|R\|_{\rho,2}^2=\langle R^*R+R R^*\rangle_\rho
$$
with the relevant functional as subscript. A seam gauge transformation
relates the two descriptions. Put
$\alpha_x=\sum_j\theta_j x_j/L$ using layer coordinates $0,\ldots,L-1$.
Conjugate by the block diagonal unitary which is
$\exp(-i\sum_x\eta_x\alpha_x n_x)$ and its inverse in the two copies.
Indeed the bit flip changes the exponent to its negative up to a
scalar, and $\sum\eta_x\alpha_x=0$. Each $b_x b_y$ term picks up
$e^{i(\eta_x\alpha_x+\eta_y\alpha_y)}$ in the first off-diagonal block,
turning the distributed phase into the fixed one, and the conjugate
in the second. Thus when returning to the distributed gauge,
ordinary $b_x$ insertions acquire factors $e^{\pm i\eta_x\alpha_x}$
with opposite choices in the copies. All projections used here commute
with this unitary.

Here are two consequences for $M=M_1$, $Q_1=M+M^*$ and $J=M^*-M$,
valid in either the zero or adjacent functional. A superscript $c\to0$
below means that the fixed-seam operator has been carried into the
distributed gauge. If $H$ is the whole layer or either coordinate half
layer, then
$$
 \left\|M_{1_H}^{c\to0}-\frac{|H|}{2V}Q_1\right\|_{\rho,2}
 \le C V L^{-1/3},\qquad
 \langle J^*J\rangle_{c}\le C V . \tag{L2}
$$
In the second estimate only the zero functional is needed.

### First estimate

We give details about the precision and about the normalization in
the adjacent sector. Estimate (S2) is unchanged with the adjacent
functional. Indeed in §2.2 there use $K=I+Q/\sqrt m$ and normalize by
$\langle K^2\rangle=1+\langle I\rangle\in[1,2]$, so that the mean of
$Q$ in the trial density is at least $\sqrt m$. All the energy bounds
hold unchanged. Also (S2) holds for the variable operator
$|\theta|Q_1$ with $u$ replaced by $1/L$, in both functionals.
In (S3) the constant-mode magnetic eigenvalue is at least
$c|\theta|^2/L^2$, cancelling the extra source factor squared.
The zero-angle point is harmless. The remaining steps of (S2) apply
to the integrated trace with uniformly bounded coefficients.

For a real wave profile $f$ the difference $M_f-M_f^*$ is, up to $i$
and a charge rotation, $Q_{\eta f}$. Hence each nonexceptional Fourier
mode of $M$ has seminorm at most $C\sqrt{V L\log L}$ by (S2), using
cosine and sine. The exceptions are zero and $(\pi,\pi)$, for which the
same estimate holds with the extra multiplier $|\theta|$. On the layer
the function $1_H(e^{\pm i\eta_x\alpha_x}-1)$ splits as
$1_H(\cos\alpha_x-1)\pm i\eta_x1_H\sin\alpha_x$. The sum of the suprema
over $\theta$ of its absolute normalized Fourier coefficients is
$O(\log^2 L)$. Indeed for the unstaggered exponentials before subtraction
the geometric sums on intervals give bounds $C/(1+|m_j|)$ in each
coordinate of integer frequency $m_j$ represented about zero. The
stagger shifts the indices. At either exceptional frequency the
coefficient is also $O(|\theta|)$ directly. These estimates work
separately in each copy since the state is block diagonal. For
$1_H$ alone its coefficient at $(\pi,\pi)$ is zero, and its constant
coefficient is $|H|/V$. Finally $M-Q_1/2$ has the bound for a
nonexceptional mode by rotation to $Q_\eta$. Summing gives
$O(\sqrt{V L\log L}\log^2 L)$, which proves the first part of (L2).

### Second estimate

Rotate $J$ to $iQ_\eta$ up to sign. In (S3) with fixed seams and
profile $\eta_x$ on every layer, the magnetic inverse quadratic form
costs at most $C LV$. To see this, gauge the Laplacian back to uniform
phases. The horizontal profile in the inverse quadratic form becomes
$\eta_x e^{\pm i\alpha_x}$. Its normalized Fourier coefficients
when both angles have absolute value at most $\pi/2$ are bounded by
$C|\theta_1\theta_2|/L^2$, by the two geometric sums. The inverse
eigenvalue is bounded by $C L^2$ there away from zero frequency and
by $C L^2/|\theta|^2$ at zero. Thus their total contribution after
division by $LV$ is bounded, using zero inverse on an unused nullspace.
On the remaining frequencies use Parseval and the uniform inverse bound.
Consequently (S4) and (S2) apply with $u$ replaced by one. The second
inequality of (L2) follows.

## 2. Slow transitions of the ordered component

We claim, in the fixed gauge,
$$
 -\langle D^2\rangle_c\ge cV^2,\qquad
 \int\sum_{d_{ij}\ge1/L}P_i |D_{ij}|^2\,d\theta
       \le C V^2 L^{-1/3},\qquad D=D_1. \tag{L3}
$$
In this appendix $P_i$ are the spectral weights of the zero functional
with $W_c$ and $d_{ij}=|E_j-E_i|$, $E_i=-\log|\lambda_i|$.

For the first assertion use (S7) and (L2) for the full layer, then
charge rotation. For the second, put one monomer in each of two opposite
half layers $H,H'$ at the same time, with the time cut immediately
beside that layer. Then
$$
 \langle M_{1_H} M_{1_{H'}}\rangle_{c,1}
       \le \langle M_{1_H} M_{1_{H'}}\rangle_c .
$$
Indeed each side counts precisely these pairs of monomers in the
corresponding fixed cut ensemble divided by $Z_0$. Reflect in the
horizontal direction perpendicular to the dividing seam, using that seam
and the opposite cut. The seam occupation pattern tests the cut flux
there. There is one deleted vertex in each half, so both half sums run
over identical choices in reflected coordinates. The other horizontal
records must agree. In the time records a shift by one is bounded by the
unshifted pairing as before. This argument uses the cut definition even
when holes are present.

By (L2) and Cauchy-Schwarz, either two-monomer expectation is within
$O(V^2L^{-1/3})$ of $1/16$ times the corresponding fixed-gauge
expectation of $Q_1^2$. Charge rotation therefore gives
$$
 \langle D^* D\rangle_{c,1}\le\langle D^*D\rangle_c + C V^2L^{-1/3}.
$$

There is a multiplicity to account for when exchanging row and column
indices. Write $U=(Q_1+D)/2$ so that $[N_1,U]=-U$. Since
$D=U-U^*$, a transition from $P$ lands entirely at $|N_1|=1$.
In the reverse sum only transitions returning to $P$ occur. In each
of charges $+1,-1$ exactly one of $U,U^*$ returns, and their squared
norms in that sector differ in expectation by at most $C V$ because
$\|[U,U^*]\|\le V$. The density $W_c^L$ commutes with charge even
though $W_c$ reverses it. Hence
$$
 \int\sum_{ij} P_i e^{-L(E_j-E_i)} |D_{ij}|^2\,d\theta
   = \langle D^*D\rangle_{c,1}+O(V).
$$
Equivalently the sum on the left is the trace against $W_c^L/(2Z_0)$
of $D^*P D$. This explains the factor $1/2$ in $P'$.

For the signed first moment,
$$
 \int\sum_{ij}P_i(E_j-E_i)|D_{ij}|^2\,d\theta\le C V
$$
by the proof of (S6) applied to $iD$, with error
$O(V^2(\log L/L)^3)$. Combining and using
$e^{-s}-1+s\ge c\,1_{\{|s|\ge1\}}$ for real $s$ proves (L3).

## 3. A source tested in two directions

Label the axes $x,y,z$. Let $q=2\pi a/L$ for a fixed positive integer
$a$ and assume $0<q\le\pi/2$. Set
$$
 u=2\sin(q/2),\qquad h_j=1-\cos(qj),\qquad
 f_j=\frac{h_{j+1}-h_j}{u}=\sin(q(j+1/2)).
$$
Consider the polynomial
$G(t)=Z_c(t f)/Z_0$ with source $t f_{x}$ independent of $y,z$.

### 3.1. Transfer along $x$

Write $M=M_1$ on the $y,z$ layer and $J=M^*-M$.
Since $W_c M^*=M W_c$, the product of the $L$ layer factors
$e^{(t/u)(h_{j+1}-h_j)M} W_c$, in increasing order of $j$, can be
written with interior insertions
$$
 e^{(t/u) h_j M^*}e^{-(t/u) h_j M}
$$
between successive $W_c$'s, $j=1,\ldots,L-1$. There are no boundary
insertions since $h_0=h_L=0$. The first two derivatives of the insertion
with respect to its scalar exponent parameter are $J$ and
$J^2+[M,M^*]$ at zero. Thus
$$
 u^2 G''(0)=\sum_{j=1}^{L-1}h_j^2\langle[M,M^*]\rangle_c
   -\int\sum_{i,k} P_i |J_{ik}|^2
       B(\lambda_k/\lambda_i)\,d\theta ,
 \quad B(r)=\sum_{j,l=1}^{L-1}h_j h_l r^{|j-l|}. \tag{L4}
$$
This is direct multiplication in the spectral basis. Skew adjointness
supplies the minus sign.

For every real $r$, $B(r)\ge-C L$. For $r\ge0$ use $h_j\ge0$.
For $-1\le r\le0$ the matrix $(r^{|j-l|})$ is positive semidefinite,
for example by the Poisson kernel. At $r<-1$, symmetry $h_j=h_{L-j}$
gives
$$
 B(r)+B(1/r)=2r^{-L}\left(\sum_{j=1}^{L-1}h_j r^j\right)^2\ge0.
$$
Here $|B(1/r)|\le C L$ since partial sums of
$r^{-l} e^{i\omega l}$ over nonnegative $l$ are bounded by two for
$\omega=0,\pm q$, by the geometric formula. Apply this bound in each
row on either side of the diagonal. Now (L2), (L4) and the norm of
$[M,M^*]$ give
$$
 G''(0)\le C LV/u^2. \tag{L5}
$$

### 3.2. Transfer along $z$

In the remainder take time along $z$, with the same cuts and the
same source. Let $Q=Q_f$, $M_f=\sum f_x b_{x,y}$. We claim
$$
 \mathcal B_c(Q):=
 \int\sum_{ij}\frac{P_i |Q_{ij}|^2}{d_{ij}+L^{-1}}\,d\theta
      \le C V/u^2 . \tag{L6}
$$
Indeed, the second derivative in this direction is
$$
 G''(0)/L=\int\sum_{ij}P_i |(M_f)_{ij}|^2 F_L(r)\,d\theta,\qquad
 F_L(r)= r+2\sum_{t=1}^{L-1}(1-t/L)r^{t+1},\qquad
 r=\lambda_j/\lambda_i .
$$
This uses the fixed position of the projection. There are $L-t$
ordered positions of a pair of layers with positive difference $t$
and the two derivatives can be assigned in either order. The extra
$r$ comes from $M_f W_c=W_c M_f^*$. We have
$$
 F_L(r)+C(1-r^2)\ \ge\
 c\frac{(1+r)^2}{|\log|r||+L^{-1}}\quad(r\ne0) . \tag{L7}
$$
Take $C=1/2$ and a sufficiently small numerical $c$ for all large $L$.
For $0<r\le1/2$ the contact term suffices. For $1/2\le r\le1$ sum the
first $\asymp 1/(|\log r|+L^{-1})$ terms. For $r\ge1$ the first
half and last quarter of the sum give at least a constant times
$L(1+r)^2$, absorbing any fixed contact subtraction for large $L$.
For negative $r$ the exact formula is
$$
 F_L(r)=\frac{r(1+r)}{1-r}
       -\frac{2r^2(1-r^L)}{L(1-r)^2}.
$$
For $r=-s<0$, the left side in (L7) therefore equals
$$
 \frac{1-s^2}{(1+s)^2}
 \left(\frac{1+s^2}{2}-\frac2L\sum_{j=1}^{L/2}s^{2j}\right).
$$
For $s\le1$ the parenthesis is at least
$(1-s^2)/2+c s^2\min(1,L(1-s))$ by using the last half of the sum
of $s^2-s^{2j}$. For $s\ge1$ it is negative with magnitude at least
$c L s^2 (s^2-1)$ by Bernoulli's inequality on the last half.
These bounds give (L7) directly. Since the integrated contact sum is
$\langle [M_f,M_f^*]\rangle_c=O(V)$, and
$Q_{ij}=(1+r)(M_f)_{ij}$, (L5) and (L7) prove (L6).

## 4. The neutral product and completion of the proof

In this section constants with subscript $a$ may depend on the fixed
integer wave. Put $X=Q/\sqrt{VL}$. We first establish
$$
 m_1=\langle X^2\rangle_c=O(\log L),\qquad
 m_2=\langle X^4\rangle_c=O(\log^2 L). \tag{L8}
$$
In (S3) the repeated horizontal profile $f$ in the fixed gauge has
inverse magnetic cost $O(L V L^2)$. Indeed after gauging to distributed
phases its constant Fourier coefficient is $O(|\theta|)$ since $f$
averages to zero. The inverse eigenvalues are $O(L^2)$ at the other
frequencies. Thus (S2) applies with $1/L$ in place of $u$ and gives
the bound for $m_1$. Also (S4) gives
$$
 \log\left(\int\operatorname{Tr}\exp(\log W_c^L+t X)\,d\theta/(2Z)\right)
 \ \le C t^2
$$
where the normalization $1/(2Z)$ is understood **inside** the logarithm,
for $|t|\le L\sqrt{VL}/2$.

Assume $m_2\ge 1+m_1$, let $\alpha=\sqrt{m_2/(1+m_1)}$ and set
$K=1+\alpha X+X^2$. Charge parity gives
$p=\langle K^2\rangle_c=1+(2+\alpha^2)m_1+m_2\asymp m_2$,
$\langle K X K\rangle_c=2\alpha(m_1+m_2)$. As in (S6),
$$
 \int\sum_{ij}P_i(E_j-E_i)|K_{ij}|^2\,d\theta
 \le \tfrac14\langle[W_c^2 K W_c^{-2},K]\rangle_c
       +C p(\log L/L)^3+L^{-10}.
$$
To bound the commutator let $Y=W_c^2 X W_c^{-2}$. Locality gives
$\|[X,Y]\|+\|[Y,Y^*]\|\le C/L$. Also
$\langle Y^*Y\rangle_c\le C m_1+L^{-10}$ by (S5) with exponent four
instead of two (same proof), since the column of $Y$ picks up
$e^{2(E_i-E_j)}$ when the row is $j$ and the column is $i$.
The bound for $Y Y^*$ follows by the commutator. Mixed cubic terms
vanish by charge parity. In $[X^2,Y^2]$, put $[X,Y]$ between $X$ and
$Y$ in each of the four Leibniz terms. The reordering uses nested
commutators of norm $O(V/(VL)^{3/2})$ by counting overlapping supports,
multiplied by at most $C\sqrt L$ for the remaining factor. Cauchy-Schwarz
then gives
$$
 |\langle[W_c^2 K W_c^{-2},K]\rangle_c|
 \le C(\alpha^2+1+m_1)/L.
$$
The entropy argument following (S6) for the normalized trial
$K\rho_\theta K/p$ consequently costs at most $C\log L$ since
$\alpha^2+1+m_1\le 2m_2$ and $\|K\|$ is polynomial. It yields
$c t\alpha\le C\log L+C t^2$. Take $t$ a sufficiently small fixed
multiple of $\alpha\le L$ to get (L8).

Let $A=(D Q+Q D)/2$ and $A_0$ its neutral part. We now show
$$
 \mathcal B_c(A_0)\le C V^3/u^2 \tag{L9}
$$
for all sufficiently large $L$ depending on $a$, with a numerical $C$.
The matrix entries of $A_0$ within $P$ are those of $A$.
By (5) within $P$ and locality, the part with $d_{ij}>M/L$,
for fixed $M>2$, contributes at most $C V^3 L^2/M^2$ since on this
range $(d+1/L)^{-1}\le C (L/M)^2(1-e^{-Ld})\sinh(2d)$.
In the remaining part use $A=Q D+O(V)$ in norm, costing at most
$C L V^2$ for the squared error.

Partition the energies into intervals $[l/L,(l+1)/L)$ as in §4 of
[proof.md](proof.md). Restrict the row and column of $Q D$ to $P$,
in intervals $l,j$ with $|l-j|\le M+1$. The intermediate index can
be in any charge. If its interval $r$ satisfies $|r-j|\le1$,
use $\|D\|\le V$ on the right. The weight
$e^{-l} L/(2Z_0(1+|l-j|))$ is within a numerical factor of the one with
$j$ replaced by $r$. Summing as in the
near part of (10) gives $C V^2\mathcal B_c(Q)$ since the weighted
row is retained on $Q$. This has the required bound by (L6).
For the rest fix $j-l$, and write $I_l,I_j$ for the interval
projections restricted to $P$. Let $B_j$ project onto all intermediate
intervals at distance at least two from $j$, without charge restriction.
Then
$$
 \|I_l Q B_j D I_j\|_{\rm HS}^2
 \le \big(\operatorname{Tr}I_l Q^4 I_l\big)^{1/2}
      \big(V^2\|B_j D I_j\|_{\rm HS}^2\big)^{1/2}.
$$
Indeed apply Hilbert-Schmidt Cauchy-Schwarz to the two positive
products on the intermediate subspace, and bound the squared Hilbert-Schmidt
norms by compressing $Q^2$ or using $\|D\|\le V$ respectively.
Weighting by $L e^{-l}/(2Z_0)$, summing and integrating, the two outside
weights are comparable with constants depending on $M$. By (L8), (L3)
and Cauchy-Schwarz, the result is at most
$$
 C_M L\big((VL)^2\log^2 L\big)^{1/2}
       \big(V^4 L^{-1/3}\big)^{1/2}
 =o_M(V^3 L^2).
$$
Only finitely many offsets occur at fixed $M$. Taking $L\to\infty$
then $M\to\infty$ at fixed $a$, as in (10), proves (L9).

Finally, in (11) use $N=N_f$ and $Q=Q_f$. Although the seams break
translation invariance of monomer tests, (L2) and its proof give
$$
 \|(D_{f^2}-D/2)\|_{c,2}=o(V)
$$
by charge rotation. Indeed $f^2-1/2$ has only the two frequencies
$\pm 2q$ before the gauge change. After it, the same Fourier bounds
apply with shifted indices and both exceptional coefficients are
$O(|\theta|)$ since they vanish at zero twist for large $L$.
Thus (L3), (L8) give $\langle[N,A_0]\rangle_c\ge cV^2$.
The filter and (13) apply exactly as in §4 of [sector.md](sector.md),
using (L9) in place of its final product estimate. The real profile
$\sin(q(x+1/2))$ contributes half the normal spectral variance by
translation invariance of the **perfect matching** law and orthogonality
of the two transverse waves. This gives
$$
 S_{zz}^0(q,0,\omega)\ge c\,\frac{u^2}{u^2+4\sin^2(\omega/2)} .
$$
Reflection covers negative $q$. By permutation of coordinates this
is all that §6 of [proof.md](proof.md) requires for the two-component
blocks. The entries at zero normal frequency are already bounded below
by §4 of [sector.md](sector.md). This proves (L1).
