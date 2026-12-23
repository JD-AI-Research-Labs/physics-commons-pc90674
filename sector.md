# Lower bounds in the zero-flux sector

Use the notation of [proof.md](proof.md) and add a superscript $0$ for
the uniform law conditioned on all three fluxes vanishing. We prove that
for every fixed integer $h\ne0$, for $k=2\pi h/L$ and all sufficiently
large even $L$ (possibly depending on $h$),

$$
 S^0(k)\succeq \frac{c}{\log L}
       \left(I-\frac{p(k)p(k)^T}{|p(k)|^2}\right). \tag{S1}
$$

The constant $c>0$ is numerical. Also $S_{ii}^0(k)\ge c$ whenever
$k_i=0$. Consequently

$$
 \liminf_L \log L\ \operatorname{Var}_{\mu_L^0}X_L(f)
       \ge c\|\Pi_0 f\|_2^2.
$$

For fields with each component independent of its own coordinate the
logarithm can be dropped. [lower.md](lower.md) builds on this estimate and removes the logarithm
for **all** fields.
The proof supplies a separate order result for monomer insertions in a
sector. We do not assume that conditioning leaves correlations unchanged.

## 1. Twisted transfer

Write $Z_0$ for the perfect matching count in the sector. We first need
only $Z/Z_0\le L^{C}$. To impose each new zero-flux condition choose
a transfer direction **different** from that of the new flux. Cut into
two halves perpendicular to this transfer direction. As in
[Qian, #5613](https://github.com/OpenRSI-Foundation/physics-commons/issues/5613),
condition on both seam patterns, imposing a previously fixed normal
flux on the seam if necessary. Also condition on the common records of
any previously fixed transverse fluxes. These records count the signed
half contribution on the corresponding section. Reflection interchanges
halves and reverses the sign of transverse fields. Thus previously fixed
zero totals require equality of the records in reflected coordinates,
and the two halves in those coordinates are then independent and
identically distributed. Imposing the new constraint asks for another
record to agree. There are $O(L^2)$ possible values. Cauchy-Schwarz
gives the claimed bound on repeating this for all three constraints.

For the time direction of [proof.md](proof.md), take angular parameters
$\theta\in[-\pi,\pi]^2$ with normalized uniform measure $d\theta$.
Use for each positive horizontal edge $x,x+e_j$ the coefficient
$a_{x,x+e_j}=\exp(i\eta_x\theta_j/L)$, independent of edge ordering.
Replace the transfer by
$$
 T_\theta=\exp\left(\sum_{\{x,y\}}a_{xy} b_x b_y\right)F,\qquad
 W=\begin{pmatrix}0&T_\theta\\ T_\theta^*&0\end{pmatrix}.
$$
Ordinary seam operators act identically on the two copies.
The alternating horizontal coefficients implement the horizontal
twists, up to complex conjugation depending on the starting copy.
In particular $W$ is Hermitian invertible and $b_x W=W b_x^*$.
Let $P$ project onto the kernel of $N_1$. It commutes with $W$ since
$W$ reverses $N_1$. Define

$$
 \rho_\theta=\frac{P W^L}{2Z_0},\qquad
 \langle R\rangle_0=\int\operatorname{Tr}\rho_\theta R\,d\theta .
$$

Indeed $P$ imposes zero time flux. The signed sum of occupied horizontal
edges in each direction divided by $L$ is its flux, since the subtracted
background has zero sum. Integration imposes both remaining zeros, so
$\langle I\rangle_0=1$, and insertions of diagonal seam operators give
exactly their classical moments. Also
$\int\operatorname{Tr}W^L\,d\theta\le 2Z$ by taking absolute values
in the matching expansion. Translation along the seam preserves this
state on ordinary operators, as a parity change just reverses $\theta$.

For neutral operators (commuting with $N_1$) the spectral reasoning in
[proof.md](proof.md) applies within $P$. Conjugation by each fixed power
of $W$ takes a local ordinary operator to an operator local on the seam
with possibly different diagonal copy blocks. Formula (4) still works
against ordinary operators. We must also estimate **charged** operators,
for which intermediate states can leave $P$.

## 2. A high-mode estimate for the projected state

With $q$ any nonzero horizontal grid wave in $[-\pi,\pi]^2$, $f$ its
cosine or sine, and $Q=Q_f$, we prove
$$
 m=\langle Q^2\rangle_0
 \ \le\ C V\left(\frac1u+\frac{\log L}{Lu^2}\right),
 \qquad u^2=\sum_{j=1}^2 2(1-\cos q_j). \tag{S2}
$$

### 2.1. Gaussian domination with phases

On the full cubic torus put arbitrary unit phases $a_{xy}=a_{yx}$
on edges. Let $Z_a(g)$ count partial matchings with these weights
and complex monomer weights $g_x$. For any complex $v$ set
$g_x=\sum_{y\sim x}(a_{xy}\bar v_y-v_x)$. Then
$$
 |Z_a(g)|\le Z\exp\left(\sum_{\{x,y\}}
                    |v_x-a_{xy}\bar v_y|^2\right). \tag{S3}
$$

For an edge introduce standard circular complex Gaussians $X_{xy}$ at
its two ends, linked by $X_{yx}=a_{xy}\bar X_{xy}$ and satisfying
$\mathbb E|X_{xy}|^2=1$. Different edges are independent. If
$W_x'=\sum_{y\sim x}X_{xy}$, pairing gives
$Z_a(g)=\mathbb E\prod_x(W_x'+g_x)$. As in (7) of the main proof,
completing the square gives the left side before taking modulus,
multiplied by the inverse exponential on the right, as the expectation
of the product of
$$
 (W_x'-12 v_x)\exp\big(2\operatorname{Re}(\bar v_x W_x')-12|v_x|^2\big).
$$
Indeed the mean shift at the $x$-end of the edge is $v_x+a_{xy}\bar v_y$.
Apply Cauchy-Schwarz across opposite seams, keeping either half and
reflecting its **complex conjugate** into the other, with new seam
phases one. The two norms are exactly the corresponding expectations,
since conjugate reflection conjugates both the vertex values and the
internal edge phases, while seam variables on the two ends are
conjugates. Apply this bound to a maximizer over the finite set of
original values, their conjugates and the phase one. Either folded
assignment remains maximizing.

For precision, one can first disseminate an edge pattern along each
direction to make all phases one. In a chosen direction begin with any
single layer, reflecting it to give two consecutive layers with all
edges between them of phase one. Extend such a run by doubling as in
(7), until all edges in this direction have phase one. Prior directions
stay fixed. Then do the same for vertex values, disseminating one
layer pattern with conjugation at each step. Even $L$ ensures the two
ends close with the right alternating pattern. The final field alternates
between one number and its conjugate on the bipartition, so $g=0$ and
the penalty vanishes. This proves (S3).

For the alternating phases of the transfer (time edges have phase one)
take $g=h f$ repeated in each layer with $h$ real. On the even sublattice
put $v_x=w_x$, on the odd $v_x=\overline{w_x}$. Conjugate the equations
for $g$ on the odd sublattice. The operator on $w$ is the usual lattice
Laplacian with forward shifts multiplied by $e^{i\theta_j/L}$ and
backward shifts by the conjugate, up to overall choice of sign of
$\theta$. Its negative quadratic form is the penalty in (S3). At
$q,-q$ the positive eigenvalues of its negative are at least $c u^2$,
since every nonzero grid component has circle distance from zero
at least $2\pi/L$. Thus the penalty is at most $C LV h^2/u^2$.
The transfer with sources is $e^{h M_f}W$, Hermitian by
$b_x W=W b_x^*$. Applying the argument for (8) now gives
$$
 \log\int\frac{\operatorname{Tr}
       \exp(\log W^L+tQ)}{2Z}\,d\theta
       \le C Vt^2/(L u^2),\qquad |t|\le L/2. \tag{S4}
$$
This estimate uses the unprojected partition function as reference.

### 2.2. Energy with a projection

Take a common eigenbasis of $P,W$, writing its eigenvalues as
$\delta_i\in\{0,1\}, \lambda_i\ne0$, and put $E_i=-\log|\lambda_i|$,
$P_i=\delta_i|\lambda_i|^L/(2Z_0)$. For any ordinary operator $R$
of norm at most a fixed power of $L$, and $b>0$ sufficiently large,
$$
 \int\sum_{E_i-E_j>b\log L/L}P_i e^{2(E_i-E_j)}
                   |R_{ij}|^2\,d\theta \le L^{-10}. \tag{S5}
$$
In fact replace $P_i e^{2(E_i-E_j)}$ there by at most
$L^{-b/2}|\lambda_j|^L/(2Z_0)$ and use the polynomial partition ratio.
This controls the possible negative gaps without assuming detailed
balance between different charge sectors.

Assume $m\ge1$ and put $K=I+Q/\sqrt m$. Then
$\langle K^2\rangle_0=2$, since rotation by $\pi$ negates $Q$ and
preserves the state. With $x=E_j-E_i$, use
$x\le\sinh(2x)/2$ for positive gaps, an additive error
$O((\log L/L)^3)$ for $-b\log L/L\le x<0$ and (S5) on the remaining
tail. Thus
$$
 \int\sum_{ij}P_i(E_j-E_i)|K_{ij}|^2\,d\theta
 \le \tfrac14\langle[W^2 K W^{-2},K]\rangle_0
       +C(\log L/L)^3
 \le C V/m + C(\log L/L)^3. \tag{S6}
$$
The commutator identity uses row $i$ alone, with factors
$e^{2x}-e^{-2x}$. The final bound is by locality.

Use the trial density $\gamma_\theta=K\rho_\theta K/2$ against
$\tau_\theta=W^L/(2Z)$ in the entropy variational inequality for (S4),
with the trace integrated over $\theta$. It is normalized in that
integrated trace, and
$$
 \int \operatorname{Tr}\gamma_\theta(\log\gamma_\theta-
        \log\tau_\theta)\,d\theta
 \le C\log L + C L V/m.
$$
Indeed use the nonzero spectrum of
$\sqrt{\rho_\theta}K^2\sqrt{\rho_\theta}/2\le
\|K\|^2(Z/Z_0)\tau_\theta/2$
as in (9), then (S6). The variational inequality applies also for
unnormalized reference matrices by dividing their exponentiated
perturbation by its total integrated trace. Now
$\int\operatorname{Tr}\gamma_\theta Q\,d\theta=\sqrt m$ by charge parity.
It follows for $0<t\le L/2$ that
$$
 t\sqrt m\le C\log L+C L V/m+C Vt^2/(L u^2).
$$
Use $t=c L u^2\sqrt m/V$ with a sufficiently small numerical $c$,
recalling $\sqrt m\le V$. This yields (S2), also trivial for $m<1$.

## 3. Long-range order from local insertions

We show
$$
 \langle Q_1^2\rangle_0\ge c_0 V^2. \tag{S7}
$$
Here $Q_1$ denotes the constant profile, not a component label.
One cannot directly use unconditioned monomer order in this step.
We adapt the signed layer argument of
[Taggi, corrected PDF of 25 November 2026, §5.2](https://arxiv.org/pdf/1909.06558)
to the local limit and use (S2) to pass back to the full scale.

### 3.1. A local monomer ratio

For a fixed odd-parity displacement $z$ in $\mathbb Z^3$ delete $0,z$.
Complete the missing divergence by a formal edge chain between them,
using alternating signed multiplicities $+1,-1,\ldots,+1$ along a fixed
nearest-neighbor path of bounded length. Thus the sum of multiplicities
at each vertex of the completed configuration is one, irrespective of
positivity. Count the resulting punctured matchings with zero completed
flux and divide by $Z_0$, writing $\Xi_L^0(z)$. This is independent of
the fixed local path for large $L$, since differences are divergence-free
and miss a distant section in each direction. At even parity put
$\Xi_L^0(z)=0$. This definition is symmetric under coordinate reflections
and permutations. In particular $\Xi_L^0(e_i)=1/6$ by completion by
the single edge and symmetry of the sector.

For $z=(x,t)$, $t\ge0$ fixed, choose the chain inside the layers $0$
through $t$. Put
$$
 F_L(x,t)=\langle b_0 W^t b_x W^{-t}\rangle_0.
$$
This represents precisely the two insertions except for the horizontal
phase of the chain. Indeed in the trace the projected seam is outside
the insertion interval, so it tests the completed time flux. The
original horizontal phase times the phase of the chain tests the
two remaining completed fluxes on integration. The chain multiplier
differs from one by $O_z(1/L)$, with the correct starting sign for each
copy. The trace integrand before insertion of this multiplier is bounded
in integrated absolute value by $C_t$, since conjugation by fixed
$W^t$ is local and $\langle I\rangle_0=1$. The argument applies to
each starting copy. For even parity there is no such matching and the
coincident insertion is zero by $b_0^2=0$. Hence
$$
 F_L(x,t)-\Xi_L^0(x,t)\longrightarrow0. \tag{S8}
$$

### 3.2. Spectral representation

For real $f$ let $M_f=\sum f_x b_x$ as before. In the eigenbasis,
$M_f W=W M_f^*$ gives $\overline{(M_f)_{ji}}=r (M_f)_{ij}$ for
$r=\lambda_j/\lambda_i$. Thus the horizontal Fourier sum of $F_L(x,t)$
at $q$ is a moment of $r^{t+1}$ with a positive measure $\nu_{L,q}$,
obtained by giving $r$ the weights
$$
 V^{-1}\int P_i\big(|(M_{\cos})_{ij}|^2+
                        |(M_{\sin})_{ij}|^2\big)\,d\theta
$$
in the sense of pushforward, where the profiles have frequency $q$.
This follows from layer translation invariance and inversion, or by
taking the cosine transform. The contact identity is exact,
$$
 \int(1-r^2)\,d\nu_{L,q}=2/3.
$$
Indeed this is the normalized sum of the two expected commutators
$[M_f,M_f^*]$, using the occupation probability $1/6$. Also
$$
 \int(1+r)^2\,d\nu_{L,q}
   =V^{-1}\big(\langle Q_{\cos}^2\rangle_0+
                        \langle Q_{\sin}^2\rangle_0\big). \tag{S9}
$$

Take the measure $\nu_L=V^{-1}\sum_q\delta_q\otimes\nu_{L,q}$.
Its mass is $5/6$ by Fourier orthogonality and $\langle b_x b_x^*\rangle_0$.
Along any subsequence pass to a further weak limit $\nu$ supported on
$|r|\le1$. All fixed moments pass to the limit because, for every
$\epsilon>0$, on $|r|>1+\epsilon$ the argument of (S5) gives exponential
decay even after multiplying by any fixed power of $|r|$. Do this in
all three time directions. By (S8) the common pointwise limit $\Xi(z)$
has in each orientation the representation
$$
 \Xi(x,t)=\int e^{iq\cdot x}r^{|t|+1}\,d\nu(q,r),\qquad
 \int(1-r^2)\,d\nu(q,r)=\tfrac23\,dq. \tag{S10}
$$
The last equality denotes the horizontal marginal, with normalized
Haar measure $dq$. For negative $t$ we used reflection of completed
matchings.

### 3.3. A positive atom

Formula (S10) makes $\Xi$ the Fourier coefficients of a finite **signed**
measure on the three-torus. Use the Poisson kernel for
$r^{|t|}$, with point masses at frequency $0$ or $\pi$ for $r=1,-1$
respectively, and multiply by $r$. By uniqueness of Fourier coefficients
it is the same measure in all three orientations. For $|r|<1$ the
contribution has a density
$$
 H(q,\omega)=\int\frac{r}{1-2r\cos\omega+r^2}\,d\kappa_q(r),
 \qquad d\kappa_q(r)\,dq=(1-r^2)d\nu(q,r),\quad
 \kappa_q([-1,1])=K=2/3.
$$
This follows by disintegrating the contact measure in (S10).
The endpoint contributions are singular and have opposite signs.
Thus the positive singular part must be on frequency zero in **each**
coordinate and the negative one on frequency $\pi$ in each coordinate.
Since $\Xi$ vanishes at even parity, shifting all three frequencies
by $\pi$ negates the measure. Write the two atoms as $A,-A$.

For almost every $k$, with $\epsilon(k)=2\sum_i(1-\cos k_i)$, we have
$$
 H(k)\le K/\epsilon(k). \tag{S11}
$$
In a fixed coordinate, put $s=2(1-\cos\omega)$. To increase $s$ by
$\delta$, the integrand $y$ becomes $y/(1+\delta y)$. For
$0<s<s+\delta<4$ the denominator is positive and this map is concave
on the relevant interval. Jensen therefore shows that a positive
final $H$ requires a positive initial one, and that $1/H$ increases by
at least $\delta/K$. This holds for almost every pair of old and new
angles and almost every choice of the other coordinates. Apply it in
each coordinate from a smaller absolute wave to $k$. By Fubini this
is valid along the three steps for almost every pair of endpoint
vectors so ordered. When $H(k)>0$, send the smaller vector to zero
and discard its positive reciprocal. This proves (S11).

Write $D(k)=\sum_i\cos k_i/3$ in this paragraph and use normalized
Haar measure. By the nearest-neighbor value and the sign change,
$$
 \frac16=2A+\int D H
 \le 2A+\frac K6\int\frac{|D|}{1-|D|}
 \le 2A+\frac K6\big(R+\sqrt{R(1+R)}\big),
 \qquad R=\int\frac{D^2}{1-D^2}.
$$
For the last inequality split $|D|/(1-|D|)$ into
$(|D|+D^2)/(1-D^2)$ and apply Cauchy-Schwarz.
Here $R<0.55$, so $A$ is bounded below by a numerical positive constant.
An elementary verification of the bound is to sum the first 100 terms
in $R=\sum_{n\ge1}\int D^{2n}$. The exact sum is below $0.47$ using
$$
 \int D^{2n}=\frac{\binom{2n}{n}}{36^n}
             \sum_{j=0}^n\binom nj^2\binom{2j}{j},
$$
by counting closed walks, also checked in [check.py](check.py).
Restrict to $D\ge0$ and double. If any $|k_i|\ge\pi/2$ then $D\le2/3$.
Otherwise $1-\cos k_i\ge4 k_i^2/\pi^2$ by monotonicity of
$\sin x/x$ on $[0,\pi/4]$. Integrating the Gaussian majorant for
$e^{-2n(1-D)}$ on $\mathbb R^3$ shows
$\int D^{2n}\le2(2/3)^{2n}+2(\sqrt{3\pi/8}/2)^3 n^{-3/2}$.
The coefficient of $n^{-3/2}$ is below $1/3$, giving a tail below
$0.08$.

The atom $A$ is exactly $\nu(\{(0,1)\})$ for each time direction.
It contributes $4A$ to the marginal at $q=0$ of $(1+r)^2d\nu$.
For its finite-size counterpart, (S2) and (S9) bound the entire
contribution of $0<|q|<\delta$ by
$$
 C\left(\delta+\frac{(\log L)^2}{L}\right)
$$
using the two-dimensional grid and summing in radial shells.
Taking the limit inferior on an open ball and then $\delta\downarrow0$
gives a lower bound $4A$ on the limit inferior of the $q=0$ mass alone.
That mass is $\langle Q_1^2\rangle_0/V^2$. The subsequence was arbitrary,
proving (S7).

## 4. The dimer variance

Keep $f=\cos(q\cdot x)$ with $q=2\pi a/L$ for fixed nonzero integer $a$.
Take $N=N_f$ and $A=(D Q_f+Q_f D)/2$ as in §5 of the main proof,
where $D=D_1$ is again the staggered operator there. Charge rotations
leave the projected state invariant. Thus (S2), (S7) and translation
invariance give
$$
 \langle[N,A]\rangle_0
   =-\langle Q_f^2\rangle_0+\tfrac12\langle Q_1^2\rangle_0
   \ge c V^2.
$$
Replace $A$ by its neutral part $A_0$, the average over charge rotations.
This leaves the expectation unchanged because $N$ is neutral.
The filter $\widetilde N=N-W^{-1}NW$ is also neutral. Its error from
$2N$ is again a scalar plus a sum of two-site terms of norm $O(u)$
per edge, since only unit phases have been added to the transfer.
Thus $|\langle[\widetilde N,A_0]\rangle_0|\ge c V^2$.

Now (13) applies on the projected space with $T$ replaced by $W$ and
with the trace integrated over $\theta$. In detail, order the real
eigenvalues there by absolute value. The matrix entries may be complex,
but the absolute values used in (13) are symmetric in the two indices.
The spectral weights on this space are proportional to $|\lambda_i|^L$,
so the same pairing and Cauchy-Schwarz, including integration, apply.
The estimate of $\mathcal E(A_0)$ by $C V^3$ follows from the same
local double commutator as before. In place of (10) it suffices to use
$$
 \mathcal B(A_0)\le L\langle A_0 A_0^*\rangle_0
 \le L\langle A A^*\rangle_0
 \le C L V^2\big(1+\langle Q_f^2\rangle_0\big)
 \le C V^3\left(\frac L u+\frac{\log L}{u^2}\right).
$$
Here charge averaging is contractive, and we wrote $A$ as $Q_f D$
plus a commutator of norm $O(V)$ to put $Q_f$ on the left.
At time frequency $\omega=k_i$ let $v=2|\sin(\omega/2)|$.
As in §5 the resulting normal dimer variance obeys
$$
 S_{ii}^0(k)\ge
 \frac{c}{1+v^2(L/u+(\log L)/u^2)}
 \ge \frac{c'}{\log L}\,\frac{u^2}{u^2+v^2}.
$$
The second step holds for sufficiently large $L$ depending on $a$
since $L u\le 2\pi|a|$. The first step has no logarithmic loss when
$v=0$.

Finally §6 of the main proof applies verbatim with the sector gluing
from §1 here. This proves (S1). For components independent of their own
coordinate each wave has support only on components with $k_i=0$.
Reflection makes their cross terms vanish, so the first inequality above
gives the claimed log-free bound there. The same finite-mode exhaustion
works for both statements because the constant mode vanishes identically
in this sector.
