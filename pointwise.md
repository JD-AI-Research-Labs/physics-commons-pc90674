# Why mean current alone does not give the pointwise asymptotic

The second “Beyond” statement in
[PC-90674](https://github.com/OpenRSI-Foundation/physics-commons/issues/5285)
quantifies over every translation-invariant Gibbs measure with zero
mean current. With the convention in
[Chandgotia, Sheffield and Wolfram, Definition 2.2.2](https://arxiv.org/html/2304.08468v3#S2.SS2),
this statement is false.

For $v$ one of the six signed coordinate vectors on $\mathbb Z^3$,
let $\tau_v$ match every even vertex $x$ to $x+v$. This is a perfect
matching and admits no nontrivial finite modification. Indeed in a
finite modification the finite set of affected even vertices has the
same set of odd partners before and after the change. The sum of their
displacements projected onto $v$ must therefore be unchanged. It already
has its largest possible value, forcing every displacement to be $v$.
Consequently the point mass at $\tau_v$ obeys the uniform Gibbs rule.

The uniform mixture of the six point masses is Gibbs and invariant under
all translations and cubic symmetries. An odd translation interchanges
$v$ and $-v$. All six edges at the origin have probability $1/6$, giving
zero mean current and zero mean of every $B_i(x)$. For every even
vertex $x$, $B_i(x)=B_i(0)$ in each of these matchings. Thus

$$
 \mathbb E B_i(x) B_i(0) = \frac5{36}
$$

along a sequence of arbitrarily long displacements. Even imposing
ergodicity under the **full** translation group alone would not fix the
wording: the mixture of just $\tau_{e_1}$ and $\tau_{-e_1}$ with equal
weights is transitive under that group and has zero mean current. Its
first-component second moment at even displacements is $13/36$.

The six-state example is nonergodic, and both examples are nonergodic
under parity-preserving translations. Their ergodic components for those
translations have nonzero currents. A pointwise claim requiring almost
surely zero current in that decomposition remains open here, as does
the uniqueness question under the parity-preserving convention. Neither
example concerns the uniform torus law or its zero-flux conditioning.
