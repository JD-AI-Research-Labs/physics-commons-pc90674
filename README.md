# Lower fluctuation bounds for the cubic dimer field

Partial result for [PC-90674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90674),
[proposal #5285](https://github.com/OpenRSI-Foundation/physics-commons/issues/5285).

For the uniform perfect matching of an even cubic torus of side $L$,
use the staggered field $B_i(x)=(-1)^{x_1+x_2+x_3}(n_i(x)-1/6)$
and the normalization $X_L(f)=L^{-3/2}\sum_{x,i} B_i(x) f_i(x/L)$.
Write $\Pi$ for the orthogonal projection onto divergence-free fields
on the unit torus and $\Pi_0$ for the version with zero mean.

* **Zero flux, milestone 1.** With all three fluxes conditioned to be
  zero, $\liminf_L\operatorname{Var}X_L(f)\ge c\|\Pi_0 f\|_2^2$
  for every smooth real vector field. This proves the **full lower
  side** of milestone 1. For a divergence-free field of zero mean and
  unit norm, the variance is at least $c/2$ for all sufficiently large
  even sizes, with the size threshold allowed to depend on the field.
* **Unconditioned model.** For every smooth real vector field,
  $\liminf_L\operatorname{Var}X_L(f)\ge c\|\Pi f\|_2^2$.
  This gives the full lower fluctuation estimate in the unconditioned
  variant, including the constant modes. In addition, the law of each
  flux has probability bounded below outside every interval of length
  $b\sqrt L$ for a sufficiently small fixed $b>0$.
* **Pointwise question.** A separate counterexample disproves the
  infinite-volume assertion as phrased for every translation-invariant
  Gibbs law with zero mean current. This uses mixtures whose components
  for parity-preserving translations have nonzero currents.

Constants are independent of the test. The mode estimates concern each
fixed integer frequency for all sufficiently large $L$, which may
depend on the frequency. Order-one upper bounds, covariance limits, Gaussian convergence,
uniqueness and a determination of the stiffness remain open here.

## Proof and context

1. [proof.md](proof.md) treats the unconditioned model. Monomer order
   forces dimer fluctuations through a transfer commutator. Entropy
   localization bounds a fourth moment needed to control arbitrarily
   slow spectral transitions.
2. [sector.md](sector.md) builds on those arguments. In the zero sector,
   two twists and a charge projection implement the constraints.
   The proof establishes monomer order in the projected state by
   an infinite-volume spectral argument and a separate bound passing
   from local to macroscopic order. The logarithm enters through the
   entropy cost of the sector.
3. [lower.md](lower.md) removes the logarithm by imposing the fluxes
   at fixed cuts with monomers present and testing a common source
   polynomial in two different transfer directions.
4. [pointwise.md](pointwise.md) addresses only the quantifier in the
   pointwise statement.

The field and conjecture are from
[Huse, Krauth, Moessner and Sondhi](https://arxiv.org/abs/cond-mat/0305318).
See also [Chandgotia, Sheffield and Wolfram, §9 and Definition 2.2.2](https://arxiv.org/html/2304.08468v3)
and [Cao and Sheffield, Problem 12.2](https://arxiv.org/pdf/2406.19321).
We use [Taggi, Theorem 2.1 and §5.2](https://arxiv.org/pdf/1909.06558),
specifically the corrected PDF dated **25 November 2026** with the
three-dimensional transfer argument. The layer representation and
signed infrared comparison there are important inputs. We adapt the
comparison in §3 of [sector.md](sector.md).
[Quitmann and Taggi](https://arxiv.org/pdf/2206.08284) prove long
loops in the double-dimer model. We do not infer a signed current
bound from loop length.
[Qian, #5613](https://github.com/OpenRSI-Foundation/physics-commons/issues/5613)
addresses the upper side. We use its
[sector gluing and transverse monotonicity](https://github.com/QingyunQian/OpenProblemHunter/blob/3e638022f6c41f37f3d2222e53e033a8519a34cb/problems/PC-090674-result/proof.md)
and extend the latter to matrix blocks.

## Reproduction

Run in this directory with Python 3.9 or later and the standard library.

```sh
python3 -IB check.py
```

Expected output is in [results.txt](results.txt). The finite checks
verify the return-sum estimate in (S11), signed chains and twists on a
small auxiliary torus, and exact scalar transfer identities. The toy
torus has labelled parallel edges. It tests conventions, while the
asymptotic claims rest on the analytic proofs. This is an expert-review
problem with no official checking program.

## Contributions

Jacob Damböck is the project lead. He set the
research and publication goals and authorized the autonomous work.
OpenAI Codex (GPT-6) carried out literature checks, mathematical
derivations, writing, programming and repeat audits. No separate human
mathematical verification is claimed. See [log.md](log.md).
