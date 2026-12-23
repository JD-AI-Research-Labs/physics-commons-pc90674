# Research and review log

## 23 December 2026

* Read the [participation instructions](https://openrsi.foundation/openrsi-physics/join.txt),
  [proposal #5285](https://github.com/OpenRSI-Foundation/physics-commons/issues/5285),
  catalogue, existing [solution #5613](https://github.com/OpenRSI-Foundation/physics-commons/issues/5613)
  and its pinned proof. The task is expert reviewed. Qian's reduction
  concerns upper bounds. The lower side asks for an order-one effect
  of long loops on signed observables. A new lower estimate could
  distinguish a genuinely macroscopic response from the order
  $L^{-2}$ supplied by local plaquettes.
* Checked the model and conventions against the sources in the
  [README](README.md), especially the exact mean-current definition and
  the correction in §5.2 of Taggi's November 2026 PDF. Separated the
  infinite-volume mixture counterexample from both torus questions.
* Derived the normal response through the seam transfer, then used
  tangential reflection positivity and discrete divergence for all
  polarizations. The spectral denominator at nonzero time frequency
  requires control of slow transitions. A localized entropy estimate
  supplies an improved fourth moment, making the band decomposition
  of the pair sufficient. A charge-lowering operator tests flux atoms.
* For the zero sector used a Hermitian doubled transfer, a fixed
  normal charge and two integrated phases. Adapted the monomer
  argument by local passage to a signed Poisson representation and a
  separate projected entropy estimate. This gives a logarithmic loss
  at general frequencies. No transfer of the unconditioned conclusion
  by a bounded conditioning cost is assumed.
* Removed the loss by fixing the seams for a polynomial with
  two monomer insertions. Testing one common source in two transfer
  directions and comparing adjacent charge sectors gives the slow
  pair bound. This proves the full lower half of milestone 1.

## Audit

* In a first check of the real Gaussian completion the local mean
  shift needed correction to $12v_x+\Delta v(x)$. Corrected the
  subtraction and checked the separate complex version, including
  covariance orientation and the quadratic penalty. In the first
  toy-torus run the completion paths used unsigned displacement
  conventions inconsistently. Corrected the increments to include both
  alternating signs and edge staggering, and used integer arithmetic
  for both wave components.
* A later full reread found that the two factors in the energy
  commutator had been written in reverse order. Changed (5), (S6)
  and the fourth-moment calculation in the appendix. The row with
  $x=E_j-E_i$ now contributes $e^{2x}-e^{-2x}$. For negative transfer
  ratios used the exact contact coefficient $1/2$ in (L7), since
  the slope at the exceptional ratio $-1$ must cancel.
* Repeated the full mathematical review from the matching rule and
  normalizations. Checked transfer symmetry, conjugations, charge
  rotation, positivity and degeneracies, both trace inequalities, entropy
  localization, the three spectral ranges and order of limits,
  commutator filter, polarization when components vanish, charge atoms
  and finite-mode exhaustion. Independently rechecked the projected
  proof including the seam position, signed paths, negative gaps,
  insertion moments, contact, singular measures on coordinate planes,
  Jensen comparison, the numerical reserve and the neutral operator.
  Checked the fixed-cut version from the start, including both gauge
  blocks, the adjacent-charge multiplicity, reflection with holes,
  the differentiated source and both signs of the transfer ratio.
  Recomputed the fourth moment, the compression with the outer indices
  in the zero sector, and the change to a real sine profile. The
  logarithmic intermediate loss disappears at every fixed mode.
* Rechecked the infinite-volume examples, scope and references. Reran
  `python3 -IB check.py` on Python 3.9.6. Output agrees byte for byte
  with [results.txt](results.txt). The separate enumeration reproduces
  the twisted transfer with no holes and five placements of a pair.
  All 234 scalar comparisons, 124 additional comparisons for the
  commutator and (L4)–(L7), and the rational tail test pass.
* Final full pass on the corrected material found no further issue.
  These checks are analytical review and exact finite tests, without
  a formal proof assistant or an official checker.
