"""Exact finite checks for the cubic dimer bounds. Run python3 -IB check.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def integral_bound():
    # Integral of D^(2n) is the central coefficient of a Laurent power.
    total = sum(
        F(comb(2*n, n) * sum(comb(n, j)**2 * comb(2*j, j)
                              for j in range(n+1)), 36**n)
        for n in range(1, 101)
    )
    assert total < F(47, 100)
    # pi < 22/7. Bound the Gaussian integral, geometric and power tails.
    assert 4 * (3 * F(22, 7) / 8 / 4)**3 < F(1, 9)
    tail = 2 * F(4, 9)**101 / (1 - F(4, 9)) + F(2, 30)
    assert total + tail < F(55, 100)
    assert F(55, 100) * F(155, 100) < (F(3, 2) - F(55, 100))**2
    print("first 100 return terms x 10^12, floor =", (10**12 * total).__floor__())
    print("return sum < 11/20, positive atom test passed")


# A toy layered torus. Preserve both labelled edges on a side of length
# two. The proof concerns cubic tori of even side >= 4, not this geometry.
SIDES = (2, 2, 4)
SITES = tuple(product(*(range(n) for n in SIDES)))
ORIGIN = (0, 0, 0)
ALL = 15
MASK = {x[:2]: 1 << (x[0] + 2*x[1]) for x in SITES}
INCIDENT = {x: [] for x in SITES}
HORIZONTAL = []
for start in SITES:
    for axis, length in enumerate(SIDES):
        end = list(start)
        end[axis] = (end[axis]+1) % length
        end = tuple(end)
        edge = (start, end, axis)
        INCIDENT[start].append(edge)
        INCIDENT[end].append(edge)
        if axis != 2 and start[2] == 0:
            HORIZONTAL.append(edge)


def sign(x):
    return (-1)**sum(x)


def direct(holes, chain):
    """Enumerate labelled perfect matchings of the punctured graph."""
    counts = Counter()

    def rec(remaining, used):
        if not remaining:
            flux = [0]*3
            wr = wi = 0
            for x, y, i in used:
                flux[i] += sign(x)
                if i == 2:
                    wr += sign(x) * (-1)**x[0] * (1, 0, -1, 0)[x[2]]
                    wi += sign(x) * (-1)**x[0] * (0, 1, 0, -1)[x[2]]
            for i, inc in enumerate(chain):
                flux[i] += inc
            assert all(t % n == 0 for t, n in zip(flux, SIDES))
            counts[tuple(flux), wr*wr + wi*wi] += 1
            return
        x = min(remaining)
        for e in INCIDENT[x]:
            a, b, _ = e
            if a in remaining and b in remaining:
                rec(remaining - {a, b}, used + [e])

    rec(set(SITES) - set(holes), [])
    return counts


def layer_map():
    """Laurent coefficients of exp(sum a_xy b_x b_y) F."""
    out = {}
    for seam in range(16):
        row = Counter({(ALL ^ seam, 0, 0): 1})
        for x, y, i in HORIZONTAL:
            bits = MASK[x[:2]] | MASK[y[:2]]
            for (s, a, b), multiplicity in list(row.items()):
                if s & bits == bits:
                    row[s ^ bits, a + (i == 0)*sign(x),
                        b + (i == 1)*sign(x)] += multiplicity
        out[seam] = row
    return out


LAYER = layer_map()


def transfer(holes, chain):
    """Trace with alternating twists and site lowering insertions."""
    counts = Counter()
    for initial in range(16):
        time_flux = -sum(sign((u, v)) for (u, v), bit in MASK.items()
                         if initial & bit)
        states = Counter({(initial, 0, 0, 0, 0): 1})
        for t in range(4):
            deleted = sum(MASK[x[:2]] for x in holes if x[2] == t)
            nxt = Counter()
            for (s, a, b, re, im), val in states.items():
                for (out, x, y), mult in LAYER[s].items():
                    if out & deleted != deleted:
                        continue
                    d = (-1)**t
                    r = out ^ deleted
                    amp = sum(sign((u, v, t)) * (-1)**u
                              for (u, v), bit in MASK.items() if r & bit)
                    new = (r, a+d*x, b+d*y, re + (1, 0, -1, 0)[t]*amp,
                           im + (0, 1, 0, -1)[t]*amp)
                    nxt[new] += val*mult
            states = nxt
        for (s, a, b, re, im), val in states.items():
            if s == initial:
                flux = (a+chain[0], b+chain[1], 4*time_flux)
                counts[flux, re*re+im*im] += val
    return counts


def finite_checks():
    # Chains have no crossing of the projected time seam. Their time
    # increments enter direct sums. Transfer uses seam conservation.
    cases = [
        ([], (0, 0, 0)),
        ([ORIGIN, (1, 0, 0)], (1, 0, 0)),
        ([ORIGIN, (0, 0, 1)], (0, 0, 1)),
        ([ORIGIN, (1, 0, 2)], (1, 0, 2)),
        ([ORIGIN, (1, 1, 1)], (1, 1, 1)),
        ([ORIGIN, (0, 0, 3)], (0, 0, 3)),
    ]
    for holes, chain in cases:
        counts = direct(holes, chain)
        assert counts == transfer(holes, chain)
        n0 = sum(n for (flux, _), n in counts.items() if not any(flux))
        if not holes:
            var = F(sum(m*n for (flux, m), n in counts.items()
                        if not any(flux)), n0*len(SITES))
            assert var > 0
            print("toy torus coverings =", sum(counts.values()),
                  "zero sector =", n0, "normal wave variance in sector =", var)
        else:
            assert n0 > 0
    print("direct counts match transfer by flux and wave for", len(cases), "cases")


def scalar_checks():
    # Compare the time Fourier coefficient and the inequality in (13)
    # exactly at four times and frequencies, including negative r.
    checked = 0
    for j in range(-39, 40):
        if j == 0:
            continue
        r = F(j, 40)
        s = abs(r)
        for c in (-1, 0, 1):
            v2 = 2*(1-c)
            cosines = (1, c, 2*c*c-1, c)
            value = sum((r**t + r**(4-t)) * (-1)**t * cosines[t]
                        for t in range(4))
            assert value == (1-r**4)*(1-r*r)/(1 + 2*r*c + r*r)
            numerator = (1-r)**2 * (1 + 2*r*c + r*r)
            assert numerator == (1-r*r)**2 - r*v2*(1-r)**2
            assert numerator <= (1-s*s)**2 + 4*v2*s
            checked += 1
    print("exact transfer-frequency comparisons =", checked)


def extension_checks():
    count = 0
    for length in (4, 6, 8, 12):
        # q=pi/2 or pi/3, rescale h by 2 to stay integral.
        h = ([0, 2, 4, 2] * (length//4) if length % 4 == 0
             else [0, 1, 3, 4, 3, 1])
        for j in range(1, 32):
            s = F(j, 16)
            r = -s
            # E_j-E_i = -log(s), so W^2 K W^-2 in row i picks up s^-2.
            left = F(1, s**2) - s**2
            assert left * (1-s) >= 0
            assert (left == 0) == (s == 1)
            def envelope(a):
                return sum(h[x]*h[y]*a**abs(x-y)
                           for x in range(length) for y in range(length))
            assert envelope(r) + envelope(1/r) == (
                2 * r**(-length) * sum(v*r**x for x, v in enumerate(h))**2)
            value = r + 2*sum((1-F(t, length))*r**(t+1)
                              for t in range(1, length))
            factor = ((1-s**2)/(1+s)**2 *
                      ((1+s**2)/2 - F(2, length)*sum(
                          s**(2*t) for t in range(1, length//2+1))))
            assert value + (1-s**2)/2 == factor >= 0
            count += 1
    print("commutator orientation, envelope and contact comparisons =", count)


if __name__ == "__main__":
    integral_bound()
    finite_checks()
    scalar_checks()
    extension_checks()
