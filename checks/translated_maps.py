"""Finite rational checks for the translated-map section.

These test identities and finite examples only. No limiting measure,
Fourier exponent or almost-sure assertion is inferred from this run.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
from math import gcd
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def matrix(word):
    # Return p, p_previous, q, q_previous.
    p, a, q, b = 0, 1, 1, 0
    for d in word:
        p, a, q, b = d*p+a, p, d*q+b, q
    return p, a, q, b


def tail(word, z):
    for d in reversed(word):
        z = F(1, d+z)
    return z


def length(word):
    return abs(tail(word, F(1))-tail(word, F(0)))


def phase_tests():
    multiplicity = Counter()
    count = 0
    for n in range(1, 7):
        for u in product(range(1, 5), repeat=n):
            p, a, q, b = matrix(u)
            assert gcd(q, b) == 1 and abs(a*q-b*p) == 1
            assert F(b, q) == tail(u[::-1], F(0))
            multiplicity[F(b, q)] += 1
            for lam in (F(0), F(2, 5), F(1)):
                c = (b+lam*a)/(q+lam*p)
                assert 0 <= c <= 1
                assert abs(c-F(b, q)) <= F(1, q*q)
                for z in (F(0), F(3, 7), F(1)):
                    x, deriv = z, F(1)
                    for d in reversed(u):
                        x = 1/(d+x)
                        deriv *= -x*x
                    # Chain rule compared to the factored derivative.
                    lhs = deriv/(1+lam*x)**2
                    rhs = (-1)**n/(q+lam*p)**2/(1+c*z)**2
                    assert lhs == rhs
                    count += 1
    assert max(multiplicity.values()) == 2
    pairs = 0
    for lam in (F(0), F(3, 11), F(1)):
        rows = []
        for u in product(range(1, 4), repeat=4):
            p, a, q, b = matrix(u)
            rows.append((1/(q+lam*p), (b+lam*a)/(q+lam*p)))
        for (r, c), (s, d) in combinations(rows, 2):
            assert max(abs(r-s), abs(r*d-s*c))*2 >= min(r, s)*abs(c-d)
            pairs += 1
    return dict(derivatives=count, pairs=pairs, reversed_fractions=len(multiplicity),
                double_representations=sum(v == 2 for v in multiplicity.values()))


def amplitudes():
    # A finite prefix cap with a position-dependent alphabet.
    suffixes = sorted(product(range(1, 5), range(1, 6), range(1, 4)),
                      key=lambda w: tail(w, F(1, 2)))
    norm = sum(map(length, suffixes))
    ref = [length(w)/norm for w in suffixes]
    trials = 0
    for u in product(range(1, 4), repeat=4):
        raw = [length(u+v) for v in suffixes]
        total = sum(raw)
        amp = [x/(total*y) for x, y in zip(raw, ref)]
        assert amp == sorted(amp, reverse=True)
        assert max(amp) <= 4*min(amp)
        assert sum(a*y for a, y in zip(amp, ref)) == 1
        for v, a, y in zip(suffixes, amp, ref):
            assert a*y == length(u+v)/total
            trials += 1
    return trials


def state_tests():
    # Actual frame is [[p_previous,p],[q_previous,q]].
    def frame(w, mod):
        p, a, q, b = matrix(w)
        return tuple(v % mod for v in (a, p, b, q))

    def advance(st, word, mod):
        a, p, b, q = st
        for d in word:
            a, p, b, q = p, (a+d*p) % mod, q, (b+d*q) % mod
        return a, p, b, q

    examples = 0
    catches = 0
    classes = defaultdict(set)
    for u in product(range(1, 5), repeat=5):
        large = frame(u, 6)
        classes[frame(u, 2)].add(large)
        for v in product(range(1, 4), repeat=3):
            new = advance(large, v, 6)
            assert new == frame(u+v, 6)
            assert tuple(x % 2 for x in new) == frame(u+v, 2)
            examples += 1
    for lifts in classes.values():
        catches += len(lifts) > 1
    assert catches > 0
    return dict(coupled_updates=examples, ambiguous_mod_two_classes=catches)


def slices():
    # Count mass on fibres of a nonlinear difference map two ways.
    # Work in integer units on circles with several unit charts.
    tests = 0
    for H in (1, 2, 4):
        period = H*32
        nu = [(i*i+3*i+5*(i//32)+11) % 17 for i in range(period)]
        corr = [sum(nu[y]*nu[(y+t) % period] for y in range(period))
                for t in range(period)]
        src = [(i, i*i+11*i+5, (i**3+2) % 13) for i in range(64)]
        for scale in (1, 2, 4, 8, 16, 32, 64):
            cells = defaultdict(list)
            for x, fx, wt in src:
                cells[x//scale].append((fx, wt))
            for cell in cells.values():
                masses = [sum(w*nu[(t+fx) % period] for fx, w in cell)
                          for t in range(period)]
                assert sum(masses) == sum(w for _, w in cell)*sum(nu)
                assert sum(a*a for a in masses) == sum(
                    v*w*corr[(y-x) % period] for x, v in cell for y, w in cell)
                tests += 1
    return tests


if __name__ == "__main__":
    report = dict(phase=phase_tests(), amplitudes=amplitudes(),
                  states=state_tests(), slice_cells=slices())
    Path(__file__).with_suffix('.json').write_text(json.dumps(report, indent=2)+'\n')
    print(report)
