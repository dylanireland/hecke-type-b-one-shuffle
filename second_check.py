#!/usr/bin/env python3
"""Second check of the spectrum of the 1-shuffle element X_n in the Hecke algebra of type B. It shares no code with verify.py.

Python 3.8 or later, no other packages, less than a minute. The last line is CONFIRMED, or the program stops with an error.

Part 1. The 2 x 2 matrix in the proof of part (a): its trace and determinant, in exact fractions.
Part 2. The Tsetlin library with arbitrary weights, also zero, equal and negative ones: its characteristic polynomial.
Part 3. The case p = q = 1: the signed permutations with j letters that are fixed up to the sign, l of them with the sign +, are
        counted one by one, and the operator x A_n + y X_n on the group algebra is compared with 2^n libraries.
Part 4. The simple modules of H_n for random p and q modulo a prime, in seminormal form: one basis vector for every standard
        bitableau. H_n as a module over itself contains every simple module as often as its dimension says. So the simple modules
        together give the multiplicities of the theorem, here up to n = 7, where H_n has the dimension 645120.
Part 5. The formula in the second open question of the paper, on the simple modules of the cyclotomic Hecke algebras with m
        parameters. This part tests a statement that the paper does not prove.
"""
import itertools
import random
from fractions import Fraction
from math import comb, factorial

PRIME = 2 ** 61 - 1


def D(m):
    """Permutations of m letters without a fixed letter."""
    a, b = 1, 0
    for k in range(2, m + 2):
        a, b = b, (k - 1) * (a + b)
    return a


# ----------------------------------------------------------------------------------------------------------------------- part 1
def matrix_of_the_induction():
    count = 0
    for _ in range(3):
        P, Q = (Fraction(random.choice((-1, 1)) * random.randint(1, 9), random.randint(1, 9)) for _ in range(2))

        def value(j, l):
            return (P + Q ** (j - l)) * sum(Q ** i for i in range(l))
        for j in range(13):
            for l in range(j + 1):
                t = value(j, l)
                a, b, c, d = t, (1 - Q) * t, Q ** j, P + Q ** j + Q * t
                assert a + d == value(j + 1, l + 1) + value(j + 1, l)
                assert a * d - b * c == value(j + 1, l + 1) * value(j + 1, l)
                count += 1
    print("part 1: trace and determinant of the 2 x 2 matrix agree in %d cases" % count)


# ----------------------------------------------------------------------------------------------------------------------- part 2
def library(weights):
    """One step takes the card c from any place and puts it at the end, with the factor weights[c]. Rows: from, columns: to."""
    decks = list(itertools.permutations(range(len(weights))))
    where = {deck: k for k, deck in enumerate(decks)}
    table = [[0] * len(decks) for _ in decks]
    for k, deck in enumerate(decks):
        for c in deck:
            table[k][where[tuple(x for x in deck if x != c) + (c,)]] += weights[c]
    return table


def det_mod(table):
    """Determinant modulo PRIME, by elimination in place."""
    size, sign, value = len(table), 1, 1
    for c in range(size):
        r = c
        while r < size and table[r][c] % PRIME == 0:
            r += 1
        if r == size:
            return 0
        if r != c:
            table[r], table[c], sign = table[c], table[r], -sign
        pivot = table[c]
        value = value * pivot[c] % PRIME
        inv = pow(pivot[c], PRIME - 2, PRIME)
        for r in range(c + 1, size):
            row = table[r]
            if row[c]:
                f = PRIME - row[c] * inv % PRIME
                table[r] = row[:c] + [(u + f * w) % PRIME for u, w in zip(row[c:], pivot[c:])]
    return sign * value % PRIME


def library_agrees(weights):
    n, z = len(weights), random.randrange(PRIME)
    table = library(weights)
    for k, row in enumerate(table):
        table[k] = [-u % PRIME for u in row]
        table[k][k] = (table[k][k] + z) % PRIME
    right = 1
    for size in range(n + 1):
        for U in itertools.combinations(range(n), size):
            right = right * pow(z - sum(weights[c] for c in U), D(n - size), PRIME) % PRIME
    return det_mod(table) == right


def libraries():
    count = 0
    for n in range(1, 6):
        w, u = random.randint(2, 10 ** 9), random.randint(2, 10 ** 9)
        cases = [[random.randint(1, 10 ** 9) for _ in range(n)], [w] * n, [0] * n, [w] + [0] * (n - 1), [w if i % 2 else u for i in range(n)],
                 [w if i % 2 else 0 for i in range(n)], [w if i % 2 else -w for i in range(n)], [random.randint(-10 ** 9, 10 ** 9) for _ in range(n)]]
        for weights in cases:
            assert library_agrees(weights)
            count += 1
    print("part 2: characteristic polynomial of the library agrees for %d choices of weights, up to 5 cards" % count)


# ----------------------------------------------------------------------------------------------------------------------- part 3
def multiplicity(n, j, l):
    return comb(n, j) * comb(j, l) * 2 ** (n - j) * D(n - j)


def group_case():
    for n in range(1, 7):
        found = {}
        for w in itertools.permutations(range(n)):
            fixed = sum(w[i] == i for i in range(n))
            for signs in itertools.product((1, -1), repeat=n):
                plus = sum(w[i] == i and signs[i] == 1 for i in range(n))
                found[fixed, plus] = found.get((fixed, plus), 0) + 1
        assert found == {(j, l): multiplicity(n, j, l) for j in range(n + 1) for l in range(j + 1) if j != n - 1}
    # A deck is a list of cards c or -c (face up or face down). Left multiplication by X_n: turn the last card over or not, and put it at any
    # place. The vector of S and a deck without signs is the sum over all signs, with a factor -1 for every card of S that is face down.
    for n in range(1, 5):
        x, y = random.randint(2, 10 ** 6), random.randint(2, 10 ** 6)
        for S in itertools.chain.from_iterable(itertools.combinations(range(1, n + 1), k) for k in range(n + 1)):
            for deck in itertools.permutations(range(1, n + 1)):
                left, right = {}, {}
                for signs in itertools.product((1, -1), repeat=n):
                    d = tuple(s * c for s, c in zip(signs, deck))
                    f = (-1) ** sum(-c in d for c in S)
                    for last, factor in ((d[-1], x + y), (-d[-1], y)):
                        for place in range(n):
                            e = d[:-1][:place] + (last,) + d[:-1][place:]
                            left[e] = left.get(e, 0) + f * factor
                weight = x if deck[-1] in S else x + 2 * y
                for place in range(n):
                    e = deck[:-1][:place] + (deck[-1],) + deck[:-1][place:]
                    for signs in itertools.product((1, -1), repeat=n):
                        d = tuple(s * c for s, c in zip(signs, e))
                        right[d] = right.get(d, 0) + weight * (-1) ** sum(-c in d for c in S)
                assert {k: v for k, v in left.items() if v} == {k: v for k, v in right.items() if v}
    print("part 3: signed permutations counted up to n = 6, splitting into libraries checked up to n = 4")


# ----------------------------------------------------------------------------------------------------------------- parts 4 and 5
def standard_tableaux(m, n):
    """All lists of m Young diagrams with n boxes together, each with its standard tableaux. A tableau is the list of the boxes (which
    diagram, row, column) of the numbers 1, 2, ..., n."""
    level = {((),) * m: [()]}
    for _ in range(n):
        following = {}
        for shape, tableaux in level.items():
            for k, part in enumerate(shape):
                for r in range(len(part) + 1):
                    c = part[r] if r < len(part) else 0
                    if r == 0 or part[r - 1] > c:
                        new = shape[:k] + (part[:r] + (c + 1,) + part[r + 1:],) + shape[k + 1:]
                        following.setdefault(new, []).extend(t + ((k, r, c),) for t in tableaux)
        level = following
    return level


class Simple:
    """A simple module of the algebra with (tau - v_1)...(tau - v_m) = 0. Its elements are row vectors, and generators act from the right."""

    def __init__(self, n, tableaux, parameters, q):
        self.n, self.parameters, self.q, self.size = n, parameters, q, len(tableaux)
        self.gap = (q - pow(q, -1, PRIME)) % PRIME
        index = {t: k for k, t in enumerate(tableaux)}
        content = [[parameters[k] * pow(q, 2 * (c - r), PRIME) % PRIME for k, r, c in t] for t in tableaux]
        self.diagram = [t[0][0] for t in tableaux]        # the diagram that contains 1: tau acts as its parameter
        self.moves = {}
        for i in range(1, n):
            plan = []
            for k, t in enumerate(tableaux):
                a, b = content[k][i - 1], content[k][i]
                diagonal = self.gap * b * pow(b - a, -1, PRIME) % PRIME
                other = index.get(t[:i - 1] + (t[i], t[i - 1]) + t[i + 1:], k)       # i and i + 1 exchanged, if this is standard
                plan.append((k, diagonal, other, (diagonal + pow(q, -1, PRIME)) % PRIME if other != k else 0))
            self.moves[i] = plan

    def sigma(self, v, i):
        """v sigma_i, where sigma_i sends the basis vector k to diagonal * k + factor * other."""
        return [(v[k] * diagonal + v[other] * factor) % PRIME for k, diagonal, other, factor in self.moves[i]]

    def sigma_inverse(self, v, i):
        return [(u - self.gap * w) % PRIME for u, w in zip(self.sigma(v, i), v)]

    def function_of_tau(self, v, values):
        """v f(tau), where f(v_k) = values[k]"""
        return [u * values[k] % PRIME for u, k in zip(v, self.diagram)]

    def function_of_tau_n(self, v, values):
        """v f(tau_n) with tau_n = sigma_(n-1)^(-1) ... sigma_1^(-1) tau sigma_1 ... sigma_(n-1)"""
        for i in range(self.n - 1, 0, -1):
            v = self.sigma_inverse(v, i)
        v = self.function_of_tau(v, values)
        for i in range(1, self.n):
            v = self.sigma(v, i)
        return v

    def A(self, v):
        """v A_n"""
        total = list(v)
        for k in range(1, self.n):
            w = v
            for i in range(self.n - k, self.n):
                w = self.sigma(w, i)
            c = pow(self.q, k, PRIME)
            total = [(u + c * x) % PRIME for u, x in zip(total, w)]
        return total

    def is_a_module(self):
        v, s = [random.randrange(PRIME) for _ in range(self.size)], self.sigma

        def t(w):
            return self.function_of_tau(w, self.parameters)
        w = v
        for c in self.parameters:
            w = [(a - c * b) % PRIME for a, b in zip(t(w), w)]
        good = not any(w)
        for i in range(1, self.n):
            good &= s(s(v, i), i) == [(self.gap * a + b) % PRIME for a, b in zip(s(v, i), v)]
            good &= s(t(v), i) == t(s(v, i)) if i > 1 else s(t(s(t(v), 1)), 1) == t(s(t(s(v, 1)), 1))
            good &= all(s(s(v, i), k) == s(s(v, k), i) for k in range(i + 2, self.n))
            if i + 1 < self.n:
                good &= s(s(s(v, i), i + 1), i) == s(s(s(v, i + 1), i), i + 1)
        return good


def compare(m, n, parameters, q, element, expected):
    """expected is a list of (value of A_n, value of the element, multiplicity). On all simple modules together the determinant of
    z - x A_n - y (element) is compared with the product of the (z - x value - y value)^multiplicity at a random point, and the product of
    (element - value) over all different values must be 0 on every simple module."""
    x, y, z = (random.randrange(PRIME) for _ in range(3))
    left, dimension, modules, largest = 1, 0, 0, 0
    for tableaux in standard_tableaux(m, n).values():
        V = Simple(n, tableaux, parameters, q)
        assert V.is_a_module()
        table = []
        for k in range(V.size):
            e = [int(i == k) for i in range(V.size)]
            table.append([(z * i - x * u - y * w) % PRIME for i, u, w in zip(e, V.A(e), element(V, e))])
        left = left * pow(det_mod(table), V.size, PRIME) % PRIME
        v = [random.randrange(PRIME) for _ in range(V.size)]
        for c in {w for u, w, k in expected}:
            v = [(u - c * w) % PRIME for u, w in zip(element(V, v), v)]
        assert not any(v)
        dimension, modules, largest = dimension + V.size ** 2, modules + 1, max(largest, V.size)
    assert dimension == m ** n * factorial(n) == sum(k for u, w, k in expected)
    right = 1
    for u, w, k in expected:
        right = right * pow(z - x * u - y * w, k, PRIME) % PRIME
    assert left == right
    return modules, largest


def type_B():
    for n in range(1, 8):
        p, q = random.randrange(2, PRIME - 1), random.randrange(2, PRIME - 1)
        P, Q = p * p, q * q
        number = [sum(pow(Q, i, PRIME) for i in range(j)) for j in range(n + 1)]
        expected = [(number[j], (P + pow(Q, j - l, PRIME)) * number[l] % PRIME, multiplicity(n, j, l))
                    for j in range(n + 1) for l in range(j + 1) if j != n - 1]
        parameters = (p, -pow(p, -1, PRIME) % PRIME)

        def X(V, v):
            v = V.A(v)
            return [(u + p * w) % PRIME for u, w in zip(v, V.function_of_tau_n(v, parameters))]
        modules, largest = compare(2, n, parameters, q, X, expected)
        print("part 4: n = %d, %3d simple modules of dimension up to %3d: theorem with all multiplicities, X_%d is diagonalizable"
              % (n, modules, largest, n))


def all_sums(m, total):
    """All (j_1, ..., j_m) of integers >= 0 with the given sum."""
    if m == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in all_sums(m - 1, total - first):
                yield (first,) + rest


def more_parameters():
    cases = [(1, 4), (1, 5), (3, 1), (3, 2), (3, 3), (3, 4), (3, 5), (4, 1), (4, 2), (4, 3), (4, 4), (5, 1), (5, 2), (5, 3)]
    for m, n in cases:
        q = random.randrange(2, PRIME - 1)
        v, f = [[random.randrange(2, PRIME - 1) for _ in range(m)] for _ in range(2)]        # the parameters, and the values f(v_k)
        Q = q * q
        number = [sum(pow(Q, i, PRIME) for i in range(j)) for j in range(n + 1)]
        expected = []
        for j in range(n + 1):
            for js in all_sums(m, j):
                value, count = 0, factorial(n) // factorial(n - j) * m ** (n - j) * D(n - j)
                for k in range(m):
                    term = f[k] * number[js[k]]
                    for i in range(m):
                        if i != k:
                            term = term * (v[k] - pow(Q, js[i], PRIME) * v[i]) * pow(v[k] - v[i], -1, PRIME) % PRIME
                    value += term
                    count //= factorial(js[k])
                if j != n - 1:
                    expected.append((number[j], value % PRIME, count))

        def element(V, w):
            return V.function_of_tau_n(V.A(w), f)
        compare(m, n, v, q, element, expected)
    print("part 5: the formula of the second open question agrees for (m,n) = %s" % ", ".join("(%d,%d)" % c for c in cases))


if __name__ == "__main__":
    random.seed(1712)
    matrix_of_the_induction()
    libraries()
    group_case()
    type_B()
    more_parameters()
    print("CONFIRMED")
