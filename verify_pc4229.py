"""Deterministic finite checks for the weak Ising phase construction.

Run with python3 -I -B. These identities test finite parts of the argument.
They make no statistical claim about high-dimensional Haar samples.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import cos, sin, pi


I = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Y = ((0, -1j), (1j, 0))
Z = ((1, 0), (0, -1))


def require(condition):
    if not condition:
        raise ArithmeticError("finite check failed")


def mul(*args):
    p = I
    for a in args:
        p = tuple(tuple(sum(p[i][k]*a[k][j] for k in (0, 1))
                        for j in (0, 1)) for i in (0, 1))
    return p


def scale(c, a):
    return tuple(tuple(c*t for t in row) for row in a)


def add(a, b):
    return tuple(tuple(x+y for x, y in zip(r, s)) for r, s in zip(a, b))


def adj(a):
    return tuple(tuple(x.conjugate() for x in row) for row in zip(*a))


def close(a, b):
    require(max(abs(x-y) for r, s in zip(a, b) for x, y in zip(r, s)) < 1e-11)


def rot(p, t):
    return add(scale(cos(t), I), scale(1j*sin(t), p))


def comm(a, b):
    return mul(a, b, adj(a), adj(b))


def check_rotations():
    for a, b in product((0, 1), repeat=2):
        u, v = rot(X, a*pi/2), rot(X, b*pi/2)
        v = comm(v, rot(Z, -pi/8))
        close(v, rot(Z, b*pi/4))
        close(comm(u, v), rot(Z, -a*b*pi/2))
        close(comm(scale(-1, u), v), comm(u, v))
    for j in range(-29, 30):
        t = j/7
        r = rot(Y, -t/2)
        w = mul(r, scale(1j, X), adj(r))
        require(abs(abs(w[1][0])**2 - cos(t)**2) < 1e-12)
        for v in (w, mul(r, rot(X, 1.321), rot(Z, 2*t))):
            close(mul(adj(v), v), I)
            axis = mul(v, Z, adj(v))
            close(scale(0.5, add(axis, mul(Z, axis, Z))),
                  scale(1-2*abs(v[1][0])**2, Z))
            close(comm(v, I), I)
            close(comm(I, v), I)


def check_toggles():
    for a, b in product((I, X, Y, Z), repeat=2):
        parity = 1 if (a in (X, Y)) == (b in (X, Y)) else -1
        for i, j, k, l in product((0, 1), repeat=4):
            val = a[i][k]*b[j][l]
            require((-1)**(i+j)*val == parity*(-1)**(k+l)*val)
        for same in (False, True):
            right = 1 if same else -1
            for angle in (0.05, 0.17, 0.25):
                t = angle*(1 + right*parity)
                p = sin(2*angle)**2 if parity == right else 0
                require(abs(sin(t)**2 - p) < 1e-14)
    for r in range(1, 10):
        p = Q(1, 29)
        odd = sum(p**sum(v)*(1-p)**(r-sum(v))
                  for v in product((0, 1), repeat=r) if sum(v) % 2)
        require(odd == (1-(1-2*p)**r)/2)


def check_walsh():
    for d in (2, 4, 8, 16):
        def sign(x, z):
            return (-1)**bin(x & z).count('1')
        for x, y, u in product(range(d), repeat=3):
            val = sum(sign(x, z)*sign(y, z)*sign(u, z) for z in range(d))
            require(val == d * ((x ^ y) == u))
        for x, y, a in product(range(d), repeat=3):
            val = sum(sign(x, z)*sign(y, z ^ a) for z in range(d))
            require(val == d*sign(y, a)*(x == y))


def check_records():
    # Reconstruct one signed sector from its two endpoint sets and XOR set.
    count = 0
    for size in range(4):
        for edges in combinations(list(product(range(5), repeat=2)), size):
            xs = {x for x, _ in edges}
            ys = {y for _, y in edges}
            ds = {x ^ y for x, y in edges}
            if len(xs) != size or len(ys) != size:
                continue
            if len({x ^ y for x in xs for y in ys}) != size*size:
                continue
            require({(x, y) for x in xs for y in ys if x ^ y in ds} == set(edges))
            count += 1
    require(count > 100)


def check_compression():
    """Count permutation extensions and filter the five-phase characters.

    Check every creation and cancellation at dimension three.
    Compare squared coefficients as rationals.
    """
    from itertools import permutations
    d = 3
    perms = tuple(permutations(range(d)))
    records = []
    for size in range(d+1):
        for xs in combinations(range(d), size):
            for ys in permutations(range(d), size):
                for signs in product((-1, 1), repeat=size):
                    r = tuple(zip(xs, ys, signs))
                    support = {p for p in perms if all(p[x] == y for x, y, _ in r)}
                    exponents = tuple(sum(s for x, _, s in r if x == j) for j in range(d))
                    records.append((r, support, exponents))
    for a, sa, ea in records:
        if len(a) == d:
            continue
        for x, y in product(range(d), repeat=2):
            target, want = None, Q(0)
            if (x, y, -1) in a:
                target = tuple(t for t in a if t != (x, y, -1))
                want = Q(1, d-len(a)+1)
            elif all(i != x and j != y for i, j, _ in a):
                target = tuple(sorted(a+((x, y, 1),)))
                want = Q(1, d-len(a))
            for b, sb, eb in records:
                phases = all((ea[i]+(i == x)-eb[i]) % 5 == 0 for i in range(d))
                count = sum(p[x] == y for p in sa & sb) if phases else 0
                got = Q(count**2, len(sa)*len(sb))
                require(got == (want if b == target else 0))


def main():
    check_rotations()
    check_toggles()
    check_walsh()
    check_records()
    check_compression()
    print("PASS  rotation, pulse, Walsh and record compression checks")


if __name__ == "__main__":
    main()
