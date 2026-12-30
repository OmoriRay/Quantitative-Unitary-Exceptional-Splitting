"""Finite checks for Quantitative exceptional elliptic factors. Python 3.11+."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, log, prod
from time import perf_counter


class Mismatch(AssertionError):
    pass


def check(condition, *case):
    global checks
    if not condition:
        raise Mismatch(*case)
    checks += 1


def vp(x, p):
    v = 0
    while x and x % p == 0:
        x //= p
        v += 1
    return v if x else float("inf")


def det(matrix):
    # Fraction-free elimination, including row exchanges.
    a = [list(row) for row in matrix]
    sign = prev = 1
    for i in range(len(a) - 1):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign *= -1
        for row in a[i+1:]:
            for k in range(i+1, len(a)):
                row[k] = (row[k]*a[i][i] - row[i]*a[i][k]) // prev
        prev = a[i][i]
    return sign*a[-1][-1]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def diag(values):
    return [[v if i == j else 0 for j in range(len(values))]
            for i, v in enumerate(values)]


def multiply(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def R(t, k):
    return sum(t**i for i in range(k+1))


def convolve(x, y):
    out = [0]*len(x)
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                out[(i+j) % len(out)] += a*b
    return out


def hermitian_density():
    # Precision 3 resolves every prescribed nonzero residue. Each mask
    # records which components have already acquired a unit coordinate.
    for q, split in product((2, 3, 5, 7), (False, True)):
        m = q**3
        full = 3 if split else 1
        hist = [[0]*m for _ in range(full+1)]
        for a, b in product(range(m), repeat=2):
            if split:
                norm = a*b
                mask = int(bool(a % q)) + 2*bool(b % q)
            else:
                # X^2+X+1 at 2, X^2-u for a nonsquare u otherwise.
                norm = a*a+a*b+b*b if q == 2 else a*a-{3: 2, 5: 2, 7: 3}[q]*b*b
                mask = int(bool(a % q or b % q))
            hist[mask][norm % m] += 1
        counts = hist
        for n in range(1, 7):
            if n > 1:
                nxt = [[0]*m for _ in hist]
                for i, x in enumerate(counts):
                    for j, y in enumerate(hist):
                        z = nxt[i | j]
                        for k, c in enumerate(convolve(x, y)):
                            z[k] += c
                counts = nxt
            eps = 1 if split else (-1)**n
            unit = 1-F(eps, q**n)
            t = F(eps, q**(n-1))
            for k in range(3):
                residues = [i for i in range(1, m) if vp(i, q) == k]
                scale = m**(2*n-1)
                primitive = unit*(1 if not k else 1-t if split else 1+t)
                check(all(sum(c[i] for c in counts) == unit*R(t, k)*scale
                          for i in residues), q, split, n, k, "total")
                check(all(counts[full][i] == primitive*scale for i in residues),
                      q, split, n, k, "primitive")


def basis_products(squares, scale=1):
    # Ordered monomial basis: e_i^2 = Q(e_i), e_j e_i = -e_i e_j for j > i.
    for i, j in product(range(len(squares)), repeat=2):
        if i == j:
            yield i, j, 0, F(squares[i], scale)
        else:
            yield i, j, (1 << i) | (1 << j), 1 if i < j else -1


def clifford_extraction():
    for n in range(3, 8):
        # Generator 2j is e_j and 2j+1 is i e_j. The negative line is j=0.
        def act(g, mask):
            j, imag = divmod(g, 2)
            bit = 1 << j
            z = 1j if imag else 1
            if mask & bit:
                z = z.conjugate() * (-1 if j == 0 else 1)
            return mask ^ bit, (-1)**((mask & (bit-1)).bit_count())*z

        def compose(g, h, mask):
            mid, x = act(h, mask)
            end, y = act(g, mid)
            return end, x*y

        for g in range(2*n):
            check(act(g, 0) == (1 << (g//2), 1j**(g % 2)), n, g)
        for g, h, word, coeff in basis_products([-1, -1]+[1]*(2*n-2)):
            def relation(mask):
                i, a = compose(g, h, mask)
                if not word:
                    return (i, a) == (mask, coeff)
                j, b = compose(min(g, h), max(g, h), mask)
                return i == j and a == coeff*b and b != 0
            check(all(map(relation, range(1 << n))), n, g, h)
        for mask in range(1 << n):
            end, z = compose(0, 1, mask) if mutant == 2 else compose(1, 0, mask)
            expected = -1j if mask & 1 else 1j
            check((end, z, z.conjugate()) == (mask, expected, -expected), n, mask)


def scaled_clifford():
    # Products in the orthogonal monomial basis. Repeated generators
    # contract with the diagonal form, independently of the map psi.
    squares = (1, 1, 2, 2, -1, -1)
    words = range(1 << len(squares))
    even = [x for x in words if x.bit_count() % 2 == 0]

    def coefficient(x, y, scale):
        c = F(1)
        for i, a in enumerate(squares):
            if x >> i & 1:
                if mutant != 13:
                    c *= (-1)**((y % (1 << i)).bit_count())
                if y >> i & 1:
                    c *= F(a, scale)
        return c

    for scale in (1, 3, 9, 35):
        for i, j, word, expected in basis_products(squares, scale):
            x, y = 1 << i, 1 << j
            check((x ^ y, coefficient(x, y, scale)) == (word, expected),
                  "basis product", scale, i, j)
    for d in (3, 9, 35):
        psi = [F(d)**((x.bit_count()//2)*(-1 if mutant == 3 else 1)) for x in words]
        for x, y in combinations_with_replacement(even[1:], 2):
            check(psi[x]*psi[y]*coefficient(x, y, d) ==
                  psi[x ^ y]*coefficient(x, y, 1), d, x, y)
        for x in words:
            factor = F(1, d) if x.bit_count() % 2 else 1
            for i in range(len(squares)):
                v = 1 << i
                check(psi[x]*coefficient(v, x, d) ==
                      factor*psi[x ^ v]*coefficient(v, x, 1), d, x, i)

    for q in (3, 5, 7):
        inert = [[2, 0], [0, -2*{3: 2, 5: 2, 7: 3}[q]]]
        split = [[0, 1], [1, 0]]
        for gram, x, y, d in ((inert, q, q, q*q), (split, q, 1, q),
                              (split, 1, q, q), (split, q, q, q*q)):
            change = diag([x, y])
            raw = multiply(multiply(change, gram), change)
            scaled = [[F(a, d) for a in row] for row in raw]
            check(scaled == gram and det(change) == d and det(raw) == d*d*det(gram)
                  and det(gram) % q != 0, q, x, y, gram)


def quadratic_product(z, w, u, m):
    # Coordinates in (Z/m)[theta] with theta^2 = u a nonsquare modulo p.
    a, b = z
    x, y = w
    return (a*x+u*b*y) % m, (a*y+b*x) % m


def conjugate(z, m):
    x, y = z
    return (x, y % m) if mutant == 14 else (x, -y % m)


def inert_crystal():
    for n, p in product(range(3, 6), (3, 7)):
        r = n-1
        fa, f0 = diag([p]*r+[1]), p
        check((vp(det(fa), p), vp(f0, p), vp(det(fa), p)-n*vp(f0, p)) ==
              (r, 1, -1), n, p)
        for s in range(1, 5):
            # A diagonal semilinear example over unramified W/p^(2s+2).
            # Since theta^p = -theta mod p, sigma(theta) lifts to -theta.
            m = p**(2*s+2)
            u = {3: 2, 7: 3}[p]
            check(pow(u, (p-1)//2, p) == p-1, p, "nonsquare")
            plus_z = [(1, 1)]*r+[(p**s, p**s)]
            minus_z = [(1, m-1)]*r+[(p**(s-1), m-p**(s-1))]
            gram_det = (1, 0)
            for i, (x, y) in enumerate(zip(plus_z, minus_z, strict=True)):
                lhs = quadratic_product(y, (f0, 0), u, m)
                rhs = quadratic_product((fa[i][i], 0), conjugate(x, m), u, m)
                check(lhs == rhs != quadratic_product((fa[i][i], 0), x, u, m),
                      "semilinear", n, p, s, i)
                gram_det = quadratic_product(gram_det, quadratic_product(x, y, u, m), u, m)
            check(gram_det == ((1-u)**n*p**(2*s-1) % m, 0)
                  and vp(gram_det[0], p) == 2*s-1, "twisted determinant", n, p, s)
            # Rational columns are fixed by sigma. Include non-sharp lifts.
            for extra in (0, 1):
                plus = diag([p**extra]+[1]*(r-1)+[p**s])
                plus[0][-1] = 2
                minus = [[a//f0 for a in row] for row in multiply(fa, plus)]
                t = multiply(list(zip(*minus)), plus)
                bound = 2*s if mutant == 1 else 2*s-1
                check(vp(det(minus), p) == vp(det(plus), p)-1 and
                      det(t) == p**(2*(s+extra)-1) and det(t) % p**bound == 0,
                      n, p, s, extra)


def split_crystal():
    for p, s in product((3, 5), range(1, 5)):
        m = p**s
        u = 2
        indices = {}
        for z in ((0, 1), (1, 0), (1, 2), (m-1, m-2)):
            x, y = z
            check(conjugate(z, m) == (x, (m-y) % m), "conjugation", p, s, z)
            for a, b in ((0, 1), (2, 1), (1, m-1)):
                # ell(alpha z) = bar(alpha) ell(z), with ell(z) = bar(z).
                lhs = conjugate(quadratic_product((a, b), z, u, m), m)
                rhs = quadratic_product((a, m-b), conjugate(z, m), u, m)
                check(lhs == rhs, "conjugate linear", p, s, z, a, b)
        for a in (1, 2, 3):
            # Minus is ignored at split p. Inert conjugation negates
            # the second coordinate in a trace-zero integral basis.
            split = {p**a*x % m for x in range(m)}
            inert = {conjugate(z, m) for z in product(split, repeat=2)}
            indices[a] = len(split), len(inert)
        for exponents in ((1,), (1, 2), (1, 1, 3), (2, 3)):
            observed = tuple(prod(indices[a][j] for a in exponents) for j in (0, 1))
            length = sum(max(0, s-a) for a in exponents)
            check(observed == (p**length, p**(2*length)), p, s, exponents)
    for n in range(3, 9):
        # Matrices of split Frobenius on target and both source orientations.
        target = (diag([3]*(n-1)+[1]), diag([1]*(n-1)+[3]))
        for c in (1, 3):
            source = (diag([c]*n), diag([3//c]*n))
            check([vp(det(t), 3) for t in target] == [n-1, 1] and
                  all(vp(det(a), 3) != vp(det(b), 3) for a, b in zip(target, source)),
                  "split slopes", n, c)
        for q in (3, 7):
            for k in range(5):
                x, y = [1]+[0]*(n-1), [q**k, 1]+[0]*(n-2)
                check(dot(x, y) == q**k and gcd(q, *x) == gcd(q, *y) == 1, n, q, k)
            for a, b in ((q, 1), (1, q), (q, q)):
                x, y = [a]*n, [b]*n
                kernel = [(u, v) for u, v in product(range(q), repeat=2)
                          if all(u*z % q == 0 for z in x) and all(v*z % q == 0 for z in y)]
                check(len(kernel) == gcd(q, *x)*gcd(q, *y) > 1, n, q, a, b)


def gram_trace():
    for D, t in product((3, 4, 7), range(1, 6)):
        # theta^2 = b theta - c. Hermitian tridiagonal with theta
        # above the diagonal. Its determinant satisfies a continuant.
        b = D % 2
        c = (D+b*b)//4
        base = [[2, b], [b, 2*c]]
        upper = multiply([[0, 1], [-c, b]], base)
        gram = diag([0]*(2*t))
        prev, herm = 0, 1
        for i in range(t):
            prev, herm = herm, (4+i)*herm-c*prev
            for j, k in product(range(2), repeat=2):
                u, v = 2*i+j, 2*i+k
                gram[u][v] = (4+i)*base[j][k]
                if i+1 < t:
                    gram[u][v+2] = gram[v+2][u] = upper[j][k]
        trace = det(gram)
        volume = trace if mutant == 4 else isqrt(trace//D**t)
        check(trace == D**t*herm**2 and volume == herm, D, t)

    # At 7 the two opposite norm lines glue along (delta/7,delta/7).
    # In the basis 1,theta, delta=2 theta-1. The third line remains.
    block = [[2, 1], [1, 4]]
    old = [[block[i % 2][j % 2]*(1 if i < 4 else -1) if i//2 == j//2 else 0
            for j in range(6)] for i in range(6)]
    change = diag([7]*6)
    if mutant != 8:
        change[2] = [0, 0, -1, 2, -1, 2]
    raw = multiply(multiply(change, old), list(zip(*change)))
    enlarged = [[x//49 for x in row] for row in raw]
    check(all(x % 49 == 0 for row in raw for x in row) and
          all(row[i] % 2 == 0 for i, row in enumerate(enlarged)) and
          det(old) == 49*det(enlarged) == 7**3, "ramified maximal lattice")

    for r, p, s in product((2, 3), (3, 7), range(1, 5)):
        # A hyperbolic basis of U, then omega+p^s eta and p^s eta.
        # Shear every new column by previous ones, preserving prefix minors.
        size = 2*r+2
        plane = [[int(i ^ 1 == j) for j in range(size)] for i in range(size)]
        vectors = diag([1]*(2*r+1)+[p**s])
        vectors[-2][-1] = p**s
        for i in range(1, size):
            vectors[i] = [x+y for x, y in zip(vectors[i], vectors[i-1])]
        g = multiply(multiply(vectors, plane), list(zip(*vectors)))
        # Prefixes inside U need no p factor. Vary their basis independently.
        for t in range(1, 2*r+1):
            if (p, s) != (3, 1):
                break
            prefix = [row[:] for row in vectors[:t]]
            if t % 2:
                prefix[-1][t] = r
            minor = multiply(multiply(prefix, plane), list(zip(*prefix)))
            check(abs(det(minor)) == (2*r if t % 2 else 1), r, t)
        for t in (size-1, size):
            value = abs(det([row[:t] for row in g[:t]]))
            factor = 2 if t % 2 and mutant != 11 else 1
            # A weaker divisor also divides. Test exact sharpness.
            check(value == factor*p**(s*max(0, t-2*r)), r, p, s, t)


def ideal_sieve():
    for n, q, k in product(range(3, 9), (2, 3, 5, 7, 11), range(10)):
        u = F(1, q**(n-1))
        t = (-1)**n*u
        check(R(t, k)-u*u*R(t, k-2) == (1+t if k else 1), "inert", n, q, k)
        singles = 1 if mutant == 7 else 2
        check(R(u, k)-singles*u*R(u, k-1)+u*u*R(u, k-2) == (1-u if k else 1),
              "split", n, q, k)
    # Isolate prescriptions at 3 and 7, with no auxiliary exclusions.
    top = 2*10**6//21
    free = bytearray([1])*(top+1)
    for j in range(2, isqrt(top)+1):
        free[j*j::j*j] = bytes(top//(j*j))
    for y, expected in ((10**4, 189), (10**5, 1902), (10**6, 18995)):
        sample = [21*t for t in range(y//21+1, 2*y//21+1) if free[t] and gcd(t, 21) == 1]
        check(len(sample) == expected and all(vp(m, 3) == vp(m, 7) == 1 for m in sample), y)
    # With k_3=0 and k_7=1, P is still 21 but P_k is only 7.
    sample = {7*t for t in range(1, 1001) if free[t] and gcd(t, 21) == 1}
    check(sample == {m for m in range(1, 7001) if vp(m, 3) == 0 and vp(m, 7) == 1
                     and free[m]}, "mixed zero prescription")
    # Both split ideals for Q(sqrt(-7)), h=1. Integral tail majorant.
    y = 2000
    primes = [q for q in range(2, 2*y+1) if chi(q) == 1 and
              all(q % j for j in range(2, isqrt(q)+1))]
    for r, cutoff in product((2, 3, 4), (10, 30, 100)):
        cost = sum(2*a**r*log(2*a) for q in primes if q > cutoff
                   for a in range(y//q+1, 2*y//q+1))
        check(0 < cost <= 2*(2*y)**(r+1)*log(2*y)/(r*cutoff**r), r, cutoff)


def degree_normalization():
    for q in (3, 5, 7):
        # Kernel index and pullback computed on rank-two Tate modules.
        for i, j in combinations_with_replacement(range(3), 2):
            u = diag([q**i, q**j])
            d = det(u)
            if i == j:
                check(vp(d, q) % 2 == 0, q, i)
            if i+j == 1:
                check(vp(d, q) % 2 == (0 if mutant == 5 else 1), q, i, j)
            for a in (1, q, q*q):
                pol = [[0, a], [-a, 0]]
                m = multiply(multiply(u, pol), u)[0][1]
                degree = det(pol)
                image = degree if mutant == 6 else a
                check(m == d*image and degree == a*a and vp(degree, q) != 1 and
                      (vp(m, q) != 1 or i != j or vp(image, q) == 1), q, i, j, a)


    # Enumerate possible kernel indices independently for hx and delta x.
    # Their pullback degrees must agree after division by the same a(C).
    for D, h in ((7, 7), (15, 15), (20, 10), (8, 4), (24, 12), (23, 1)):
        common = gcd(h*h, D)
        seen = {}
        for t in (1, 13, 17, 13*17):
            m = 11**2*t
            candidates = {h*h*m//d for d in divisors(h*h)}
            actual = {a for a in candidates if D*m % a == 0}
            check(actual == {m*u for u in divisors(common)}, "two pullbacks", D, h, m)
            for a in actual:
                recovered = a
                while (g := gcd(recovered, h)) > 1:
                    recovered //= g
                check(recovered == seen.setdefault(a, m) == m and vp(a, 11) == 2
                      and vp(a, 19) == 0 and vp(a, 2) <= max(1, vp(D, 2))
                      and all(vp(a, q) <= 1 for q in (3, 5, 7, 13, 17, 23)),
                      "degree recovery", D, h, a)


def coroots(kind, m):
    dim = m+1 if kind == "A" else m
    e = diag([1]*dim)
    def pair(i, j, sign):
        return [a+sign*b for a, b in zip(e[i], e[j])]
    simple = [pair(i, i+1, -1) for i in range(dim-1)]
    positive = [pair(i, j, -1) for i, j in combinations(range(dim), 2)]
    if kind != "A":
        positive.extend(pair(i, j, 1) for i, j in combinations(range(dim), 2))
        if kind == "D":
            simple.append(pair(-2, -1, 1))
        else:
            scale = 1 if kind == "B" else 2
            axes = [[scale*x for x in row] for row in e]
            positive.extend(axes)
            simple.append(axes[-1])
    lam = [sum(2*a[i]//dot(a, a) for a in positive) for i in range(dim)]
    for i, beta in enumerate(simple):
        check(dot(beta, lam) == (1 if mutant == 12 else 2), kind, m, i)


def cm_types():
    group, phi = set(range(1, 7)), {1, 2, 3}
    def translate(g, subset):
        return {g*x % 7 for x in subset}
    check({g for g in group if translate(g, phi) == phi} == {1}, "CM stabilizer")
    squares = {a*a % 7 for a in group}
    check((len(phi & squares), len(phi-squares)) == (2, 1), "signature")
    # All index-two subgroups and the two roots in the cyclotomic basis.
    subgroups = [set(h) for h in combinations(group, 3)
                 if all(translate(g, h) == set(h) for g in h)]
    check(subgroups == [squares], "unique quadratic subfield")
    delta = [0]+[1 if i in squares else -1 for i in range(1, 7)]
    square = convolve(delta, delta)
    check([x-square[-1] for x in square[:-1]] == [-7, 0, 0, 0, 0, 0] and
          translate(6, squares) == group-squares, "opposite roots")
    qualifying = set()
    for g in sorted(group):
        unseen = group.copy()
        orbits = []
        while unseen:
            x = min(unseen)
            orbit = set()
            while x not in orbit:
                orbit.add(x)
                x = g*x % 7
            unseen -= orbit
            orbits.append(orbit)
        slopes = sorted(F(len(o & phi), len(o)) for o in orbits for _ in o)
        degree_two = translate(g, squares) != squares
        if degree_two and slopes == [F(1, 2)]*6:
            qualifying.add(g)
        if g in (3, 5, 6):
            check(degree_two and slopes == [F(1, 2)]*6 and
                  orbits == ([{1, 6}, {2, 5}, {3, 4}] if g == 6 else [group]),
                  "inert supersingular", g)
        elif g == 1:
            check(not degree_two and slopes == [0]*3+[1]*3, "ordinary")
        else:
            check(slopes == [F(1, 3)]*3+[F(2, 3)]*3 and not degree_two,
                  "split nonordinary", g)
    delta = F(len(qualifying), len(group))
    check(qualifying == {3, 5, 6} and delta == F(1, 2) and 2*delta == 1, "CM density")
    for kind, m in product("ABCD", range(2, 9)):
        if kind != "D" or m >= 4:
            coroots(kind, m)


def chi(d):
    return (0, 1, 1, -1, 1, -1, -1)[d % 7]


def divisors(m):
    return [d for d in range(1, m+1) if m % d == 0]


def density7(n):
    # Over Z_7 complete the norm to x^2+7y^2 (rescale y).
    # Each opposite pair among the 7-scaled lines enlarges to a unit
    # hyperbolic plane. Remaining positive lines are anisotropic mod 7.
    # For n=5 the three positive lines left after cancellation split
    # as a hyperbolic plane and a line of nonsquare unit coefficient.
    unit = [1]*(n-1)+[-1, 1, -1]
    rem = [1]*(n-2)
    if len(rem) == 3:
        unit += [1, -1]
        rem = [-1]

    def histogram(coeff):
        h = [1]+[0]*6
        for a in coeff:
            counts = Counter(a*x*x % 7 for x in range(7))
            h = convolve(h, [counts[i] for i in range(7)])
        return h

    tables = [(len(c), histogram(c)) for c in (unit, rem)]
    def alpha(m, side=0):
        dim, h = tables[side]
        # Singular solutions have all unit coordinates divisible by 7.
        # Divide by 7 and exchange the two blocks.
        if m % 7:
            return F(h[m % 7], 7**(dim-1)) if dim else F(0)
        return F(7, 7**dim)*(h[0]-1+alpha(m//7, 1-side))
    if mutant == 15:
        return lambda m: F(1)
    return alpha


def congruences7(n, precision):
    # Direct enumeration modulo 7^precision, independent of singular recursion.
    # Glue the opposite pair to two hyperbolic planes. The other lines
    # are x^2+7y^2. At n=5 the three scaled lines split off another plane
    # and leave the negative scaled line (determinant modulo squares).
    m = 7**precision
    h = [1]+[0]*(m-1)
    for _ in range(3 if n == 5 else 2):
        plane = Counter(x*y % m for x, y in product(range(m), repeat=2))
        h = convolve(h, [plane[t] for t in range(m)])
    for a in ([1, 1, 1, -7] if n == 5 else [1, 7]*(n-2)):
        line = Counter(a*x*x % m for x in range(m))
        h = convolve(h, [line[t] for t in range(m)])
    return [F(c, m**(2*n-1)) for c in h]


def periodic_surrogate(r, weights):
    # Repeat one finite sample. No uniform approximation to B is asserted.
    # Numerical sanity checks only for tuning and the limiting ratio.
    mean = sum((2/float(b))**(1/r) for b in weights)/len(weights)
    lo, hi = 0., .5
    for _ in range(60):
        u = (lo+hi)/2
        if mean*(u**(-1/r)+(1-u)**(-1/r)) > 1:
            lo = u
        else:
            hi = u
    check(abs(mean*(hi**(-1/r)+(1-hi)**(-1/r))-1) < 1e-10, r, "tuning")
    t = F(hi)
    period = len(weights)
    for scale in (40, 80, 160):
        # log_2(x) = limit. Bracket log_2(2a) by integers. Search with
        # rational weights using only integers, returning a count interval.
        limit = 10**scale
        def count(b, residue, upper_log):
            left, right = 0, 1
            def fits(a):
                log_bound = a.bit_length()+int(upper_log and (a & (a-1)) != 0)
                return b.numerator*a**r*log_bound <= limit*b.denominator
            while fits(right):
                right *= 2
            while right-left > 1:
                mid = (left+right)//2
                if fits(mid):
                    left = mid
                else:
                    right = mid
            return (left+period-1-residue)//period
        lower, upper = [sum(count(w*b/2, i, up) for w in (t, 1-t)
                            for i, b in enumerate(weights)) for up in (True, False)]
        check(0 < lower <= upper and 100*(upper-lower) < lower, r, scale, "bracket")
        target = (r*limit*log(2)/log(limit*log(2)))**(1/r)
        check(max(abs(c/target-1) for c in (lower, upper)) < (.01 if scale == 160 else .03),
              r, scale, "periodic ratio")


def height_barrier():
    limit = 350
    div = {m: divisors(m) for m in range(1, limit+1)}
    rho = {m: sum(map(chi, ds)) for m, ds in div.items()}
    # Count generators directly in Z[(1+sqrt(-7))/2].
    radius = 2*isqrt(limit)
    generators = {d: [] for d in div}
    for x, y in product(range(-radius, radius+1), repeat=2):
        d = x*x+x*y+2*y*y
        if d in generators:
            generators[d].append((x, y))
    norms = {d: len(z) for d, z in generators.items()}
    for m in div:
        check(norms[m] == 2*rho[m], "norm", m)
    inert = [p for p in range(2, 20000) if chi(p) == -1 and
             all(p % j for j in range(2, isqrt(p)+1))]

    def layers(a, d, j):
        p = inert[2*(a-1)+j]
        # Membership in p^(s-1) O_E reduces the norm by p^(2s-2).
        depths = range(1) if mutant == 16 else range(vp(d, p)//2+1)
        return sum(norms[d//p**(2*i)] for i in depths)

    check((inert[0], norms[9], layers(1, 9, 0)-norms[9], layers(1, 9, 0)) ==
          (3, 2, 2, 4), "p=3 d=9 depths")
    for m, ds in div.items():
        extra_weight = 1
        for d, j in product(ds, (0, 1)):
            a = m//d
            p = inert[2*(a-1)+j]
            extra = layers(a, d, j)-norms[d]
            depths = [vp(gcd(x, y), p) for x, y in generators[d]]
            check(extra == sum(depths) and all(p**(2*k) <= d for k in depths),
                  "generator depths", a, d, p)
            extra_weight *= p**(2*extra)
        # Exponentiate the extra log weight and its divisor majorant.
        check(extra_weight <= prod(d**(4*len(div[d])) for d in ds),
              "two places, two units", m)
        for r in (2, 3, 4):
            # log2(d) <= bit_length(d). Sum tau(d) via d=ij and use
            # bit_length(ij) <= bit_length(i)+bit_length(j). Dyadic
            # blocks give sum bit_length(i)/i^2 <= 4 and zeta(2) <= 2.
            bound = sum(4*len(div[d])*d.bit_length()*(m//d)**r for d in ds)
            check((extra_weight-1).bit_length() <= bound <= 64*m**r, "O(m^r)", m, r)

    for r in (2, 3, 4):
        n = r+1
        alpha = density7(n)
        for precision in (1, 2, 3):
            hist = congruences7(n, precision)
            check(all(hist[m] == alpha(m) for m in range(1, len(hist))
                      if 1+2*vp(m, 7) <= precision), "congruences at 7", n, precision)
        if n == 3:
            check((hist[1], hist[7]) == (F(50, 49), F(2402, 2401)), "ramified witnesses")
        B = {}
        for m, ds in div.items():
            primes = [p for p in ds if p != 7 and len(div[p]) == 2]
            local = alpha(m)
            if m % 7 == 0 and mutant != 10:
                local -= F(alpha(m//7), 7**r)
            # Normalize C_* to 1 for the exact identity.
            B[m] = local*prod(1-F(1 if n % 2 else chi(p), p**r) for p in primes)
            C = alpha(m)*prod(R(F(chi(p)**n, p**r), vp(m, p)) for p in primes)
            # Exact H1 envelopes after replacing log(2a) by log(2m).
            # For H2 take the coefficient of log m from first layers.
            first = sum(layers(m//d, d, 0)*(m//d)**r for d in ds)
            # Bound both endpoints of the simplex of weights t_1+t_2=1.
            tuned = [sum(F(layers(m//d, d, j), 2)*B[m//d]*(m//d)**r
                         for d in ds) for j in (0, 1)]
            check(2*m**r <= first <= 16*m**r and 0 < min(tuned) <= max(tuned) <= 16*m**r and
                  F(1, 4) < B[m] < 3, r, m, "H1")
            leading = sum(B[m//d]*norms[d]*(m//d)**r/2 for d in ds)
            check(leading == C*m**r, r, m, "H2")
        periodic_surrogate(r, [1024*b for b in B.values()])


def weighted_matching():
    h, D = 6, 24
    factors = divisors(gcd(h*h, D))
    # Divide all weights by Y^r log Y. Places occur in pairs over a prime.
    for y in (20, 43, 100):
        norms = [m for m in range(y+1, 2*y+1) if gcd(m, h) == 1]
        edges = [(m, (i+j) % y, 1+(3*i+j) % 5, factors[(i+j) % len(factors)])
                 for i, m in enumerate(norms) for j in range(3)]
        total = sum(e[2] for e in edges)
        c1, c2 = [max(sum(e[2] for e in edges if e[k] == v)
                      for v in {e[k] for e in edges}) for k in (0, 1)]
        pairs = []
        while edges:
            m, w, _, u = edges[0]
            pairs.append((m, w, u))
            edges = [e for e in edges if e[0] != m and e[1] != w]
        check(len(pairs)*(c1+c2) >= total and
              len({m for m, _, _ in pairs}) == len({w for _, w, _ in pairs}) == len(pairs),
              y, "greedy")
        keep = {w//2: (m, u) for m, w, u in pairs}
        groups = {f: [m*u for m, u in keep.values() if f == u] for f in factors}
        degrees = {a for group in groups.values() for a in group}
        check(2*len(keep) >= len(pairs) and sum(map(len, groups.values())) == len(keep)
              and len(degrees) == len(keep)
              and max(map(len, groups.values()))*len(factors) >= len(keep), y, "partition")


def divided_powers():
    for p in (2, 3, 5, 7):
        for j in range(1, 13):
            k = 2**j
            v = sum(k//p**i for i in range(1, j+1))
            if p == 2:
                check(k-v > 1 if mutant == 9 else k-v == 1, p, k)
            else:
                check(all(s*k-v >= s+(k-1)*(s-F(1, p-1)) > s for s in (1, 2, 3)),
                      p, k)


SUITES = (hermitian_density, clifford_extraction, scaled_clifford, inert_crystal,
          split_crystal, gram_trace, ideal_sieve, degree_normalization, cm_types,
          height_barrier, weighted_matching, divided_powers)
MUTATIONS = (inert_crystal, clifford_extraction, scaled_clifford, gram_trace,
             degree_normalization, degree_normalization, ideal_sieve, gram_trace,
             divided_powers, height_barrier, gram_trace, cm_types,
             scaled_clifford, split_crystal, height_barrier, height_barrier)

if __name__ == "__main__":
    start = perf_counter()
    checks = mutant = 0
    for suite in SUITES:
        before = checks
        suite()
        print(f"{suite.__name__}: {checks-before}")
    baseline = checks
    for mutant, suite in enumerate(MUTATIONS, 1):
        try:
            suite()
        except Mismatch as failure:
            print(f"Rejected mutation {mutant}: {suite.__name__} {failure.args}")
        else:
            raise AssertionError(f"Undetected mutation {mutant}")
    print(f"PASS: {baseline} assertions, {len(MUTATIONS)} mutations caught, "
          f"{len(SUITES)} suites in {perf_counter()-start:.3f}s")
