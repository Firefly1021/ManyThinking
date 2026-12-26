"""Exact finite-field certificate for the pressure and interface in the note.

Arithmetic in Z[sqrt(3)] with the indicated denominators is mapped to F_1009.
This is a non-vanishing test only. No floating-point linear algebra is used.
Only Python's standard library is needed.
"""
from math import factorial, isqrt

P = 1009
assert all(P % i for i in range(2, isqrt(P)+1))
root = next(i for i in range(P) if (i*i-3) % P == 0)


def inv(x):
    return pow(x % P, -1, P)


def sub(x, y):
    return [(a-b) % P for a, b in zip(x, y)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y)) % P


def mv(a, v):
    return [dot(row, v) for row in a]


def zero(n, m):
    return [[0]*m for _ in range(n)]


def solve(a, b):
    """All pivots must exist in F_P. Check against the original system."""
    n = len(b)
    t = [row[:] + [rhs] for row, rhs in zip(a, b)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if t[i][j] % P)
        t[j], t[pivot] = t[pivot], t[j]
        factor = inv(t[j][j])
        t[j] = [(x*factor) % P for x in t[j]]
        for i in range(n):
            if i != j and t[i][j]:
                t[i] = sub(t[i], [t[i][j]*x for x in t[j]])
    y = [row[-1] for row in t]
    assert mv(a, y) == [r % P for r in b]
    return y


# Coordinate and basis conventions. The last pressure basis is omitted.
inner = [[1, 0], [-inv(2) % P, root*inv(2) % P], [-inv(2) % P, -root*inv(2) % P]]
x = inner + [[2*a % P, 2*b % P] for a, b in inner]
cells = [(0, 1, 2)]
for i in range(3):
    j = (i+1) % 3
    cells.extend([(i, i+3, j+3), (i, j+3, j)])
pairs = [(0, 1), (1, 2), (2, 0)]
edges = sorted({tuple(sorted((c[i], c[j]))) for c in cells for i, j in pairs})
vectors = [[1, 0], [0, 1]]
columns = []
for node in range(6 + len(edges) + len(cells)):
    if 3 <= node < 6:
        continue
    if 6 <= node < 6 + len(edges) and min(edges[node-6]) >= 3:
        a, b = edges[node-6]
        columns.append((node, sub(x[b], x[a])))
    else:
        columns.extend((node, direction) for direction in vectors)
n = len(columns)
m = 3*len(cells)-1
assert (n, m) == (41, 20)

# A scalar polynomial is a list of (coefficient, tuple of barycentric indices).
phi = [[(2, (i, i)), (-1, (i,))] for i in range(3)]
phi += [[(4, (i, j))] for i, j in pairs]
phi += [[(27, (0, 1, 2))]]
one = [(1, ())]


def product(f, g):
    return [(a*b % P, i+j) for a, i in f for b, j in g]


def deriv(f, direction, gradients):
    return [(a*dot(gradients[j], direction) % P, indices[:k]+indices[k+1:])
            for a, indices in f for k, j in enumerate(indices)]


def integral(f, area):
    value = 0
    for a, indices in f:
        value += (a*factorial(indices.count(0))*factorial(indices.count(1))
                  *factorial(indices.count(2))*inv(factorial(len(indices)+2)))
    return value*2*area % P


def assemble(translation):
    mass, visc, div = zero(n, n), zero(n, n), zero(m, n)
    mean, conv, div_prime = zero(2, n), zero(n, n), zero(m, n)
    for k, c in enumerate(cells):
        e, f = sub(x[c[1]], x[c[0]]), sub(x[c[2]], x[c[0]])
        det = (e[0]*f[1]-e[1]*f[0]) % P
        area = det*inv(2) % P
        g1 = [f[1]*inv(det) % P, -f[0]*inv(det) % P]
        g2 = [-e[1]*inv(det) % P, e[0]*inv(det) % P]
        gradients = [sub(sub([0, 0], g1), g2), g1, g2]
        local = list(c) + [6+edges.index(tuple(sorted((c[i], c[j])))) for i, j in pairs]
        local.append(6 + len(edges) + k)
        fun = [(idx, phi[local.index(node)], d) for idx, (node, d) in enumerate(columns)
               if node in local]
        # The shape velocity is translation times the nodal mask chi.
        chi = [(1, (a,)) for a in range(3) if c[a] < 3]
        gc = [sum(gradients[a][j] for a in range(3) if c[a] < 3) % P for j in range(2)]
        for i, u, d in fun:
            if k == 0:
                for a in range(2):
                    mean[a][i] = integral(u, 1)*d[a] % P
            du = deriv(u, d, gradients)
            da = deriv(u, translation, gradients)
            for a in range(3):
                row = 3*k+a
                if row >= m:
                    continue
                q = [(1, (a,))]
                qdiv = integral(product(q, du), area)
                div[row][i] = (div[row][i]-qdiv) % P
                shape = dot(translation, gc)*qdiv-dot(d, gc)*integral(product(q, da), area)
                div_prime[row][i] = (div_prime[row][i]-shape) % P
            for j, v, t in fun:
                mass[j][i] = (mass[j][i]+dot(d, t)*integral(product(u, v), area)) % P
                g = sum(integral(product(deriv(u, b, gradients), deriv(v, b, gradients)), area)
                        for b in vectors)
                cross = integral(product(deriv(u, t, gradients), deriv(v, d, gradients)), area)
                visc[j][i] = (visc[j][i]+dot(d, t)*g+cross) % P
                conv[j][i] = (conv[j][i]+dot(d, t)*integral(product(product(v, chi), da), area)) % P
    return mass, visc, div, mean, conv, div_prime


if __name__ == "__main__":
    mass, visc, b, mean, _, _ = assemble([0, 0])
    saddle = [row+[r[i] for r in b] for i, row in enumerate(mass)] + [r+[0]*m for r in b]
    v = solve(saddle, mean[0]+[0]*m)[:n]
    accel = mv(mean, solve(saddle, mv(visc, v)+[0]*m)[:n])
    _, _, _, _, conv, bprime = assemble(accel)
    response = solve(saddle, mv(conv, v)+[-a for a in mv(bprime, v)])
    u, pressure = response[:n], response[n:]
    print("prime", P, "sqrt(3) maps to", root)
    print("L M0^-1 A0 v", accel)
    print("L z", mv(mean, u))
    print("pressure coefficients 1..3", pressure[:3])
    assert any(accel) and any(mv(mean, u)) and any(pressure)
