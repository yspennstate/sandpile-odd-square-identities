"""Duplication checks beyond odd squares (open problems 3 and 4, Remark 7.2).  Standard library only.

Part 1 (rectangles).  For even 2 <= n <= m <= MMAX, compute the identity e and the integer potential
  u (Delta u = e, zero exterior) of the wired n x m rectangle, and of the (n+1) x (m+1) rectangle,
  and test whether u_{(n+1)x(m+1)}(i,j) = u_{nxm}(pi_{n/2}(i), pi_{m/2}(j)), where pi_c is the map of
  Theorem 1.1 (central row and column duplicated).
Part 2 (all-ones class, Conjecture 4.2 of Dartois-Magnien).  For sides 2p <= SMAX, compute the
  recurrent configuration 1bar equivalent to the all-ones configuration, as stab(1 + e), and the
  integer potential v with Delta v = 1bar - 1 (zero exterior); print the normal differences
  A^v_x = v(x,p-1) - v(x,p), 1 <= x <= p, test duplication of v, and test whether the
  Dartois-Magnien configuration with l = l' = 1 (arms 1bar(x,p) - 1, centre 1) equals 1bar_{2p+1}.
Part 3 (Remark 7.2).  For 1 <= p <= PMAX with all A_x = 1, and 0 <= l, l' <= 3, test that the
  potential obtained from u_{2p} by repeating column p l times and row p l' times has Laplacian equal
  to the configuration of Conjecture 4.1 of Dartois-Magnien.

Identity: e = stab(6 - stab(6)); potential u = -(odometer of stab(e + e)); both are checked
(Laplacian and Dhar's burning test).
Usage: python3 -I rectangles.py [MMAX [SMAX [PMAX]]]   (defaults 40 40 15)
"""
import sys


def stabilize(n, m, h, odo=None):
    W = m + 2
    stack = [x * W + y for x in range(1, n + 1) for y in range(1, m + 1) if h[x * W + y] >= 4]
    while stack:
        i = stack.pop()
        if h[i] < 4:
            continue
        k, h[i] = divmod(h[i], 4)
        if odo is not None:
            odo[i] += k
        for j in (i - W, i + W, i - 1, i + 1):
            x, y = divmod(j, W)
            if 1 <= x <= n and 1 <= y <= m:
                h[j] += k
                if h[j] >= 4:
                    stack.append(j)


def lap(n, m, f, x, y):
    W = m + 2
    i = x * W + y
    return f[i - W] + f[i + W] + f[i - 1] + f[i + 1] - 4 * f[i]


def burns(n, m, e):
    W = m + 2
    alive = [False] * ((n + 2) * W)
    for x in range(1, n + 1):
        for y in range(1, m + 1):
            alive[x * W + y] = True
    left = n * m
    while True:
        wave = [i for i in range(len(alive)) if alive[i] and
                e[i] >= alive[i - W] + alive[i + W] + alive[i - 1] + alive[i + 1]]
        if not wave:
            break
        for i in wave:
            alive[i] = False
        left -= len(wave)
    return left == 0


def interior(n, m):
    W = m + 2
    return [x * W + y for x in range(1, n + 1) for y in range(1, m + 1)]


def identity(n, m):
    """identity e and potential u of the wired n x m rectangle (arrays (n+2)x(m+2), index x*(m+2)+y)."""
    S = (n + 2) * (m + 2)
    h = [0] * S
    for i in interior(n, m):
        h[i] = 6
    stabilize(n, m, h)
    for i in interior(n, m):
        h[i] = 6 - h[i]
    stabilize(n, m, h)
    e = h[:]
    h2 = [2 * v for v in e]
    odo = [0] * S
    stabilize(n, m, h2, odo)
    assert h2 == e
    u = [-v for v in odo]
    for x in range(1, n + 1):
        for y in range(1, m + 1):
            assert lap(n, m, u, x, y) == e[x * (m + 2) + y]
    assert burns(n, m, e)
    return e, u


def pimap(c, l):
    """pi_{c,l}(i) = i (i <= c), c (c < i <= c + l), i - l (i > c + l); l = 1 is pi of Theorem 1.1."""
    return lambda i: i if i <= c else (c if i <= c + l else i - l)


def duplicated(f, n, m, l=1, lp=1):
    """repeat column-index n/2 (first coordinate) l times and m/2 lp times; returns array on (n+l) x (m+lp)."""
    N, M = n + l, m + lp
    pi, pj = pimap(n // 2, l), pimap(m // 2, lp)
    g = [0] * ((N + 2) * (M + 2))
    for i in range(N + 2):
        for j in range(M + 2):
            g[i * (M + 2) + j] = f[pi(i) * (m + 2) + pj(j)]
    return g


def part_rectangles(mmax):
    print("# Part 1: duplication of the central row and column of the potential, even n x m -> (n+1) x (m+1)")
    cache = {}

    def ident(n, m):
        if (n, m) not in cache:
            cache[(n, m)] = identity(n, m)
        return cache[(n, m)]

    holds, fails, fail_stable, fail_burns = [], [], 0, 0
    for n in range(2, mmax + 1, 2):
        for m in range(n, mmax + 1, 2):
            _, u = ident(n, m)
            _, uo = ident(n + 1, m + 1)
            g = duplicated(u, n, m)
            if g == uo:
                holds.append((n, m))
                continue
            fails.append((n, m))
            # diagnose: is the Laplacian of the duplicated potential stable, and does it burn?
            N, M = n + 1, m + 1
            et = [0] * ((N + 2) * (M + 2))
            for i in range(1, N + 1):
                for j in range(1, M + 1):
                    et[i * (M + 2) + j] = lap(N, M, g, i, j)
            vals = [et[i] for i in interior(N, M)]
            if 0 <= min(vals) and max(vals) <= 3:
                fail_stable += 1
                fail_burns += burns(N, M, et)
    print("holds (%d pairs): %s" % (len(holds), " ".join("%dx%d" % p for p in holds)))
    print("fails (%d pairs): %s" % (len(fails), " ".join("%dx%d" % p for p in fails)))
    print("failing pairs whose duplicated potential has a stable Laplacian: %d; of these, recurrent: %d"
          % (fail_stable, fail_burns))


def part_all_ones(smax):
    print("# Part 2: all-ones class 1bar on the 2p-square; v with Delta v = 1bar - 1")
    for p in range(1, smax // 2 + 1):
        n, no = 2 * p, 2 * p + 1
        W, Wo = n + 2, no + 2
        res = []
        for s in (n, no):
            e, u = identity(s, s)
            h = e[:]
            for i in interior(s, s):
                h[i] += 1
            odo = [0] * len(h)
            stabilize(s, s, h, odo)
            assert burns(s, s, h)
            v = [odo[i] + u[i] for i in range(len(h))]
            for x in range(1, s + 1):
                for y in range(1, s + 1):
                    assert lap(s, s, v, x, y) == h[x * (s + 2) + y] - 1
            res.append((h, v))
        (oneE, vE), (oneO, vO) = res
        A = [vE[x * W + p - 1] - vE[x * W + p] for x in range(1, p + 1)]
        dup = duplicated(vE, n, n) == vO
        pi = pimap(p, 1)
        dm = True
        for i in range(1, no + 1):
            for j in range(1, no + 1):
                if i != p + 1 and j != p + 1:
                    want = oneE[pi(i) * W + pi(j)]
                elif i == p + 1 and j == p + 1:
                    want = 1
                else:
                    t = j if i == p + 1 else i
                    want = oneE[pi(t) * W + p] - 1
                if oneO[i * Wo + j] != want:
                    dm = False
        print("side %2d  A^v(outer->inner)=%s  v duplicated: %s  DM 4.2 rule (l=l'=1) gives 1bar_%d: %s"
              % (n, "".join(map(str, A)), dup, no, dm))


def part_widths(pmax, lmax=3):
    print("# Part 3: Remark 7.2, seeds with all A_x = 1, widths 0 <= l, l' <= %d" % lmax)
    for p in range(1, pmax + 1):
        n = 2 * p
        W = n + 2
        e, u = identity(n, n)
        A = [u[x * W + p - 1] - u[x * W + p] for x in range(1, p + 1)]
        if any(a != 1 for a in A):
            print("p=%2d  A=%s  (skipped: some A_x != 1)" % (p, "".join(map(str, A))))
            continue
        ok = True
        for l in range(lmax + 1):
            for lp in range(lmax + 1):
                N, M = n + l, n + lp
                g = duplicated(u, n, n, l, lp)
                pi, pj = pimap(p, l), pimap(p, lp)
                for i in range(1, N + 1):
                    for j in range(1, M + 1):
                        ins_i, ins_j = p < i <= p + l, p < j <= p + lp
                        if ins_i and ins_j:
                            want = 0
                        elif ins_i:
                            want = e[p * W + pj(j)] - 1
                        elif ins_j:
                            want = e[pi(i) * W + p] - 1
                        else:
                            want = e[pi(i) * W + pj(j)]
                        if lap(N, M, g, i, j) != want:
                            ok = False
        print("p=%2d  A=%s  Laplacian of duplicated potential = DM configuration for all l,l' <= %d: %s"
              % (p, "".join(map(str, A)), lmax, ok))


def main():
    mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    smax = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    pmax = int(sys.argv[3]) if len(sys.argv) > 3 else 15
    part_rectangles(mmax)
    part_all_ones(smax)
    part_widths(pmax)


if __name__ == "__main__":
    main()
