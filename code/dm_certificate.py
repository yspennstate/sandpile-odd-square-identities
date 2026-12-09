"""Dartois-Magnien Conjecture 4.1 with l=l'=1: exact certificates.  Standard library only.

For each even side 2p <= PMAX (default 30) this script
  * computes the identity e_{2p}, e_{2p+1} as stab(6 - stab(6)) and the integer
    potential u_{2p} (Delta u = e, zero exterior) as minus the odometer of stab(2e);
  * builds the Dartois-Magnien configuration DM on the (2p+1)-square (quadrants copied,
    arm sites = neighbouring old seam height minus one, centre 0);
  * records the normal differences A_x = u(x,p-1)-u(x,p) along the seam and D = e_{2p+1}-DM;
  * if D != 0, solves Delta z = D exactly over the rationals (banded Gaussian elimination
    with Fractions) and prints z at the outer arm site; DM is toppling-equivalent to the
    identity iff z is integer-valued (Delta is invertible over Q).
For side 18 it also verifies the modulo-41 invariant H(x,y)=X(x)Y(y).
Usage: python3 -I dm_certificate.py [PMAX]
"""
import sys
from fractions import Fraction


def stabilize(n, h, odo=None):
    W = n + 2
    stack = [x * W + y for x in range(1, n + 1) for y in range(1, n + 1) if h[x * W + y] >= 4]
    while stack:
        i = stack.pop()
        if h[i] < 4:
            continue
        k, h[i] = divmod(h[i], 4)
        if odo is not None:
            odo[i] += k
        for j in (i - W, i + W, i - 1, i + 1):
            x, y = divmod(j, W)
            if 1 <= x <= n and 1 <= y <= n:
                h[j] += k
                if h[j] >= 4:
                    stack.append(j)


def identity(n):
    W = n + 2
    h = [0] * (W * W)
    for x in range(1, n + 1):
        for y in range(1, n + 1):
            h[x * W + y] = 6
    stabilize(n, h)
    for x in range(1, n + 1):
        for y in range(1, n + 1):
            h[x * W + y] = 6 - h[x * W + y]
    stabilize(n, h)
    e = h[:]
    h2 = [2 * v for v in e]
    odo = [0] * (W * W)
    stabilize(n, h2, odo)
    assert h2 == e
    u = [-v for v in odo]
    for x in range(1, n + 1):
        for y in range(1, n + 1):
            i = x * W + y
            assert u[i - W] + u[i + W] + u[i - 1] + u[i + 1] - 4 * u[i] == e[i]
    return e, u


def burns(n, e, waves=None):
    W = n + 2
    alive = [False] * (W * W)
    for x in range(1, n + 1):
        for y in range(1, n + 1):
            alive[x * W + y] = True
    left = n * n
    while True:
        wave = [i for i in range(W * W) if alive[i] and
                e[i] >= alive[i - W] + alive[i + W] + alive[i - 1] + alive[i + 1]]
        if not wave:
            break
        for i in wave:
            alive[i] = False
        left -= len(wave)
        if waves is not None:
            waves.append(len(wave))
    return left == 0


def solve_laplacian(n, D):
    """Exact solution z (zero exterior) of Delta z = D on the n-square; banded elimination."""
    N = n * n
    idx = lambda x, y: (x - 1) * n + (y - 1)
    rows = []
    for x in range(1, n + 1):
        for y in range(1, n + 1):
            r = {idx(x, y): Fraction(-4)}
            for (a, b) in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)):
                if 1 <= a <= n and 1 <= b <= n:
                    r[idx(a, b)] = Fraction(1)
            rows.append([r, Fraction(D[x * (n + 2) + y])])
    for k in range(N):
        piv = rows[k][0][k]
        for i in range(k + 1, min(N, k + n + 1)):
            f = rows[i][0].get(k)
            if f:
                f = f / piv
                for j, v in rows[k][0].items():
                    if j >= k:
                        rows[i][0][j] = rows[i][0].get(j, 0) - f * v
                rows[i][1] -= f * rows[k][1]
                del rows[i][0][k]
    z = [Fraction(0)] * N
    for k in range(N - 1, -1, -1):
        s = rows[k][1] - sum(v * z[j] for j, v in rows[k][0].items() if j > k)
        z[k] = s / rows[k][0][k]
    return lambda x, y: z[idx(x, y)]


def dm_case(p, verbose=False):
    ne, no = 2 * p, 2 * p + 1
    We, Wo = ne + 2, no + 2
    eE, uE = identity(ne)
    eO, uO = identity(no)
    assert burns(ne, eE) and burns(no, eO)
    A = [uE[x * We + p - 1] - uE[x * We + p] for x in range(1, p + 1)]
    row = [eE[x * We + p] for x in range(1, p + 1)]
    pi = lambda i: i if i <= p else (p if i == p + 1 else i - 1)
    DM = [0] * (Wo * Wo)
    for i in range(1, no + 1):
        for j in range(1, no + 1):
            if i != p + 1 and j != p + 1:
                DM[i * Wo + j] = eE[pi(i) * We + pi(j)]
            elif i == p + 1 and j == p + 1:
                DM[i * Wo + j] = 0
            else:
                t = j if i == p + 1 else i          # coordinate along the arm
                DM[i * Wo + j] = eE[pi(t) * We + p] - 1
    D = [eO[k] - DM[k] for k in range(Wo * Wo)]
    support = [(i, j, D[i * Wo + j]) for i in range(1, no + 1) for j in range(1, no + 1) if D[i * Wo + j]]
    out = {"side": ne, "A": A, "row": row, "arm_identity": [eO[x * Wo + p + 1] for x in range(1, p + 1)],
           "arm_DM": [r - 1 for r in row], "support": support, "DM_burns": burns(no, DM)}
    if support:
        z = solve_laplacian(no, D)
        out["z_outer_arm"] = z(1, p + 1)
        out["z_11"] = z(1, 1)
    return out, eE, uE, eO, D


def mod41_certificate(D, n):
    P = 41
    X = [0, 1]
    Y = [0, 1]
    for i in range(1, n + 1):
        X.append((9 * X[i] - X[i - 1]) % P)
        Y.append((-5 * Y[i] - Y[i - 1]) % P)
    assert X[n + 1] == 0 and Y[n + 1] == 0
    W = n + 2
    H = [[X[x] * Y[y] % P for y in range(W)] for x in range(W)]
    for x in range(1, n + 1):
        for y in range(1, n + 1):
            assert (H[x - 1][y] + H[x + 1][y] + H[x][y - 1] + H[x][y + 1] - 4 * H[x][y]) % P == 0
    pairing = sum(H[x][y] * D[x * W + y] for x in range(1, n + 1) for y in range(1, n + 1)) % P
    return X[:11], Y[:11], pairing


def main():
    pmax_side = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    print("# Dartois-Magnien Conjecture 4.1, l=l'=1, even sides 2..%d" % pmax_side)
    failing = []
    for p in range(1, pmax_side // 2 + 1):
        out, eE, uE, eO, D = dm_case(p)
        ok = not out["support"]
        line = "side %2d  A(outer->inner)=%s  DM==identity: %s" % (out["side"], "".join(map(str, out["A"])), ok)
        if not ok:
            failing.append(out["side"])
            zz = out["z_outer_arm"]
            line += "  defect sites=%d grains=%d  z(1,p+1)=%s (=%.6f)  z(1,1)=%s  DM recurrent: %s" % (
                len(out["support"]), sum(s[2] for s in out["support"]), zz, float(zz), out["z_11"], out["DM_burns"])
        print(line)
        if p == 9:
            print("  side 18: old row-9 heights (outer->inner) %s" % out["row"])
            print("  side 18: identity arm heights %s, DM arm heights %s" % (out["arm_identity"], out["arm_DM"]))
            print("  side 18: defect e_19 - DM at %s" % [(i, j, v) for (i, j, v) in out["support"]])
            X, Y, pr = mod41_certificate(D, 19)
            print("  side 18: X=%s Y=%s ; <H, e_19 - DM> = %d mod 41" % (X, Y, pr))
            tri = [[-uE[x * 20 + y] for y in range(1, x + 1)] for x in range(1, 10)]
            w = []
            assert burns(18, eE, w)
            print("  side 18: burning waves of e_18: %s (total %d)" % (w, sum(w)))
            print("  side 18: -u(x,y), 1<=y<=x<=9:")
            for r in tri:
                print("   ", " ".join("%2d" % v for v in r))
    print("# failing even sides <= %d: %s" % (pmax_side, failing))


if __name__ == "__main__":
    main()
