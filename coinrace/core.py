"""Cyclic coin races with independent biased coins.

Two players toss independent coins with the same bias p = P(1), each
waiting for a chosen binary word.  A word's *profile* records, for every
prefix that is also a suffix (border), its length and its number of ones.
The waiting-time distribution of a word depends only on its profile, so
races can be studied profile by profile.

Exact computations use fractions.Fraction (automaton linear systems and
distribution DP).  Float versions of the same systems are provided for
long words, where exact elimination would be too slow; they return
residuals so callers can audit the solve.

Reference point (abstract only): Soren Riis, "Which coins admit cyclic
races?", arXiv:2612.33153.  This module is an independent reconstruction
of the profile/race machinery, not a reproduction of the paper's proofs.
"""

from fractions import Fraction
from itertools import product
from operator import mul


def parse(word):
    """Accept '0011' or an iterable of bits; return a tuple of ints."""
    if isinstance(word, str):
        return tuple(int(c) for c in word.strip())
    return tuple(int(b) for b in word)


def borders(word):
    """Lengths k (1..n) whose prefix of length k equals the suffix."""
    w = parse(word)
    n = len(w)
    return [k for k in range(1, n + 1) if w[:k] == w[n - k:]]


def profile(word):
    """Tuple of (border length, ones in that prefix), increasing length."""
    w = parse(word)
    return tuple((k, sum(w[:k])) for k in borders(w))


def transitions(word):
    """Prefix-function automaton.

    State i (0 <= i < n) means the longest prefix of the word that is a
    suffix of the tosses so far has length i.  transitions[i][b] is the
    next state after tossing b; the value n means the word just completed.
    """
    w = parse(word)
    n = len(w)
    table = []
    for i in range(n):
        row = []
        for b in (0, 1):
            s = w[:i] + (b,)
            j = min(n, i + 1)
            while j > 0 and s[len(s) - j:] != w[:j]:
                j -= 1
            row.append(j)
        table.append(tuple(row))
    return table


def expected_wait(word, p):
    """Exact mean waiting time: sum over borders of 1/P(border prefix)."""
    p = Fraction(p)
    q = 1 - p
    total = Fraction(0)
    for k, ones in profile(word):
        total += p ** (-ones) * q ** (-(k - ones))
    return total


def _solve_exact(matrix, rhs):
    """Gaussian elimination over Fraction; matrix n x n, rhs n x r."""
    n = len(matrix)
    r = len(rhs[0])
    aug = [list(matrix[i]) + list(rhs[i]) for i in range(n)]
    for col in range(n):
        piv = next(i for i in range(col, n) if aug[i][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        inv = aug[col][col]
        aug[col] = [x / inv for x in aug[col]]
        for i in range(n):
            if i != col and aug[i][col] != 0:
                factor = aug[i][col]
                aug[i] = [x - factor * y for x, y in zip(aug[i], aug[col])]
    return [row[n:n + r] for row in aug]


def moments(word, p):
    """Exact (E[T], E[T^2]) from the automaton first-step equations."""
    w = parse(word)
    n = len(w)
    p = Fraction(p)
    q = 1 - p
    table = transitions(w)
    # E_i = 1 + sum_b prob_b * E_{next}   (E_n = 0)
    # S_i = 1 + 2*sum_b prob_b*E_next + sum_b prob_b*S_next
    matrix = [[Fraction(1) if i == j else Fraction(0) for j in range(n)]
              for i in range(n)]
    for i in range(n):
        for b, prob in ((0, q), (1, p)):
            j = table[i][b]
            if j < n:
                matrix[i][j] -= prob
    mean = _solve_exact(matrix, [[Fraction(1)] for _ in range(n)])
    rhs = []
    for i in range(n):
        extra = Fraction(1)
        for b, prob in ((0, q), (1, p)):
            j = table[i][b]
            if j < n:
                extra += 2 * prob * mean[j][0]
        rhs.append([extra])
    second = _solve_exact(matrix, rhs)
    return mean[0][0], second[0][0]


def distribution(word, p, t_max):
    """Exact pmf [P(T=t) for t=0..t_max] plus the tail P(T>t_max).

    p may be a Fraction (exact) or float.  Returns (pmf, tail).
    """
    w = parse(word)
    n = len(w)
    table = transitions(w)
    if isinstance(p, Fraction):
        probs = (1 - p, p)
        zero, one = Fraction(0), Fraction(1)
    else:
        probs = (1.0 - p, float(p))
        zero, one = 0.0, 1.0
    state = [zero] * n
    state[0] = one
    pmf = [zero] * (t_max + 1)
    for t in range(1, t_max + 1):
        new = [zero] * n
        done = zero
        for i in range(n):
            mass = state[i]
            if mass == 0:
                continue
            for b in (0, 1):
                j = table[i][b]
                if j == n:
                    done += mass * probs[b]
                else:
                    new[j] += mass * probs[b]
        pmf[t] = done
        state = new
    return pmf, sum(state)


def race_exact(u, v, p):
    """Exact (P(Tu<Tv), P(Tv<Tu), P(Tu=Tv)) via the product automaton."""
    u, v = parse(u), parse(v)
    n, m = len(u), len(v)
    p = Fraction(p)
    q = 1 - p
    tu, tv = transitions(u), transitions(v)
    size = n * m
    matrix = [[Fraction(1) if i == j else Fraction(0) for j in range(size)]
              for i in range(size)]
    rhs = [[Fraction(0)] * 3 for _ in range(size)]
    for i in range(n):
        for j in range(m):
            s = i * m + j
            for a, pa in ((0, q), (1, p)):
                for b, pb in ((0, q), (1, p)):
                    prob = pa * pb
                    i2, j2 = tu[i][a], tv[j][b]
                    if i2 == n and j2 == m:
                        rhs[s][2] += prob
                    elif i2 == n:
                        rhs[s][0] += prob
                    elif j2 == m:
                        rhs[s][1] += prob
                    else:
                        matrix[s][i2 * m + j2] -= prob
    sol = _solve_exact(matrix, rhs)
    return tuple(sol[0])


def race_float(u, v, p):
    """Float race probabilities; returns ((win, lose, tie), residual)."""
    u, v = parse(u), parse(v)
    n, m = len(u), len(v)
    tu, tv = transitions(u), transitions(v)
    size = n * m
    matrix = [[1.0 if i == j else 0.0 for j in range(size)]
              for i in range(size)]
    rhs = [[0.0] * 3 for _ in range(size)]
    for i in range(n):
        for j in range(m):
            s = i * m + j
            for a, pa in ((0, 1.0 - p), (1, p)):
                for b, pb in ((0, 1.0 - p), (1, p)):
                    prob = pa * pb
                    i2, j2 = tu[i][a], tv[j][b]
                    if i2 == n and j2 == m:
                        rhs[s][2] += prob
                    elif i2 == n:
                        rhs[s][0] += prob
                    elif j2 == m:
                        rhs[s][1] += prob
                    else:
                        matrix[s][i2 * m + j2] -= prob
    aug = [matrix[i][:] + rhs[i][:] for i in range(size)]
    for col in range(size):
        piv = max(range(col, size), key=lambda i: abs(aug[i][col]))
        aug[col], aug[piv] = aug[piv], aug[col]
        pivot = aug[col][col]
        for i in range(size):
            if i != col and aug[i][col] != 0.0:
                factor = aug[i][col] / pivot
                row_i, row_c = aug[i], aug[col]
                for k in range(col, size + 3):
                    row_i[k] -= factor * row_c[k]
    sol = [[aug[i][size + r] / aug[i][i] for r in range(3)]
           for i in range(size)]
    residual = 0.0
    for i in range(size):
        for r in range(3):
            lhs = sum(matrix[i][k] * sol[k][r] for k in range(size))
            residual = max(residual, abs(lhs - rhs[i][r]))
    return tuple(sol[0]), residual


def race_from_pmfs(pmf_u, pmf_v):
    """(P(U<V), P(V<U), P(U=V)) truncated to the pmf support.

    The missing mass is bounded by the two tails; callers compare
    against exact solves or check the tails are negligible.
    """
    surv_v = []
    acc = 0.0
    for x in pmf_v:
        acc += x
        surv_v.append(1.0 - acc)
    surv_u = []
    acc = 0.0
    for x in pmf_u:
        acc += x
        surv_u.append(1.0 - acc)
    win = sum(map(mul, pmf_u, surv_v))
    lose = sum(map(mul, pmf_v, surv_u))
    tie = sum(map(mul, pmf_u, pmf_v))
    return win, lose, tie


def profiles_of_length(n, ones=None, max_proper_borders=None):
    """Map profile -> (representative word, number of words with it)."""
    out = {}
    for w in product((0, 1), repeat=n):
        if ones is not None and sum(w) != ones:
            continue
        prof = profile(w)
        if max_proper_borders is not None and len(prof) - 1 > max_proper_borders:
            continue
        if prof in out:
            rep, count = out[prof]
            out[prof] = (rep, count + 1)
        else:
            out[prof] = (w, 1)
    return out


def find_cycles(beat, length=3):
    """All directed cycles of the given length in a beat matrix.

    beat[i][j] is True when i beats j.  Cycles are returned as tuples
    starting at their smallest index to avoid rotation duplicates.
    """
    m = len(beat)
    cycles = []
    if length == 3:
        for i in range(m):
            for j in range(m):
                if j == i or not beat[i][j]:
                    continue
                for k in range(m):
                    if k in (i, j):
                        continue
                    if beat[j][k] and beat[k][i] and i == min(i, j, k):
                        cycles.append((i, j, k))
        return cycles
    # generic DFS for other lengths
    def dfs(start, path):
        if len(path) == length:
            if beat[path[-1]][start]:
                cycles.append(tuple(path))
            return
        for nxt in range(m):
            if nxt not in path and nxt > start and beat[path[-1]][nxt]:
                dfs(start, path + [nxt])
    for s in range(m):
        dfs(s, [s])
    return cycles


def alpha_minus_one(prof, p, theta):
    """alpha(e^{i theta}) - 1, where alpha(z) = E[z^T] for a profile.

    Guibas-Odlyzko form: alpha(z) = z^n / (z^n + (1-z) A(z)) with
    A(z) = sum over borders (k, ones) of z^{n-k} / P(prefix_k).
    Returning alpha-1 = -(1-z)A(z)/(z^n+(1-z)A(z)) avoids cancellation
    near theta = 0, where alpha is close to 1.
    """
    import cmath
    n = prof[-1][0]
    z = cmath.exp(1j * theta)
    a_poly = sum(z ** (n - k) / (p ** ones * (1 - p) ** (k - ones))
                 for k, ones in prof)
    t = (1 - z) * a_poly
    return -t / (z ** n + t)


def _log_grid(nlog, theta_min=1e-14):
    """Log-spaced theta grid on (0, pi] with trapezoid weights in log theta.

    The race-margin integrand peaks near theta ~ 1/E[T], which can be
    1e-10 or smaller for rare words; a log grid resolves every scale.
    Returns (thetas, coeff) where the margin is
    D = sum_g coeff_g * (-Im(alpha_u conj(alpha_v)))_g ... see
    race_margin_integral for the derivation.
    """
    import math
    lo, hi = math.log(theta_min), math.log(math.pi)
    ds = (hi - lo) / (nlog - 1)
    thetas = []
    coeff = []
    for g in range(nlog):
        theta = math.exp(lo + g * ds)
        weight = ds * (0.5 if g in (0, nlog - 1) else 1.0)
        thetas.append(theta)
        # D = (1/pi) int_0^pi -cot(theta/2) Im(alpha_u conj(alpha_v)) dtheta
        coeff.append(-(1.0 / math.tan(theta / 2)) * theta * weight / math.pi)
    return thetas, coeff


def alpha_value(prof, p, theta):
    """alpha(e^{i theta}) computed without cancellation at either end."""
    import cmath
    n = prof[-1][0]
    z = cmath.exp(1j * theta)
    a_poly = sum(z ** (n - k) / (p ** ones * (1 - p) ** (k - ones))
                 for k, ones in prof)
    t = (1 - z) * a_poly
    if abs(t) > 1:
        return z ** n / (z ** n + t)
    return 1 - t / (z ** n + t)


def race_margin_integral(u, v, p, nlog=20000):
    """D = P(Tu<Tv) - P(Tv<Tu) by Fourier integral of the profiles.

    From D = (1/2pi) int i cot(theta/2) (alpha_u conj(alpha_v) - 1) dtheta
    over (-pi, pi], symmetry gives the real form used in _log_grid.
    This stays accurate when E[T] is huge and the product-automaton
    linear system is too ill-conditioned for float elimination.
    """
    thetas, coeff = _log_grid(nlog)
    prof_u, prof_v = profile(u), profile(v)
    total = 0.0
    for theta, c in zip(thetas, coeff):
        au = alpha_value(prof_u, p, theta)
        av = alpha_value(prof_v, p, theta)
        total += c * (au.imag * av.real - au.real * av.imag)
    return total


def margin_matrix(profiles, p, nlog=8000):
    """Pairwise race margins D[i][j] for a list of profiles (float).

    Uses the same log-grid integral; the inner products run through
    sum(map(mul, ...)) so a few hundred profiles stay feasible.
    """
    thetas, coeff = _log_grid(nlog)
    scaled_im = []
    scaled_re = []
    plain_re = []
    plain_im = []
    for prof in profiles:
        re_row, im_row = [], []
        for theta in thetas:
            alpha = alpha_value(prof, p, theta)
            re_row.append(alpha.real)
            im_row.append(alpha.imag)
        plain_re.append(re_row)
        plain_im.append(im_row)
        scaled_im.append([c * x for c, x in zip(coeff, im_row)])
        scaled_re.append([c * x for c, x in zip(coeff, re_row)])
    m = len(profiles)
    out = [[0.0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            d = (sum(map(mul, scaled_im[i], plain_re[j]))
                 - sum(map(mul, scaled_re[i], plain_im[j])))
            out[i][j] = d
            out[j][i] = -d
    return out
