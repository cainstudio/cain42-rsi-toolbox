#!/usr/bin/env python3
"""Small, dependency-free statistics helpers for RSI experiments (stdlib only).

paired_t       paired t-test with 95% CI
holm           Holm-Bonferroni adjustment
power_mde      minimum detectable effect for a paired design
ratio_ci       bootstrap CI for a ratio of means (e.g. cost per discovery)
"""
import math, random

def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 200, 3e-12, 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < FPMIN: d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = FPMIN if abs(d) < FPMIN else d
        c = 1.0 + aa / c; c = FPMIN if abs(c) < FPMIN else c
        d = 1.0 / d; h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = FPMIN if abs(d) < FPMIN else d
        c = 1.0 + aa / c; c = FPMIN if abs(c) < FPMIN else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPS: break
    return h

def t_sf(t, df):
    """P(T > |t|) upper tail."""
    t = abs(t)
    if t == 0: return 0.5
    a, b = df / 2.0, 0.5
    x = df / (df + t * t)
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    if x < (a + 1) / (a + b + 2):
        ib = math.exp(math.log(x) * a + math.log(1 - x) * b - lbeta) * _betacf(a, b, x) / a
    else:
        ib = 1 - math.exp(math.log(1 - x) * b + math.log(x) * a - lbeta) * _betacf(b, a, 1 - x) / b
    return 0.5 * (1 - ib)

def t_ppf(q, df):
    lo, hi = 0.0, 100.0
    for _ in range(120):
        mid = (lo + hi) / 2
        if 1 - t_sf(mid, df) < q: lo = mid
        else: hi = mid
    return (lo + hi) / 2

def paired_t(a, b):
    n = min(len(a), len(b))
    d = [a[i] - b[i] for i in range(n)]
    m = sum(d) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in d) / (n - 1))
    se = sd / math.sqrt(n)
    t = m / se if se else 0.0
    p = 2 * t_sf(t, n - 1) if se else 1.0
    half = t_ppf(0.975, n - 1) * se
    return {"n": n, "diff": m, "sd": sd, "t": t, "df": n - 1, "p": p, "ci": [m - half, m + half]}

def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    out, prev = [1.0] * len(ps), 0.0
    for rank, i in enumerate(order):
        prev = max(prev, min(1.0, (len(ps) - rank) * ps[i]))
        out[i] = prev
    return out

def power_mde(n, sd, power=0.8, alpha=0.05):
    z = 1.959963984540054 + 0.8416212335729143
    return z * sd / math.sqrt(n)

def n_for_mde(mde, sd, power=0.8):
    z = 1.959963984540054 + 0.8416212335729143
    return math.ceil((z * sd / mde) ** 2)

def ratio_ci(a, b, reps=4000, seed=831):
    rng = random.Random(seed)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    boot = []
    for _ in range(reps):
        ia = [a[rng.randrange(len(a))] for _ in a]
        ib = [b[rng.randrange(len(b))] for _ in b]
        boot.append((sum(ia) / len(ia)) / max(1e-12, sum(ib) / len(ib)))
    boot.sort()
    return {"ratio": ma / mb, "ci": [boot[int(.025 * reps)], boot[int(.975 * reps) - 1]]}
