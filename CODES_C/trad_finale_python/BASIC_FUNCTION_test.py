import math
import random
import numpy as np

def step_function(x, xmin):
    return 1.0 if x >= xmin else 0.0

def kronecker(x, xmin):
    return 1.0 if x == xmin else 0.0

def arrangement(p, n):
    if p > n: return 0
    return math.factorial(n) // (math.factorial(n - p) if p < n else 1)

def combination(p, n):
    if p > n: return 0
    return math.comb(n, p)

def nb_possible_couple(n):
    return n * n

def random_max(max_val):
    return random.random() * max_val

def random_int(max_val):
    return random.randint(1, max_val)

def random_a_b(a, b):
    if a >= b:
        raise ValueError("a must be < b")
    return random.uniform(a, b)

def fact(n):
    return float(math.factorial(int(n)))

def poisson_proba(nu, n):
    return math.exp(-nu) * (nu ** n) / math.factorial(n)

def g_poisson(nu):
    a, s, v = -1, -1.0, 0.0
    q = math.exp(-nu)
    u = random.random()
    while s < u and a < int(100 * nu):
        a += 1
        v += (nu ** a) / math.factorial(a)
        s = v * q
    return a

def polynomial_eval(x, a, N):
    if N == 0: return a[0]
    pom = a[0]
    for i in range(1, N + 1):
        pom = pom * x + a[i]
    return pom

def polynomial1_eval(x, a, N):
    if N == 0: return a[0]
    pom = x + a[0]
    for i in range(1, N):
        pom = pom * x + a[i]
    return pom

def ln_gamma(x):
    try:
        return math.lgamma(x)
    except ValueError:
        return float('inf')

def gaus(mean, sigma):
    return random.gauss(mean, sigma)

def poisson(mean):
    if mean <= 0: return 0
    if mean < 1E9: return np.random.poisson(mean)
    return int(gaus(0, 1) * math.sqrt(mean) + mean + 0.5)

def poisson_d(mean):
    if mean <= 0: return 0.0
    if mean < 1E9: return float(np.random.poisson(mean))
    return gaus(0, 1) * math.sqrt(mean) + mean + 0.5

def normal_distribution(mu, sigma):
    if sigma <= 0.0:
        raise ValueError("sigma must be > 0")
    return mu + sigma * random.gauss(0, 1)

def interpol(x, tabx, taby, N, x_log_scale=False, y_log_scale=False, extra_low_null=False, extra_high_null=False):
    xmin, xmax = tabx[0], tabx[N-1]
    ymin, ymax = taby[0], taby[N-1]

    if x <= xmin: return 0.0 if extra_low_null else ymin
    if x >= xmax: return 0.0 if extra_high_null else ymax

    imin, imax = 0, N - 1
    while (imax - imin) > 1:
        icurrent = (imin + imax) // 2
        if x < tabx[icurrent]:
            imax = icurrent
        else:
            imin = icurrent

    x1, x2 = tabx[imin], tabx[imax]
    y1, y2 = taby[imin], taby[imax]

    if not x_log_scale:
        if not y_log_scale:
            a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
            return a * (x - x1) + y1
        else:
            if y1 > 0 and y2 > 0 and x2 != x1:
                a = (math.log(y2) - math.log(y1)) / (x2 - x1)
                return math.exp(a * (x - x1) + math.log(y1))
            a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
            return a * (x - x1) + y1
    else:
        if not y_log_scale:
            if x1 > 0 and x2 > 0 and x2 != x1:
                a = (y2 - y1) / (math.log(x2) - math.log(x1))
                return a * (math.log(x) - math.log(x1)) + y1
            a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
            return a * (x - x1) + y1
        else:
            if x1 > 0 and x2 > 0 and y1 > 0 and y2 > 0 and x2 != x1:
                a = (math.log(y2) - math.log(y1)) / (math.log(x2) - math.log(x1))
                return math.exp(a * (math.log(x) - math.log(x1)) + math.log(y1))
            a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
            return a * (x - x1) + y1

def runge_kutta_solver_4(y, dydx, n, x, h, derivs):
    hh = h / 2.0
    h6 = h / 6.0
    xh = x + hh

    yt = [y[i] + hh * dydx[i] for i in range(n)]
    dyt = derivs(n, xh, yt)

    yt = [y[i] + hh * dyt[i] for i in range(n)]
    dym = derivs(n, xh, yt)

    yt = [y[i] + h * dym[i] for i in range(n)]
    for i in range(n):
        dym[i] = dyt[i] + dym[i]
    dyt = derivs(n, x + h, yt)

    return [y[i] + h6 * (dydx[i] + dyt[i] + 2.0 * dym[i]) for i in range(n)]

def runge_kutta_dumb_4_lin(vstart, nvar, x1, x2, nstep, derivs):
    if x2 < x1:
        x2 = 10.0 * x1
    xout = [0.0] * (nstep + 1)
    yout = [[0.0] * (nstep + 1) for _ in range(nvar)]

    v = list(vstart)
    for i in range(nvar):
        yout[i][0] = v[i]

    xout[0] = x1
    x = x1
    h = (x2 - x1) / nstep

    for k in range(nstep):
        dv = derivs(nvar, x, v)
        v = runge_kutta_solver_4(v, dv, nvar, x, h, derivs)
        xout[k+1] = x + h
        x = x + h
        for i in range(nvar):
            yout[i][k+1] = v[i]
    return xout, yout