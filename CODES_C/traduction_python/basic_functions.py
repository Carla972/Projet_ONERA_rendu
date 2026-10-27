"""Traduction Python des fonctions numériques déclarées dans BASIC_FUNCTION_decl.h.

Le fichier C++ fourni ne contient que les déclarations de nombreuses fonctions.
Les fonctions dont le comportement est documenté dans l'en-tête sont implémentées
ici. Les fonctions liées à des bibliothèques externes ou sans définition fournie
ne peuvent pas être reproduites fidèlement à partir de cet en-tête seul.
"""
from __future__ import annotations
import math
import random
from typing import Callable, Sequence

PI = math.pi

def step_function(x: float, parameter: float) -> float:
    """Retourne 1 si x > parameter, sinon 0 (convention du commentaire C++)."""
    return 1.0 if x > parameter else 0.0

def Kronecker(x: float, parameter: float) -> float:
    """Symbole de Kronecker : 1 si les arguments sont égaux, sinon 0."""
    return 1.0 if x == parameter else 0.0

def Arrangement(n: int, p: int) -> int:
    """A(p,n) = n!/(n-p)! ; arguments dans l'ordre (n, p)."""
    if n < 0 or p < 0 or p > n:
        return 0
    return math.factorial(n) // math.factorial(n-p)

def Combination(n: int, p: int) -> int:
    """C(p,n) = n!/(p!(n-p)!)."""
    if n < 0 or p < 0 or p > n:
        return 0
    return math.comb(n, p)

def Nb_possible_couple(n: int) -> int:
    """Nombre de couples indiqué par le commentaire C++ : n²."""
    return n*n

def fact(n: int) -> float:
    if n < 0:
        raise ValueError("La factorielle n'est définie ici que pour n >= 0.")
    return float(math.factorial(n))

def PoissonProba(nu: float, n: int) -> float:
    if nu < 0 or n < 0:
        raise ValueError("nu et n doivent être positifs ou nuls.")
    return math.exp(-nu + n*math.log(nu) - math.lgamma(n+1)) if nu > 0 else (1.0 if n == 0 else 0.0)

def Gpoisson(nu: float) -> int:
    """Tirage suivant une loi de Poisson, algorithme de Knuth."""
    if nu < 0:
        raise ValueError("nu doit être >= 0.")
    if nu == 0:
        return 0
    limit, product, k = math.exp(-nu), 1.0, 0
    while product > limit:
        k += 1
        product *= random.random()
    return k - 1

def GpoissonRandom(nu: float) -> int:
    return Gpoisson(nu)

def Rndm() -> float:
    return random.random()

def Polynomialeval(x: float, a: Sequence[float], N: int | None = None) -> float:
    """Évalue a[0] + a[1]x + ... + a[N]x^N par Horner."""
    coeffs = list(a[:N+1] if N is not None else a)
    result = 0.0
    for coefficient in reversed(coeffs):
        result = result*x + coefficient
    return result

def Polynomial1eval(x: float, a: Sequence[float], N: int | None = None) -> float:
    """Évaluation d'un polynôme par Horner (même convention de coefficients)."""
    return Polynomialeval(x, a, N)

def LnGamma(x: float) -> float:
    return math.lgamma(x)

def Gaus(mean: float, sigma: float) -> float:
    if sigma < 0:
        raise ValueError("sigma doit être positif ou nul.")
    return random.gauss(mean, sigma)

def Poisson(mean: float) -> int:
    return Gpoisson(mean)

def PoissonD(mean: float) -> float:
    """Retourne un tirage de Poisson sous forme flottante."""
    return float(Gpoisson(mean))

def Normal_Distribution(mean: float, sigma: float) -> float:
    return Gaus(mean, sigma)

def Random(maximum: float | int) -> float | int:
    """Surcharge C++ Random(double/int) : uniforme dans [0, maximum)."""
    if maximum < 0:
        raise ValueError("maximum doit être >= 0.")
    if isinstance(maximum, int):
        return random.randrange(maximum) if maximum else 0
    return random.random()*maximum

def Random_a_b(a: float, b: float) -> float:
    if b < a:
        raise ValueError("b doit être >= a.")
    return random.uniform(a, b)

def interpol(x: float, tabx: Sequence[float], taby: Sequence[float],
             N: int | None = None, xlog: bool = False, ylog: bool = False,
             Extra_low_limit_null: bool = False,
             Extra_high_limit_null: bool = False) -> float:
    """Interpolation par dichotomie entre points monotones.

    xlog/ylog indiquent si l'axe correspondant est logarithmique.
    En dehors de l'intervalle, retourne 0 si le drapeau associé est vrai,
    sinon la valeur de bord. Les tableaux doivent être monotones et de même taille.
    """
    xs, ys = list(tabx), list(taby)
    if N is not None:
        xs, ys = xs[:N], ys[:N]
    if len(xs) != len(ys) or len(xs) < 2:
        raise ValueError("tabx et taby doivent avoir la même taille (>= 2).")
    increasing = xs[-1] > xs[0]
    if any((xs[i+1] <= xs[i]) if increasing else (xs[i+1] >= xs[i])
           for i in range(len(xs)-1)):
        raise ValueError("tabx doit être strictement monotone.")
    if (xlog and x <= 0) or (ylog and any(y <= 0 for y in ys)):
        raise ValueError("Les valeurs logarithmiques doivent être strictement positives.")
    lo, hi = (xs[0], xs[-1]) if increasing else (xs[-1], xs[0])
    if x < lo:
        return 0.0 if Extra_low_limit_null else (ys[0] if increasing else ys[-1])
    if x > hi:
        return 0.0 if Extra_high_limit_null else (ys[-1] if increasing else ys[0])
    # Recherche de l'intervalle, en tenant compte du sens de tabx.
    idx = 0
    for i in range(len(xs)-1):
        if min(xs[i], xs[i+1]) <= x <= max(xs[i], xs[i+1]):
            idx = i
            break
    xa, xb, ya, yb = xs[idx], xs[idx+1], ys[idx], ys[idx+1]
    tx = (math.log(x)-math.log(xa))/(math.log(xb)-math.log(xa)) if xlog else (x-xa)/(xb-xa)
    if ylog:
        return math.exp(math.log(ya) + tx*(math.log(yb)-math.log(ya)))
    return ya + tx*(yb-ya)

Derivative = Callable[[float, Sequence[float]], Sequence[float]]

def _rk_step(x: float, y: Sequence[float], h: float, derivs: Derivative, order: int) -> list[float]:
    y = list(y)
    k1 = list(derivs(x, y))
    if len(k1) != len(y):
        raise ValueError("La dérivée doit avoir la même dimension que y.")
    if order == 2:
        y2 = [yi + h*ki for yi, ki in zip(y, k1)]
        k2 = list(derivs(x+h, y2))
        return [yi + h*(a+b)/2 for yi, a, b in zip(y, k1, k2)]
    k2 = list(derivs(x+h/2, [yi+h*ki/2 for yi,ki in zip(y,k1)]))
    k3 = list(derivs(x+h/2, [yi+h*ki/2 for yi,ki in zip(y,k2)]))
    k4 = list(derivs(x+h, [yi+h*ki for yi,ki in zip(y,k3)]))
    return [yi + h*(a+2*b+2*c+d)/6 for yi,a,b,c,d in zip(y,k1,k2,k3,k4)]

def RungeKuttaSolver_4(y: Sequence[float], x: float, h: float, derivs: Derivative) -> list[float]:
    return _rk_step(x, y, h, derivs, 4)

def RungeKuttaSolver_2(y: Sequence[float], x: float, h: float, derivs: Derivative) -> list[float]:
    return _rk_step(x, y, h, derivs, 2)

def RungeKuttaDumb_4_Lin(vstart: Sequence[float], x1: float, x2: float,
                         nstep: int, derivs: Derivative):
    return _integrate(vstart, x1, x2, nstep, derivs, 4, logarithmic=False)

def RungeKuttaDumb_4_Log(vstart: Sequence[float], x1: float, x2: float,
                         nstep: int, derivs: Derivative):
    return _integrate(vstart, x1, x2, nstep, derivs, 4, logarithmic=True)

def RungeKuttaDumb_2_Lin(vstart: Sequence[float], x1: float, x2: float,
                         nstep: int, derivs: Derivative):
    return _integrate(vstart, x1, x2, nstep, derivs, 2, logarithmic=False)

def RungeKuttaDumb_2_Log(vstart: Sequence[float], x1: float, x2: float,
                         nstep: int, derivs: Derivative):
    return _integrate(vstart, x1, x2, nstep, derivs, 2, logarithmic=True)

def _integrate(vstart, x1, x2, nstep, derivs, order, logarithmic):
    if nstep < 2:
        raise ValueError("nstep doit être >= 2.")
    if x2 <= x1:
        raise ValueError("x2 doit être supérieur à x1.")
    if logarithmic and x1 <= 0:
        raise ValueError("x1 doit être positif pour une grille logarithmique.")
    xs = ([math.exp(math.log(x1)+(math.log(x2)-math.log(x1))*i/(nstep-1))
           for i in range(nstep)] if logarithmic
          else [x1+(x2-x1)*i/(nstep-1) for i in range(nstep)])
    ys = [list(map(float, vstart))]
    for i in range(nstep-1):
        ys.append(_rk_step(xs[i], ys[-1], xs[i+1]-xs[i], derivs, order))
    return xs, ys

# Non implémentées faute de code source/dépendances dans les fichiers fournis :
# les détails exacts de certaines surcharges C++, les unités et conventions
# de retour doivent être confirmés à partir de leurs définitions originales.
