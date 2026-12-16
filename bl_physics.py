"""Physics for the heat-conduction / Buckley-Leverett comparison (NumPy only).

Both problems are the same conservation law with a different flux law:

    d(theta)/dt + dq/dx = 0

    heat               q = v * theta - alpha * d(theta)/dx   (carried + Fourier)
    Buckley-Leverett   q = f_w(S)    - eps * dS/dx           (Darcy + capillarity)

Each flux has a part that carries the quantity along and a part that spreads
it.  Pure heat conduction is the case v = 0 (nothing carries); the classic
Buckley-Leverett shock is the case eps = 0 (nothing spreads).

They are posed here on the same half-line x >= 0 with the same data: the
medium starts at theta = 0 and the left end is held at theta = 1 (for the
waterflood: water is injected at unit rate, which holds the inlet at
1 - S_or when eps = 0).  Under that data each has an exact self-similar
solution:

    heat     theta = erfc(x / (2 sqrt(alpha t)))    depends only on x / sqrt(t)
    BL       S     = S(x / t)                       depends only on x / t

``eps`` is a constant capillary-diffusion coefficient (an inverse Peclet
number).  With eps = 0 the Buckley-Leverett equation is purely hyperbolic and
the exact solution is used.  With eps > 0 it is a convection-diffusion
equation and is integrated numerically.  Switching convection off in that
solver leaves exactly the heat equation.

Importing this module has no side effects.
"""

from functools import lru_cache
import math

import numpy as np

# ---------------------------------------------------------------------------
# Rock / fluid model
# ---------------------------------------------------------------------------
S_WC = 0.20   # connate water saturation
S_OR = 0.20   # residual oil saturation
MU_O = 2.0    # oil viscosity [cP]
N_W = 2.0     # Corey exponent, water
N_O = 2.0     # Corey exponent, oil

DS = 1.0 - S_WC - S_OR   # movable saturation range
S_INJ = 1.0 - S_OR       # saturation held at the inlet


def normalised_sat(sw):
    """Normalised water saturation (S_w - S_wc) / (1 - S_wc - S_or), in [0, 1]."""
    return np.clip((np.asarray(sw, dtype=float) - S_WC) / DS, 0.0, 1.0)


def physical_sat(theta):
    """Inverse of :func:`normalised_sat`."""
    return S_WC + DS * np.asarray(theta, dtype=float)


def rel_perms(sw):
    """Corey relative permeabilities (k_rw, k_ro)."""
    sn = normalised_sat(sw)
    return sn ** N_W, (1.0 - sn) ** N_O


def fractional_flow(sw, mu_w):
    """Water fractional flow f_w(S_w) for water viscosity ``mu_w`` [cP]."""
    krw, kro = rel_perms(sw)
    lam_w = krw / mu_w
    return lam_w / (lam_w + kro / MU_O)   # the two mobilities never vanish together


def dfw_dsw(sw, mu_w):
    """Analytic derivative df_w/dS_w: the speed of the saturation value S_w."""
    sn = normalised_sat(sw)
    a = sn ** N_W / mu_w
    b = (1.0 - sn) ** N_O / MU_O
    da = N_W * sn ** (N_W - 1.0) / mu_w
    db = -N_O * (1.0 - sn) ** (N_O - 1.0) / MU_O
    return (da * b - a * db) / (a + b) ** 2 / DS


# ---------------------------------------------------------------------------
# Buckley-Leverett: exact solution (eps = 0)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=512)
def welge(mu_w):
    """Welge tangent construction.

    Returns ``(s_shock, v_shock)``: the saturation just behind the front and
    the front speed, which is both the chord slope f_w(S*) / (S* - S_wc)
    (Rankine-Hugoniot) and the tangent slope f_w'(S*).
    """
    mu_w = float(mu_w)
    s = np.linspace(S_WC, S_INJ, 4097)[1:]
    chord = fractional_flow(s, mu_w) / (s - S_WC)
    i = int(np.argmax(chord))
    if i == len(s) - 1:                       # no tangent point: piston-like
        return S_INJ, float(chord[-1])
    # Refine: g(S) = f'(S)(S - S_wc) - f(S) changes sign at the tangent point.
    lo, hi = s[max(i - 1, 0)], s[i + 1]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        g = dfw_dsw(mid, mu_w) * (mid - S_WC) - fractional_flow(mid, mu_w)
        if g > 0.0:
            lo = mid
        else:
            hi = mid
    s_shock = 0.5 * (lo + hi)
    return float(s_shock), float(fractional_flow(s_shock, mu_w) / (s_shock - S_WC))


@lru_cache(maxsize=512)
def _rarefaction_table(mu_w):
    """Wave speed -> saturation behind the front (both ascending in speed)."""
    s_shock, v_shock = welge(mu_w)
    s = np.linspace(S_INJ, s_shock, 513)
    v = np.maximum.accumulate(dfw_dsw(s, mu_w))   # 0 at the inlet, rising to the front
    v[-1] = v_shock
    return v, s


def bl_exact(x, t, mu_w):
    """Exact Buckley-Leverett saturation S_w(x, t) for a waterflood (eps = 0).

    Initial state S_wc, inlet held at 1 - S_or.  The solution depends on
    x / t only: a rarefaction fan behind a shock moving at the Welge speed.
    ``x`` and ``t`` broadcast against each other.
    """
    x, t = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(t, dtype=float))
    _, v_shock = welge(mu_w)
    v_tab, s_tab = _rarefaction_table(mu_w)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = np.where(t > 0.0, x / t, np.inf)
    sw = np.where(xi < v_shock, np.interp(xi, v_tab, s_tab), S_WC)
    return np.where(x <= 0.0, S_INJ, sw)


# ---------------------------------------------------------------------------
# Heat conduction: exact solution
# ---------------------------------------------------------------------------
_erfc = np.vectorize(math.erfc, otypes=[float])

ETA_FRONT = 1.0   # the heat "front" is the level theta = erfc(1) ~ 0.157


def _erfcx(z):
    """Scaled complementary error function exp(z**2) * erfc(z) for z >= 0."""
    z = np.asarray(z, dtype=float)
    near = np.minimum(z, 25.0)
    direct = np.exp(near * near) * _erfc(near)
    with np.errstate(divide="ignore"):
        w = 0.5 / (z * z)
        series = (1.0 - w + 3.0 * w ** 2 - 15.0 * w ** 3) / (z * math.sqrt(math.pi))
    return np.where(z < 25.0, direct, series)


def heat_exact(x, t, alpha, v=0.0):
    """Exact temperature theta(x, t) in a half-space whose end is held at 1.

    Without flow (``v = 0``) this is pure conduction,
    theta = erfc(x / (2 sqrt(alpha t))), which depends on x / sqrt(t) only.

    With ``v > 0`` the heat is also carried by a fluid moving at speed v,

        d(theta)/dt + v d(theta)/dx = alpha d2(theta)/dx2

    and the solution is that of Ogata and Banks (1961):

        theta = 1/2 [ erfc((x - v t) / s) + exp(v x / alpha) erfc((x + v t) / s) ]

    with s = 2 sqrt(alpha t).  The second term is evaluated in the equivalent
    form exp(-a**2) erfcx(b), which cannot overflow.
    ``x`` and ``t`` broadcast against each other.
    """
    x, t = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(t, dtype=float))
    with np.errstate(divide="ignore", invalid="ignore"):
        spread = 2.0 * np.sqrt(alpha * t)
        if v == 0.0:
            eta = np.where(t > 0.0, x / spread, np.inf)
            theta = _erfc(np.minimum(eta, 30.0))   # erfc(30) is already 0 in double precision
        else:
            a = np.where(t > 0.0, (x - v * t) / spread, np.inf)
            b = np.where(t > 0.0, (x + v * t) / spread, np.inf)
            a = np.clip(a, -30.0, 30.0)
            theta = 0.5 * (_erfc(a) + np.exp(-a * a) * _erfcx(np.clip(b, 0.0, 1e8)))
    return np.where(x <= 0.0, 1.0, theta)


def heat_front(t, alpha, v=0.0):
    """How far the heat has reached: v t + 2 sqrt(alpha t).

    The first term is the distance it has been carried, the second the
    distance it has spread.  Without flow this is the usual penetration
    depth, where theta = erfc(1).
    """
    t = np.asarray(t, dtype=float)
    return v * t + 2.0 * ETA_FRONT * np.sqrt(alpha * t)


def bl_front(t, mu_w):
    """Position of the Buckley-Leverett shock front, v_shock * t."""
    return welge(mu_w)[1] * np.asarray(t, dtype=float)


# ---------------------------------------------------------------------------
# Convection-diffusion solver (eps > 0)
# ---------------------------------------------------------------------------
def solve_bl(mu_w, eps=0.0, *, nx=200, n_out=201, t_end=1.0, length=1.0,
             convect=True, cfl=0.5):
    """Integrate  dS/dt + d f_w(S)/dx = eps * d2S/dx2  on 0 <= x <= ``length``.

    Finite volumes, ``nx`` cells per unit length.  Convection: second-order
    MUSCL upwind fluxes (minmod limiter) with Heun time stepping, so the front
    is not smeared by the scheme.  Diffusion: backward Euler, so there is no
    dx**2 time-step restriction.  With eps > 0 the grid extends past
    ``length`` so the outflow boundary does not disturb the part returned.

    Inlet: water is injected at unit rate, so the total water flux
    f_w - eps * dS/dx equals 1 there and time is exactly the pore volumes
    injected.  With eps = 0 that is the same as holding S at 1 - S_or.

    ``convect=False`` drops the flux term and holds the inlet value instead:
    that is the heat equation with diffusivity ``eps`` and a hot end.

    Returns ``(x, t, S)`` with ``S[i, k] = S_w(x[i], t[k])``.  ``x[0] = 0`` is
    the inlet, the remaining nodes are cell centres.
    """
    dx = 1.0 / nx
    pad = 0.5 if eps > 0.0 else 0.0
    n = int(round((length + pad) * nx))

    # Normalised flux table: one np.interp per evaluation, any Corey exponents.
    th_tab = np.linspace(0.0, 1.0, 2049)
    f_tab = fractional_flow(physical_sat(th_tab), mu_w)
    v_max = float(np.max(np.diff(f_tab) / np.diff(th_tab))) / DS if convect else 0.0

    t_out = np.linspace(0.0, t_end, n_out)
    dt_out = t_out[1] - t_out[0]
    # Without convection nothing limits the step for stability; this keeps the
    # first-order time error of the implicit step small.
    dt_max = cfl * dx / v_max if convect else dt_out / 8.0
    n_sub = max(1, int(math.ceil(dt_out / dt_max)))
    dt = dt_out / n_sub

    if eps > 0.0:
        # (I - dt*eps*L) theta_new = theta + dt*eps*b.  L is the second
        # difference with zero gradient at the far end.  At the inlet face it
        # has zero diffusive flux when water is injected at a fixed rate (the
        # whole inflow is the convective term), or theta = 1 for the heat
        # problem, in which case b carries that value.
        r = dt * eps / dx ** 2
        lap = np.zeros((n, n))
        i = np.arange(n)
        lap[i, i] = -2.0
        lap[i[:-1], i[:-1] + 1] = 1.0
        lap[i[1:], i[1:] - 1] = 1.0
        lap[0, 0] = -1.0 if convect else -3.0
        lap[-1, -1] = -1.0
        implicit = np.linalg.inv(np.eye(n) - r * lap)
        # Entries far from the diagonal decay to denormal numbers, which are
        # very slow to multiply; they are far below round-off, so drop them.
        implicit[np.abs(implicit) < 1e-15] = 0.0
        source = 0.0 if convect else implicit[:, 0] * (2.0 * r)
    scale = dt / (DS * dx)

    ghost = np.empty(n + 2)
    dflux = np.empty(n)

    def advance(th):
        """One forward-Euler convection step."""
        ghost[1:-1] = th
        ghost[0], ghost[-1] = th[0], th[-1]
        d = np.diff(ghost)
        a, b = d[:-1], d[1:]
        slope = np.where(a * b > 0.0, np.where(np.abs(a) < np.abs(b), a, b), 0.0)
        flux = np.interp(th + 0.5 * slope, th_tab, f_tab)   # f_w' >= 0: upwind is the left state
        dflux[0] = flux[0] - 1.0                             # f_w = 1 enters at the inlet
        dflux[1:] = flux[1:] - flux[:-1]
        return th - scale * dflux

    theta = np.zeros(n)
    out = np.empty((n + 1, n_out))
    out[1:, 0] = theta
    for k in range(1, n_out):
        for _ in range(n_sub):
            if convect:
                theta = 0.5 * (theta + advance(advance(theta)))
            if eps > 0.0:
                theta = implicit @ theta + source
                theta[theta < 1e-15] = 0.0   # same reason: no denormal tail ahead of the front
        out[1:, k] = theta
    if convect and eps > 0.0:
        out[0] = np.clip(1.5 * out[1] - 0.5 * out[2], 0.0, 1.0)   # inlet value floats: extrapolate
    else:
        out[0] = 1.0

    keep = int(round(length * nx))
    x = np.concatenate(([0.0], (np.arange(keep) + 0.5) * dx))
    return x, t_out, physical_sat(out[:keep + 1])
