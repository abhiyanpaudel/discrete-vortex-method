from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np


@dataclass(frozen=True)
class Solution:
    cl: float
    lift: float
    gamma: np.ndarray
    panel_cl: np.ndarray
    x_panel: np.ndarray
    y_panel: np.ndarray
    x_vort: np.ndarray
    y_vort: np.ndarray
    x_coll: np.ndarray
    y_coll: np.ndarray
    G: np.ndarray
    R: np.ndarray


def _naca(series, n, c):
    if not isinstance(series, str) or len(series) != 4 or not series.isascii() or not series.isdigit():
        raise ValueError('Use a four-digit NACA string, e.g. "0012".')
    m, p, t = int(series[0])/100, int(series[1])/10, int(series[2:])/100
    if bool(m) != bool(p):
        raise ValueError("A symmetric section starts with 00. A cambered section needs 0 < p < 1.")

    theta = np.linspace(0, np.pi, n + 1)
    x = 0.5*(1 - np.cos(theta))
    a = m / np.where(x < p, p, 1 - p)**2
    yc = m - a*(x - p)**2
    yc[[0, -1]] = 0.
    beta = np.arctan(2*a*(p - x))
    yt = 5*t*(0.2969*np.sqrt(x) - 0.1260*x - 0.3516*x**2
              + 0.2843*x**3 - 0.1036*x**4)
    yt[-1] = 0.
    return c*x, c*yc, c*yt*np.sin(beta), c*yt*np.cos(beta)


def camberline(series, alpha_deg, panels=50, *, c=1., U_inf=1., rho=1., placement="camber"):
    """Free-air solution. Positive circulation is clockwise. Lift is per unit span."""
    if isinstance(panels, bool) or not isinstance(panels, Integral) or panels < 1:
        raise ValueError("panels must be a positive integer")
    for value in (alpha_deg, c, U_inf, rho):
        if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
            raise ValueError("Use finite real inputs")
    if min(c, U_inf, rho) <= 0:
        raise ValueError("c, U_inf and rho must be positive")
    if placement not in ("camber", "matlab"):
        raise ValueError('placement must be "camber" or "matlab"')

    x, yc, offset, _ = _naca(series, panels, c)
    # dvm_camberline.m pairs upper-surface x with camber height.
    x_panel = x if placement == "camber" else x - offset
    y_panel = yc
    dx, dy = np.diff(x_panel), np.diff(y_panel)
    s = np.hypot(dx, dy)
    nx, ny = -dy/s, dx/s

    x_vort = x_panel[:-1] + 0.25*dx
    y_vort = y_panel[:-1] + 0.25*dy
    x_coll = x_panel[:-1] + 0.75*dx
    y_coll = y_panel[:-1] + 0.75*dy

    x_dist = x_coll[:, None] - x_vort
    y_dist = y_coll[:, None] - y_vort
    dist = x_dist**2 + y_dist**2
    num = y_dist*nx[:, None] - x_dist*ny[:, None]
    G = num / (2*np.pi*dist)

    alpha = np.deg2rad(alpha_deg)
    R = -U_inf*(np.cos(alpha)*nx + np.sin(alpha)*ny)
    gamma = np.linalg.solve(G, R)

    panel_lift = rho*U_inf*gamma
    lift = panel_lift.sum()
    panel_cl = panel_lift / (0.5*rho*U_inf**2*c)
    cl = panel_cl.sum()
    return Solution(float(cl), float(lift), gamma, panel_cl, x_panel, y_panel,
                    x_vort, y_vort, x_coll, y_coll, G, R)
