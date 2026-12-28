from dataclasses import dataclass
from numbers import Real

import numpy as np

from .dvm import Solution, _naca, camberline


@dataclass(frozen=True)
class GroundSolution(Solution):
    cl_free: float
    U_inf: float
    cl_ref: float | None = None

    def velocity(self, x, y):
        """Air velocity above the wall, away from the point vortices."""
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        if np.any(y < 0) or not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError("Use finite coordinates with y >= 0")
        dx = x[..., None] - self.x_vort
        dy = y[..., None] - self.y_vort
        dy_img = y[..., None] + self.y_vort
        dist = dx**2 + dy**2
        if np.any(dist == 0):
            raise ValueError("Velocity is singular at a vortex")
        real = self.gamma / (2*np.pi*dist)
        image = -self.gamma / (2*np.pi*(dx**2 + dy_img**2))
        u = self.U_inf + np.sum(dy*real + dy_img*image, axis=-1)
        v = -np.sum(dx*(real + image), axis=-1)
        return u, v


def _rotate(x, y, alpha, c, h_qcp):
    # Keep the trailing edge at x = c. The quarter-chord reference lies on the chord.
    X = c + (x - c)*np.cos(alpha) + y*np.sin(alpha)
    Y = h_qcp - (x - 0.25*c)*np.sin(alpha) + y*np.cos(alpha)
    return X, Y


def _outline(series, alpha, c, h_qcp):
    x, yc, dx, dy = _naca(series, 2048, c)
    upper = _rotate(x - dx, yc + dy, alpha, c, h_qcp)
    lower = _rotate(x + dx, yc - dy, alpha, c, h_qcp)
    return upper, lower


def ground_effect(series, alpha_deg, h_qcp, panels=25, *, c=1., U_inf=1., rho=1., cl_ref=None):
    """Steady section above a slip wall. h_qcp and c have the same units.

    cl_ref optionally prescribes free-air lift coefficient at this incidence.
    cl_free always reports the unconstrained camber-line result.
    """
    if cl_ref is not None and (isinstance(cl_ref, bool) or not isinstance(cl_ref, Real)
                               or not np.isfinite(cl_ref)):
        raise ValueError("cl_ref must be a finite free-air lift coefficient")
    if (isinstance(h_qcp, bool) or not isinstance(h_qcp, Real)
            or not np.isfinite(h_qcp) or h_qcp <= 0):
        raise ValueError("h_qcp must be a positive, finite height")

    free = camberline(series, alpha_deg, panels, c=c, U_inf=U_inf, rho=rho)
    alpha = np.deg2rad(alpha_deg)
    upper, lower = _outline(series, alpha, c, h_qcp)
    if min(upper[1].min(), lower[1].min()) <= 1e-7*c:
        raise ValueError("The section touches or crosses the ground. Increase h_qcp.")

    x_panel, y_panel = _rotate(free.x_panel, free.y_panel, alpha, c, h_qcp)
    x_vort, y_vort = _rotate(free.x_vort, free.y_vort, alpha, c, h_qcp)
    x_coll, y_coll = _rotate(free.x_coll, free.y_coll, alpha, c, h_qcp)
    dx, dy = np.diff(free.x_panel), np.diff(free.y_panel)
    s = np.hypot(dx, dy)
    nx = (dx*np.sin(alpha) - dy*np.cos(alpha))/s
    ny = (dx*np.cos(alpha) + dy*np.sin(alpha))/s

    # Rigid rotation preserves the real-vortex influence matrix.
    x_dist = x_coll[:, None] - x_vort
    y_dist = y_coll[:, None] + y_vort
    dist = x_dist**2 + y_dist**2
    G_img = (y_dist*nx[:, None] - x_dist*ny[:, None]) / (2*np.pi*dist)
    G = free.G - G_img
    R = -U_inf*nx
    if cl_ref is not None:
        # Mondal (2013), Eqs. 4.1–4.4. The least-norm correction to R
        # is parallel to w, where w.T @ G_free = 1.T.
        w = np.linalg.solve(free.G.T, np.ones(panels))
        delta = 0.5*U_inf*c*(cl_ref - free.cl)
        R = R + w*(delta/(w @ w))
    gamma = np.linalg.solve(G, R)

    # Exclude the real vortex's self term, retain its own image.
    dx = x_vort[:, None] - x_vort
    dy = y_vort[:, None] - y_vort
    dy_img = y_vort[:, None] + y_vort
    dist = dx**2 + dy**2
    np.fill_diagonal(dist, np.inf)
    u_real = (dy/dist) @ gamma / (2*np.pi)
    u_img = -(dy_img/(dx**2 + dy_img**2)) @ gamma / (2*np.pi)
    panel_lift = rho*gamma*(U_inf + u_real + u_img)
    panel_cl = panel_lift / (0.5*rho*U_inf**2*c)
    return GroundSolution(float(panel_cl.sum()), float(panel_lift.sum()), gamma, panel_cl,
                          x_panel, y_panel, x_vort, y_vort, x_coll, y_coll, G, R,
                          free.cl, U_inf, cl_ref)
