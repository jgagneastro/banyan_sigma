"""Proper motion marginalization for a single BANYAN Sigma component."""

import numpy as np
import pandas as pd
from scipy.special import logsumexp, ndtri, stdtrit
from scipy.stats import qmc

from .core import (
    TGAL,
    banyan_sigma_solve_multivar,
    equatorial_galactic,
    kappa,
    solver_output_columns,
)


def pm_nodes(samples, seed):
    """Common randomized quasi-Monte Carlo nodes, independent of batch order."""
    if not isinstance(samples, (int, np.integer)) or samples < 16 or samples & (samples - 1):
        raise ValueError("pm_mc_samples must be a power of two of at least 16")
    if not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("pm_mc_seed must be a nonnegative integer")
    u = qmc.Sobol(3, scramble=True, seed=int(seed)).random_base2(int(samples).bit_length() - 1)
    u = np.clip(u, 1.0e-10, 1.0 - 1.0e-10)
    # A Student t with six degrees of freedom covers tails around the
    # proposals in log distance. The other two coordinates draw the PM
    # conditional on distance for kinematic summaries.
    return stdtrit(6, u[:, 0]), ndtri(u[:, 1:])


def sky_basis(ra, dec):
    """Galactic unit vectors along the line of sight, east and north."""
    ra, dec = np.radians([ra, dec])
    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)
    radial = np.column_stack((ca * cd, sa * cd, sd)) @ TGAL.T
    east = np.column_stack((-sa, ca, np.zeros_like(sa))) @ TGAL.T
    north = np.column_stack((-ca * sd, -sa * sd, cd)) @ TGAL.T
    return radial, east, north


def _design(data, model):
    """Whiten the residual Omega*rv + (Gamma + B*z)*d - tau, integrate RV.

    z has two independent standard normal coordinates. B includes the Cholesky
    factor of the measured PM covariance, including singular error ellipses.
    """
    ra, dec, ma, md, ea, ed, rho = (
        data[["RA", "DEC", "PMRA", "PMDEC", "EPMRA", "EPMDEC", "PM_CORR"]].to_numpy(float).T
    )
    radial, east, north = sky_basis(ra, dec)
    gl, gb = np.radians(equatorial_galactic(ra, dec))
    # Use the same positional transform as the reference solver.
    rows = np.zeros((len(data), 5, 8))
    rows[:, 0, 3:6] = radial
    rows[:, 1, :3] = np.column_stack((np.cos(gb) * np.cos(gl), np.cos(gb) * np.sin(gl), np.sin(gb)))
    rows[:, 1, 3:6] = kappa * (ma[:, None] * east + md[:, None] * north)
    rows[:, 2, 3:6] = kappa * (ea[:, None] * east + (rho * ed)[:, None] * north)
    rows[:, 3, 3:6] = kappa * (ed * np.sqrt(1 - rho**2))[:, None] * north
    rows[:, 4, :6] = model["CENTER_VEC"]
    rows[:, 4, 3:6] += kappa * (
        data["PSIRA"].to_numpy()[:, None] * east + data["PSIDEC"].to_numpy()[:, None] * north
    )
    rows[:, :, :6] = rows[:, :, :6] @ np.linalg.cholesky(model["PRECISION_MATRIX"])
    for i, key in enumerate(("RV", "DIST")):
        obs, err = data[[key, "E" + key]].to_numpy(float).T
        valid = np.isfinite(obs) & np.isfinite(err)
        inv = 1 / np.maximum(err[valid], 1e-3)
        rows[valid, i, 6 + i] = inv
        rows[valid, 4, 6 + i] = obs[valid] * inv
    omega = rows[:, :1]
    norm = omega @ omega.transpose(0, 2, 1)
    residual = rows[:, 1:]
    residual -= (residual @ omega.transpose(0, 2, 1)) / norm * omega
    return residual, 0.5 * np.log(model["PRECISION_DETERM"] / norm[:, 0, 0])


def _project(rows):
    """Rotate the standard normal PM offsets into independent directions."""
    a, b, t = rows[:, 0], rows[:, 1:3], rows[:, 3]
    rotation, s, axes = np.linalg.svd(b, full_matrices=False)
    # A zero singular value supplies no PM freedom. Leave that direction in
    # the fixed part of the quadratic (important for rank-one ellipses).
    s[s <= np.finfo(float).eps * 8 * s[:, :1]] = 0.0
    axes *= (s != 0)[:, :, None]
    ac = (axes @ a[:, :, None])[:, :, 0]
    tc = (axes @ t[:, :, None])[:, :, 0]
    av = a - (ac[:, None] @ axes)[:, 0]
    tv = t - (tc[:, None] @ axes)[:, 0]
    p = (av * av).sum(axis=1)
    h = (av * tv).sum(axis=1)
    fixed = ((tv - (h / p)[:, None] * av) ** 2).sum(axis=1)
    return rotation, s, ac, tc, p, h, fixed


def _proposal(s, a, b, p, h):
    """Find proposals starting from both tight and unconstrained PM limits."""
    precision = np.column_stack((p + (a * a).sum(axis=1), p))
    linear = np.column_stack((h + (a * b).sum(axis=1), h))
    root = np.hypot(linear, np.sqrt(20 * precision))
    d = 10 / (root + np.abs(linear)) + np.maximum(linear, 0) / precision
    # Allow a second maximum behind the spatial peak. A large velocity
    # residual can favour this solution even on the opposite side of the sky.
    d[:, 1] += np.sqrt((b * b).sum(axis=1) / p)
    x = np.log(d)
    p, h = p[:, None], h[:, None]
    # A bounded Newton search need not find an exact optimum. It selects
    # sampling locations only. The full density is used in the integral.
    for _ in range(16):
        d = np.exp(x)
        # Gradient and negative curvature of the density in log distance.
        g = 5 - (p * d - h) * d
        k = (2 * p * d - h) * d
        for j in range(2):
            sd2 = (s[:, j, None] * d) ** 2
            v = 1 + sd2
            f = sd2 / v
            ad = a[:, j, None] * d
            r = (ad - b[:, j, None]) / np.sqrt(v)
            dr = ad / np.sqrt(v) - f * r
            g -= f + r * dr
            k += 2 * f * (1 - f) + dr**2 + r * ((1 - 2 * f) * dr - f * (1 - f) * r)
        x += np.clip(g / np.maximum(k, 1), -1, 1)
    return x, 1 / np.sqrt(np.maximum(k, 2))


def _integrate(data, model, nodes, summaries=True):
    rows, lognorm = _design(data, model)
    rotation, s, a, b, p, h, fixed = _project(rows)
    loc, scale = _proposal(s, a, b, p, h)
    base, normal = nodes
    # Equal allocations to both proposals, with the full mixture in the
    # denominator. This also covers a second, distant FIELD peak.
    x = np.concatenate(
        [loc[:, j, None] + scale[:, j, None] * part for j, part in enumerate(np.split(base, 2))],
        axis=1,
    )

    def proposal(j):
        width = scale[:, j, None]
        return -np.log(width) - 3.5 * np.log1p(((x - loc[:, j, None]) / width) ** 2 / 6)

    log_q = np.logaddexp(proposal(0), proposal(1)) + np.log(15 / (32 * np.sqrt(6)))
    d = np.exp(x)
    # At fixed distance the PM integrals are Gaussian. The variance and
    # determinant terms below account for the errors exactly once.
    chi2 = p[:, None] * (d - (h / p)[:, None]) ** 2
    if summaries:
        z = np.empty((len(data), len(base), 2))
    for j in range(2):
        sd = s[:, j, None] * d
        var = 1 + sd**2
        delta = b[:, j, None] - a[:, j, None] * d
        chi2 += delta**2 / var + np.log(var)
        if summaries:
            z[:, :, j] = sd * delta / var + normal[:, j] / np.sqrt(var)
    # The Jacobian d**4 dd becomes exp(5*x) dx with x = log(d).
    terms = 5 * x - 0.5 * chi2 - log_q
    total = logsumexp(terms, axis=1)
    # Preserve the zero-error solver's normalization of the d**4 integral.
    ln_p = lognorm - 0.5 * fixed + total - np.log(len(base)) + 2.5 * np.log(2) - np.log(24)
    if not summaries:
        return ln_p, None, None
    return ln_p, z @ rotation.transpose(0, 2, 1), np.exp(terms - total[:, None])


def _solve_draws(data, model, z):
    """Solve at the latent proper motions, with no extra PM inflation."""
    draws = z.shape[1]

    def repeat(key):
        return np.repeat(data[key].to_numpy(float), draws)

    x, y = z.reshape(-1, 2).T
    rho = repeat("PM_CORR")
    ma = repeat("PMRA") + repeat("EPMRA") * x
    md = repeat("PMDEC") + repeat("EPMDEC") * (rho * x + np.sqrt(1 - rho**2) * y)
    zero = np.zeros_like(ma)
    return banyan_sigma_solve_multivar(
        repeat("RA"),
        repeat("DEC"),
        ma,
        md,
        zero,
        zero,
        precision_matrix=model["PRECISION_MATRIX"],
        center_vec=model["CENTER_VEC"],
        precision_matrix_determinant=model["PRECISION_DETERM"],
        rv_measured=repeat("RV"),
        rv_error=repeat("ERV"),
        dist_measured=repeat("DIST"),
        dist_error=repeat("EDIST"),
        psira=repeat("PSIRA"),
        psidec=repeat("PSIDEC"),
        psira_error=zero,
        psidec_error=zero,
    )


def _summaries(data, model, z, weights):
    """Average the ordinary zero-error solutions using posterior draw weights."""
    n, draws = weights.shape
    values = _solve_draws(data, model, z)
    result = {}
    for key in solver_output_columns[1:]:
        v = values[key].to_numpy().reshape(n, draws)
        if key.startswith("E"):
            parent = key[1:]
            delta = values[parent].to_numpy().reshape(n, draws) - result[parent][:, None]
            result[key] = np.sqrt(np.sum(weights * (v**2 + delta**2), axis=1))
        else:
            result[key] = np.sum(weights * v, axis=1)
    return result


def solve_pm(data, model, nodes, lnp_only):
    """Bound temporary storage independently of catalogue length."""
    chunk = max(1, (131072 if lnp_only else 16384) // len(nodes[0]))
    exact = (data["EPMRA"].to_numpy() == 0) & (data["EPMDEC"].to_numpy() == 0)
    if np.any(exact):
        # Avoid numerical integration noise when there is nothing to sample.
        result = _solve_draws(data.iloc[exact], model, np.zeros((exact.sum(), 1, 2)))
        if lnp_only:
            result = result[["LN_P"]]
        if exact.all():
            return result
        sampled = solve_pm(data.iloc[~exact], model, nodes, lnp_only)
        result.index, sampled.index = np.flatnonzero(exact), np.flatnonzero(~exact)
        return pd.concat([result, sampled]).sort_index()
    parts = []
    for start in range(0, len(data), chunk):
        batch = data.iloc[start : start + chunk]
        ln_p, z, weights = _integrate(batch, model, nodes, not lnp_only)
        result = {"LN_P": ln_p}
        if not lnp_only:
            result.update(_summaries(batch, model, z, weights))
        parts.append(pd.DataFrame(result))
    return pd.concat(parts, ignore_index=True)
