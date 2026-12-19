"""Calibrate the PM integrator on synthetic observations, separately by group."""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.special import logsumexp

from .core import TGAL, kappa, membership_probability
from .pm import pm_nodes, sky_basis

_LOG_ODDS = np.log(9.0)
_RELEASE_TPR = (0.50, 0.68, 0.82, 0.90)


def _subset(models, hypotheses):
    names = np.char.strip(models["NAME"].astype(str))
    return models[np.isin(names, hypotheses)]


def _fingerprint(models):
    digest = sha256()
    for name in np.char.strip(models["NAME"].astype(str)):
        digest.update(name.encode() + b"\0")
    for key in ("CENTER_VEC", "PRECISION_MATRIX", "PRECISION_DETERM", "COEFFICIENT"):
        digest.update(np.asarray(models[key], dtype="<f8").tobytes())
    return digest.hexdigest()


@dataclass(frozen=True)
class PMCalibration:
    """Recovery offsets for one measurement configuration at P >= 0.90."""

    hypotheses: tuple
    samples: int
    seed: int
    errors: tuple
    target_tpr: float
    model_hash: str
    scope: str
    report: pd.DataFrame
    ya_field_fpr: float

    @property
    def heldout_tpr(self):
        """Recovery over all accepted validation members for the chosen scope."""
        metric = "ya_tpr" if self.scope == "global" else "pairwise_tpr"
        return float(np.average(self.report[metric], weights=self.report["n_validation"]))

    def priors_for(self, data, models, hypotheses, samples, seed, parallax):
        """Reject silent reuse with different observations, models or sampler."""
        if (samples, seed) != (self.samples, self.seed):
            raise ValueError("PM calibration requires the same sample count and seed")
        if (
            sorted(hypotheses) != sorted(self.hypotheses)
            or _fingerprint(_subset(models, hypotheses)) != self.model_hash
        ):
            raise ValueError("PM calibration requires the same hypotheses and models")
        ea, ed, rho, erv, edist, eplx = self.errors
        if np.any(data[["PSIRA", "PSIDEC", "EPSIRA", "EPSIDEC"]].to_numpy() != 0):
            raise ValueError("PM calibration does not include parallax motion (psi)")
        if not np.allclose(
            data[["EPMRA", "EPMDEC", "PM_CORR"]], [ea, ed, rho], atol=1e-12, rtol=1e-10
        ):
            raise ValueError("PM errors and correlation must match the calibration")
        if (eplx is not None) != parallax:
            raise ValueError("Parallax usage must match the PM calibration")
        for key, error in (("RV", erv), ("DIST", eplx if parallax else edist)):
            obs, sigma = data[[key, "E" + key]].to_numpy(float).T
            if error is None and np.isnan(obs).all():
                continue
            if parallax and key == "DIST":
                sigma = 1000 * sigma / obs**2
            if (
                error is None
                or not np.isfinite(obs).all()
                or not np.allclose(sigma, error, atol=1e-12, rtol=1e-10)
            ):
                raise ValueError(f"{key} availability and error must match the PM calibration")
        offsets = [0.0 if h == "FIELD" else self.report.loc[h, "ln_prior"] for h in hypotheses]
        return np.broadcast_to(offsets, (len(data), len(hypotheses)))


def _simulate(models, count, rng, errors):
    """Draw the model mixture and inject the same measurement errors once."""
    ea, ed, rho, erv, edist, eplx = errors
    weights = np.asarray(models["COEFFICIENT"], dtype=float)
    # Older single Gaussian models may leave COEFFICIENT blank.
    if len(models) == 1:
        weights = np.ones(1)
    if not np.isfinite(weights).all() or (weights < 0).any() or weights.sum() <= 0:
        raise ValueError("Invalid mixture coefficients")
    which = rng.choice(len(models), size=count, p=weights / weights.sum())
    xyzuvw = np.empty((count, 6))
    for j, row in enumerate(models):
        mask = which == j
        xyzuvw[mask] = rng.multivariate_normal(
            row["CENTER_VEC"], np.linalg.inv(row["PRECISION_MATRIX"]), mask.sum()
        )
    pos, vel = xyzuvw[:, :3], xyzuvw[:, 3:]
    dist = np.linalg.norm(pos, axis=1)
    x, y, z = (pos @ TGAL).T
    ra = np.degrees(np.arctan2(y, x)) % 360
    dec = np.degrees(np.arctan2(z, np.hypot(x, y)))
    radial, east, north = sky_basis(ra, dec)
    u, v, w, t = rng.standard_normal((4, count))
    pmra = (east * vel).sum(axis=1) / (kappa * dist) + ea * u
    pmdec = (north * vel).sum(axis=1) / (kappa * dist) + ed * (rho * u + np.sqrt(1 - rho**2) * v)
    data = pd.DataFrame(
        {
            "RA": ra,
            "DEC": dec,
            "PMRA": pmra,
            "PMDEC": pmdec,
            "EPMRA": ea,
            "EPMDEC": ed,
            "PM_CORR": rho,
        }
    )
    if erv is not None:
        data["RV"] = (radial * vel).sum(axis=1) + erv * w
        data["ERV"] = erv
    if edist is not None:
        data["DIST"], data["EDIST"] = dist + edist * t, edist
    if eplx is not None:
        data["PLX"], data["EPLX"] = 1000 / dist + eplx * t, eplx
    # The classifier accepts only positive distances and parallaxes.
    for key in ("DIST", "PLX"):
        if key in data:
            data = data[data[key] > 0]
    return data.reset_index(drop=True)


def calibrate_pm(
    hypotheses,
    *,
    epmra,
    epmdec,
    pm_corr=0.0,
    erv=None,
    edist=None,
    eplx=None,
    samples=256,
    seed=0,
    n_calibration=4096,
    n_validation=4096,
    target_tpr=0.90,
    scope="pairwise",
    custom_models=None,
):
    """Fit one log prior per association against FIELD at a 90% threshold.

    Pass scalar uncertainties in mas/yr, km/s, pc or mas. Omit missing
    observables. Use target_tpr="release" for the four mode-specific goals.
    scope="pairwise" matches the release convention of each group vs FIELD.
    scope="global" calibrates YA_PROB over all simulated members in the
    selected groups, using a common log odds shift after the pairwise fit.
    Neither the validation sample nor FIELD controls set either threshold.
    """
    pm_nodes(samples, seed)
    if scope not in ("pairwise", "global"):
        raise ValueError('scope must be "pairwise" or "global"')
    if isinstance(hypotheses, (str, bytes)):
        hypotheses = [hypotheses]
    names = [
        str(h, "utf8").strip().upper() if isinstance(h, bytes) else str(h).strip().upper()
        for h in hypotheses
    ]
    if "FIELD" not in names:
        names.append("FIELD")
    if any("FIELD" in h and h != "FIELD" for h in names):
        raise ValueError("Calibration requires one FIELD hypothesis")
    if len(set(names)) != len(names) or len(names) < 2:
        raise ValueError("Supply unique hypotheses including at least one association")
    for count in (n_calibration, n_validation):
        if not isinstance(count, (int, np.integer)) or count < 2:
            raise ValueError("Calibration and validation counts must be integers >= 2")
    errors = (epmra, epmdec, pm_corr, erv, edist, eplx)
    if any(not np.isscalar(v) for v in errors if v is not None):
        raise ValueError("Calibration requires one scalar error configuration at a time")
    if (
        not np.isfinite(errors[:3]).all()
        or min(epmra, epmdec) < 0
        or abs(pm_corr) > 1
        or any(v is not None and (not np.isfinite(v) or v <= 0) for v in errors[3:])
        or (edist is not None and eplx is not None)
    ):
        raise ValueError("Invalid errors or correlation. Supply at most one of edist and eplx")
    mode = int(erv is not None) + 2 * int(edist is not None or eplx is not None)
    if target_tpr == "release":
        target_tpr = _RELEASE_TPR[mode]
    if not isinstance(target_tpr, (float, int, np.number)) or not 0 < target_tpr < 1:
        raise ValueError("target_tpr must be between zero and one")
    if custom_models is None:
        custom_models = Table.read(Path(__file__).parent / "data" / "banyan_sigma_parameters.fits")
    models = _subset(custom_models, names)
    missing = set(names) - set(np.char.strip(models["NAME"].astype(str)))
    if missing:
        raise ValueError(f"Missing models for {sorted(missing)}")

    def evidence(data, groups):
        # No release priors or posterior averaging. The normalization cancels
        # identically in each group-minus-FIELD log likelihood ratio.
        scores = membership_probability(
            stars_data=data,
            custom_models=models,
            hypotheses=groups + ["FIELD"],
            use_dist=edist is not None,
            use_plx=eplx is not None,
            use_rv=erv is not None,
            unit_priors=True,
            lnp_only=True,
            pm_mc_samples=samples,
            pm_mc_seed=seed,
        )
        ratios = scores[:, :-1] - scores[:, -1:]
        if not np.isfinite(ratios).all():
            raise ValueError("Nonfinite Monte Carlo calibration scores")
        return ratios

    groups = [h for h in names if h != "FIELD"]
    streams = np.random.SeedSequence(seed).spawn(1 + 2 * len(groups))
    field = _simulate(
        _subset(models, ["FIELD"]), n_validation, np.random.default_rng(streams[0]), errors
    )
    if len(field) < 2:
        raise ValueError("Too few valid simulated FIELD observations")
    controls = evidence(field, groups)
    records = []
    joint_train = []
    joint_test = []
    for j, group in enumerate(groups):
        selected = _subset(models, [group])
        train = _simulate(
            selected, n_calibration, np.random.default_rng(streams[2 * j + 1]), errors
        )
        test = _simulate(selected, n_validation, np.random.default_rng(streams[2 * j + 2]), errors)
        if min(len(train), len(test)) < 2:
            raise ValueError("Too few valid simulated observations for calibration")
        # Pairwise calibration only needs the generating group and FIELD.
        # A joint run also scores all other associations on each member.
        joint = scope == "global"
        scores = evidence(pd.concat([train, test], ignore_index=True), groups if joint else [group])
        if joint:
            joint_train.append(scores[: len(train)])
            joint_test.append(scores[len(train) :])
        ratio = scores[:, j if joint else 0]
        cut = np.quantile(ratio[: len(train)], 1 - target_tpr)
        holdout = ratio[len(train) :]
        old = (
            np.atleast_1d(selected["LN_PRIOR"][0]) if "LN_PRIOR" in selected.colnames else [np.nan]
        )
        original = old[mode if len(old) > 1 else 0]
        records.append(
            {
                "association": group,
                "ln_prior": _LOG_ODDS - cut,
                "n_calibration": len(train),
                "n_validation": len(test),
                "pairwise_tpr": np.mean(holdout >= cut),
                "original_prior_tpr": np.mean(holdout + original >= _LOG_ODDS)
                if np.isfinite(original)
                else np.nan,
                "pairwise_fpr": np.mean(controls[:, j] >= cut),
                "n_field": len(field),
            }
        )
    report = pd.DataFrame(records).set_index("association")
    if scope == "global":
        # BANYAN projects the evidence-weighted group priors onto FIELD.
        # Its YA log odds therefore equal logsumexp(ratio_i + prior_i).
        report["pairwise_ln_prior"] = report["ln_prior"]
        offsets = report["ln_prior"].to_numpy()
        pooled = logsumexp(np.concatenate(joint_train) + offsets, axis=1)
        shift = _LOG_ODDS - np.quantile(pooled, 1 - target_tpr)
        offsets = offsets + shift
        report["ln_prior"] = offsets
        report["ya_tpr"] = [
            np.mean(logsumexp(v + offsets, axis=1) >= _LOG_ODDS) for v in joint_test
        ]
    ya_field = logsumexp(controls + report["ln_prior"].to_numpy(), axis=1)
    return PMCalibration(
        tuple(names),
        samples,
        seed,
        errors,
        target_tpr,
        _fingerprint(models),
        scope,
        report,
        float(np.mean(ya_field >= _LOG_ODDS)),
    )
