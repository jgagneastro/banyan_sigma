"""Independent integrations, classifier invariants and held-out recovery tests."""

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table, vstack
from scipy.integrate import quad

import banyan_sigma
from banyan_sigma import calibrate_pm, membership_probability
from banyan_sigma.calibration import _simulate
from banyan_sigma.core import TGAL, equatorial_galactic, kappa

STAR = {"ra": 166.1, "dec": -34.5, "pmra": -64.0, "pmdec": -18.0}
ERRORS = {"epmra": 30.0, "epmdec": 20.0, "pm_corr": -0.35}


@pytest.fixture(scope="module")
def models():
    table = Table.read(Path(banyan_sigma.__file__).parent / "data/banyan_sigma_parameters.fits")
    return table[np.isin(table["NAME"].astype(str), ["TWA", "BPMG", "FIELD"])]


def _row(table, name):
    return table[table["NAME"].astype(str) == name]


def _reference(component, errors, extra):
    """Deterministic quadrature in velocity space, independent of the MC kernel.

    Add PM covariance in UVW at every distance. Integrate out RV by projecting
    into the tangent plane, or add its measured variance in the radial axis.
    Constants common to both hypotheses cancel in the odds.
    """
    ra, dec = np.radians([STAR["ra"], STAR["dec"]])
    east = TGAL @ [-np.sin(ra), np.cos(ra), 0.0]
    north = TGAL @ [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    radial = np.cross(east, north)
    tangents = np.column_stack((east, north))
    gl, gb = np.radians(equatorial_galactic(STAR["ra"], STAR["dec"]))
    direction = np.array([np.cos(gb) * np.cos(gl), np.cos(gb) * np.sin(gl), np.sin(gb)])
    a, b = errors["epmra"], errors["epmdec"]
    cross = a * b * errors["pm_corr"]
    pm_cov = tangents @ [[a * a, cross], [cross, b * b]] @ tangents.T
    v = tangents @ [STAR["pmra"], STAR["pmdec"]]
    cov = np.array(component["COVARIANCE_MATRIX"])
    center = np.array(component["CENTER_VEC"])
    if "rv" in extra:
        cov[3:, 3:] += extra["erv"] ** 2 * np.outer(radial, radial)
    else:
        projection = np.eye(6)[:5]
        projection[3:, 3:] = tangents.T

    def integrand(d):
        matrix = cov.copy()
        matrix[3:, 3:] += (kappa * d) ** 2 * pm_cov
        residual = np.r_[direction * d, kappa * d * v + extra.get("rv", 0) * radial] - center
        if "rv" not in extra:
            residual = projection @ residual
            matrix = projection @ matrix @ projection.T
        chi2 = residual @ np.linalg.solve(matrix, residual)
        if "dist" in extra:
            chi2 += ((d - extra["dist"]) / extra["edist"]) ** 2
        return d**4 * np.exp(-chi2 / 2) / np.sqrt(np.linalg.det(matrix))

    # Split at the measured distance so both tails resolve a narrow peak.
    bounds = [0.0, extra.get("dist", 100.0), np.inf]
    return np.log(
        sum(
            quad(integrand, lo, hi, epsabs=1.0e-30, epsrel=1.0e-9, limit=250)[0]
            for lo, hi in itertools.pairwise(bounds)
        )
    )


@pytest.mark.parametrize(
    "extra",
    [
        {},
        {"rv": 11.0, "erv": 1.0},
        {"dist": 51.0, "edist": 2.0},
        {"rv": 11.0, "erv": 1.0, "dist": 51.0, "edist": 2.0},
    ],
)
@pytest.mark.parametrize("errors", [ERRORS, {"epmra": 150.0, "epmdec": 100.0, "pm_corr": 0.6}])
def test_integrated_odds_against_velocity_space_quadrature(models, errors, extra):
    group = _row(models, "TWA")[:1]
    field = _row(models, "FIELD")[8:9]
    pair = vstack([group, field])
    expected = _reference(group[0], errors, extra) - _reference(field[0], errors, extra)
    scores = membership_probability(
        **STAR,
        **errors,
        **extra,
        unit_priors=True,
        lnp_only=True,
        custom_models=pair,
        pm_mc_samples=4096,
        pm_mc_seed=42,
    )
    np.testing.assert_allclose(scores[0, 0] - scores[0, 1], expected, atol=0.005, rtol=0)


def test_nonzero_correlation_and_singular_pm_errors(models):
    kw = dict(
        **STAR,
        epmra=12.0,
        epmdec=12.0,
        custom_models=models,
        unit_priors=True,
        lnp_only=True,
        pm_mc_samples=512,
    )
    plus = membership_probability(**kw, pm_corr=1.0)
    minus = membership_probability(**kw, pm_corr=-1.0)
    assert not np.allclose(plus, minus)
    for result in (plus, minus):
        assert np.isfinite(result).all()
        np.testing.assert_allclose(np.exp(result).sum(axis=1), 1.0)


def test_mixed_batch_and_summary_parity(models):
    data = pd.DataFrame([{k.upper(): v for k, v in {**STAR, **ERRORS}.items()}] * 3)
    data["EPMRA"] = [0.0, 30.0, 0.0]
    data["EPMDEC"] = [0.0, 20.0, 15.0]
    data["RV"], data["ERV"] = [np.nan, 10.0, 12.0], [np.nan, 1.0, 0.6]
    data["DIST"], data["EDIST"] = [np.nan, np.nan, 55.0], [np.nan, np.nan, 1.0]
    data.index = [2, 77, 85]
    kw = {
        "custom_models": models,
        "stars_data": data,
        "unit_priors": True,
        "use_rv": True,
        "use_dist": True,
        "pm_mc_samples": 256,
        "pm_mc_seed": 17,
    }
    full = membership_probability(**kw)
    logs = membership_probability(**kw, lnp_only=True, ntargets_max=1)
    np.testing.assert_allclose(full["ALL"].values, np.exp(logs), atol=1e-13, rtol=1e-10)
    np.testing.assert_allclose(full["ALL"].sum(axis=1), 1.0)
    assert np.isfinite(full["BPMG"].to_numpy()).all()
    exact = membership_probability(
        **STAR, epmra=0.0, epmdec=0.0, custom_models=models, unit_priors=True, lnp_only=True
    )
    np.testing.assert_array_equal(logs[:1], exact)
    pd.testing.assert_frame_equal(full, membership_probability(**kw, ntargets_max=2))


def test_uncalibrated_warning_and_filtered_scores(models):
    kw = dict(
        **STAR,
        **ERRORS,
        pm_mc_samples=64,
        custom_models=models,
        restrained_distance_range=[1.0e6, 2.0e6],
    )
    with pytest.warns(UserWarning, match="no guaranteed recovery"):
        out = membership_probability(**kw)
    assert out[("ALL", "FIELD")].iat[0] == 1.0
    assert np.isnan(out[("TWA", "D_OPT")].iat[0])
    with pytest.warns(UserWarning):
        scores = membership_probability(**kw, lnp_only=True)
    np.testing.assert_allclose(np.exp(scores), out["ALL"].to_numpy())


def test_invalid_inputs(models):
    kw = dict(**STAR, epmra=5.0, epmdec=6.0, custom_models=models, unit_priors=True)
    for opts in (
        {"pm_mc_samples": 12},
        {"pm_mc_samples": 64, "pm_corr": 1.1},
        {"pm_mc_samples": 64, "pm_corr": np.nan},
        {"pm_mc_seed": -1},
        {"pm_mc_samples": 128, "pm_mc_seed": -1},
        {"pm_corr": 0.5},
    ):
        with pytest.raises(ValueError, match="pm_"):
            membership_probability(**kw, **opts)


def test_pairwise_recovery_on_new_stars(models):
    original = models.copy()
    config = dict(**ERRORS, erv=1.0, eplx=0.25)
    cal = calibrate_pm(
        "TWA",
        **config,
        custom_models=models,
        seed=19,
        samples=128,
        n_calibration=1536,
        n_validation=1024,
    )
    report = cal.report.loc["TWA"]
    assert abs(report.pairwise_tpr - 0.90) < 0.04
    assert report.original_prior_tpr < 0.2
    assert 0 <= cal.ya_field_fpr <= 1
    fresh = _simulate(_row(models, "TWA"), 1024, np.random.default_rng(673), cal.errors)
    values = membership_probability(
        stars_data=fresh,
        custom_models=models,
        use_plx=True,
        use_rv=True,
        pm_calibration=cal,
        lnp_only=True,
    )
    assert abs(np.mean(values[:, 0] >= np.log(0.9)) - 0.90) < 0.04
    np.testing.assert_array_equal(np.array(models["LN_PRIOR"]), np.array(original["LN_PRIOR"]))
    assert len(models.indices) == 0


def test_combined_recovery_on_new_stars(models):
    cal = calibrate_pm(
        ["TWA", "BPMG"],
        **ERRORS,
        custom_models=models,
        scope="global",
        seed=12,
        samples=128,
        n_calibration=1024,
        n_validation=1024,
    )
    rng = np.random.default_rng(101)
    data = pd.concat(
        [_simulate(_row(models, name), 1024, rng, cal.errors) for name in ("TWA", "BPMG")],
        ignore_index=True,
    )
    logs = membership_probability(
        stars_data=data,
        custom_models=models,
        pm_calibration=cal,
        hypotheses=["FIELD", "BPMG", "TWA"],
        lnp_only=True,
    )
    assert abs(np.mean(logs[:, 0] <= np.log(0.1)) - 0.90) < 0.04
    assert abs(cal.report.ya_tpr.mean() - 0.90) < 0.04


def test_release_configuration_and_mismatch_guards(models):
    cal = calibrate_pm(
        "TWA",
        **ERRORS,
        custom_models=models,
        target_tpr="release",
        samples=64,
        n_calibration=512,
        n_validation=512,
    )
    assert cal.target_tpr == 0.5
    assert abs(cal.report.pairwise_tpr.iat[0] - 0.5) < 0.08
    kw = dict(**STAR, **ERRORS, custom_models=models, pm_calibration=cal)
    modified = models.copy()
    modified["CENTER_VEC"][modified["NAME"].astype(str) == "TWA"] += 1.0
    for options in (
        {"epmra": 31.0},
        {"pm_corr": 0.0},
        {"erv": 1.0, "rv": 10.0},
        {"dist": 51.0, "edist": 2.0},
        {"unit_priors": True},
        {"pm_mc_seed": 2},
        {"pm_mc_samples": 128},
        {"hypotheses": ["BPMG", "FIELD"]},
        {"custom_models": modified},
        {"restrained_distance_range": [1, 200]},
    ):
        with pytest.raises(ValueError, match="calibration"):
            membership_probability(**{**kw, **options})


def test_validation_count_has_no_effect_on_fitted_offsets(models):
    options = dict(
        **ERRORS, custom_models=models, scope="global", samples=64, seed=30, n_calibration=512
    )
    first = calibrate_pm(["BPMG", "TWA"], n_validation=128, **options)
    second = calibrate_pm(["BPMG", "TWA"], n_validation=384, **options)
    np.testing.assert_allclose(first.report.ln_prior, second.report.ln_prior, rtol=0, atol=1e-12)
    assert second.report.n_validation.sum() == 768
    assert second.heldout_tpr == pytest.approx(second.report.ya_tpr.mean(), abs=1e-14)


@pytest.mark.parametrize(
    ("measurements", "target"),
    [({"erv": 1.0}, 0.68), ({"edist": 2.0}, 0.82), ({"erv": 1.0, "eplx": 0.1}, 0.90)],
)
def test_release_distance_modes(models, measurements, target):
    cal = calibrate_pm(
        "TWA",
        **ERRORS,
        **measurements,
        custom_models=models,
        samples=64,
        target_tpr="release",
        n_calibration=512,
        n_validation=512,
    )
    assert cal.target_tpr == target
    assert abs(cal.heldout_tpr - target) < 0.08
