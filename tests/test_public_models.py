from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

import banyan_sigma
from banyan_sigma import membership_probability


def test_bundled_model_set():
    path = Path(banyan_sigma.__file__).parent / "data" / "banyan_sigma_parameters.fits"
    assert fits.getval(path, "BSMDID") == 32
    header = fits.getheader(path)
    assert header["VERSION"] == "32.2"
    assert header["DOI"] == "10.5281/zenodo.25459045"
    assert [header[k] for k in ("PM", "PMRV", "PMPLX", "PMRVPLX")] == [.50, .68, .82, .90]
    assert fits.getval(path, "NASSOC") == 7996
    models = Table.read(path)
    names = np.char.strip(models["NAME"].astype(str))
    assert {"PISMG", "SIR", "UMAMG", "CASTAU", "CUMA"}.isdisjoint(names)
    assert "UMA" in names
    assert np.sum(names == "FIELD") == 10
    assert np.sum(names != "FIELD") == 12027
    assert len(np.unique(names)) == 7997
    assert np.isfinite(models["CENTER_VEC"]).all()
    assert (np.linalg.eigvalsh(models["COVARIANCE_MATRIX"]) > 0).all()


@pytest.mark.parametrize("rv", [False, True])
@pytest.mark.parametrize("distance", [False, True])
def test_default_catalogue_classifies_star(rv, distance):
    extra = {}
    if rv:
        extra.update(rv=[11.0], erv=[0.4])
    if distance:
        extra.update(dist=[51.0], edist=[1.0])
    values = membership_probability(
        ra=[166.1], dec=[-34.5], pmra=[-64.0], pmdec=[-18.0],
        epmra=[0.3], epmdec=[0.3],
        hypotheses=np.array(["TWA", "ABDMG", "FIELD"]),
        lnp_only=True,
        **extra,
    )
    assert values.shape == (1, 3)
    assert np.isfinite(values).all()
