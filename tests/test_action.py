import numpy as np
import pytest
from origen.action import Params,action,gradient,finite_difference_gradient,exchange_fields,laplacian_periodic

def test_variational_gradient_matches_finite_difference():
    rng=np.random.default_rng(123); x=0.08*rng.normal(size=(4,9)); p=Params()
    assert np.max(np.abs(gradient(x,p)-finite_difference_gradient(x,p,1e-6))) < 2e-6

def test_action_finite_and_shape_validation():
    x=np.zeros((4,8)); assert np.isfinite(action(x))
    with pytest.raises(ValueError): action(np.zeros((3,8)))

def test_exchange_is_not_assumed_to_be_symmetry():
    x=np.array([[1.,2.,3.],[2.,1.,0.],[.2,.3,.4],[0.,0.,0.]])
    assert not np.allclose(action(x),action(exchange_fields(x)))

def test_polarity_pairing_invariant_for_q_sigma_joint_flip():
    rng=np.random.default_rng(9); x=rng.normal(size=(4,12))*.1
    p=Params(sigma=1); xp=x.copy(); xp[2]*=-1
    pm=Params(sigma=-1)
    assert action(x,p)==pytest.approx(action(xp,pm),rel=1e-12,abs=1e-12)

def test_periodic_laplacian_annihilates_constants():
    assert np.allclose(laplacian_periodic(np.ones(7)),0)
