import numpy as np
import pytest
from origen.action import Params, action, gradient, finite_difference_gradient, exchange_fields


def random_fields(seed=0, n=7, scale=0.12):
    return scale * np.random.default_rng(seed).normal(size=(4, n))


def quartic_boundedness_margin(p):
    return 4.0 * ((p.u_e / 4.0) * (p.lam_q / 4.0) * (p.u_i / 4.0) ** 2) ** 0.25


def test_gradient_matches_finite_difference_across_seeds_and_sizes():
    p = Params()
    for seed, n in [(0, 3), (1, 5), (2, 8), (11, 13)]:
        x = random_fields(seed, n)
        err = np.max(np.abs(gradient(x, p) - finite_difference_gradient(x, p, 2e-6)))
        assert err < 3e-6


def test_gradient_is_translation_equivariant_on_periodic_lattice():
    x = random_fields(17, 11)
    shifted = np.roll(x, 3, axis=1)
    assert action(shifted) == pytest.approx(action(x), abs=1e-12)
    assert np.allclose(gradient(shifted), np.roll(gradient(x), 3, axis=1), atol=1e-12)


def test_joint_q_and_branch_flip_is_exact_symmetry():
    x = random_fields(19, 9)
    xp = x.copy()
    xp[2] *= -1
    assert action(xp, Params(sigma=-1)) == pytest.approx(action(x, Params(sigma=1)), abs=1e-12)


def test_field_exchange_is_not_declared_a_symmetry():
    x = random_fields(23, 9)
    assert not np.isclose(action(x), action(exchange_fields(x)), rtol=1e-10, atol=1e-12)


def test_default_quartic_potential_has_sufficient_boundedness_margin():
    p = Params()
    assert abs(p.g) < quartic_boundedness_margin(p)


def test_invalid_parameters_are_rejected():
    with pytest.raises(ValueError):
        action(np.zeros((4, 5)), Params(z_e=0))
    with pytest.raises(ValueError):
        action(np.zeros((4, 5)), Params(sigma=0))
    with pytest.raises(ValueError):
        action(np.zeros((4, 5)), Params(g=float('nan')))


def test_nonfinite_fields_are_rejected():
    x = np.zeros((4, 5))
    x[0, 2] = np.inf
    with pytest.raises(ValueError):
        action(x)
