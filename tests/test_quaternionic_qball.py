import numpy as np
from origen.action import Params
from experiments.run_quaternionic_qball import (
    qball_energy_and_grad,
    full_u1_action_and_grad,
    evolve_qball_hamiltonian,
)


def test_qball_energy_gradient_matches_fd():
    p = Params()
    h = 0.5
    rng = np.random.default_rng(5)
    rp = np.abs(0.3 * rng.normal(size=(2, 16))) + 0.1
    _, g_ana, _ = qball_energy_and_grad(rp, Q=5.0, h=h, p=p, beta=0.8, lam_a=0.15)
    eps = 1e-6
    g_fd = np.zeros_like(rp)
    for idx in np.ndindex(rp.shape):
        xp = rp.copy(); xm = rp.copy()
        xp[idx] += eps; xm[idx] -= eps
        ep, _, _ = qball_energy_and_grad(xp, Q=5.0, h=h, p=p, beta=0.8, lam_a=0.15)
        em, _, _ = qball_energy_and_grad(xm, Q=5.0, h=h, p=p, beta=0.8, lam_a=0.15)
        g_fd[idx] = (ep - em) / (2.0 * eps)
    assert np.max(np.abs(g_ana - g_fd)) < 1e-8


def test_u1_symplectic_conserves_energy_and_charge():
    p = Params()
    h = 0.5
    N = 32
    xg = np.arange(N) * h
    rho = 0.5 * np.exp(-0.5 * ((xg - 8.0) / 2.0) ** 2)
    phi = 0.3 * np.exp(-0.5 * ((xg - 8.0) / 2.0) ** 2)
    x0 = np.stack([rho, np.zeros(N), phi])
    v0 = np.stack([np.zeros(N), 0.4 * rho, np.zeros(N)])
    out = evolve_qball_hamiltonian(x0, v0, h, p, beta=0.8, lam_a=0.15, dt=0.04, steps=100)
    assert out["max_energy_drift"] < 1e-4
    assert out["max_charge_drift"] < 1e-12
