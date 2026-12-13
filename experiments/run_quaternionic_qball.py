"""G4D Quaternionic Q-ball experiment:
Tests whether conserving the U(1) Noether charge Q in the (i, j) plane
stabilizes an isolated localized soliton on top of the E=I=0 vacuum
at beta=0.80 (where static real fields collapsed to zero).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from origen.action import Params, laplacian_periodic


def ipr(field: np.ndarray) -> float:
    s2 = float(np.sum(field ** 2))
    if s2 < 1e-24:
        return 0.0
    return float(len(field) * np.sum(field ** 4) / (s2 * s2))


def qball_energy_and_grad(
    rho_phi: np.ndarray,
    Q: float,
    h: float,
    p: Params,
    beta: float,
    lam_a: float,
) -> tuple[float, np.ndarray, float]:
    """Fixed-charge energy E_tot[rho, Phi; Q] = Q^2 / (2 * sum(h * rho^2)) + S_static[rho, Phi].
    Here |psi|^2 = rho^2, so 0.5*r*(E^2+I^2) = 0.5*r*rho^2 and 0.25*u*(E^4+I^4) ~ 0.25*u*rho^4 (isotropic U(1)).
    """
    rho, phi = rho_phi
    drho = np.roll(rho, -1) - rho
    dphi = np.roll(phi, -1) - phi

    norm_sq = float(np.sum(h * rho * rho))
    norm_sq_safe = max(norm_sq, 1e-18)
    omega = Q / norm_sq_safe
    T_rot = 0.5 * Q * omega  # = Q^2 / (2 * norm_sq)

    S_stat = float(np.sum(
        0.5 * (p.z_e / h) * drho ** 2
        + h * (0.5 * (p.r_e - beta * phi) * rho ** 2 + 0.25 * p.u_e * rho ** 4)
        + 0.5 * (p.z_a / h) * dphi ** 2
        + h * (0.5 * (p.mu_a ** 2) * phi ** 2 + 0.25 * lam_a * phi ** 4)
    ))

    # dT_rot / drho_i = - (Q^2 / norm_sq^2) * h * rho_i = - omega^2 * h * rho_i
    drho_grad = (
        (p.z_e / h) * laplacian_periodic(rho)
        + h * ((p.r_e - beta * phi) * rho + p.u_e * rho ** 3 - (omega ** 2) * rho)
    )
    dphi_grad = (
        (p.z_a / h) * laplacian_periodic(phi)
        + h * ((p.mu_a ** 2) * phi + lam_a * phi ** 3 - 0.5 * beta * rho ** 2)
    )
    return T_rot + S_stat, np.stack([drho_grad, dphi_grad]), float(omega)


def full_u1_action_and_grad(
    fields: np.ndarray, h: float, p: Params, beta: float, lam_a: float
) -> tuple[float, np.ndarray]:
    """Full 3-field (E, I, Phi) U(1)-invariant action & gradient for symplectic dynamics."""
    E, I, phi = fields
    dE_f = np.roll(E, -1) - E
    dI_f = np.roll(I, -1) - I
    dP_f = np.roll(phi, -1) - phi
    rho2 = E * E + I * I

    S = float(np.sum(
        0.5 * (p.z_e / h) * (dE_f ** 2 + dI_f ** 2)
        + h * (0.5 * (p.r_e - beta * phi) * rho2 + 0.25 * p.u_e * rho2 ** 2)
        + 0.5 * (p.z_a / h) * dP_f ** 2
        + h * (0.5 * (p.mu_a ** 2) * phi ** 2 + 0.25 * lam_a * phi ** 4)
    ))

    dE = (p.z_e / h) * laplacian_periodic(E) + h * ((p.r_e - beta * phi) * E + p.u_e * rho2 * E)
    dI = (p.z_e / h) * laplacian_periodic(I) + h * ((p.r_e - beta * phi) * I + p.u_e * rho2 * I)
    dP = (p.z_a / h) * laplacian_periodic(phi) + h * ((p.mu_a ** 2) * phi + lam_a * phi ** 3 - 0.5 * beta * rho2)
    return S, np.stack([dE, dI, dP])


def evolve_qball_hamiltonian(
    x0: np.ndarray, v0: np.ndarray, h: float, p: Params, beta: float, lam_a: float, dt: float = 0.04, steps: int = 2000
) -> dict:
    """Symplectic Velocity-Verlet for h * d^2 f / dt^2 = -grad S."""
    x = x0.copy()
    v = v0.copy()
    S, g = full_u1_action_and_grad(x, h, p, beta, lam_a)
    H0 = 0.5 * float(np.sum(h * v * v)) + S
    Q0 = float(np.sum(h * (x[0] * v[1] - x[1] * v[0])))
    max_dH = 0.0
    max_dQ = 0.0
    t_hist, ipr_hist, max_rho_hist, edge_rho_hist = [], [], [], []
    snapshots = {}

    for step in range(steps + 1):
        T = 0.5 * float(np.sum(h * v * v))
        Q_cur = float(np.sum(h * (x[0] * v[1] - x[1] * v[0])))
        max_dH = max(max_dH, abs((T + S) - H0))
        max_dQ = max(max_dQ, abs(Q_cur - Q0))
        rho = np.sqrt(x[0] ** 2 + x[1] ** 2)
        if step % 25 == 0:
            t_hist.append(float(step * dt))
            ipr_hist.append(ipr(rho))
            max_rho_hist.append(float(np.max(rho)))
            edge_rho_hist.append(float(rho[0]))
        if step in (0, steps // 2, steps):
            snapshots[step] = rho.copy()
        if step == steps:
            break
        v_half = v - 0.5 * dt * (g / h)
        x = x + dt * v_half
        S, g = full_u1_action_and_grad(x, h, p, beta, lam_a)
        v = v_half - 0.5 * dt * (g / h)

    return {
        "H0": float(H0),
        "Q0": float(Q0),
        "max_energy_drift": float(max_dH),
        "max_charge_drift": float(max_dQ),
        "t": t_hist,
        "ipr_rho": ipr_hist,
        "max_rho": max_rho_hist,
        "edge_rho": edge_rho_hist,
        "snapshots": snapshots,
        "final_fields": x,
    }


def main():
    p = Params()
    beta = 0.80  # Collapsed to S=0 in Option 2!
    lam_a = 0.15
    L = 32.0
    N = 64
    h = L / N

    # 1. Gradient check for qball_energy_and_grad
    rng = np.random.default_rng(31)
    rp_test = np.abs(0.3 * rng.normal(size=(2, 16))) + 0.1
    _, g_ana, _ = qball_energy_and_grad(rp_test, Q=5.0, h=h, p=p, beta=beta, lam_a=lam_a)
    eps = 1e-6
    g_fd = np.zeros_like(rp_test)
    for idx in np.ndindex(rp_test.shape):
        xp = rp_test.copy(); xm = rp_test.copy()
        xp[idx] += eps; xm[idx] -= eps
        ep, _, _ = qball_energy_and_grad(xp, Q=5.0, h=h, p=p, beta=beta, lam_a=lam_a)
        em, _, _ = qball_energy_and_grad(xm, Q=5.0, h=h, p=p, beta=beta, lam_a=lam_a)
        g_fd[idx] = (ep - em) / (2.0 * eps)
    grad_err = float(np.max(np.abs(g_ana - g_fd)))

    # 2. Scan Q in [2, 5, 10, 20, 40] at beta=0.80
    x_grid = np.arange(N) * h
    rho0 = 0.9 * np.exp(-0.5 * ((x_grid - L / 2.0) / 2.5) ** 2)
    phi0 = 0.8 * np.exp(-0.5 * ((x_grid - L / 2.0) / 2.5) ** 2)
    seed_rp = np.stack([rho0, phi0])

    q_scan = []
    q10_profile = None
    q10_omega = None
    for Q in (2.0, 5.0, 10.0, 20.0, 40.0):
        def fg(flat, qval=Q):
            e, g, _ = qball_energy_and_grad(flat.reshape(2, N), qval, h, p, beta, lam_a)
            return e, g.ravel()
        res = minimize(fg, seed_rp.ravel(), method="L-BFGS-B", jac=True, options={"gtol": 1e-9, "ftol": 1e-14, "maxiter": 4000})
        rp_f = res.x.reshape(2, N)
        E_tot, _, omega = qball_energy_and_grad(rp_f, Q, h, p, beta, lam_a)
        E_free = Q * np.sqrt(p.r_e)
        rho_f, phi_f = rp_f
        q_scan.append({
            "Q": Q,
            "E_qball": float(E_tot),
            "E_free_threshold": float(E_free),
            "is_bound": bool(E_tot < E_free - 1e-4),
            "omega": omega,
            "max_rho": float(np.max(np.abs(rho_f))),
            "edge_rho": float(abs(rho_f[0])),
            "ipr_rho": ipr(rho_f),
            "max_phi": float(np.max(phi_f)),
        })
        if Q == 10.0:
            q10_profile = rp_f
            q10_omega = omega

    # 3. Continuum refinement at Q=10 across N = 32, 64, 128, 256
    continuum_q10 = {}
    for Nr in (32, 64, 128, 256):
        hr = L / Nr
        xg = np.arange(Nr) * hr
        r0 = 0.9 * np.exp(-0.5 * ((xg - L / 2.0) / 2.5) ** 2)
        p0 = 0.8 * np.exp(-0.5 * ((xg - L / 2.0) / 2.5) ** 2)
        def fgr(flat):
            e, g, _ = qball_energy_and_grad(flat.reshape(2, Nr), 10.0, hr, p, beta, lam_a)
            return e, g.ravel()
        resr = minimize(fgr, np.stack([r0, p0]).ravel(), method="L-BFGS-B", jac=True, options={"gtol": 1e-9, "ftol": 1e-14, "maxiter": 4000})
        rpf = resr.x.reshape(2, Nr)
        Et, _, om = qball_energy_and_grad(rpf, 10.0, hr, p, beta, lam_a)
        continuum_q10[str(Nr)] = {
            "h": hr,
            "E_qball": float(Et),
            "omega": om,
            "max_rho": float(np.max(np.abs(rpf[0]))),
            "edge_rho": float(abs(rpf[0, 0])),
            "ipr_rho": ipr(rpf[0]),
            "max_phi": float(np.max(rpf[1])),
        }

    # 4. Real-time Hamiltonian dynamics of Q=10 Q-ball (t=0..80)
    rho_10, phi_10 = q10_profile
    x0_dyn = np.stack([rho_10, np.zeros(N), phi_10])
    v0_dyn = np.stack([np.zeros(N), q10_omega * rho_10, np.zeros(N)])
    dyn_stat = evolve_qball_hamiltonian(x0_dyn, v0_dyn, h, p, beta, lam_a, dt=0.04, steps=2000)

    # 5. Two-Q-ball head-on collision (each Q=10, boosted with opposite momenta)
    half = N // 2
    rho_shifted_L = np.roll(rho_10, -N // 4)
    phi_shifted_L = np.roll(phi_10, -N // 4)
    rho_shifted_R = np.roll(rho_10, N // 4)
    phi_shifted_R = np.roll(phi_10, N // 4)
    # Small boost k_boost = 0.25
    k_b = 0.25
    psi_L = rho_shifted_L * np.exp(1j * k_b * (x_grid - L / 4.0))
    psi_R = rho_shifted_R * np.exp(-1j * k_b * (x_grid - 3.0 * L / 4.0))
    # Approximate time derivative: d/dt (rho(x - v t) e^{i(omega t + k x)})
    dpsi_L_dx = (np.roll(rho_shifted_L, -1) - np.roll(rho_shifted_L, 1)) / (2.0 * h)
    dpsi_R_dx = (np.roll(rho_shifted_R, -1) - np.roll(rho_shifted_R, 1)) / (2.0 * h)
    v_gr = k_b / q10_omega
    dt_psi_L = (1j * q10_omega * rho_shifted_L - v_gr * dpsi_L_dx) * np.exp(1j * k_b * (x_grid - L / 4.0))
    dt_psi_R = (1j * q10_omega * rho_shifted_R + v_gr * dpsi_R_dx) * np.exp(-1j * k_b * (x_grid - 3.0 * L / 4.0))

    x0_col = np.stack([np.real(psi_L + psi_R), np.imag(psi_L + psi_R), phi_shifted_L + phi_shifted_R])
    v0_col = np.stack([np.real(dt_psi_L + dt_psi_R), np.imag(dt_psi_L + dt_psi_R), np.zeros(N)])
    dyn_col = evolve_qball_hamiltonian(x0_col, v0_col, h, p, beta, lam_a, dt=0.04, steps=2000)

    # Plot
    out_dir = Path("/working_dir/c_107edc3ad01e16fb/artifacts/file_generation/ttl=63d/output")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), dpi=150)

    axes[0].plot(x_grid, rho_10, label="rho(x) = |E + iI|")
    axes[0].plot(x_grid, phi_10, label="Phi(x) = A + a")
    axes[0].axhline(p.r_e / beta, color="r", linestyle="--", linewidth=1, label="r_0/beta")
    axes[0].set_title(f"Q=10 Q-Ball at beta=0.80 (IPR={ipr(rho_10):.2f})")
    axes[0].set_xlabel("x")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].plot(dyn_stat["t"], dyn_stat["ipr_rho"], label="IPR(rho)")
    axes[1].plot(dyn_stat["t"], dyn_stat["max_rho"], label="max(rho)")
    axes[1].set_title(f"Stationary Q-Ball Dynamics (dH={dyn_stat['max_energy_drift']:.1e}, dQ={dyn_stat['max_charge_drift']:.1e})")
    axes[1].set_xlabel("Physical time t")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    axes[2].plot(x_grid, dyn_col["snapshots"][0], label="t=0", alpha=0.8)
    axes[2].plot(x_grid, dyn_col["snapshots"][1000], label="t=40", alpha=0.8)
    axes[2].plot(x_grid, dyn_col["snapshots"][2000], label="t=80", alpha=0.8)
    axes[2].set_title("Head-on Collision of Two Q=10 Q-Balls")
    axes[2].set_xlabel("x")
    axes[2].set_ylabel("|psi(x,t)|")
    axes[2].legend(fontsize=8)
    axes[2].grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_dir / "origen_quaternionic_qball.png")
    plt.close(fig)

    summary = {
        "gradient_fd_max_error": grad_err,
        "beta": beta,
        "lam_a": lam_a,
        "Q_scan": q_scan,
        "continuum_Q10": continuum_q10,
        "stationary_Q10_dynamics": {
            "H0": dyn_stat["H0"],
            "Q0": dyn_stat["Q0"],
            "max_energy_drift": dyn_stat["max_energy_drift"],
            "max_charge_drift": dyn_stat["max_charge_drift"],
            "initial_ipr": dyn_stat["ipr_rho"][0],
            "final_ipr": dyn_stat["ipr_rho"][-1],
            "final_edge_rho": dyn_stat["edge_rho"][-1],
        },
        "collision_Q10_Q10": {
            "H0": dyn_col["H0"],
            "Q0": dyn_col["Q0"],
            "max_energy_drift": dyn_col["max_energy_drift"],
            "max_charge_drift": dyn_col["max_charge_drift"],
            "initial_ipr": dyn_col["ipr_rho"][0],
            "mid_ipr_t40": dyn_col["ipr_rho"][len(dyn_col["ipr_rho"]) // 2],
            "final_ipr_t80": dyn_col["ipr_rho"][-1],
        },
    }
    Path("results/quaternionic_qball.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
