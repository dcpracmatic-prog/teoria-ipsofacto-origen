"""Measures the static interaction potential V_int(d, delta_theta), force F = -dV_int/dd,
and real-time acceleration from rest between two Q=2.0 quaternionic Q-balls
at relative phases delta_theta in {0, pi/2, pi}.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from origen.action import Params
from experiments.run_quaternionic_qball import (
    qball_energy_and_grad,
    full_u1_action_and_grad,
    evolve_qball_hamiltonian,
)


def two_qball_energy(
    rho1: np.ndarray,
    phi1: np.ndarray,
    omega1: float,
    d: float,
    delta_theta: float,
    h: float,
    p: Params,
    beta: float,
    lam_a: float,
) -> float:
    """Compute total energy H = T + S of two Q-balls separated by distance d with relative phase delta_theta."""
    N = len(rho1)
    shift = int(round(d / (2.0 * h)))
    rho_L = np.roll(rho1, -shift)
    phi_L = np.roll(phi1, -shift)
    rho_R = np.roll(rho1, shift)
    phi_R = np.roll(phi1, shift)

    # At t=0: psi_L = rho_L, psi_R = rho_R * exp(i * delta_theta)
    # Time derivatives: dpsi_L/dt = i*omega1*rho_L, dpsi_R/dt = i*omega1*rho_R*exp(i*delta_theta)
    psi = rho_L + rho_R * np.exp(1j * delta_theta)
    dpsi_dt = 1j * omega1 * rho_L + 1j * omega1 * rho_R * np.exp(1j * delta_theta)
    phi = phi_L + phi_R

    fields = np.stack([np.real(psi), np.imag(psi), phi])
    S, _ = full_u1_action_and_grad(fields, h, p, beta, lam_a)
    T = 0.5 * float(np.sum(h * (np.abs(dpsi_dt) ** 2)))
    return float(T + S)


def track_separation_from_rest(
    rho1: np.ndarray,
    phi1: np.ndarray,
    omega1: float,
    d0: float,
    delta_theta: float,
    h: float,
    L: float,
    p: Params,
    beta: float,
    lam_a: float,
    dt: float = 0.04,
    steps: int = 1500,
) -> tuple[list[float], list[float]]:
    """Evolve two Q-balls starting from rest at separation d0 and track peak-to-peak distance."""
    N = len(rho1)
    shift = int(round(d0 / (2.0 * h)))
    rho_L = np.roll(rho1, -shift)
    phi_L = np.roll(phi1, -shift)
    rho_R = np.roll(rho1, shift)
    phi_R = np.roll(phi1, shift)

    psi = rho_L + rho_R * np.exp(1j * delta_theta)
    dpsi_dt = 1j * omega1 * (rho_L + rho_R * np.exp(1j * delta_theta))
    x0 = np.stack([np.real(psi), np.imag(psi), phi_L + phi_R])
    v0 = np.stack([np.real(dpsi_dt), np.imag(dpsi_dt), np.zeros(N)])

    # Run symplectic evolution
    x = x0.copy()
    v = v0.copy()
    _, g = full_u1_action_and_grad(x, h, p, beta, lam_a)
    t_list, d_list = [], []
    xg = np.arange(N) * h
    mid = N // 2

    for step in range(steps + 1):
        if step % 25 == 0:
            rho = np.sqrt(x[0] ** 2 + x[1] ** 2)
            # Center-of-mass position in left half [0, L/2) and right half [L/2, L)
            wL = rho[:mid] ** 2
            wR = rho[mid:] ** 2
            xL = float(np.sum(xg[:mid] * wL) / max(np.sum(wL), 1e-12))
            xR = float(np.sum(xg[mid:] * wR) / max(np.sum(wR), 1e-12))
            t_list.append(float(step * dt))
            d_list.append(float(xR - xL))
        if step == steps:
            break
        v_half = v - 0.5 * dt * (g / h)
        x = x + dt * v_half
        _, g = full_u1_action_and_grad(x, h, p, beta, lam_a)
        v = v_half - 0.5 * dt * (g / h)

    return t_list, d_list


def main():
    p = Params()
    beta, lam_a = 0.80, 0.15
    L, N = 128.0, 256
    h = L / N
    xg = np.arange(N) * h

    # 1. Obtain single Q=2.0 Q-ball
    r0 = 0.8 * np.exp(-0.5 * ((xg - L / 2.0) / 4.0) ** 2)
    p0 = 0.6 * np.exp(-0.5 * ((xg - L / 2.0) / 4.0) ** 2)
    res = minimize(
        lambda flat: (lambda egw: (egw[0], egw[1].ravel()))(qball_energy_and_grad(flat.reshape(2, N), 2.0, h, p, beta, lam_a)),
        np.stack([r0, p0]).ravel(), method="L-BFGS-B", jac=True, options={"gtol": 1e-9, "ftol": 1e-14, "maxiter": 4000}
    )
    rp2 = res.x.reshape(2, N)
    E1, _, om1 = qball_energy_and_grad(rp2, 2.0, h, p, beta, lam_a)
    rho1, phi1 = rp2

    # 2. Interaction potential V_int(d) and force F(d) = -dV_int/dd
    ds = [10.0, 12.0, 14.0, 16.0, 20.0, 24.0, 30.0, 40.0]
    phases = {"in_phase_0": 0.0, "orthogonal_pi_2": np.pi / 2.0, "anti_phase_pi": np.pi}
    potential_data = {}
    force_data = {}

    for label, dth in phases.items():
        v_list = []
        for d in ds:
            E2 = two_qball_energy(rho1, phi1, om1, d, dth, h, p, beta, lam_a)
            v_list.append(float(E2 - 2.0 * E1))
        potential_data[label] = v_list
        # Centered finite difference force F = -dV/dd
        d_arr = np.array(ds)
        v_arr = np.array(v_list)
        f_arr = -np.gradient(v_arr, d_arr)
        force_data[label] = [float(f) for f in f_arr]

    # 3. Real-time dynamics from rest at initial separation d0 = 16.0
    dyn_sep = {}
    for label, dth in phases.items():
        t_list, d_list = track_separation_from_rest(rho1, phi1, om1, 16.0, dth, h, L, p, beta, lam_a, dt=0.04, steps=1500)
        dyn_sep[label] = {"t": t_list, "d": d_list, "d0": d_list[0], "d_final": d_list[-1], "delta_d": d_list[-1] - d_list[0]}

    # Plot
    out_dir = Path("/working_dir/c_107edc3ad01e16fb/artifacts/file_generation/ttl=63d/output")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), dpi=150)

    labels_pretty = {"in_phase_0": "En fase (0)", "orthogonal_pi_2": "Ortogonal (pi/2)", "anti_phase_pi": "Antifase (pi)"}
    for label in phases:
        axes[0].plot(ds, potential_data[label], "o-", label=labels_pretty[label])
        axes[1].plot(ds, force_data[label], "o-", label=labels_pretty[label])
        axes[2].plot(dyn_sep[label]["t"], dyn_sep[label]["d"], label=labels_pretty[label])

    axes[0].axhline(0.0, color="k", linestyle="--", linewidth=0.8)
    axes[0].set_title("Potencial de interacción V_int(d)")
    axes[0].set_xlabel("Separación d")
    axes[0].set_ylabel("E_2 - 2 E_1")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].axhline(0.0, color="k", linestyle="--", linewidth=0.8)
    axes[1].set_title("Fuerza F(d) = -dV_int/dd (<0 atrae, >0 repele)")
    axes[1].set_xlabel("Separación d")
    axes[1].set_ylabel("F(d)")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    axes[2].set_title("Separación d(t) desde reposo (d0=16)")
    axes[2].set_xlabel("Tiempo físico t")
    axes[2].set_ylabel("d(t)")
    axes[2].legend(fontsize=8)
    axes[2].grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_dir / "origen_qball_interaction_force.png")
    plt.close(fig)

    summary = {
        "E_single_Q2": float(E1),
        "omega_single": float(om1),
        "distances": ds,
        "V_int": potential_data,
        "Force": force_data,
        "dynamics_from_rest_d16": {
            k: {"d0": v["d0"], "d_final": v["d_final"], "delta_d": v["delta_d"]}
            for k, v in dyn_sep.items()
        },
    }
    Path("results/qball_interaction_force.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
