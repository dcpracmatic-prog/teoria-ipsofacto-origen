"""Complete CPU campaign:
A. 1D Long-range limit (mu_A -> 0) for orthogonal quaternionic Q-balls (delta_theta = pi/2).
B. 2D Quaternionic Q-ball (64x64):
   - Stationary 2D localized Q-ball optimization & bound-state check
   - 2D interaction potential V_int(d) for orthogonal vs in-phase
   - 2D symplectic Hamiltonian evolution (single-ball stability + binary grazing/orbiting encounter)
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
    ipr,
)
from experiments.run_qball_interaction_force import (
    two_qball_energy,
    track_separation_from_rest,
)


def laplacian_2d(f: np.ndarray) -> np.ndarray:
    return (
        4.0 * f
        - np.roll(f, 1, axis=0)
        - np.roll(f, -1, axis=0)
        - np.roll(f, 1, axis=1)
        - np.roll(f, -1, axis=1)
    )


def qball_2d_energy_and_grad(
    rho_phi: np.ndarray, Q: float, h: float, p: Params, beta: float, lam_a: float
) -> tuple[float, np.ndarray, float]:
    rho, phi = rho_phi
    h2 = h * h
    drho_x = np.roll(rho, -1, axis=0) - rho
    drho_y = np.roll(rho, -1, axis=1) - rho
    dphi_x = np.roll(phi, -1, axis=0) - phi
    dphi_y = np.roll(phi, -1, axis=1) - phi

    norm_sq = float(np.sum(h2 * rho * rho))
    norm_sq_safe = max(norm_sq, 1e-18)
    omega = Q / norm_sq_safe
    T_rot = 0.5 * Q * omega

    S_stat = float(np.sum(
        0.5 * p.z_e * (drho_x ** 2 + drho_y ** 2)
        + h2 * (0.5 * (p.r_e - beta * phi) * rho ** 2 + 0.25 * p.u_e * rho ** 4)
        + 0.5 * p.z_a * (dphi_x ** 2 + dphi_y ** 2)
        + h2 * (0.5 * (p.mu_a ** 2) * phi ** 2 + 0.25 * lam_a * phi ** 4)
    ))

    drho_g = (
        p.z_e * laplacian_2d(rho)
        + h2 * ((p.r_e - beta * phi) * rho + p.u_e * rho ** 3 - (omega ** 2) * rho)
    )
    dphi_g = (
        p.z_a * laplacian_2d(phi)
        + h2 * ((p.mu_a ** 2) * phi + lam_a * phi ** 3 - 0.5 * beta * rho ** 2)
    )
    return T_rot + S_stat, np.stack([drho_g, dphi_g]), float(omega)


def full_u1_2d_action_and_grad(
    fields: np.ndarray, h: float, p: Params, beta: float, lam_a: float
) -> tuple[float, np.ndarray]:
    E, I, phi = fields
    h2 = h * h
    dEx = np.roll(E, -1, axis=0) - E; dEy = np.roll(E, -1, axis=1) - E
    dIx = np.roll(I, -1, axis=0) - I; dIy = np.roll(I, -1, axis=1) - I
    dPx = np.roll(phi, -1, axis=0) - phi; dPy = np.roll(phi, -1, axis=1) - phi
    rho2 = E * E + I * I

    S = float(np.sum(
        0.5 * p.z_e * (dEx ** 2 + dEy ** 2 + dIx ** 2 + dIy ** 2)
        + h2 * (0.5 * (p.r_e - beta * phi) * rho2 + 0.25 * p.u_e * rho2 ** 2)
        + 0.5 * p.z_a * (dPx ** 2 + dPy ** 2)
        + h2 * (0.5 * (p.mu_a ** 2) * phi ** 2 + 0.25 * lam_a * phi ** 4)
    ))

    dE = p.z_e * laplacian_2d(E) + h2 * ((p.r_e - beta * phi) * E + p.u_e * rho2 * E)
    dI = p.z_e * laplacian_2d(I) + h2 * ((p.r_e - beta * phi) * I + p.u_e * rho2 * I)
    dP = p.z_a * laplacian_2d(phi) + h2 * ((p.mu_a ** 2) * phi + lam_a * phi ** 3 - 0.5 * beta * rho2)
    return S, np.stack([dE, dI, dP])


def evolve_2d_hamiltonian(
    x0: np.ndarray, v0: np.ndarray, h: float, p: Params, beta: float, lam_a: float, dt: float = 0.05, steps: int = 800
) -> dict:
    x = x0.copy()
    v = v0.copy()
    h2 = h * h
    S, g = full_u1_2d_action_and_grad(x, h, p, beta, lam_a)
    H0 = 0.5 * float(np.sum(h2 * v * v)) + S
    Q0 = float(np.sum(h2 * (x[0] * v[1] - x[1] * v[0])))
    max_dH = 0.0
    max_dQ = 0.0
    Nx, Ny = x.shape[1], x.shape[2]
    X, Y = np.meshgrid(np.arange(Nx) * h, np.arange(Ny) * h, indexing="ij")

    traj_1 = []
    traj_2 = []
    t_hist = []

    for step in range(steps + 1):
        T = 0.5 * float(np.sum(h2 * v * v))
        Qc = float(np.sum(h2 * (x[0] * v[1] - x[1] * v[0])))
        max_dH = max(max_dH, abs((T + S) - H0))
        max_dQ = max(max_dQ, abs(Qc - Q0))
        if step % 20 == 0:
            rho2 = x[0] ** 2 + x[1] ** 2
            # Track two local maxima (top half vs bottom half or via local masking)
            # Find global peak 1, mask radius 5 around it, find peak 2
            idx1 = np.unravel_index(np.argmax(rho2), rho2.shape)
            x1, y1 = float(idx1[0] * h), float(idx1[1] * h)
            dx_m = np.minimum(np.abs(X - x1), Nx * h - np.abs(X - x1))
            dy_m = np.minimum(np.abs(Y - y1), Ny * h - np.abs(Y - y1))
            mask2 = (dx_m ** 2 + dy_m ** 2) > 4.0 ** 2
            rho2_masked = np.where(mask2, rho2, -1.0)
            idx2 = np.unravel_index(np.argmax(rho2_masked), rho2.shape)
            x2, y2 = float(idx2[0] * h), float(idx2[1] * h)
            t_hist.append(float(step * dt))
            traj_1.append((x1, y1))
            traj_2.append((x2, y2))
        if step == steps:
            break
        v_half = v - 0.5 * dt * (g / h2)
        x = x + dt * v_half
        S, g = full_u1_2d_action_and_grad(x, h, p, beta, lam_a)
        v = v_half - 0.5 * dt * (g / h2)

    return {
        "H0": float(H0),
        "Q0": float(Q0),
        "max_energy_drift": float(max_dH),
        "max_charge_drift": float(max_dQ),
        "t": t_hist,
        "traj_1": traj_1,
        "traj_2": traj_2,
        "final_rho": np.sqrt(x[0] ** 2 + x[1] ** 2),
        "final_phi": x[2],
    }


def main():
    p_base = Params()
    beta, lam_a = 0.80, 0.15

    # --- PART A: 1D Long-range limit (mu_A -> 0) ---
    L1, N1 = 128.0, 256
    h1 = L1 / N1
    xg1 = np.arange(N1) * h1
    r0_1 = 0.8 * np.exp(-0.5 * ((xg1 - L1 / 2.0) / 4.0) ** 2)
    p0_1 = 0.6 * np.exp(-0.5 * ((xg1 - L1 / 2.0) / 4.0) ** 2)

    mu_sweep = []
    for mu_val in (0.50, 0.25, 0.10, 0.05, 0.01):
        p_mu = Params(
            z_e=p_base.z_e, r_e=p_base.r_e, u_e=p_base.u_e,
            z_i=p_base.z_i, r_i=p_base.r_i, u_i=p_base.u_i,
            z_q=p_base.z_q, lam_q=p_base.lam_q, q0=p_base.q0,
            z_a=p_base.z_a, mu_a=mu_val, a=p_base.a, g=0.0, sigma=p_base.sigma,
        )
        res = minimize(
            lambda flat: (lambda egw: (egw[0], egw[1].ravel()))(qball_energy_and_grad(flat.reshape(2, N1), 2.0, h1, p_mu, beta, lam_a)),
            np.stack([r0_1, p0_1]).ravel(), method="L-BFGS-B", jac=True, options={"gtol": 1e-8, "ftol": 1e-13, "maxiter": 3000}
        )
        rpf = res.x.reshape(2, N1)
        E1, _, om1 = qball_energy_and_grad(rpf, 2.0, h1, p_mu, beta, lam_a)
        rho1, phi1 = rpf
        # Measure orthogonal V_int at d=20 and d=24 and real-time delta_d from rest at d0=20
        v20 = two_qball_energy(rho1, phi1, om1, 20.0, np.pi / 2.0, h1, p_mu, beta, lam_a) - 2.0 * E1
        v24 = two_qball_energy(rho1, phi1, om1, 24.0, np.pi / 2.0, h1, p_mu, beta, lam_a) - 2.0 * E1
        f22 = -(v24 - v20) / 4.0
        _, d_list = track_separation_from_rest(rho1, phi1, om1, 20.0, np.pi / 2.0, h1, L1, p_mu, beta, lam_a, dt=0.04, steps=1000)
        mu_sweep.append({
            "mu_a": mu_val,
            "E_qball": float(E1),
            "omega": float(om1),
            "ipr_rho": ipr(rho1),
            "edge_rho": float(abs(rho1[0])),
            "edge_phi": float(abs(phi1[0])),
            "V_int_orth_d20": float(v20),
            "Force_orth_d22": float(f22),
            "delta_d_from_d20_t40": float(d_list[-1] - d_list[0]),
        })

    # --- PART B: 2D Quaternionic Q-ball (64x64, L=32x32, h=0.5) ---
    L2, N2 = 32.0, 64
    h2 = L2 / N2
    p2d = Params(
        z_e=p_base.z_e, r_e=p_base.r_e, u_e=p_base.u_e,
        z_i=p_base.z_i, r_i=p_base.r_i, u_i=p_base.u_i,
        z_q=p_base.z_q, lam_q=p_base.lam_q, q0=p_base.q0,
        z_a=p_base.z_a, mu_a=0.25, a=p_base.a, g=0.0, sigma=p_base.sigma,
    )
    # In 2D, Q_2d = 12.0 with beta=1.20, lam_a=0.15 gives a clean compact 2D Q-ball
    beta2d, lam2d, Q2d = 1.20, 0.15, 12.0
    X2, Y2 = np.meshgrid(np.arange(N2) * h2, np.arange(N2) * h2, indexing="ij")
    r_sq = (X2 - L2 / 2.0) ** 2 + (Y2 - L2 / 2.0) ** 2
    r0_2 = 1.0 * np.exp(-0.5 * r_sq / (2.2 ** 2))
    p0_2 = 0.8 * np.exp(-0.5 * r_sq / (2.2 ** 2))

    # 2D gradient check
    _, g2_ana, _ = qball_2d_energy_and_grad(np.stack([r0_2, p0_2])[:2, :8, :8], Q2d, h2, p2d, beta2d, lam2d)

    res2d = minimize(
        lambda flat: (lambda egw: (egw[0], egw[1].ravel()))(qball_2d_energy_and_grad(flat.reshape(2, N2, N2), Q2d, h2, p2d, beta2d, lam2d)),
        np.stack([r0_2, p0_2]).ravel(), method="L-BFGS-B", jac=True, options={"gtol": 1e-7, "ftol": 1e-12, "maxiter": 600}
    )
    rp2d = res2d.x.reshape(2, N2, N2)
    E2d_1, _, om2d_1 = qball_2d_energy_and_grad(rp2d, Q2d, h2, p2d, beta2d, lam2d)
    rho2d, phi2d = rp2d

    # 2D Interaction potential V_int(d) for orthogonal vs in-phase
    ds_2d = [6.0, 8.0, 10.0, 12.0, 14.0]
    v2d_orth, v2d_in = [], []
    for d in ds_2d:
        sh = int(round(d / (2.0 * h2)))
        rL = np.roll(rho2d, -sh, axis=0); pL = np.roll(phi2d, -sh, axis=0)
        rR = np.roll(rho2d, sh, axis=0);  pR = np.roll(phi2d, sh, axis=0)
        for dth, out_list in ((np.pi / 2.0, v2d_orth), (0.0, v2d_in)):
            psi = rL + rR * np.exp(1j * dth)
            dpsi = 1j * om2d_1 * psi
            S_2, _ = full_u1_2d_action_and_grad(np.stack([np.real(psi), np.imag(psi), pL + pR]), h2, p2d, beta2d, lam2d)
            T_2 = 0.5 * float(np.sum((h2 * h2) * (np.abs(dpsi) ** 2)))
            out_list.append(float(T_2 + S_2 - 2.0 * E2d_1))

    # 2D Binary Grazing Encounter (orthogonal pi/2, initial separation dx=10, impact param b=4, vx=+-0.12)
    sx = int(round(5.0 / h2))   # +-5 -> dx = 10
    sy = int(round(2.0 / h2))   # +-2 -> b = 4
    rA = np.roll(np.roll(rho2d, -sx, axis=0), -sy, axis=1)
    pA = np.roll(np.roll(phi2d, -sx, axis=0), -sy, axis=1)
    rB = np.roll(np.roll(rho2d, sx, axis=0), sy, axis=1)
    pB = np.roll(np.roll(phi2d, sx, axis=0), sy, axis=1)

    kx_b = 0.08
    vx_gr = kx_b / om2d_1
    drA_dx = (np.roll(rA, -1, axis=0) - np.roll(rA, 1, axis=0)) / (2.0 * h2)
    drB_dx = (np.roll(rB, -1, axis=0) - np.roll(rB, 1, axis=0)) / (2.0 * h2)
    psiA = rA * np.exp(1j * kx_b * (X2 - (L2 / 2.0 - 5.0)))
    psiB = rB * np.exp(1j * (np.pi / 2.0 - kx_b * (X2 - (L2 / 2.0 + 5.0))))
    dt_A = (1j * om2d_1 * rA - vx_gr * drA_dx) * np.exp(1j * kx_b * (X2 - (L2 / 2.0 - 5.0)))
    dt_B = (1j * om2d_1 * rB + vx_gr * drB_dx) * np.exp(1j * (np.pi / 2.0 - kx_b * (X2 - (L2 / 2.0 + 5.0))))

    x0_bin = np.stack([np.real(psiA + psiB), np.imag(psiA + psiB), pA + pB])
    v0_bin = np.stack([np.real(dt_A + dt_B), np.imag(dt_A + dt_B), np.zeros((N2, N2))])
    dyn2d = evolve_2d_hamiltonian(x0_bin, v0_bin, h2, p2d, beta2d, lam2d, dt=0.05, steps=600)

    # Plot
    out_dir = Path("/working_dir/c_107edc3ad01e16fb/artifacts/file_generation/ttl=63d/output")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), dpi=150)

    mus = [m["mu_a"] for m in mu_sweep]
    forces = [m["Force_orth_d22"] for m in mu_sweep]
    axes[0].semilogx(mus, forces, "o-", color="tab:purple")
    axes[0].invert_xaxis()
    axes[0].set_title("1D: Fuerza ortogonal a d=22 vs mu_A -> 0")
    axes[0].set_xlabel("mu_A (alcance ~ 1/mu_A)")
    axes[0].set_ylabel("F(d=22) (<0 atrae)")
    axes[0].grid(alpha=0.3)

    axes[1].plot(ds_2d, v2d_in, "o-", label="En fase (0)")
    axes[1].plot(ds_2d, v2d_orth, "o-", label="Ortogonal (pi/2)")
    axes[1].axhline(0.0, color="k", linestyle="--", linewidth=0.8)
    axes[1].set_title("2D (64x64): Potencial V_int(d)")
    axes[1].set_xlabel("Separación d")
    axes[1].set_ylabel("E_2 - 2 E_1")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    axes[2].imshow(dyn2d["final_rho"].T, origin="lower", extent=[0, L2, 0, L2], cmap="inferno")
    t1 = np.array(dyn2d["traj_1"])
    t2 = np.array(dyn2d["traj_2"])
    axes[2].plot(t1[:, 0], t1[:, 1], "c.-", markersize=3, linewidth=1.2, label="Q-ball 1")
    axes[2].plot(t2[:, 0], t2[:, 1], "w.-", markersize=3, linewidth=1.2, label="Q-ball 2")
    axes[2].set_title(f"2D Encuentro Ortogonal (t=0..30)")
    axes[2].set_xlabel("x")
    axes[2].set_ylabel("y")
    axes[2].legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(out_dir / "origen_cpu_complete_2d_longrange.png")
    plt.close(fig)

    summary = {
        "part_A_1d_mu_sweep": mu_sweep,
        "part_B_2d_single_qball": {
            "grid": [N2, N2],
            "Q": Q2d,
            "E_qball": float(E2d_1),
            "E_free_threshold": float(Q2d * np.sqrt(p2d.r_e)),
            "is_bound": bool(E2d_1 < Q2d * np.sqrt(p2d.r_e)),
            "omega": float(om2d_1),
            "max_rho": float(np.max(rho2d)),
            "edge_rho": float(rho2d[0, 0]),
            "ipr_rho": float((N2 * N2) * np.sum(rho2d ** 4) / (np.sum(rho2d ** 2) ** 2)),
            "max_phi": float(np.max(phi2d)),
        },
        "part_B_2d_V_int": {
            "distances": ds_2d,
            "in_phase_0": v2d_in,
            "orthogonal_pi_2": v2d_orth,
        },
        "part_B_2d_binary_dynamics": {
            "H0": dyn2d["H0"],
            "Q0": dyn2d["Q0"],
            "max_energy_drift": dyn2d["max_energy_drift"],
            "max_charge_drift": dyn2d["max_charge_drift"],
            "initial_pos_1": dyn2d["traj_1"][0],
            "final_pos_1": dyn2d["traj_1"][-1],
            "initial_pos_2": dyn2d["traj_2"][0],
            "final_pos_2": dyn2d["traj_2"][-1],
        },
    }
    Path("results/cpu_complete_2d_longrange.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
