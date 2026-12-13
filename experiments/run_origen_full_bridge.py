"""Experimento puente completo (CPU):
1. Parte del estado base E = I = 0 (vacio / preexistencia, S = 0).
2. Crea un par bipolar (+Q, -Q) con carga total neta Q_total = 0 (conserva la nada neta).
3. Evoluciona bajo dinámica simpléctica y mide:
   - Supervivencia del par frente a relajación al vacío.
   - Remanente de 4 esquinas (E*I^2 imperfecto) y asimetría E != I.
   - Métrica efectiva emergente (g_00, dz_eff, dv_eff) por atasco de red.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np

from origen.action import Params
from origen.network_bridge import (
    four_corner_cell_residual,
    emergent_metric_from_atasco,
    recursive_four_corner_laplacian,
)
from experiments.run_quaternionic_qball import (
    qball_energy_and_grad,
    full_u1_action_and_grad,
    ipr,
)
from scipy.optimize import minimize


def main():
    p = Params()
    L, N = 128.0, 256
    h = L / N
    xg = np.arange(N) * h
    beta, lam_a = 0.80, 0.15

    # 1. Estado base exacto (preexistencia)
    vac = np.zeros((4, N))
    from origen.action import action as base_action
    S_vac = base_action(vac, p)

    # 2. Construir perfil de excitación elemental Q_single = 2.0
    r0 = 0.8 * np.exp(-0.5 * ((xg - L / 2.0) / 4.0) ** 2)
    p0 = 0.6 * np.exp(-0.5 * ((xg - L / 2.0) / 4.0) ** 2)
    res = minimize(
        lambda flat: (lambda egw: (egw[0], egw[1].ravel()))(
            qball_energy_and_grad(flat.reshape(2, N), 2.0, h, p, beta, lam_a)
        ),
        np.stack([r0, p0]).ravel(),
        method="L-BFGS-B",
        jac=True,
        bounds=[(0.0, None)] * N + [(None, None)] * N,
    )
    rho_1, phi_1 = res.x.reshape(2, N)
    E_1, _, om_1 = qball_energy_and_grad(res.x.reshape(2, N), 2.0, h, p, beta, lam_a)

    # 3. Génesis bipolar desde vacío neto: par (+Q, -Q) con Q_total = 0
    #    (+Q en x = L/2 - 12, -Q en x = L/2 + 12, rotación opuesta en plano (E, I))
    sh = int(round(12.0 / h))
    rL = np.roll(rho_1, -sh); pL = np.roll(phi_1, -sh)
    rR = np.roll(rho_1,  sh); pR = np.roll(phi_1,  sh)

    E0 = rL + rR
    I0 = np.zeros(N)
    P0 = pL + pR
    vE0 = np.zeros(N)
    # +omega en izquierda (+Q) y -omega en derecha (-Q) -> Q_neto = 0!
    vI0 = (+om_1 * rL) + (-om_1 * rR)
    vP0 = np.zeros(N)

    x = np.stack([E0, I0, P0])
    v = np.stack([vE0, vI0, vP0])
    Q_net_0 = float(np.sum(h * (x[0] * v[1] - x[1] * v[0])))
    Q_abs_0 = float(np.sum(h * np.abs(x[0] * v[1] - x[1] * v[0])))

    dt, steps = 0.04, 1500
    S, g = full_u1_action_and_grad(x, h, p, beta, lam_a)
    H0 = 0.5 * float(np.sum(h * v * v)) + S
    max_dH, max_dQ_net = 0.0, 0.0

    for _ in range(steps):
        v_h = v - 0.5 * dt * (g / h)
        x = x + dt * v_h
        S, g = full_u1_action_and_grad(x, h, p, beta, lam_a)
        v = v_h - 0.5 * dt * (g / h)
        H_c = 0.5 * float(np.sum(h * v * v)) + S
        Q_c = float(np.sum(h * (x[0] * v[1] - x[1] * v[0])))
        max_dH = max(max_dH, abs(H_c - H0))
        max_dQ_net = max(max_dQ_net, abs(Q_c - Q_net_0))

    rho_fin = np.sqrt(x[0] ** 2 + x[1] ** 2)

    # 4. Conectar con la celda de 4 esquinas y métrica emergente (atasco de red)
    E_plus = np.maximum(x[0], 0.0)
    E_minus = np.maximum(-x[0], 0.0)
    I_plus = np.maximum(x[1], 0.0)
    I_minus = np.maximum(-x[1], 0.0)
    cell = four_corner_cell_residual(E_plus, I_plus, E_minus, I_minus, epsilon_imperfection=0.05)
    metric = emergent_metric_from_atasco(cell["atasco_density"], alpha_sat=2.0)
    rec_lap = recursive_four_corner_laplacian(rho_fin, levels=3)

    report = {
        "S_preexistence_vacuum": float(S_vac),
        "bipolar_pair_Q_net_initial": Q_net_0,
        "bipolar_pair_Q_abs_initial": Q_abs_0,
        "max_energy_drift": float(max_dH),
        "max_Q_net_drift": float(max_dQ_net),
        "final_ipr_rho": float(ipr(rho_fin)),
        "final_max_rho": float(np.max(rho_fin)),
        "final_edge_rho": float(rho_fin[0]),
        "max_remnant_EI2": float(np.max(np.abs(cell["remnant"]))),
        "min_g00_at_mass": float(np.min(metric["g_00"])),
        "g00_at_vacuum_edge": float(metric["g_00"][0]),
        "max_dz_dilation": float(np.max(metric["dz_eff"])),
        "recursive_laplacian_l2": float(np.linalg.norm(rec_lap)),
    }
    Path("results/full_bridge_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
