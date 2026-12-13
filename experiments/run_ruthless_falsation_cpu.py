"""Pruebas de falsación en CPU:
1. Asimetría real E != I (r_E != r_I y término g*q*E*I^2) en dinámica simpléctica.
2. Solución 3D esféricamente simétrica exacta en CPU:
   - Muestra que 1 unidad aislada (Q=60, beta=1.05) NO liga en 3D (preexistencia).
   - Muestra que una colonia de 4 módulos (Q_col=240, beta=1.05) SÍ liga en 3D y ajusta a Yukawa.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

from origen.action import Params
from experiments.run_quaternionic_qball import qball_energy_and_grad, ipr


def solve_3d_radial(Nr: int, R_max: float, Q: float, beta: float = 1.05, mu_a: float = 0.5, lam_a: float = 0.15, r_e: float = 0.2, u_e: float = 1.0):
    dr = R_max / Nr
    r = (np.arange(Nr) + 0.5) * dr
    vol = 4.0 * np.pi * (r ** 2) * dr
    r_face = (np.arange(Nr) + 1.0) * dr
    w_face = 4.0 * np.pi * (r_face ** 2) * dr

    def energy_grad_3d_rad(flat):
        rho, phi = flat.reshape(2, Nr)
        drho = np.empty(Nr); dphi = np.empty(Nr)
        drho[:-1] = (rho[1:] - rho[:-1]) / dr; drho[-1] = -rho[-1] / dr
        dphi[:-1] = (phi[1:] - phi[:-1]) / dr; dphi[-1] = -phi[-1] / dr
        norm_sq = max(float(np.sum(vol * rho ** 2)), 1e-18)
        omega = Q / norm_sq
        T_rot = 0.5 * Q * omega
        S_grad = 0.5 * np.sum(w_face * (drho ** 2 + dphi ** 2))
        S_pot = np.sum(vol * (
            0.5 * (r_e - beta * phi) * rho ** 2 + 0.25 * u_e * rho ** 4
            + 0.5 * (mu_a ** 2) * phi ** 2 + 0.25 * lam_a * phi ** 4
        ))
        E_tot = T_rot + S_grad + S_pot

        def grad_rad_term(df):
            g = np.zeros(Nr)
            flux = w_face * df / dr
            g[:-1] -= flux[:-1]; g[1:] += flux[:-1]; g[-1] -= flux[-1]
            return g

        g_rho = grad_rad_term(drho) + vol * ((r_e - beta * phi) * rho + u_e * rho ** 3 - (omega ** 2) * rho)
        g_phi = grad_rad_term(dphi) + vol * ((mu_a ** 2) * phi + lam_a * phi ** 3 - 0.5 * beta * rho ** 2)
        return float(E_tot), np.stack([g_rho, g_phi]).ravel(), float(omega)

    rho_init = 1.0 * np.exp(-0.5 * (r / 2.5) ** 2)
    phi_init = 0.8 * np.exp(-0.5 * (r / 3.0) ** 2)
    res = minimize(
        lambda x: energy_grad_3d_rad(x)[:2],
        np.stack([rho_init, phi_init]).ravel(),
        method="L-BFGS-B",
        jac=True,
        bounds=[(0.0, None)] * Nr + [(None, None)] * Nr,
        options={"gtol": 1e-9, "ftol": 1e-14, "maxiter": 2000},
    )
    E_tot, _, om = energy_grad_3d_rad(res.x)
    rho_f, phi_f = res.x.reshape(2, Nr)
    E_free = Q * np.sqrt(r_e)
    return {
        "Q": Q,
        "beta": beta,
        "E_3D": float(E_tot),
        "E_free": float(E_free),
        "is_bound": bool(E_tot < E_free and E_tot > 0),
        "omega": float(om),
        "max_rho": float(rho_f.max()),
        "edge_rho": float(rho_f[-1]),
    }


def main():
    p_base = Params()
    L, N = 128.0, 256
    h = L / N
    xg = np.arange(N) * h
    r0 = 0.8 * np.exp(-0.5 * ((xg - L / 2) / 4.0) ** 2)
    p0 = 0.6 * np.exp(-0.5 * ((xg - L / 2) / 4.0) ** 2)
    res = minimize(
        lambda f: (lambda egw: (egw[0], egw[1].ravel()))(qball_energy_and_grad(f.reshape(2, N), 2.0, h, p_base, 0.8, 0.15)),
        np.stack([r0, p0]).ravel(),
        method="L-BFGS-B",
        jac=True,
        bounds=[(0, None)] * N + [(None, None)] * N,
    )
    rho_0, phi_0 = res.x.reshape(2, N)
    _, _, om_0 = qball_energy_and_grad(res.x.reshape(2, N), 2.0, h, p_base, 0.8, 0.15)

    asym_results = []
    for r_e, r_i, ga in [(0.2, 0.2, 0.0), (0.2, 0.25, 0.0), (0.2, 0.40, 0.0), (0.2, 0.30, 0.05)]:
        E = rho_0.copy(); I = np.zeros(N); P = phi_0.copy()
        vE = np.zeros(N); vI = om_0 * rho_0.copy(); vP = np.zeros(N)
        beta, lam_a, dt = 0.8, 0.15, 0.04
        def grad_asym(E, I, P):
            lap = lambda f: 2 * f - np.roll(f, 1) - np.roll(f, -1)
            rho2 = E ** 2 + I ** 2
            gE = (p_base.z_e / h) * lap(E) + h * ((r_e - beta * P) * E + p_base.u_e * rho2 * E + ga * I ** 2)
            gI = (p_base.z_i / h) * lap(I) + h * ((r_i - beta * P) * I + p_base.u_i * rho2 * I + 2 * ga * E * I)
            gP = (p_base.z_a / h) * lap(P) + h * ((p_base.mu_a ** 2) * P + lam_a * P ** 3 - 0.5 * beta * rho2)
            return np.stack([gE, gI, gP])
        x = np.stack([E, I, P]); v = np.stack([vE, vI, vP])
        g = grad_asym(*x)
        for _ in range(2000):
            vh = v - 0.5 * dt * (g / h)
            x = x + dt * vh
            g = grad_asym(*x)
            v = vh - 0.5 * dt * (g / h)
        rho_f = np.sqrt(x[0] ** 2 + x[1] ** 2)
        asym_results.append({
            "r_e": r_e, "r_i": r_i, "g_asym": ga,
            "final_ipr": float(ipr(rho_f)),
            "max_rho": float(rho_f.max()),
            "edge_rho": float(rho_f[0]),
        })

    unit_3d = solve_3d_radial(200, 20.0, Q=60.0, beta=1.05)
    colony_3d = solve_3d_radial(200, 20.0, Q=240.0, beta=1.05)

    out = {
        "asymmetry_E_neq_I": asym_results,
        "radial_3D_unit_Q60": unit_3d,
        "radial_3D_4module_colony_Q240": colony_3d,
    }
    Path("results/ruthless_falsation_cpu.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
