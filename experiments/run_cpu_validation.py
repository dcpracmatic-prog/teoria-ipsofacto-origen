"""Reproducible CPU-only numerical probes for ORIGEN 0.9.0-dev.

Run from repository root:
    python -m pip install -r experiments/requirements.txt
    PYTHONPATH=src python experiments/run_cpu_validation.py

These probes test numerical properties of the implemented ansatz only.
They are not physical validation and random-start minimization is not a proof
of global optimality.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from origen.action import Params, action, gradient  # noqa: E402


def fd_gradient(x: np.ndarray, p: Params, eps: float = 1e-6) -> np.ndarray:
    out = np.empty_like(x)
    for idx in np.ndindex(x.shape):
        xp, xm = x.copy(), x.copy()
        xp[idx] += eps
        xm[idx] -= eps
        out[idx] = (action(xp, p) - action(xm, p)) / (2 * eps)
    return out


def hessian_symmetry_error(x: np.ndarray, p: Params, eps: float = 2e-5) -> float:
    flat = x.ravel()
    h = np.empty((flat.size, flat.size))
    for j in range(flat.size):
        xp, xm = flat.copy(), flat.copy()
        xp[j] += eps
        xm[j] -= eps
        h[:, j] = (
            gradient(xp.reshape(x.shape), p) - gradient(xm.reshape(x.shape), p)
        ).ravel() / (2 * eps)
    return float(np.max(np.abs(h - h.T)))


def quartic_margin(p: Params) -> float:
    return float(4 * ((p.u_e / 4) * (p.lam_q / 4) * (p.u_i / 4) ** 2) ** 0.25)


def optimize_multistart(p: Params, n: int, starts: int, seed_base: int) -> dict:
    candidates = []
    for seed in range(starts):
        rng = np.random.default_rng(seed_base + seed)
        x0 = 0.25 * rng.normal(size=(4, n))
        res = minimize(
            lambda z: action(z.reshape(4, n), p),
            x0.ravel(),
            jac=lambda z: gradient(z.reshape(4, n), p).ravel(),
            method="L-BFGS-B",
            options={"maxiter": 4000, "ftol": 1e-13, "gtol": 1e-9, "maxls": 50},
        )
        x = res.x.reshape(4, n)
        candidates.append((float(res.fun), bool(res.success), int(res.nit),
                           float(np.max(np.abs(gradient(x, p)))), x))
    best = min(candidates, key=lambda row: row[0])
    x = best[4]
    return {
        "N": n,
        "best_action": best[0],
        "best_optimizer_success": best[1],
        "best_iterations": best[2],
        "best_gradient_inf_norm": best[3],
        "successful_starts": sum(row[1] for row in candidates),
        "starts_below_zero": sum(row[0] < -1e-9 for row in candidates),
        "field_means": {name: float(np.mean(x[i])) for i, name in enumerate(("E", "I", "q", "A"))},
        "field_mean_absolute": {name: float(np.mean(np.abs(x[i]))) for i, name in enumerate(("E", "I", "q", "A"))},
        "field_standard_deviations": {name: float(np.std(x[i])) for i, name in enumerate(("E", "I", "q", "A"))},
    }


def main() -> None:
    p = Params()
    rng = np.random.default_rng(20261211)
    errors = []
    for n in (3, 4, 7, 16, 31):
        for scale in (0.01, 0.1, 0.5, 1.0):
            for _ in range(5):
                x = scale * rng.normal(size=(4, n))
                errors.append(float(np.max(np.abs(gradient(x, p) - fd_gradient(x, p)))))

    hessian_errors = {
        str(n): hessian_symmetry_error(0.15 * rng.normal(size=(4, n)), p)
        for n in (3, 5, 8)
    }

    negative_quartic = 0
    min_quartic = float("inf")
    for _ in range(10000):
        E, I, q = rng.normal(size=3)
        v4 = p.u_e * E**4 / 4 + p.u_i * I**4 / 4 + p.lam_q * q**4 / 4 + p.g * p.sigma * q * E * I**2
        min_quartic = min(min_quartic, float(v4))
        negative_quartic += int(v4 < -1e-10)

    baseline = [optimize_multistart(p, n, 12, 1000 + n * 100) for n in (3, 5, 8, 12)]

    phase_scan = []
    for r_e in (0.2, 0.0, -0.1, -0.25, -0.5, -1.0):
        for r_i in (0.2, 0.0, -0.1, -0.25, -0.5, -1.0):
            pp = Params(r_e=r_e, r_i=r_i)
            phase_scan.append({"r_e": r_e, "r_i": r_i, **optimize_multistart(pp, 5, 8, 7000)})

    # Branch degeneracy and exchange asymmetry are checked on one fixed sample.
    x = 0.2 * rng.normal(size=(4, 9))
    x_joint = x.copy()
    x_joint[2] *= -1
    x_exchange = x.copy()
    x_exchange[[0, 1]] = x_exchange[[1, 0]]

    result = {
        "scope": "CPU-only numerical probes of the dimensionless discrete ansatz; not physical validation",
        "environment": {"python": sys.version.split()[0], "numpy": np.__version__},
        "gradient_check": {
            "cases": len(errors),
            "max_absolute_error": max(errors),
            "median_case_max_absolute_error": float(np.median(errors)),
        },
        "hessian_check": {"max_asymmetry_by_N": hessian_errors},
        "quartic_dominance": {
            "sufficient_bound_for_abs_g": quartic_margin(p),
            "default_abs_g": abs(p.g),
            "random_directions": 10000,
            "negative_quartic_directions": negative_quartic,
            "minimum_sampled_quartic": min_quartic,
        },
        "default_parameter_multistart": baseline,
        "mass_parameter_scan": phase_scan,
        "symmetry_diagnostics": {
            "joint_q_sigma_flip_action_delta": abs(action(x, p) - action(x_joint, Params(sigma=-p.sigma))),
            "E_I_exchange_action_delta": action(x_exchange, p) - action(x, p),
        },
    }
    out = ROOT / "results" / "deep_validation.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    phase_out = ROOT / "results" / "phase_scan.json"
    phase_out.write_text(json.dumps(phase_scan, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(result, indent=2, ensure_ascii=False))
    print(f"\nWrote {out.relative_to(ROOT)} and {phase_out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
