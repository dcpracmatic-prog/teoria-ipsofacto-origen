"""Puente funcional de ORIGEN:
Conecta el diagrama recursivo de 4 esquinas (1 != 3, 2 != 4) y la ecuación semilla
(E != I approx empty, remanente de cancelación imperfecta en E*I^2 y fase phi)
con la métrica efectiva emergente (factor de atasco dv*dz) y la dinámica de pares Q_net=0.
"""
from __future__ import annotations
import numpy as np


def four_corner_cell_residual(
    E_plus: np.ndarray,
    I_plus: np.ndarray,
    E_minus: np.ndarray,
    I_minus: np.ndarray,
    epsilon_imperfection: float = 0.05,
) -> dict[str, np.ndarray]:
    """Calcula la celda de 4 esquinas:
      1 (verde, +E) != 3 (naranja, -E)
      2 (verde, +I) != 4 (naranja, -I)
    Si la cancelación fuera perfecta (epsilon=0 y ramas iguales), el remanente sería 0 (vacío).
    Con imperfección de ensamblaje, el remanente (+E*I^2) - (1-eps)*(-E*I^2) alimenta la fase phi.
    """
    term_green = E_plus * (I_plus ** 2)
    term_orange = E_minus * (I_minus ** 2)
    # Remanente de 3ra ley imperfecta: (+EI^2) - (1 - eps)*(EI^2)_opuesto
    remnant = term_green - (1.0 - epsilon_imperfection) * term_orange
    # Asimetría 1!=3 y 2!=4
    asym_E = E_plus - E_minus
    asym_I = I_plus - I_minus
    return {
        "remnant": remnant,
        "asym_E": asym_E,
        "asym_I": asym_I,
        "atasco_density": np.abs(term_green) + np.abs(term_orange),
    }


def emergent_metric_from_atasco(
    atasco_density: np.ndarray,
    alpha_sat: float = 0.5,
) -> dict[str, np.ndarray]:
    """Extrae la métrica efectiva (factor de volumen dv y dilatación temporal dz)
    a partir de la densidad de atasco local de bloques N^4:
      - Donde atasco = 0 (vacío): g_00 = 1, dv = 1, dz = 1 (espacio plano sin deformación).
      - Donde atasco > 0 (macro-masa): la onda (sin+cos) se satura -> dz aumenta (reloj más lento)
        y dv se comprime: g_00 = 1 / (1 + alpha * atasco).
    """
    sat = 1.0 + alpha_sat * np.maximum(atasco_density, 0.0)
    g_00 = 1.0 / sat                  # Dilatación temporal gravitacional efectiva (< 1 en masa)
    dz_eff = np.sqrt(sat)             # Diferencial de tiempo expandido
    dv_eff = 1.0 / np.sqrt(sat)       # Compresión radial de volumen
    wave_amp = np.sqrt(2.0) * g_00    # Amplitud de sin(phi)+cos(phi) amortiguada por atasco
    return {
        "g_00": g_00,
        "dz_eff": dz_eff,
        "dv_eff": dv_eff,
        "wave_amp": wave_amp,
    }


def recursive_four_corner_laplacian(field: np.ndarray, levels: int = 3) -> np.ndarray:
    """Operador multiescala recursivo sobre la retícula (análogo al diagrama fractal de bloques):
    combina acoplamiento local (escala 1) con puentes de nivel superior (escala 2, 4, ...).
    """
    out = np.zeros_like(field, dtype=float)
    weight_sum = 0.0
    for lvl in range(levels):
        stride = 2 ** lvl
        w = 0.5 ** lvl
        lap_lvl = 2.0 * field - np.roll(field, stride) - np.roll(field, -stride)
        out += w * lap_lvl
        weight_sum += w
    return out / weight_sum
