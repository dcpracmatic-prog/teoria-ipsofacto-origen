# Teoría Ipsofacto ORIGEN

**Autor:** Arturo Salvador Balderas Hernández — ORCID [0009-0002-9090-8778](https://orcid.org/0009-0002-9090-8778)

Repositorio privado de la teoría Ipsofacto ORIGEN: código, notebooks de validación, resultados en hardware cuántico (IBM Quantum) y paper.

---

# ORIGEN Research — Validación Numérica, Astrofísica y en Hardware Cuántico Superconductor

Repositorio oficial de validación y falsación experimental del marco geométrico **ORIGEN** ($E \neq I \approx \varnothing$, integral bipolar de reloj de arena $\iint_{e^{0i}}^{\pi^2} \pm E I^2$, y red alternada de baterías $1 \neq 3, 2 \neq 4$).

## Resultados en Hardware Cuántico Superconductor (IBM Quantum, 4,096 shots)

Todos los registros y archivos JSON verificables se encuentran en [`results/qpu/`](results/qpu/).

### Comparativa de ejecuciones reales (8 Qubits v1 y 16 Qubits Malla $2\times 4$)

| Experimento | Backend | Job ID | Qubits | $\langle Z_E Z_E \rangle_{\text{bat}}$ | $\langle Z_E Z_I \rangle$ ($E\neq I$) | Largo alcance / Control $+\mu_a$ | Atenuación vs. Ideal |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **v1 (2×2)** | `ibm_kingston` | `dcfct7namn1s73asogng` | `8` | `-0.2681` | `+0.2662` | `—` | `24.07%` |
| **v1 (2×2)** | `ibm_marrakesh` | `dcfda7d97ukc738to300` | `8` | `-0.2073` | `+0.2239` | `—` | `41.29%` |
| **16Q (2×4) — A: ORIGEN** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | `-0.1603` | `+0.1883` | Largo alcance: `-0.1093` | `39.76%` |
| **16Q (2×4) — B: Vacío ($\epsilon=0$)** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | `-0.1463` | `+0.2001` | Largo alcance: `-0.1244` | `—` |
| **16Q (2×4) — C: $Z_2$ Invertido** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | `-0.1776` | `+0.2352` | $\langle Z_{\text{diff}}\rangle$: `+0.0913` $\to$ `-0.0762` | `—` |
| **16Q (2×4) — D: Masa $+\mu_a=1.8$** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | **`+0.1907`** | `+0.2685` | Largo alcance: **`+0.0320`** (caída 3.4×) | `—` |

### Resumen de validación en GPU 3D y Datos Observacionales
- **PDE 3D QUMOND GPU (`128³`, Tesla T4, $\mu_a = 0$):** Decaimiento de largo alcance $p_{\text{decay}} = 0.993$ en disco+bulbo y $1.034$ en red hourglass $2\times 2$ (frente a $18.96$ con masa Yukawa $\mu_a = 0.10$).
- **SPARC (153 galaxias, 3,168 puntos):** `origen_nu` obtiene $\chi^2_{\text{red, med}} = 11.29$ frente a `121.58` del modelo newtoniano puro.
- **Lente Gravitacional Débil KiDS-1000 (ciego, $\eta = 1$):** `origen_nu` obtiene el 1.er lugar en `Brouwer+21` (`N=60`, $\chi^2_{\text{red}} = 4.99$, `RMSE = 0.151 dex`, frente a `44.91` newtoniano).

## Estructura del Repositorio
- `src/origen/`: Módulos base (`action.py`, `network_bridge.py`, `run_demo.py`).
- `notebooks/`: Notebooks autosuficientes listos para Kaggle y IBM Quantum.
- `results/qpu/`: Reportes JSON verificables con `Job IDs`, conteos crudos y gráficas de hardware real.
- `paper/`: Sección experimental lista para LaTeX (`.tex`) y Word (`.docx`).
- `experiments/` y `tests/`: Scripts de validación CPU y pruebas unitarias (`pytest`).
- `notebooks/ORIGEN_QPU_16Q_malla_2x4_TIF.ipynb`: Notebook TIF 16 qubits, malla 2×4 (Kaggle / IBM Quantum).
- `results/results-9/` y `results/results-10/`: Resultados de las corridas 16Q (reporte, conteos crudos, gráficas y zip de resultados).
