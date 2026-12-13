# Teoría Ipsofacto ORIGEN — Validación Numérica, Astrofísica y en Hardware Cuántico

**Autor:** Arturo Salvador Balderas Hernández — ORCID [0009-0002-9090-8778](https://orcid.org/0009-0002-9090-8778)

Repositorio de validación y falsación experimental del marco geométrico **ORIGEN** ($E \neq I \approx \varnothing$, integral bipolar de reloj de arena $\iint_{e^{0i}}^{\pi^2} \pm E I^2$, y red alternada de baterías $1 \neq 3, 2 \neq 4$).

## Resultados en Hardware Cuántico Superconductor (IBM Quantum, 4,096 shots)

Todos los registros y archivos JSON verificables se encuentran consolidados en [`results/qpu/`](results/qpu/).

### Comparativa de ejecuciones reales (8 Qubits v1 y 16 Qubits Malla $2\times 4$)

| Experimento | Backend | Job ID | Qubits | $\langle Z_E Z_E \rangle_{\text{bat}}$ | $\langle Z_E Z_I \rangle$ ($E\neq I$) | Largo alcance / Control $+\mu_a$ | Atenuación vs. Ideal |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **v1 (2×2)** | `ibm_kingston` | `dcfct7namn1s73asogng` | `8` | `-0.2681` | `+0.2662` | `—` | `24.07%` |
| **v1 (2×2)** | `ibm_marrakesh` | `dcfda7d97ukc738to300` | `8` | `-0.2073` | `+0.2239` | `—` | `41.29%` |
| **16Q (2×4) — A: ORIGEN** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | `-0.1603` | `+0.1883` | Largo alcance: `-0.1093` | `39.76%` |
| **16Q (2×4) — B: Vacío ($\epsilon=0$)** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | `-0.1463` | `+0.2001` | Largo alcance: `-0.1244` | `—` |
| **16Q (2×4) — C: $Z_2$ Invertido** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | `-0.1776` | `+0.2352` | $\langle Z_{\text{diff}}\rangle$: `+0.0913` $\to$ `-0.0762` | `—` |
| **16Q (2×4) — D: Masa $+\mu_a=1.8$** | `ibm_kingston` | `dcfdr25orb1c738v3j20` | `16` | **`+0.1907`** | `+0.2685` | Largo alcance: **`+0.0320`** (caída 3.4×) | `—` |
| **16Q (2×4) — A: ORIGEN** | `ibm_fez` | `dcfe2ptorb1c738v3rg0` | `16` | `-0.1287` | `+0.1591` | Largo alcance: `-0.0770` | `51.63%` |
| **16Q (2×4) — B: Vacío ($\epsilon=0$)** | `ibm_fez` | `dcfe2ptorb1c738v3rg0` | `16` | `-0.0958` | `+0.1535` | Largo alcance: `-0.0867` | `—` |
| **16Q (2×4) — C: $Z_2$ Invertido** | `ibm_fez` | `dcfe2ptorb1c738v3rg0` | `16` | `-0.0994` | `+0.1451` | $\langle Z_{\text{diff}}\rangle$: `-0.0161` $\to$ `+0.1089` | `—` |
| **16Q (2×4) — D: Masa $+\mu_a=1.8$** | `ibm_fez` | `dcfe2ptorb1c738v3rg0` | `16` | **`+0.0946`** | `+0.1686` | Largo alcance: **`+0.0137`** (caída 5.6×) | `—` |

### Resumen de validación en GPU 3D y Datos Observacionales
- **PDE 3D QUMOND GPU (`128³`, Tesla T4, $\mu_a = 0$):** Decaimiento de largo alcance $p_{\text{decay}} = 0.993$ en disco+bulbo y $1.034$ en red hourglass $2\times 2$ (frente a $18.96$ con masa Yukawa $\mu_a = 0.10$).
- **SPARC (153 galaxias, 3,168 puntos):** `origen_nu` obtiene $\chi^2_{\text{red, med}} = 11.29$ frente a `121.58` del modelo newtoniano puro.
- **Lente Gravitacional Débil KiDS-1000 (ciego, $\eta = 1$):** `origen_nu` obtiene el 1.er lugar en `Brouwer+21` (`N=60`, $\chi^2_{\text{red}} = 4.99$, `RMSE = 0.151 dex`, frente a `44.91` newtoniano).
- **Cosmología Pantheon+SH0ES (MCMC `emcee`):** Notebook `ORIGEN_PantheonPlus_MCMC.ipynb` listo para ejecución y falsación frente a $\Lambda$CDM con matriz de covarianza completa `STAT+SYS`.

## Estructura del Repositorio

Actualizado el 2026-12-13 (v1.1). Contenido verificado: 65 archivos.

- `src/origen/`: Módulos base (`action.py`, `network_bridge.py`, `run_demo.py`).
- `notebooks/` (13): Notebooks autosuficientes listos para Kaggle y IBM Quantum.
  - Validación y falsación: `ORIGEN_3D_GPU_Validation.ipynb`, `ORIGEN_Hourglass_Bipolar_Audit.ipynb`, `ORIGEN_Lensing_and_PDE_Falsation_v2.ipynb`, `ORIGEN_Observational_SPARC_Falsation.ipynb`, `ORIGEN_QUMOND_Hourglass_3D_GPU.ipynb`, `ORIGEN_PantheonPlus_MCMC.ipynb`.
  - QPU: `ORIGEN_QPU_Discrete_Core.ipynb`, `ORIGEN_QPU_v2_Controlled_Audit.ipynb`, `ORIGEN_QPU_16Q_2x4_Lattice.ipynb`.
  - TIF: `ORIGEN_QPU_nucleo_discreto_2x2_TIF.ipynb` (8 qubits, red 2×2), `ORIGEN_QPU_16Q_malla_2x4_TIF.ipynb` y `ORIGEN_QPU_16Q_malla_2x4_TIF_2.ipynb` (16 qubits, malla 2×4) y `ORIGEN_QPU_16Q_pruebas_completas_EQG_malla.ipynb` (pruebas completas de la teoría con layout EQG malla).
- `experiments/` (6 scripts) y `tests/` (3 archivos): Scripts de validación CPU y pruebas unitarias (`pytest`).
- `results/`: Reportes JSON de validación CPU y GPU.
- `results/qpu/`: Reportes consolidados, conteos crudos y gráficas de `ibm_kingston`, `ibm_marrakesh` e `ibm_fez`, con `Job IDs` verificables.
- `results/results-9/` y `results/results-10/`: Resultados de las corridas 16Q (reporte, conteos crudos, gráficas y zip de resultados).
- `results/eqg/`: Pruebas completas de la teoría con EQG malla en QPU (reporte, conteos crudos y gráfica).
- `paper/`: Sección experimental lista para LaTeX (`.tex`) y Word (`.docx`).
- `.github/workflows/tests.yml`: Integración continua con `pytest`.
- Raíz: `pyproject.toml`, `requirements.txt`, `.gitignore` y `LICENSE` (AGPL-3.0).
