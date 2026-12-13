# Teoría Ipsofacto ORIGEN — Validación Numérica, Astrofísica y en Hardware Cuántico
[![Dependency Graph](https://github.com/dcpracmatic-prog/teoria-ipsofacto-origen/actions/workflows/dependabot/update-graph/badge.svg)](https://github.com/dcpracmatic-prog/teoria-ipsofacto-origen/actions/workflows/dependabot/update-graph)
[![ORIGEN Unit Tests](https://github.com/dcpracmatic-prog/teoria-ipsofacto-origen/actions/workflows/tests.yml/badge.svg)](https://github.com/dcpracmatic-prog/teoria-ipsofacto-origen/actions/workflows/tests.yml)

**Autor:** Arturo Salvador Balderas Hernández — ORCID [0009-0002-9090-8778](https://orcid.org/0009-0002-9090-8778)

Repositorio de validación y falsación experimental del marco geométrico **ORIGEN** ($E \neq I \approx \varnothing$, integral bipolar de reloj de arena $\iint_{e^{0i}}^{\pi^2} \pm E I^2$, y red alternada de baterías $1 \neq 3, 2 \neq 4$).

## Resultados en Hardware Cuántico Superconductor (IBM Quantum, 4,096 shots)

Registros verificables: 8 qubits en [`results/qpu/`](results/qpu/) y campañas 16Q en [`results/results-9/`](results/results-9/) (Kingston) y [`results/results-10/`](results/results-10/) (Fez), sin duplicados entre carpetas.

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

### Lectura honesta de estos números (auditoría 2026-12-13)

- **La corrida de `ibm_fez` no reproduce limpio el patrón de Kingston.** En Kingston, $\langle Z_{\text{diff}}\rangle$ pasa de $+0.0913$ (A) a $-0.0762$ (C, inversión $Z_2$); en Fez pasa de $-0.0161$ (A) a $+0.1089$ (C), con el vacío B en $-0.2070$. La atenuación de A frente al ideal es $51.63\%$ en Fez contra $39.76\%$ en Kingston, compatible con mayor ruido efectivo en esa corrida, pero eso es una explicación posible, no demostrada: con una sola corrida por backend no se puede separar ruido del chip, calibración del día y fluctuación estadística. Se incluye aquí para no seleccionar solo el backend favorable.
- **Robustez no superada:** en ambas campañas 16Q, `PASS_QPU_ROBUSTNESS: false` y `PASS_SIM_NISQ_ROBUSTNESS: false` (error relativo de baterías $39.76\%$ Kingston y $51.63\%$ Fez frente al ideal; simulación ruidosa $27.75\%$). Los demás PASS (antiparalelo, acoplamiento E–I, invariancia $Z_2$, competencia Yukawa) sí dieron `true`, pero el umbral de robustez definido en los propios reportes no se alcanzó.
- **Incertidumbres:** con 4,096 disparos, el error estadístico de una correlación $ZZ$ es del orden de $1/\sqrt{4096} \approx 0.016$ (cota conservadora; promediar pares del mismo lote no los hace independientes). En Kingston, A vs B en baterías difiere $|-0.1603-(-0.1463)| = 0.014$, dentro de ese margen, y en $\langle Z_E Z_I \rangle$ el vacío B ($+0.2001$) supera a ORIGEN A ($+0.1883$). Con estos datos **no** se puede afirmar que A se distingue de B; harían falta más disparos y réplicas por backend.

### Resumen de validación en GPU 3D y Datos Observacionales
- **Retiradas el 2026-12-13 por falta de respaldo en este repo:** las afirmaciones anteriores sobre PDE 3D QUMOND $128^3$, SPARC ($\chi^2_{\text{red, med}} = 11.29$, que además sería un ajuste pobre frente al $\approx 1$ de un buen ajuste) y KiDS-1000/Brouwer+21 ($\chi^2_{\text{red}} = 4.99$). No hay JSON de esas líneas en `results/` ni salidas ejecutadas en los notebooks correspondientes. Volverán solo cuando se incluyan los JSON y notebooks ejecutados que las respalden.
- **Cosmología Pantheon+SH0ES (MCMC `emcee`):** Notebook `ORIGEN_PantheonPlus_MCMC.ipynb` listo para ejecución y falsación frente a $\Lambda$CDM con matriz de covarianza completa `STAT+SYS`.

## Versión del código y tests

- `src/origen/action.py` es la formulación **v0.9, congelada como archivo histórico** de esta campaña ($r_e=r_i=+0.2$, $A$ esclavo de $q^2$). La validación posterior **v1.0** (2026-12-13, Kaggle, CPU) usa masas negativas $m^2=-0.5$ con condensado E/I estable ($\langle|E|\rangle\approx0.79$) y campo $A$ con doble pozo y difusión propios; la cintura solo apareció con frontera impuesta, no espontánea en periódico. Notebooks: [1D](https://www.kaggle.com/code/dcpracmatic/origen-v1-0-1d-condensado-y-a-propio-2026-12-13), [2D](https://www.kaggle.com/code/dcpracmatic/origen-v1-0-2d-hourglass-2026-12-13), [auditoría de cintura](https://www.kaggle.com/code/dcpracmatic/origen-v1-0-2d-auditoria-cintura-2026-12-13). La v1.0 aún no está portada a `src/`; hasta entonces este repo documenta la v0.9.
- **Tests ejecutados en Kaggle el 2026-12-13** sobre snapshot byte-idéntico del commit `65cb394` (hashes de blob verificados): `pytest -q` → **14 passed** (Python 3.13.18, numpy 2.1.3, scipy 1.16.3, matplotlib 3.10.0, pytest 8.4.2), y el demo `python -m origen.run_demo` salió con código 0. Notebook: [teoria-ipsofacto-origen tests 2026-12-13](https://www.kaggle.com/code/dcpracmatic/teoria-ipsofacto-origen-tests-2026-12-13).

## Estructura del Repositorio

Actualizado el 2026-12-13 (v1.1 + auditoría + EQG malla). Contenido verificado: 69 archivos. Limpieza: los duplicados exactos 16Q de Kingston y Fez se retiraron de `results/qpu/`; cada campaña queda una sola vez en `results-9/` y `results-10/`.

- `src/origen/`: Módulos base (`action.py`, `network_bridge.py`, `run_demo.py`).
- `notebooks/` (14): Notebooks autosuficientes listos para Kaggle y IBM Quantum.
  - Validación y falsación: `ORIGEN_3D_GPU_Validation.ipynb`, `ORIGEN_Hourglass_Bipolar_Audit.ipynb`, `ORIGEN_Lensing_and_PDE_Falsation_v2.ipynb`, `ORIGEN_Observational_SPARC_Falsation.ipynb`, `ORIGEN_QUMOND_Hourglass_3D_GPU.ipynb`, `ORIGEN_PantheonPlus_MCMC.ipynb`.
  - QPU: `ORIGEN_QPU_Discrete_Core.ipynb`, `ORIGEN_QPU_v2_Controlled_Audit.ipynb`, `ORIGEN_QPU_16Q_2x4_Lattice.ipynb`.
  - TIF: `ORIGEN_QPU_nucleo_discreto_2x2_TIF.ipynb` (8 qubits, red 2×2), `ORIGEN_QPU_16Q_malla_2x4_TIF.ipynb` y `ORIGEN_QPU_16Q_malla_2x4_TIF_2.ipynb` (16 qubits, malla 2×4) y `ORIGEN_QPU_16Q_pruebas_completas_EQG_malla.ipynb` (pruebas completas de la teoría con layout EQG malla, Kingston job `dcfg060m0k8s738nousg`), más `teoria-ipsofacto-origen-tests-2026-12-13.ipynb` (tests en Kaggle).
- `experiments/` (6 scripts) y `tests/` (3 archivos): Scripts de validación CPU y pruebas unitarias (`pytest`).
- `results/`: Reportes JSON de validación CPU y GPU.
- `results/qpu/`: Reportes de 8 qubits (`ibm_kingston`, `ibm_marrakesh`) con `Job IDs` verificables. Los 16Q viven en `results-9/` (Kingston) y `results-10/` (Fez), sin duplicar.
- `results/results-9/` y `results/results-10/`: Resultados de las corridas 16Q (reporte, conteos crudos, gráficas y zip de resultados).
- `results/eqg/`: Pruebas completas de la teoría con EQG malla en QPU (reporte, conteos crudos y gráfica).
- `origen-v0.3/`: Polaridades independientes con desfase (código, notebook, informe, CSV y gráficas); deriva secular de la razón $I/E$ sin ciclo límite ni atractor.
- `paper/`: Sección experimental lista para LaTeX (`.tex`) y Word (`.docx`).
- `.github/workflows/tests.yml`: Integración continua con `pytest`.
- Raíz: `pyproject.toml`, `requirements.txt`, `.gitignore` y `LICENSE` (AGPL-3.0).
