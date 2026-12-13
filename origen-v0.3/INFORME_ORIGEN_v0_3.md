# ORIGEN v0.3 — Polaridades independientes y desfase

**Autor:** Arturo Salvador Balderas Hernández — ORCID [0009-0002-9090-8778](https://orcid.org/0009-0002-9090-8778)

## Sistema ensayado
Se integra, por tramos entre cambios de signo:
\[
I'=\lambda_E\sigma_E(x)EI^2,\qquad
E'=-\lambda_I\sigma_I(x)IE^2.
\]
Se usan campos positivos, \(\lambda_E=\lambda_I=0.5\), \(E(0)=I(0)=0.5\), periodo \(T=4\), y ondas cuadradas de 50% de ciclo con desfase relativo \(\phi\in\{0,\pi/4,\pi/2,3\pi/4,\pi\}\).

## Identidad estructural exacta para acoplamientos iguales
Con \(P=EI\) y \(\lambda_E=\lambda_I=\lambda\):
\[
P'=\lambda(\sigma_E-\sigma_I)P^2,\qquad
(1/P)'=-\lambda(\sigma_E-\sigma_I).
\]
Por tanto, el producto \(EI\) ya no es constante instantáneamente cuando las polaridades difieren. Para ondas cuadradas de igual ciclo útil, la integral de \(\sigma_E-\sigma_I\) sobre un periodo completo es cero; así, \(1/(EI)\) vuelve a su valor inicial al final de cada periodo, siempre que no se alcance una singularidad.

La razón de campos satisface:
\[
(\ln(I/E))'=\lambda(\sigma_E+\sigma_I)EI.
\]
Aunque el patrón de forzamiento se repite, esta integral ponderada puede acumular una deriva neta por periodo. Esa deriva es la ruptura de reversibilidad más importante observada aquí.

## Interpretación correcta
- \(\phi=0\): polaridades sincronizadas; \(EI\) permanece constante y no hay deriva neta de la razón tras un periodo.
- \(0<\phi<\pi\): hay intervalos de signos discordantes; \(EI\) oscila dentro del ciclo y la razón \(I/E\) acumula deriva secular.
- \(\phi=\pi\): polaridades opuestas; \(\sigma_E+\sigma_I=0\), por lo que la razón \(I/E\) permanece constante, aunque \(EI\) oscila dentro del ciclo.
- El resultado no es un ciclo límite ni un atractor extraño: es un sistema no autónomo, periódicamente forzado, con deriva acumulativa en una dirección del espacio de estados.

## Singularidades y límites
La variable \(W=1/(EI)\) evoluciona linealmente por tramos. Una singularidad de producto requeriría \(W\to0\). En los casos mostrados, \(W\) permanece positivo y periódico. Sin embargo, la deriva de la razón puede hacer que uno de los campos crezca mucho mientras el otro disminuye. La simulación larga se detiene preventivamente al alcanzar 50; esta detención no se interpreta como divergencia matemática ni como colapso físico.

## Parámetros numéricos
Integrador DOP853, tolerancias relativas \(10^{-10}\), absolutas \(10^{-12}\), segmentación exacta en cada discontinuidad de las ondas cuadradas y umbral preventivo \(\max(E,I)=50\).

## Conclusión
El desfase rompe el invariante \(EI=\mathrm{constante}\) dentro del ciclo, pero para ondas cuadradas simétricas el producto retorna al mismo valor al cierre de cada periodo. La novedad dinámica es la deriva secular de la razón entre campos. No se ha encontrado evidencia de un anillo estable, ciclo límite, atractor extraño ni umbral \(\pi\) crítico. El valor \(\phi=\pi\) es un caso simétrico especial (polaridades opuestas), no un umbral de colapso.
