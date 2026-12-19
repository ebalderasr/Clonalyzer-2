# Reproducción de los resultados de CHO fed-batch SFH

Verificación realizada con el archivo canónico
`cho-fedbatch-sfh/resultados/cinetica_formato_clonalyzer.csv`.
Contiene 258 filas, cuatro clonas y doce cultivos independientes.

## Resultado

| Comparación | Resultado |
|---|---|
| 129 intervalos, μ y cuatro tasas metabólicas | Coinciden. Error absoluto máximo de 7.78 × 10⁻¹⁶ |
| 168 valores por cultivo y fase, siete parámetros | Coinciden con el CSV de referencia redondeado a seis decimales. Error máximo de 4.98 × 10⁻⁷ |
| R² y número de puntos de las regresiones de μ | Coinciden con la precisión de exportación de SFH |
| 39 comparaciones de Tukey contra WT disponibles | Coinciden con las cuatro cifras significativas de la referencia |
| Heatmap, 36 celdas | Coinciden los 30 enteros impresos, los símbolos y las seis celdas sin referencia |
| IVCD de muestras medidas hasta 288 h | Coincide en los doce cultivos |
| VCD máxima, viabilidad y lactato final | Coinciden con la precisión del CSV de referencia |

Los resúmenes comparados incluyen μ, qGlc, qLac, qGln, qGlu, Y Lac/Glc y
Y Glu/Gln. Clonalyzer informa Lac/Glc en g/g. SFH lo informa en mol/mol.
La conversión para compararlos es `g/g × 180.156 / 89.07`.
Esta conversión no cambia el porcentaje relativo ni las p de Tukey.

## Ajustes para reproducir este ejemplo

El análisis general sigue teniendo valores predeterminados. Estos ajustes son
específicos del ejemplo y no se aplican automáticamente a otros cultivos.

1. Cargar el archivo canónico y seleccionar **Fed-batch**.
2. Mantener volúmenes registrados **después** del muestreo y tasas de fase por
   **Integral balance**. El inicio de alimentación se detecta desde `is_post_feed`.
3. Seleccionar **WT** como control en resultados. Puede tener cualquier otro
   nombre en otro archivo. No se identifica por nombre de forma automática.
4. En **Exponential**, usar 0 a 72 h para tasas metabólicas.
   En **Growth rate estimate**, elegir **Log-linear regression**, de 0 a 96 h.
5. En **Stationary**, usar 96 a 288 h y regresión de μ también de 96 a 288 h.
6. Para comparar significancias, activar las pruebas y elegir **ANOVA + Tukey**,
   con α = 0.05. Se usan los cuatro grupos, como en la referencia.
7. El heatmap **Change vs control (%)** muestra ambas fases. Para la figura de
   IVCD de SFH, elegir **Figure options → Cell integral → Measured samples**.

Las opciones iniciales de μ por intervalos y Welch con Holm se conservan.
Responden a definiciones diferentes. No deben presentarse como equivalentes a
regresión y Tukey, aunque partan del mismo CSV.

## Precisión del heatmap

SFH guarda primero los valores de fase redondeados a seis decimales y luego
calcula el heatmap leyendo ese CSV. Clonalyzer mantiene la precisión completa.
Por eso el porcentaje no redondeado puede diferir hasta **0.009247 puntos
porcentuales**. Los enteros que se imprimen en las 30 celdas calculables coinciden.
No se redondean los cálculos de Clonalyzer para forzar una coincidencia artificial.

Los seis valores ausentes corresponden a referencias estacionarias inestables de
qGln y qGlu. No se rellenan con cero. La escala satura en ±100%, pero las celdas
conservan sus porcentajes reales. Los puntos corresponden al método elegido.

## Las dos integrales celulares

La integral biológica de Clonalyzer une el estado post-feed con la siguiente
muestra. La integral descriptiva de SFH une los extremos pre-feed medidos.
No son la misma definición cuando el alimento diluye la VCD.

En este archivo, la IVCD biológica es entre **1.103% y 1.347% menor** que la
integral descriptiva. Ambas se conservan por separado en el CSV:

- `IVCD_cum_cells_h_per_mL`: intervalos biológicos, opción inicial.
- `IVCD_measured_cum_cells_h_per_mL`: extremos medidos, equivalente a SFH.

Para expresarlas como millones de células·día/mL, dividir entre `24 × 10⁶`.
La opción de figura no cambia los normalizadores de las tasas específicas.

## Repetir la verificación

Desde Clonalyzer, con un Python que tenga numpy, pandas y scipy:

```bash
python scripts/verify_sfh.py /ruta/cho-fedbatch-sfh --output-dir /tmp/clonalyzer-sfh-audit
```

El comando lee la referencia sin modificarla. Compara los intervalos con sus
funciones de cálculo y los resúmenes con sus tablas publicadas. Detiene la
verificación si falla alguna tolerancia o si cambian símbolos o celdas ausentes.

Los resultados registrados están en [report.json](validation/sfh/report.json),
[comparación por fase](validation/sfh/phase_comparison.csv),
[comparación de Tukey](validation/sfh/tukey_comparison.csv),
[comparación del heatmap](validation/sfh/heatmap_comparison.csv) y
[comparación de IVCD](validation/sfh/ivcd_comparison.csv).
