# Método de cálculo: intervalos y resúmenes integrales

Clonalyzer aplica el método integral usado en SFH para resumir las tasas y los
rendimientos de una ventana. El cálculo se hace primero por cultivo independiente
(`Clone × Rep`); las barras muestran la media y DE muestral entre cultivos.
El heatmap y las pruebas opcionales usan esos mismos valores por cultivo.

## Mediciones y alimentación

El uso habitual en Fed-batch requiere **datos medidos antes y después de cada
alimentación**, tras mezclar el cultivo, con sus tiempos y volúmenes. El salto
pre→post representa una adición, se excluye del metabolismo y el intervalo
biológico siguiente empieza en la muestra post-feed. Los pares pueden compartir
`t_hr`; `is_post_feed` distingue las filas. Una fila post-feed sin pareja previa
no permite rescatar el intervalo que termina en ella: se excluye entero.

Clonalyzer usa las concentraciones que recibe. No calcula una concentración
post-feed por dilución, no copia la anterior y no rellena una medición ausente.
La estimación de valores post-feed en el conjunto **SFH es una excepción de ese
ejemplo**, no un requisito ni una operación del programa. Si se cargan valores
estimados, los resultados dependen de sus supuestos; el CSV actual no distingue
automáticamente una estimación de una medición. La procedencia debe documentarse
con el conjunto de datos.

En la interfaz, el inicio de alimentación se detecta automáticamente desde la
primera fila `is_post_feed = TRUE` de cada `Clone × Rep`. No se solicita una hora
manual. Las ventanas de barras son independientes de esta detección.

La API de Python conserva el parámetro manual opcional para compatibilidad.
No sustituye las mediciones: un intervalo que cruza un inicio sin una base
post-feed en ese límite se excluye.

## Volúmenes y muestreo

Se usan los volúmenes biológicos al inicio y final del intervalo, excluyendo el
material retirado como muestra:

| Registro de `Vol_mL` | Volumen al inicio, V₁ | Volumen al final, V₂ |
|---|---|---|
| Después del retiro | Vol₁ | Vol₂ + Retiro₂ |
| Antes del retiro | Vol₁ − Retiro₁ | Vol₂ |

`Retiro` es `Vol_Removed_mL`, en mL. Si no se proporciona, no se puede corregir
esa pérdida. La convención se elige antes del análisis y debe corresponder al CSV.
Se presupone mezcla homogénea; el retiro no cambia la concentración.

## Tasas por intervalo

Se conserva el método híbrido anterior. Sea X la VCD en células/mL y Δt en horas:

- **Batch:** todas las tasas usan ΔC y `IVCD = (X₁ + X₂) Δt / 2`.
- **Fed-batch, antes de alimentar:** el mismo cálculo por concentración.
- **Fed-batch, desde el primer alimento:** se usan cantidades
  `A = C × V / 1000` y `ITVC = (X₁V₁ + X₂V₂) Δt / 2`, con V en mL.

Glucosa y glutamina tienen signo positivo al consumirse; lactato, glutamato y
proteína, al producirse. Las tasas pueden ser negativas. μ siempre es
`ln(X₂/X₁) / Δt`; las derivadas de citometría son `(F₂ − F₁) / Δt` y requieren
ambos extremos medidos. El salto de alimentación no aporta ninguna de estas tasas.

## Una base común para resumir una ventana

Solo entran intervalos completos dentro de `[inicio, fin]`. No se interpola un
límite ni se obliga a asignar el intervalo a otra fase. Los nombres exponencial
y estacionaria son etiquetas de las ventanas elegidas, no detecciones fisiológicas.

En **Batch**, el balance ΔA guarda cambios de concentración en g/L, mg/L o
mmol/L. La exposición celular es `E = 1000 × IVCD`, en células·h/L.
No se necesitan volúmenes y un `Vol_mL` presente no se usa en este modo.

En **Fed-batch**, todos los intervalos del resumen usan cantidades en g, mg o
mmol y `E = ITVC`, en células·h. Para los intervalos iniciales calculados por
concentración, se convierte `ΔA = ΔC × Vmedio / 1000`, con
`Vmedio = (V₁ + V₂) / 2` en mL. Es la cantidad equivalente del cálculo por
concentración, no el descenso bruto de masa causado por retirar muestras.
Para los intervalos posteriores al alimento, se usan directamente los cambios
de cantidad calculados entre sus extremos biológicos.

Así se pueden mover las ventanas a través del primer alimento sin sumar g/L
con g ni IVCD con ITVC. Si los volúmenes de un intervalo inicial difieren,
el resumen utiliza explícitamente esta conversión de SFH y su ITVC; no supone
que IVCD × Vmedio sea idéntico a ITVC.

Para cada tasa y cultivo:

`q_fase = K × Σ ΔAᵢ / Σ Eᵢ`

| Tasa | Unidad del balance (Fed-batch; Batch añade /L) | K | Unidad del resultado |
|---|---|---|---|
| qGlc | g consumidos | 24 × 10¹² / 180.156 | pmol/célula/día |
| qLac | g producidos | 24 × 10¹² / 89.07 | pmol/célula/día |
| qGln | mmol consumidos | 24 × 10⁹ | pmol/célula/día |
| qGlu | mmol producidos | 24 × 10⁹ | pmol/célula/día |
| qP | mg producidos | 24 × 10⁹ | pg/célula/día |

Cada tasa suma **solo los intervalos con su balance disponible y E positiva**.
Si falta glutamato, no se divide lo medido entre las células·hora de los intervalos
que no tienen dato. No se sustituyen ausencias por cero.

El valor integral permite reconstruir el balance usado: `Σ ΔA = q_fase × Σ E / K`.
Ese cierre es una identidad del estimador, no una validación independiente de los
datos o de los supuestos de un valor estimado. Reemplaza a la media temporal de
tasas que usaban las versiones anteriores; ambos estimadores responden a preguntas
distintas y pueden diferir cuando cambia la población celular.

**μ y las derivadas de citometría conservan el peso por tiempo:**
`valor_fase = Σ(valorᵢ × Δtᵢ) / Σ Δtᵢ`, sobre sus intervalos disponibles.
μ no es una regresión de ln(X) ni incluye los saltos de dilución del alimento.

qC conserva su definición a partir de los componentes disponibles de glucosa,
glutamina y consumo de lactato: `6 ΔGlc_mol + 5 ΔGln_mol + 3 max(−ΔLac_mol, 0)`.
Se acumula ese balance por intervalo y se normaliza con su exposición válida.
No representa todas las fuentes de carbono del medio.

## Elegir cómo se resume una fase

La opción **Tasas por fase** de la interfaz, o `phase_method` en la API, decide cómo
se condensa una ventana a partir de sus intervalos.

| | `integral` (por defecto) | `duration_weighted` |
|---|---|---|
| Tasas q | balance medido ÷ exposición celular de los mismos intervalos | promedio de las tasas de intervalo, pesado por duración |
| Rendimientos | cociente de totales emparejados | promedio de los cocientes, pesado por duración |
| µ y derivadas de citometría | pesado por duración | pesado por duración |
| ¿Cierra el balance? | **sí**, 0.000000 % de error | no, hasta 7.56 % |

La prueba que separa a los dos es directa: multiplicar la tasa de la fase por la
exposición celular de la fase tiene que devolver el sustrato que el cultivo consumió
de verdad. El método integral lo devuelve exacto por construcción. El pesado por
duración no, porque pesa igual un intervalo de un día que uno de tres con el triple
de células.

`duration_weighted` se conserva para repetir y comparar resultados de antes del 18 de
diciembre de 2026, no porque sea equivalente. Si vas a publicar, usa el integral.

**No es una opción de lote alimentado.** La diferencia aparece siempre que la
exposición celular por hora cambia entre intervalos, que es lo que pasa en cualquier
cultivo que crezca o decaiga. Medida sobre el juego de datos SFH llega al 10.2 % en
modo lote y al 16.4 % en lote alimentado, así que el selector se ofrece en los dos.

Cada parámetro de los CSV de resumen por fase viene acompañado de su `*_estimator`, que dice cuál de los dos
se aplicó a ese parámetro. Es lo que permite comprobarlo después sin fiarse de la
memoria de quién corrió el análisis.

## Rendimientos y consumos pequeños

Un rendimiento de fase es el **cociente de totales de los mismos intervalos**,
no una media de rendimientos ni un cociente entre tasas con coberturas diferentes:

- `Y Lac/Glc = Σ ΔLac / Σ ΔGlc`, en g/g.
- `Y Glu/Gln = Σ ΔGlu / Σ ΔGln`, en mol/mol.
- `Y células/Glc = Σ Δcélulas / (Σ ΔGlc × 1000 / 180.156)`, en células/mmol.
- `Y células/Glu = Σ Δcélulas / Σ ΔGlu`, en células/mmol; requiere producción neta de Glu.

Solo se suman pares con ambos componentes disponibles y exposición positiva.
Se incluyen cambios con su signo, también si el sustrato aumentó en un intervalo;
lo que debe superar el umbral es el **consumo neto de la ventana**. No se seleccionan
solo los intervalos que consumen, ni solo los rendimientos de intervalo publicables.
En el periodo inicial de Fed-batch, Δcélulas usa `(X₂−X₁) × Vmedio`; después,
`X₂V₂−X₁V₁`. En Batch usa `(X₂−X₁) × 1000`, en células/L.

Los filtros iniciales de SFH, editables en **Rendimientos: consumo mínimo**, son:

| Denominador | Mínimo por intervalo equivalente |
|---|---|
| Glucosa, para Lac/Glc y células/Glc | 0.1 g/L |
| Glutamina, para Glu/Gln | 0.05 mmol/L |

Por intervalo, se exige consumo estrictamente mayor que el mínimo; en balance
de cantidades se multiplica el mínimo por el volumen medio en L.
Por fase se aplica la convención conservadora de SFH:

`umbral_fase = mínimo × Npares × volumen_medio_de_la_ventana_en_L`

En Batch el factor de volumen vale 1. En Fed-batch, el volumen medio es la media
de los volúmenes medios de todos los intervalos de la ventana con exposición válida;
`Npares` cuenta solo los intervalos con ambos componentes. Si el consumo neto no
supera estrictamente el umbral, el rendimiento queda ausente.

Estos mínimos **no son una resolución universal de YSI**, un límite de detección
ni un cálculo de incertidumbre. Multiplicar por N es un filtro conservador del
método SFH; no modela la covarianza de mediciones compartidas entre intervalos.
Adapta los valores a tu método analítico. Un mínimo cero elimina ese margen,
pero sigue exigiendo consumo neto positivo. Las tasas q no se filtran por estos
mínimos. Células/Glu mantiene únicamente su condición de producción neta positiva,
sin un mínimo analítico específico de glutamato.

## CSV, estadística y cambios respecto a versiones previas

La cinética exporta `phase_balance_basis` (`amount` o `concentration`),
`phase_cell_integral`, `phase_threshold_volume_L` y los `delta_*_balance`.
Sus unidades son las descritas arriba según la base. El balance de carbono está
en pmol C o pmol C/L. Los resúmenes añaden, según el parámetro:

- `_balance_total` y `_cell_integral`, para reproducir q.
- `_numerator_total`, `_denominator_total` y `_denominator_threshold`, para reproducir Y.
- `_n_intervals` y `_coverage_h`, para conocer los datos utilizados.
- `_estimator`: `integral_ratio`, `ratio_of_totals`, `duration_weighted` o `log_linear_regression`.

En un rendimiento filtrado, la cobertura refleja los pares medidos aunque el
resultado sea ausente; no demuestra consumo cuantificable. Los ajustes y notas
JSON registran el estimador y los mínimos elegidos. Cambiar esos mínimos requiere
volver a analizar; cambiar una ventana recalcula automáticamente sus balances.

En el ZIP, los archivos `windows/exp_replicate_summary.csv` y
`windows/stat_replicate_summary.csv` contienen las ventanas elegidas en las pestañas,
con sus límites explícitos. `data_exp_phase_summary.csv` refleja la ventana exponencial actual
en la exportación del navegador. `data_kinetics_processed.csv` contiene los intervalos.

Las barras y los heatmaps usan estos valores por cultivo. Welch con Holm sigue
siendo el método de prueba inicial. ANOVA con Tukey HSD está disponible como
alternativa explícita. μ conserva el promedio por intervalos como opción inicial
y ofrece regresión log-lineal sobre muestras pre-feed, con una ventana propia.
No se alteran las tasas instantáneas al cambiar estas opciones.

La IVCD biológica conserva su definición. `IVCD_measured_cum_cells_h_per_mL`
añade una integral descriptiva sobre muestras pre-feed medidas. Se elige cuál
mostrar en Figure options. Esta elección no cambia la exposición usada por q.

El heatmap inicial muestra cambios porcentuales contra el control en ambas fases.
Z-score permanece disponible. Véanse la [guía de comparaciones](comparaciones.md)
y la [verificación contra SFH](reproduccion-sfh.md).

Como comprobación de regresión del ejemplo SFH completo, usando las mismas
ventanas 0–72 h y 96–288 h, las tasas por intervalo se mantienen y los resúmenes
integrales coinciden con su cálculo de referencia. Las medias de los doce
cultivos en la ventana estacionaria cambian así, en pmol/célula/día:

| Tasa | Versión anterior: peso por horas | Actual: balance integral |
|---|---|---|
| qGlc | 0.749672 | 0.724589 |
| qLac | −0.086111 | −0.078382 |

La comparación numérica incluye μ, las cuatro tasas metabólicas y ambos
rendimientos, convirtiendo Lac/Glc de g/g a mol/mol al contrastarlo con SFH.
También se verificó una ventana mixta 0–288 h y se conservan los ausentes
por consumo insuficiente. Esas ventanas son decisiones
del ejemplo, no valores que deban aplicarse automáticamente a otros cultivos.
