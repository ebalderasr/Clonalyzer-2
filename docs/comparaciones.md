# Ventanas, controles y comparaciones

El análisis funciona con valores predeterminados. No requiere seleccionar un
estimador, una prueba estadística ni una ventana antes de comenzar.

## Valores predeterminados

- Tasas específicas por balance integral.
- μ de fase como promedio de las tasas de intervalo ponderado por duración.
- Ventana exponencial inicial de 0 a 96 h. La estacionaria comienza en 96 h.
- Pruebas desactivadas. El método inicial es Welch con Holm y α = 0.05.
- Heatmap de cambio porcentual respecto al control en ambas fases.
- IVCD sobre intervalos biológicos.

Las ventanas son etiquetas de resumen, no una detección fisiológica automática.
Los saltos de alimentación no cuentan como intervalos biológicos. El inicio del
alimento se detecta desde `is_post_feed` por cultivo.

## Control y colores

El selector **Control** está encima de las figuras y también en las vistas de
comparación. Se puede elegir cualquier clona, independientemente de su nombre.
Al cargar datos se asigna inicialmente la primera clona. Ningún nombre tiene un
significado especial. Los colores iniciales se asignan por orden de entrada.

Al seleccionar otro control, aparece primero en barras y leyendas y recibe gris
`#8f8d87`. Su color puede editarse después en **Figure options**, como el de
cualquier clona. Esa edición persiste al modificar ventanas o estadísticas.
Elegir un control diferente vuelve a asignar gris al nuevo control.
Las paletas también aplican gris inicialmente y permiten ajustes posteriores.

El heatmap porcentual omite la columna del control, porque este es su referencia.
Las demás columnas conservan el orden de las clonas del archivo. El Z-score sí
incluye al control.

## Ventanas y μ

Exponencial y estacionaria tienen límites independientes. Solo entran intervalos
completos. Una ventana vacía muestra resultados ausentes y no interpola límites.

**Growth rate estimate** ofrece dos opciones:

- **Interval mean** conserva el promedio de μ por intervalo ponderado por horas.
- **Log-linear regression** ajusta `ln(VCD)` frente al tiempo por `Clone × Rep`.
  Usa solo muestras pre-feed positivas y medidas. Sus límites pueden ser distintos
  de los de las tasas metabólicas. Con dos puntos se informa μ, pero no R².

La ventana real de μ aparece en el título de su gráfica y en las columnas de
exportación. Las tasas instantáneas del CSV no cambian al elegir este estimador.
La regresión no modifica las tasas q ni los rendimientos.

## Pruebas estadísticas

La unidad independiente es el cultivo, no cada tiempo medido. Las barras muestran
media y DE muestral entre cultivos. Control, método de prueba, activación y α se
comparten entre las vistas. Las ventanas de ambas fases siguen siendo independientes.

**Welch + Holm** compara cada clona contra el control sin exigir varianzas iguales.
En barras, Holm corrige las comparaciones de cada parámetro. En el heatmap
porcentual corrige todos los parámetros, clonas y fases mostrados. En el Z-score
corrige los parámetros y clonas de la fase seleccionada. Las comparaciones no
calculables cuentan para el tamaño de familia y conservan p ausente.

**ANOVA + Tukey** realiza ANOVA de una vía y Tukey HSD sobre todas las parejas de
clonas, por parámetro y fase. Las tablas visibles muestran las parejas contra el
control. La corrección incluye todas las parejas, incluso las que no se muestran.
Se requieren al menos dos cultivos medidos en cada grupo. Una comparación no
calculable no se interpreta como igualdad.

Las barras usan asteriscos sobre p ajustado. Los puntos del heatmap indican
`p ajustado < α`. Colores y símbolos representan cosas distintas: magnitud y
significancia, respectivamente. El CSV registra el método y la corrección.

## Heatmap porcentual

Para cada fase y parámetro:

`cambio (%) = 100 × (media de clona − media de control) / |media de control|`

Las fases se muestran juntas. La escala azul, gris y roja satura en ±100%.
El número impreso conserva el porcentaje real, incluso cuando supera esos límites.
Las fichas sobre cada columna usan los colores de clona.

Una celda rayada no representa cero. Se deja ausente cuando falta el dato o la
referencia no es estable: se requieren al menos dos cultivos y
`|media del control| / DE > 2.48`. Un control constante y distinto de cero es válido.
Ese umbral es un criterio fijo de selección de la referencia, no una prueba
estadística general ni un intervalo de confianza ajustado al tamaño muestral.
La tabla exportada distingue referencia inestable y ausencia de datos de la clona.

El mapa usa μ, qGlc, qLac, qGln, qGlu y Y Lac/Glc cuando están disponibles.
La ventana propia de μ se conserva en los datos del cursor y en los ajustes.

**Z-score** permanece disponible como otra vista. Calcula
`Z = (media de clona − media entre clonas) / DE entre medias`, con `ddof=0`.
Una fila constante recibe cero. Con menos de dos clonas medidas, Z queda ausente.

## Integral celular

**Figure options → Cell integral** permite mostrar la IVCD sobre intervalos
biológicos o sobre los extremos de las muestras pre-feed medidas. La segunda
opción muestra una integral descriptiva de los extremos medidos. Ambas usan trapecios,
pero sus extremos difieren cuando una alimentación diluye la VCD.

El CSV exporta ambas columnas. Esta opción cambia la figura de IVCD, no los
normalizadores usados para calcular las tasas específicas.

## Exportación y verificación

ZIP y PDF usan las figuras y ajustes actuales. El ZIP incluye los resúmenes de
ambas fases, pruebas, métodos, ventanas, ambas IVCD y valores del heatmap.
Los porcentajes se guardan en `windows/heatmap_percent_change.csv` y los Z en
`windows/heatmap_z_values.csv`, según la vista elegida.

Una ventana inválida mantiene visibles los resultados anteriores y bloquea las
exportaciones hasta corregirla. La actualización compartida es atómica.

Las [comprobaciones con datos sintéticos](software-checks.md) describen cómo
verificar el software sin conjuntos experimentales ni proyectos externos.
