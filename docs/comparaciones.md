# Ventanas, comparaciones contra control y heatmap

## Uso

La carga inicial no pide una fase exponencial. Las ventanas de resumen se eligen
en sus pestañas de barras (inicialmente 0–96 h para exponencial). El inicio de
alimentación es otro ajuste, exclusivo de Fed-batch: vacío usa las marcas
`is_post_feed` de cada cultivo; una hora manual se aplica a todos los cultivos.
Ese ajuste determina cuándo cambian los balances de concentración a masa,
independientemente de las ventanas de resumen.

La citometría empieza plegada y desactivada. Al activarla se seleccionan canales;
cerrar el panel conserva la selección. Desactivarla excluye sus columnas de la
validación numérica y del cálculo, incluidas las correlaciones. Los canales no
seleccionados también se omiten. Una selección activa sin canales se debe corregir
o desactivar antes del análisis.

Una hora manual de alimentación no sustituye mediciones pre/post ni volúmenes.
Si contradice una muestra post-feed anterior, el análisis lo indica. Si cae dentro
de un intervalo sin una muestra posterior al alimento en ese límite, no se atribuye
ese cambio al metabolismo: el intervalo se excluye y las integrales acumuladas
quedan desconocidas. Las tasas de intervalos posteriores medidos siguen disponibles.

Después de analizar el CSV aparecen tres pestañas:

- **Barras exponencial:** parámetros de la ventana exponencial, con inicio y fin editables.
- **Barras estacionaria:** los mismos parámetros para una ventana independiente.
- **Heatmap Z:** perfiles de las clonas en la fase seleccionada. Sigue automáticamente
  la ventana de la pestaña de barras correspondiente.

Cambiar un límite recalcula el resumen sin volver a cargar los datos. Solo se
incluyen intervalos biológicos completos dentro de la ventana; no se interpolan
mediciones en los límites. Una ventana sin intervalos válidos muestra un mensaje
y no inventa parámetros. Los nombres de las fases son etiquetas elegidas por el
usuario, no una detección automática de fase fisiológica.

La casilla de estadística está **desactivada por defecto**.
Al activarla se puede elegir cualquier clona del archivo como control y α=0.05,
0.01 o 0.001. **Control, activación de estadística y α se comparten entre las tres
pestañas:** modificarlos en una actualiza todas. Las ventanas exponencial y
estacionaria conservan sus límites independientes.
El control aparece siempre primero en barras, heatmap, series temporales,
leyendas y comparaciones personalizadas. Las demás clonas conservan su orden
relativo original. El control siempre es gris (`#8f8d87`), con cualquier paleta.
Al cambiar de control, la clona anterior recupera su color. WT se elige como
control inicial cuando está presente. La selección no activa las pruebas.
Los cambios inválidos quedan señalados y bloquean la exportación hasta corregirlos,
para evitar descargar resultados de una configuración anterior.
El recálculo compartido es atómico: si una ventana es inválida, las tres vistas
se señalan como pendientes y mantienen sus resultados anteriores hasta corregirla.

## Unidad de análisis y prueba

Cada cultivo independiente (`Clone × Rep`) aporta un valor por parámetro.
Para las tasas q se divide el balance total de consumo/producción entre la
integral celular de los mismos intervalos. Los rendimientos son cocientes de
totales con ambos componentes medidos, sujetos a consumo neto positivo superior
al umbral configurado. μ y las derivadas de citometría conservan el peso por
duración. Las barras muestran la media y la desviación estándar muestral entre cultivos.
El [método de cálculo](calculos.md) detalla la base común para ventanas mixtas,
las unidades, los mínimos iniciales de glucosa/glutamina y las columnas de auditoría.
Los tiempos de muestreo no se cuentan como réplicas independientes.
Las horas de cobertura y el número de intervalos se exportan por cultivo y parámetro.
En rendimientos, indican pares medidos aunque su consumo no supere el umbral.
Si faltan mediciones, dos cultivos pueden aportar coberturas diferentes de la
misma ventana; esa limitación aparece en las notas y debe considerarse al interpretar.

Cada clona se compara únicamente con el control mediante una prueba **t de Welch
bilateral**, que no exige igualdad de varianzas entre grupos.
Se requieren al menos dos cultivos medidos por grupo; si ambos grupos tienen
varianza nula no se declara significancia. La tabla distingue resultados
calculados, falta de réplicas y variación no estimable.
Referencia: [SciPy: ttest_ind](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html).

Se aplica corrección **Holm**:

- En barras, la familia es el conjunto de clonas contra control de cada parámetro.
- En el heatmap, la familia incluye todas las comparaciones de parámetros y clonas
  mostradas. Por eso un p ajustado del heatmap puede diferir del de las barras.

Las comparaciones previstas pero no calculables cuentan para el tamaño de la
familia, conservando p ausente en la salida. Se utiliza `p ajustado < α` para
marcar significancia. Referencia: [Holm en multipletests](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html).

Las barras usan asteriscos (* <0.05, ** <0.01, *** <0.001), después de ajustar p.
Las barras, réplicas y asteriscos usan posiciones numéricas explícitas con los
nombres de las clonas como etiquetas. Esto evita que identificadores como `3E8`
se interpreten como coordenadas numéricas y rompan la visualización al activar
estadística. Las réplicas se desplazan ligeramente en horizontal para distinguirlas.
El heatmap usa un punto discreto. La tabla incluye p original, p ajustado,
tamaños de grupo y diferencia de medias. Una celda sin símbolo puede ser no
significativa o no calculable; no constituye una prueba de igualdad.

## Valor Z

Para cada parámetro se calcula primero la media de los cultivos de cada clona.
Luego se estandarizan esas medias entre las clonas medidas:

`Z = (media de la clona − media entre clonas) / DE entre medias de clonas`

Se usa `ddof=0`; cada clona tiene el mismo peso en esta estandarización.
La prueba estadística usa los valores por cultivo originales, no los Z.
Una fila constante recibe Z=0. Con menos de dos clonas medidas, Z queda ausente.
Los datos faltantes permanecen vacíos.
Referencia: [SciPy: zscore](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.zscore.html).

## Paletas

El selector asigna colores a las clonas distintas del control. Este queda gris
y primero en todas las barras, incluso con la estadística desactivada. Su color
no se puede editar. Las demás clonas conservan sus selectores individuales.
La paleta inicial usa los colores de `cho-fedbatch-sfh/scripts/estilo.py`.
Se incluyen **Colors, Colorblind Safe, Floral, Waves, Starry, Pearl, Shades of Gray
y Prism Light**, con valores RGB del [catálogo ggprism](https://github.com/csdaw/ggprism/blob/master/data-raw/colour-palettes.yml),
que reproduce esquemas de Prism. [GraphPad describe los esquemas Floral,
Colorblind Safe y los inspirados en arte](https://www.graphpad.com/support/faq/prism-color-schemes/).
Si hay más clonas que colores, se informa de la repetición y se pueden ajustar
los colores manualmente. Las marcas se mantienen opacas para preservar los colores.

Las paletas categóricas se aplican a las clonas. El heatmap conserva una escala
divergente azul–blanco–rojo centrada en cero, porque sus colores representan Z.

## Exportación

El ZIP conserva las figuras de ambas fases y el heatmap, junto con:

- Resúmenes por cultivo de cada ventana.
- Tablas de pruebas con p original y ajustado.
- Z, medias, tamaños de grupo y significancia por celda.
- Ventanas, controles, α, método y notas en JSON.
- Balances e integrales de cada tasa; totales pareados y umbrales de cada rendimiento.

Las nuevas figuras también aparecen en el selector del informe PDF.
Cambiar de paleta conserva las ventanas, el control compartido y las pruebas activadas.
