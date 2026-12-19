# Registro de cambios

## 2026-12-19 (correcciones)

- Las notas y los ajustes exportados nombran el método de fase realmente usado. Con
  `duration_weighted` seguían diciendo que se había usado el balance integral; las
  tasas sí se calculaban con el método elegido. Se exporta además `phase_method`.
- Con regresión log-lineal, las notas ya no dicen que µ se pondera por duración.
- La interfaz aclara que `*_estimator` está en los CSV de resumen por fase.
- Las gráficas se dibujan con su ancho final; antes aparecían cortadas a la derecha
  por un instante, hasta que Plotly se ajustaba a la tarjeta.

## 2026-12-19

### Identidad del proyecto e interfaz en un solo idioma

- **Pie de página como banda de identidad.** Sustituye la línea única anterior por
  cuatro bloques: la marca Clonalyzer 2 con lo que hace y con qué está construido,
  columnas de documentación, proyecto y suite, y la autoría con rol y adscripción
  (Emiliano Balderas Ramírez, bioingeniero, Instituto de Biotecnología, UNAM).
  Cierra con una línea de cita del software y la licencia MIT. Se adapta a tres
  columnas, dos y una según el ancho.
- **La interfaz queda completamente en inglés.** Los errores de validación, las
  notas de cálculo, las notas de cobertura, los avisos de modo y el reporte PDF
  salían en español dentro de una interfaz en inglés. Es un cambio de texto: no
  toca ningún cálculo. Las pruebas que verificaban esos mensajes se actualizaron.
- El modal **Methods** decía «Lote» y «Lote alimentado» mientras el selector decía
  Batch y Fed-batch. Ahora usa los mismos nombres que la interfaz, y se corrigieron
  ocho frases que quedaban cortadas con minúscula tras un punto.
- **El método de resumen por fase se explica donde se elige.** Bajo el selector
  aparece una línea que describe la opción activa y cambia con ella, y el
  desplegable explica por qué solo el integral cierra el balance, que µ y las
  derivadas de citometría se pesan por duración con los dos métodos, y que la
  columna `*_estimator` del CSV registra cuál se usó.
- Botones del PDF: al terminar se restauraban como «PDF completo» y «PDF compacto»
  aunque habían empezado en inglés.
- Metadatos de cabecera: título descriptivo, descripción, autor, canónica, favicon
  y vista previa de enlace, para que la herramienta se presente bien al compartirla.

### Verificación

- Las 70 pruebas pasan.
- `scripts/verify_sfh.py` contra `cho-fedbatch-sfh` sin cambios: error máximo de
  4.98e-07 en los 168 valores de fase, comparaciones de Tukey y heatmap mostrado
  reproducidos. Ningún número cambió.
- Flujo completo en Chromium con el CSV experimental: carga, modo lote alimentado,
  análisis, pestañas y ventanas. Pie de página revisado a 1440, 900 y 420 px.

## 2026-12-19

### Selector del método para resumir una fase

- Nueva opción `phase_method` en `run_analysis` y en la interfaz, bajo **Tasas por
  fase**, con dos valores:
  - `integral` (por defecto, el de 2026-12-18): cada tasa es su propio balance
    medido entre la exposición celular que le corresponde y cada rendimiento un
    cociente de totales emparejados.
  - `duration_weighted`: el promedio de los valores de intervalo pesado por su
    duración, igual para todos los parámetros. Es como funcionaba Clonalyzer hasta
    el 2026-12-18 y se conserva para repetir y comparar resultados anteriores.
- **El selector está en los dos modos de cultivo, no solo en lote alimentado.** La
  diferencia entre los dos métodos no la causa la alimentación sino que la
  exposición celular por hora cambie entre intervalos, y eso ocurre en cualquier
  cultivo que crezca. Medido sobre el juego de datos SFH, la discrepancia llega al
  10.2 % en lote y al 16.4 % en lote alimentado.
- Solo el método integral cierra el balance: tasa × exposición celular de la fase
  devuelve el sustrato realmente consumido. Sobre el juego SFH el error de cierre
  es de 0.000000 % con el integral y de hasta 7.56 % con el pesado por duración.
- µ y las derivadas de citometría se pesan por duración con los **dos** métodos.
  No son balances sobre una cantidad consumida, así que no tienen forma integral.
- La columna `*_estimator` de los CSV dice qué método se usó en cada parámetro.
- Un valor desconocido de `phase_method` se rechaza con un error, en vez de caer
  en silencio al valor por defecto.

## 2026-12-18

### Resúmenes integrales SFH y documentación del método

- Las tasas q por fase ahora son la suma de balances dividida entre la integral
  celular de los mismos intervalos medidos, por cultivo independiente. Sustituyen
  a la media ponderada por horas. μ y derivadas de citometría mantienen su
  ponderación temporal; las tasas de intervalo mantienen el método híbrido.
- En ventanas mixtas de Fed-batch se usa una base común de cantidades e ITVC,
  convirtiendo los intervalos iniciales por concentración con su volumen medio.
  Batch conserva cambios de concentración e IVCD, sin requerir volumen.
- Los rendimientos de fase son cocientes de totales pareados con cambios firmados,
  no medias de cocientes. Exigen consumo neto positivo superior al umbral.
- Se añadieron filtros configurables de consumo mínimo para rendimientos, con
  valores iniciales SFH de 0.1 g/L de glucosa y 0.05 mM de glutamina. Se convierten
  y acumulan según volumen medio y número de intervalos; no filtran las tasas q.
  Se documentan como criterios conservadores, sin atribuirlos a una resolución
  universal del analizador ni a una propagación de incertidumbre.
- CSV y JSON conservan bases, balances, integrales, totales pareados, umbrales,
  estimadores y coberturas. Barras, heatmap y estadística usan los valores nuevos;
  los resultados anteriores requieren reanalizar el archivo original.
- El [método completo](docs/calculos.md), README, ayuda de la aplicación y guía de
  comparaciones describen las fórmulas y unidades. El flujo habitual usa mediciones
  post-feed; su reconstrucción en SFH es una excepción del ejemplo y no una
  función de Clonalyzer.

### Carga y procesamiento

- La citometría empieza plegada y desactivada. Al activarla se eligen los canales;
  cerrar el panel conserva esa selección. Los canales desactivados se omiten antes
  de validar números y no participan en cálculos, correlaciones ni gráficas.
- Se retiró la ventana exponencial de la pantalla de carga. Las ventanas de resumen
  se configuran después del análisis, en las pestañas de barras.
- Solo Fed-batch muestra el inicio de alimentación y la convención de volumen
  antes/después del muestreo. Un inicio vacío se detecta desde `is_post_feed` por
  cultivo; una hora manual se aplica a todos los cultivos.
- La hora manual no sustituye los volúmenes ni las muestras pre/post alimentación.
  Se rechaza si es posterior a una muestra post-feed ya registrada. Si un intervalo
  contiene un inicio sin medición post-feed en ese límite, se excluye de las tasas
  y las integrales acumuladas quedan desconocidas; las tasas posteriores medidas
  siguen disponibles.
- Se detectan encabezados en la primera o segunda fila y separadores coma, punto
  y coma o tabulador. Se conservan identificadores de clonas y réplicas como texto.
  Los números inválidos y duplicados ambiguos generan errores explícitos.
- Las mediciones no disponibles no se rellenan ni se convierten en cero. La falta
  de proteína o de ciertos metabolitos no bloquea los parámetros disponibles.
- Los balances incorporan el volumen retirado para muestreo cuando se proporciona
  `Vol_Removed_mL`, según la convención de registro seleccionada.

### Barras, control y estadística

- Se añadieron barras de fase exponencial y estacionaria con ventanas independientes
  que se recalculan sin volver a cargar el CSV.
- Cada cultivo independiente aporta un valor de fase a partir de sus intervalos
  completos, usando los estimadores descritos arriba. Los resúmenes exportan
  número de intervalos y horas cubiertas por parámetro; las barras muestran
  media ± desviación estándar entre cultivos.
- La estadística es opcional y empieza desactivada. Control, activación y α se
  sincronizan entre las pestañas exponencial, estacionaria y heatmap.
- Se comparan las clonas contra el control con Welch bilateral y corrección de
  Holm: por parámetro en barras y sobre todas las comparaciones del heatmap.
  La tabla distingue falta de réplicas y pruebas no calculables de resultados
  calculados sin significancia.
- El control aparece primero en gráficas y leyendas, incluidas las comparaciones
  personalizadas abiertas. Las demás clonas conservan su orden relativo original
  y sus colores. Los cambios rápidos de control mantienen consistente el orden
  mostrado en el navegador.
- Las barras, réplicas y asteriscos usan posiciones numéricas explícitas para evitar
  que nombres como `3E8` deformen el eje. Se retiraron las tarjetas de resumen de
  clonas, réplicas, tiempos y número de filas.

### Heatmap, colores y personalización

- Se añadió un heatmap de Z por parámetro entre las medias de las clonas, con
  `ddof=0`. Sigue la ventana de barras de la fase seleccionada.
- La estadística opcional del heatmap usa los valores por cultivo originales;
  un punto discreto identifica las comparaciones significativas contra el control
  según p ajustado y α. Los datos ausentes permanecen vacíos.
- Se añadieron ocho paletas Prism del catálogo ggprism, con vista previa y asignación
  automática, manteniendo la edición individual de cada clona. Cambiar de paleta
  conserva ventanas, control y estadística. El heatmap mantiene su escala divergente
  centrada en cero.
- Las gráficas estándar permiten editar títulos, etiquetas, límites, escalas,
  tamaño de marcadores, grosor de líneas y barras de error.
- Los ejes temporales muestran todo el experimento y las líneas no unen huecos
  de datos ausentes.

### Carga de gráficas y exportación

- Plotly 2.35.2 se distribuye localmente en `vendor/`, con sus licencias, para
  corregir `Plotly is not defined` cuando falla el CDN. Se verifican las fuentes
  alternativas y se ofrece reintento. Pyodide y otras dependencias externas siguen
  necesitando conexión en la carga inicial.
- El ZIP incluye cinética, resúmenes por cultivo y ventana, p originales y ajustados,
  valores Z, ajustes y notas. Las barras de ambas fases y el heatmap están disponibles
  en el informe PDF.
- Las ventanas inválidas quedan señaladas y bloquean exportaciones de resultados
  anteriores. El recálculo compartido se aplica de forma atómica.
- Los archivos de interfaz usan una versión en su URL para renovar la caché al
  publicar cambios.

### Validación realizada

- 46 pruebas `unittest` y las cinco pruebas funcionales existentes aprobadas
  tras adoptar los resúmenes integrales.
- Comparación contra el cálculo SFH de referencia: siete parámetros por cada
  uno de los doce cultivos en ambas fases y en la ventana mixta 0–288 h,
  coincidentes con tolerancia numérica de 10⁻¹². Las 129 tasas de intervalo
  se conservan; ambos rendimientos coinciden también en los ausentes por umbral.
- Verificación en Chromium de los promedios estacionarios SFH, edición de mínimos
  de consumo y conservación de estimadores/umbrales en CSV/JSON. El ZIP exportado
  permite reconstruir el balance de glucosa desde q y la integral celular.
- Sintaxis JavaScript y diferencias de Git verificadas.
- Flujo completo comprobado en Chromium sobre la web publicada: CSV experimental,
  ventanas, control compartido, orden de clonas, paletas y exportaciones PNG/PDF/ZIP.
- Comprobación visual de celdas del heatmap, barras y marcas de significancia.
- Verificación de citometría desactivada con columnas no numéricas, selección de
  un canal y análisis con el selector plegado.
- Comparación de inicio automático y manual a 72 h: misma cinética para el CSV
  experimental. Validación de horas contradictorias y de ajustes ocultos en Batch.

Los datos experimentales y los artefactos de prueba temporales no se incluyen
en el repositorio. Las instrucciones reproducibles están en el [README](README.md#local-validation).
Los métodos y límites se describen en la [guía de uso](docs/comparaciones.md).

### Commits de implementación

- `cba705f`: carga de Plotly, validación de datos, cálculos y personalización.
- `da69e9e`: ventanas recalculables, comparaciones, heatmap y paletas.
- `866688e`: configuración estadística compartida, control primero y barras estables.
- `d19885f`: consistencia del orden tras actualizaciones reemplazadas por otras nuevas.
- `18a83a0`: citometría opcional e inicio de alimentación exclusivo de Fed-batch.
