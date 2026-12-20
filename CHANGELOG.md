# Registro de cambios

## Sin publicar — rediseño de la interfaz

- **Setup → Results.** Se puede volver a la configuración, ajustar y repetir el
  análisis sin cargar de nuevo el archivo.
- El motor carga en segundo plano: ya no bloquea la elección del archivo.
- Al elegir un CSV se señalan las columnas obligatorias ausentes y se avisa si el modo
  de cultivo no corresponde al archivo. El motor de Python sigue validando los datos.
- Data y Method comparten un panel alineado. La referencia de columnas, agrupada por
  uso y con sus unidades, queda debajo junto a la plantilla descargable.
- Menú lateral agrupado (Time course, Phases, Relationships) en lugar de ocho pestañas.
- Un solo selector de control, en la barra superior. La prueba y α aparecen solo al
  activar la comparación. Se quitó **Update**: los cambios ya se aplicaban solos.
- Títulos legibles en las gráficas y los PDF. Los nombres de archivo del ZIP no cambian.
- Subtítulo en la cabecera. **What is Clonalyzer?** y **How it works** sustituyen a
  Methods como introducción; las ecuaciones se conservan en un desplegable.
- Pie de página con la firma HostCell, reutilizable en otros programas
  (`assets/brand/signature.css` y `signature.js`): curvas de cultivo que se
  convierten en tasas, integrales y rendimientos.
- `DESIGN.md` documenta el sistema visual. `scripts/hostcell_sync.py` genera y verifica
  la cabecera y el pie en cualquier programa de HostCell a partir de `hostcell.json`.
- Textos reducidos a lo necesario; el detalle queda en `docs/`. Letra mayor, sin fuentes externas, y avisos que no bloquean la página.
- El eje de clonas dice «Clone» en lugar de «Clona». Los cálculos no cambian.

## Sin publicar — identidad visual y manual de producto

- Se integró el símbolo aprobado de C y curvas como SVG compartido por cabecera,
  pie de página, favicon y los dos formatos PDF. Se añadieron icono táctil y vista
  previa de enlace. Los PDF esperan a que cargue el logo antes de generarse.
- El README se reorganizó como manual de producto, con recorrido de carga,
  análisis, ventanas, comparación, personalización y exportación.
- Las capturas muestran la aplicación ejecutada en Chromium con Pyodide y un
  CSV sintético generado de forma reproducible. No se incorporaron mediciones
  experimentales ni resultados de proyectos anteriores.
- Se documentó cómo reproducir el ejemplo, las capturas y las comprobaciones de
  ZIP/PDF. Se retiraron capturas antiguas de pantallas de configuración.

## Sin publicar — distribución del software

- Se retiraron los resultados de validación experimental, su documentación de
  reproducción y el adaptador que dependía de un proyecto externo.
- Se retiraron las capturas con mediciones y las referencias a proyectos
  anteriores. La documentación describe el software de forma independiente.
- Los colores iniciales se asignan por orden de entrada, sin identificadores
  reservados. El control sigue siendo seleccionable y editable.
- La etiqueta JSON del estimador integral pasa a `integral_balance`. Las fórmulas
  y las columnas numéricas conservan su definición.
- Se añadió `CITATION.cff`, una cita en el README y un enlace de descarga en la app.
  No se declara DOI ni versión de lanzamiento sin una publicación correspondiente.
- Se conservan las pruebas sintéticas, se documenta su alcance y se añaden
  dependencias de desarrollo para ejecutarlas con pytest.
- La limpieza afecta al árbol actual; no elimina versiones del historial Git.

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
  columnas de documentación y proyecto, y la autoría con rol y adscripción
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
  cultivo que crezca.
- Solo el método integral cierra el balance: tasa × exposición celular de la fase
  reconstruye el balance de entrada por construcción. Esto no demuestra
  validez experimental de las mediciones.
- µ y las derivadas de citometría se pesan por duración con los **dos** métodos.
  No son balances sobre una cantidad consumida, así que no tienen forma integral.
- La columna `*_estimator` de los CSV dice qué método se usó en cada parámetro.
- Un valor desconocido de `phase_method` se rechaza con un error, en vez de caer
  en silencio al valor por defecto.

## 2026-12-18

### Resúmenes integrales y documentación del método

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
  valores iniciales de 0.1 g/L de glucosa y 0.05 mM de glutamina. Se convierten
  y acumulan según volumen medio y número de intervalos; no filtran las tasas q.
  Se documentan como criterios conservadores, sin atribuirlos a una resolución
  universal del analizador ni a una propagación de incertidumbre.
- CSV y JSON conservan bases, balances, integrales, totales pareados, umbrales,
  estimadores y coberturas. Barras, heatmap y estadística usan los valores nuevos;
  los resultados anteriores requieren reanalizar el archivo original.
- El [método completo](docs/calculos.md), README, ayuda de la aplicación y guía de
  comparaciones describen las fórmulas y unidades. El flujo habitual usa mediciones
  post-feed; la reconstrucción de valores ausentes no es una función de Clonalyzer.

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
  que etiquetas con formato de notación científica deformen el eje. Se retiraron
  las tarjetas de resumen de clonas, réplicas, tiempos y número de filas.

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

### Comprobaciones del software

Las instrucciones actuales y el alcance de las pruebas sintéticas están en
[software checks](docs/software-checks.md). Este registro no distribuye
resultados de comparaciones contra conjuntos experimentales.

### Commits de implementación

- `cba705f`: carga de Plotly, validación de datos, cálculos y personalización.
- `da69e9e`: ventanas recalculables, comparaciones, heatmap y paletas.
- `866688e`: configuración estadística compartida, control primero y barras estables.
- `d19885f`: consistencia del orden tras actualizaciones reemplazadas por otras nuevas.
- `18a83a0`: citometría opcional e inicio de alimentación exclusivo de Fed-batch.
