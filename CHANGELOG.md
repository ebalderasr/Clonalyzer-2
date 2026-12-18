# Registro de cambios

## 2026-12-18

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
- Cada cultivo independiente aporta una media ponderada por duración de sus
  intervalos completos. Los resúmenes exportan número de intervalos y horas cubiertas
  por parámetro; las barras muestran media ± desviación estándar entre cultivos.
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

- 37 pruebas `unittest` y las cinco pruebas funcionales existentes aprobadas.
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
