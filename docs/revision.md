# Revisión de Clonalyzer 2

## Fallo reportado

`Plotly is not defined` significa que el navegador no cargó la biblioteca de gráficas.
El motor de Python sí podía analizar el CSV proporcionado. El archivo usa una fila
descriptiva seguida de encabezados válidos y parejas pre/post alimentación.
La solución incorpora Plotly en `vendor/`, comprueba su disponibilidad, ofrece
fuentes alternativas y conserva errores visibles con opción de reintentar.

## Problemas corregidos

| Área | Problema anterior | Comportamiento nuevo |
|---|---|---|
| Importación | Dependía de marcar correctamente si había fila descriptiva | Detecta encabezados en fila 1 o 2 y separador coma, punto y coma o tabulador |
| Identificadores | `Rep` se convertía a número, perdiendo etiquetas | Conserva réplicas y clones como texto |
| Validación | Texto inválido se convertía silenciosamente en ausente | Reporta columna y filas con números inválidos; rechaza duplicados ambiguos |
| Variables ausentes | Exigía todas las columnas metabólicas | Solo requiere tiempo, clon, réplica y VCD; calcula las métricas disponibles |
| Alimentaciones | El orden de las parejas al mismo tiempo dependía del archivo | Ordena pre antes de post y excluye intervalos que terminan en alimentación |
| Muestreo | La reducción de masa por retiro podía parecer consumo | Usa `Vol_Removed_mL` y la convención de registro de volumen seleccionada |
| Resumen de μ | Comparar extremos podía incluir dilución por alimento | Promedia tasas biológicas por duración y excluye saltos de alimentación |
| Tasas de fase | La media por horas no reconstruía el balance de toda la fase | Suma de balances dividida entre la integral celular correspondiente, con base común en ventanas mixtas |
| Rendimientos de fase | Se promediaban cocientes de intervalos y denominadores pequeños daban valores extremos | Cociente de totales pareados y mínimos de consumo configurables; se exportan totales y umbrales |
| Ventana exponencial | Podía incluir un intervalo que empezaba fuera | Solo incluye intervalos completos; mantiene filas de réplicas sin cobertura |
| Citometría | Propagaba mediciones anteriores a tiempos sin medición | Mantiene ausentes; deriva tasas solo con ambos extremos medidos |
| Carbono | Algunas ausencias se convertían en cero y el acumulado usaba otro balance | Reutiliza tasas/integrales corregidas y mantiene desconocidos los balances incompletos |
| Gráficas | El eje temporal terminaba en 270 h | Ajuste automático a todos los tiempos |
| Personalización | Colores y herramienta multieje | Añade títulos, etiquetas, límites, escalas logarítmicas, tamaños y barras SD por gráfica estándar |
| Exportación | No conservaba notas ni ajustes explícitos | Figuras con ajustes aplicados y JSON de notas/configuración en ZIP |

## Uso habitual y ejemplo SFH

El flujo habitual utiliza **mediciones post-feed** tomadas tras mezclar el cultivo.
El programa usa los valores proporcionados y no estima concentraciones por dilución.
Los valores post-feed calculados en SFH son una excepción del ejemplo, sujetos a
sus supuestos; no definen el modelo de entrada de Clonalyzer.

- Seleccionar **Fed-batch** y la convención correcta de `Vol_mL` antes de analizar.
  La opción predeterminada interpreta el volumen después del retiro de muestra;
  debe corresponder a cómo se preparó el archivo.
- La proteína sin medir no permite qP. No debe reemplazarse por cero.
- Los huecos de glutamato post-feed impiden calcular qGlu en esos intervalos.
  Copiar la concentración previa ignoraría la dilución y posibles aportes del alimento.
  Hace falta composición de alimento y un balance explícito para reconstruirla.
- El archivo incluye tiempos superiores a 270 h; el rango fijo ocultaba mediciones.
- Las tasas q de fase ahora usan el balance integral de SFH. μ y derivadas de
  citometría siguen ponderadas por tiempo; los rendimientos son cocientes de
  totales pareados. La cobertura exportada permite evaluar qué datos respaldan
  cada valor. Los mínimos de consumo son filtros ajustables, no especificaciones
  universales del analizador. Consulta el [método completo](calculos.md).

## Trabajo posterior que requiere definir el modelo experimental

1. Registrar alimentaciones y retiros como eventos con volumen y composición.
   Permitiría balances con entradas conocidas y reconstrucciones identificadas
   como estimaciones. Actualmente no se inventan concentraciones faltantes.
2. Ofrecer estimación de tasas por regresión contra IVCD/ITVC, con diagnóstico de
   ajuste, además de diferencias entre pares de muestras.
3. Permitir ventanas por clon/réplica y fases explícitas. La etiqueta actual
   `Stationary` significa fuera de la ventana elegida; no demuestra fase estacionaria.
4. Separar errores técnicos de réplicas biológicas y evitar interpretar los
   puntos temporales como réplicas independientes en las correlaciones.
   Las rectas actuales son exploratorias; no prueban causalidad.
5. Guardar/restaurar una sesión completa, incluidas gráficas personalizadas y
   zoom manual. El editor actual conserva sus ajustes en las exportaciones;
   el zoom manual de Plotly sigue siendo una interacción de visualización.

## Validación reproducible

`python -m unittest discover -s tests -v` ejecuta pruebas con datos sintéticos
de resultados conocidos. El CSV experimental no se incorpora al repositorio.
Las pruebas de navegador se ejecutan por separado con el archivo local,
incluyendo bloqueo de CDN de Plotly y generación de imágenes/ZIP.

La validación incluye pruebas numéricas de cierre de balance, cambios de
densidad, ventanas mixtas, pares incompletos y consumos pequeños, junto con las
pruebas de carga, comparación y exportación. El [registro de cambios](../CHANGELOG.md)
conserva el detalle de las comprobaciones realizadas.
