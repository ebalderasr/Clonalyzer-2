# Identidad de Clonalyzer 2

El símbolo aprobado está implementado en [clonalyzer-mark.svg](clonalyzer-mark.svg).
Es el archivo compartido por cabecera, favicon y reportes PDF.
[clonalyzer-logo-concept.png](clonalyzer-logo-concept.png) conserva la propuesta
visual original, generada con imagegen.

Concepto: una C abierta y dos curvas de crecimiento. La letra identifica la app;
las curvas representan la comparación de trayectorias que realiza el software.

- Color de referencia: azul `#1A73E8`, tomado de la interfaz.
- Símbolo sin texto, trazos redondeados y fondo transparente en el SVG.
- Uso previsto: junto al nombre Clonalyzer 2 y como icono independiente.
- SVG: trazado geométrico de la C y dos curvas; no depende de fuentes.
- `clonalyzer-icon-180.png`: SVG sobre blanco para el icono táctil.
- `clonalyzer-social.png`: vista previa de enlace, sin datos ni gráficas.

Los dos PNG de interfaz se reproducen con [capture-manual.cjs](../../scripts/capture-manual.cjs).
El SVG es la fuente de producción; la imagen conceptual se conserva como referencia.

## Firma HostCell (pie de página)

[signature.css](signature.css) contiene el pie común para los programas de HostCell.
Es independiente: no usa clases ni variables de Clonalyzer.

Concepto: una misma cantidad contada de tres maneras, como gráfica, ecuación y código.
En Clonalyzer es µ: la pendiente entre dos muestras, `ln(X₂/X₁)/Δt` y la línea de
`clonalyzer.py` que la calcula. La curva es un esquema logístico, no datos.

Para usarla en otro programa:

1. Copia `signature.css` y el bloque `<footer class="sig">` de `index.html`.
2. Cambia la figura, la ecuación y la línea de código por la cantidad central de ese
   programa. El código mostrado debe existir en él.
3. Ajusta los enlaces del proyecto y la cita. Autoría, lema y enlace a HostCell no cambian.
   **Copy** necesita la función `copyCitation` de `app.js`.

## Prompt de generación

A clean minimalist software logo symbol on a pure solid WHITE background.
Exactly one flat BLUE #1A73E8 symbol made from three smooth geometric strokes:
a large rounded C-shaped open circular arc, and inside the C two separate simple
sigmoidal growth curves ascending from lower left to upper right, plateauing at
different heights. This is the icon for Clonalyzer 2, an app for comparing growth
kinetics. Both inner curves must be clearly separated from one another and from
the outer C, including their starting points. Broad even strokes, rounded ends,
generous negative space, optically balanced. Precise crisp vector-like contours.
Flat solid color with uniform fill. Place a SINGLE symbol centered on a square
white canvas with comfortable margins. No text, no wordmark, no numbers, no extra
motifs, no gradients, no shadows, no blur, no texture, no noise, no transparency,
no glossy effects, no objects or branding mockups. An elegantly simple icon ready
to accompany a scientific app wordmark.
