# Sistema visual HostCell

Guía para aplicar la identidad de Clonalyzer 2 a los demás programas de HostCell.
Está escrita para que una persona o un agente de IA pueda seguirla sin más contexto.

**Este repositorio es la fuente.** Los banners, los estilos comunes y la animación se
editan aquí y se copian a los demás proyectos con un script. No se reescriben a mano.

Referencia visual: <https://ebalderasr.github.io/Clonalyzer-2/> y
[docs/screenshots](docs/screenshots/).

## 1. Reglas que no se negocian

1. **El pie de página es idéntico en todos los programas.** Solo cambian el nombre del
   programa, sus enlaces, su cita y su ausencia en la lista de la suite.
2. **La cabecera es idéntica** salvo logo, nombre, versión, subtítulo, pasos y, si hace
   falta, controles propios de la aplicación. El selector de idioma va en el pie.
3. Los banners **se generan** con `scripts/hostcell_sync.py`. Si uno necesita algo nuevo,
   se cambia la plantilla aquí y se sincronizan todos.
4. Cada programa tiene logo propio, hecho con el método de la sección 8.
5. La migración cambia la presentación, **no los cálculos ni los resultados**.
6. Nada de datos inventados: los enlaces, la licencia y la cita deben existir.

## 2. Archivos

| Archivo | Contenido | En otros proyectos |
|---|---|---|
| `assets/brand/hostcell.css` | Colores, tipografía, cabecera, controles, diálogos | Se copia |
| `assets/brand/hostcell.js` | Abre y cierra los diálogos de la cabecera | Se copia |
| `assets/brand/signature.css` | Pie de página | Se copia |
| `assets/brand/signature.js` | Animación del pie, Cite y Copy | Se copia |
| `assets/brand/shell.css` | Barras fijas, espacio reservado y controles del pie | Se copia y se carga al final |
| `assets/brand/header.html`, `footer.html` | Plantillas de los banners | Las usa el script |
| `assets/brand/starter.html` | Página mínima completa, sin Bootstrap | Punto de partida |
| `scripts/hostcell_sync.py` | Genera y verifica | Se ejecuta desde aquí |
| `hostcell.json` | Datos del programa | Uno por proyecto |
| `style.css` | Pantallas propias de Clonalyzer | Solo como referencia |

## 3. Cómo migrar un proyecto

Trabaja en un proyecto a la vez. Revisa antes `git status`: si hay cambios sin commit
que no son tuyos, consérvalos y avisa.

1. **Lee el programa.** Anota qué hace, sus pantallas, su idioma, si tiene traducción
   (`i18n.js`) y si funciona sin conexión (`sw.js`).
2. **Crea el logo** en `assets/brand/<programa>-mark.svg` (sección 8).
3. **Crea `hostcell.json`** en la raíz del proyecto:

   ```json
   {
     "name": "CellSplit",
     "subtitle": "Cell passaging",
     "subtitle_more": "from Neubauer counts",
     "repo": "CellSplit",
     "citation": "CellSplit: Neubauer count and inoculum calculator for CHO cell culture",
     "mark": "assets/brand/cellsplit-mark.svg"
   }
   ```

   | Campo | Uso |
   |---|---|
   | `name` | Nombre exacto del programa, sin versión |
   | `subtitle` | 2 a 4 palabras. Es lo único visible por debajo de 1000 px |
   | `subtitle_more` | Opcional. Continúa la frase en pantallas anchas |
   | `repo` | Nombre exacto del repositorio en GitHub, no el de la carpeta local |
   | `citation` | Título de la cita: `Nombre: descripción` |
   | `mark` | Ruta del SVG |
   | `version` | Opcional. Solo si el nombre lleva número, como Clonalyzer **2** |
   | `steps` | Opcional. `[["step-setup","Setup"],["step-results","Results"]]` |
   | `what`, `how` | Opcional. Por defecto `What is <name>?` y `How it works` |
   | `header_extra` | Opcional. Controles propios de la aplicación |
   | `footer_extra` | Opcional. Selector de idioma existente |
   | `page`, `kit` | Opcional. Por defecto `index.html` y `assets/brand` |

4. **Prepara `index.html`.** En `<head>`, los estilos del kit van después de Bootstrap,
   si existe, y antes de los propios:

   ```html
   <meta name="theme-color" content="#1a73e8" />
   <link rel="icon" type="image/svg+xml" href="assets/brand/cellsplit-mark.svg" />
   <link rel="stylesheet" href="assets/brand/hostcell.css" />
   <link rel="stylesheet" href="assets/brand/signature.css" />
   ```

   Sustituye la cabecera y el pie anteriores por los marcadores, cada uno en su línea y
   ambos como hijos directos de `<body>`:

   ```html
   <!-- hostcell:header -->
   <!-- /hostcell:header -->
   <main class="md-main"> … </main>
   <!-- hostcell:footer -->
   <!-- /hostcell:footer -->
   ```

   Antes de `</body>`:

   ```html
   <script src="assets/brand/hostcell.js"></script>
   <script src="assets/brand/signature.js"></script>
   ```

   Carga `assets/brand/shell.css` después de los estilos de las pantallas.
   Copia de `starter.html` el icono `i-close` y los diálogos `hc-about` y `hc-how`, y
   escribe su contenido (sección 6).
5. **Borra los estilos anteriores** de la cabecera y el pie. Varios proyectos ya usan
   `.hc-header*`, `.hc-footer*`, `.nav` u otras variables `--md-*`: si se quedan, pisan
   los del kit. Quita también las fuentes externas que dejen de usarse.
6. **Sincroniza y verifica** desde este repositorio:

   ```sh
   python3 scripts/hostcell_sync.py ../CellSplit
   python3 scripts/hostcell_sync.py ../CellSplit --check
   ```

   El primer comando escribe solo el kit y el texto entre marcadores. El segundo no
   escribe. Terminan con 0 si todo coincide, 1 si hay pendientes y 2 si no se pudo aplicar.
7. **Adapta las pantallas** con los componentes de la sección 5.
8. **Prueba en navegador** con la lista de la sección 11.

## 4. Fundamentos

### Color

| Variable | Valor | Uso |
|---|---|---|
| `--md-primary` | `#1a73e8` | Logo, botón principal, selección |
| `--md-primary-dark` | `#1557b0` | Enlaces, texto azul, hover del botón principal |
| `--md-primary-light` | `#e8f0fe` | Fondo de lo seleccionado o en hover |
| `--md-background` | `#f6f8fb` | Fondo de la página |
| `--md-surface` | `#fff` | Cabecera y tarjetas |
| `--md-surface-1` | `#f1f4f9` | Hover neutro |
| `--md-text` | `#1f2328` | Texto |
| `--md-text-secondary` | `#59616b` | Texto de apoyo |
| `--md-border` | `#d9dfe7` | Tarjetas y divisiones |
| `--md-border-strong` | `#b7c0cc` | Controles |
| `--md-success` | `#0b8043` | Archivo correcto |
| `--md-error` | `#b3261e` | Error |
| `--warning-bg` | `#fff8e6` | Fondo de aviso |

Un solo color de acento. El cian del pie no se usa en la interfaz. Tema claro únicamente.

### Tipografía

Una sola familia, la del sistema; no se descargan fuentes:
`system-ui, -apple-system, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif`.
El código y los nombres de columnas usan `--font-mono`.

| Elemento | Tamaño | Peso |
|---|---|---|
| Nombre en la cabecera | 19 px | 650 |
| Título de tarjeta o diálogo | 18 px | 600 |
| Frase inicial de un diálogo | 17 px | 400 |
| Título de sección, botón Analyze | 16 px | 600 |
| Texto, botones, campos | 14 px | 400 / 500 |
| Nota, unidad, enlace del pie | 13 px | 400 |
| Subtítulo de la cabecera | 12.5 px | 400 |

Mínimo 12 px. Sin mayúsculas sostenidas, sin cursivas decorativas y sin serif en la
interfaz. La serif se reserva a las gráficas (sección 9).

### Forma y espacio

- Radios: 10 px en tarjetas y diálogos (`--radius`), 7 px en controles (`--radius-sm`).
- Sombra casi imperceptible en tarjetas; la fuerte solo en diálogos y avisos flotantes.
- Ancho máximo del marco: 1480 px, con 20 px interiores por lado. Carga y resultados comparten el mismo margen.
- Separación habitual: 8, 10, 14, 16, 20, 24 y 28 px. Controles de 38 px de alto.
- Los bloques contiguos se alinean arriba y abajo. Si dos módulos forman un paso, van en
  **una sola tarjeta** con una línea divisoria, no en dos tarjetas de distinta altura.

### Iconos

Un sprite SVG local, `viewBox="0 0 24 24"`, trazo de 1.8 px, sin relleno, extremos
redondeados, 18 px. Se usan con `<svg class="icon" aria-hidden="true"><use href="#i-…"/></svg>`.
Sin fuentes de iconos ni emojis.

## 5. Componentes

Las clases están en `hostcell.css`. El ejemplo vivo es `index.html`.

| Clase | Uso |
|---|---|
| `.md-main` | Contenedor de la página |
| `.md-card`, `.card-heading` | Tarjeta y su título, con una nota opcional a la derecha |
| `.btn-md-primary` | Acción principal. Una por zona |
| `.btn-analyze` | Acción que inicia el cálculo, 180 × 46 px como mínimo |
| `.btn-md-outlined` | Acción secundaria |
| `.btn-md-text-sm` | Acción ligera o enlace con forma de botón |
| `.icon-btn` | Solo icono, siempre con `aria-label` |
| `.form-control`, `.form-select` | Campos, con su `<label>` encima |
| `.md-drop-zone` | Carga de archivo; `.dz-ready` y `.dz-invalid` son sus estados |
| `.callout-warning`, `.callout-error` | Aviso dentro de la página, junto a `.callout` |
| `.toasts`, `.toast-msg` | Mensaje breve que no bloquea. Sustituye a `alert()` |
| `.md-spinner`, `.md-progress-track`, `.md-progress-bar` | Espera |
| `.md-modal`, `.intro-modal` | Diálogos nativos `<dialog>` |
| `.chips` | Enlaces para saltar entre secciones. No para adornar |
| `.count-badge` | Conteo junto a un título plegable |

Patrones de Clonalyzer que conviene repetir, con su código en `index.html` y `style.css`:

- **Dos pasos, Setup y Results**, si el programa procesa un archivo. Se puede volver a
  Setup sin perder nada. Una calculadora de una pantalla no lleva pasos.
- **Barra de resultados fija** con el archivo a la izquierda y las acciones a la derecha.
- **Menú lateral agrupado** (178 px) si hay más de cuatro vistas. En móvil pasa a ser
  una fila con desplazamiento.
- **Referencia de columnas** plegada, agrupada por uso, con nombre, significado y unidad,
  junto a **Download template**. Si falta una columna, se abre y la marca.
- **Opciones poco usadas** dentro de *Advanced*, cerrado.

## 6. Cabecera y diálogos

Anatomía, de izquierda a derecha: logo de 32 px y, a 10 px, nombre con subtítulo debajo;
pasos centrados, si existen; **What is …?** y **How it works** a la derecha. Fondo blanco,
borde inferior de 1 px y 66 px de alto mínimo. La cabecera y el pie permanecen fijos. Solo se desplaza el contenido.

| Ancho | Cambio |
|---|---|
| ≤ 1000 px | Desaparecen `subtitle_more` y la línea entre pasos |
| ≤ 600 px | Filas: marca, botones de ayuda y pasos |

**Subtítulo:** dice qué analiza, no lo elogia. «CHO culture kinetics and clone
comparison», no «Powerful analytics for your lab».

**Pasos:** el activo lleva `aria-current="step"`; los que aún no están disponibles,
`disabled`. Los `id` de `steps` son los que usa el código del programa.

**`hc-about`, What is …?** Es la introducción para quien llega sin contexto:

1. Una frase: qué convierte en qué y qué permite decidir.
2. Opcional: por qué importa, en dos o tres frases.
3. «Questions it helps you answer»: 3 a 5 preguntas reales con la magnitud que responde.
4. «You bring» y «You get», en dos columnas.
5. Botones Close y How it works.

**`hc-how`, How it works.** Explica la idea central, no la interfaz:

1. Una frase con el principio del cálculo.
2. Si ayuda, una ecuación visual con tres dibujos simples (`.intro-equation`).
3. Tres o cuatro pasos cortos.
4. Las ecuaciones y los criterios, en un desplegable (`.method-details`).

**Idioma.** El pie va siempre en inglés. La cabecera se genera en inglés o en el idioma
de los campos de `hostcell.json`. Si el programa traduce al vuelo, su código cambia el
texto de `.brand-subtitle`, `[data-hc-dialog="hc-about"]` y `[data-hc-dialog="hc-how"]`.
No edites el bloque generado para añadir atributos de traducción.

## 7. Pie de página

Banda oscura de unos 191 px de alto en escritorio.

- **Izquierda:** nombre (19 px, 600), dos líneas de formación y adscripción, y los enlaces
  Portfolio, GitHub y LinkedIn en cian.
- **Derecha:** tres gráficas animadas, 600 px como máximo, y un botón de pausa.
- **Abajo:** a la izquierda, HostCell Lab Suite y seis programas, sin el actual; a la
  derecha, el programa, su código, reporte de errores, licencia y cita.

**Textura.** Sobre `#10191f`, una retícula como la de una cámara de conteo: líneas cada
22 px (blanco, alfa `08`) y cada 88 px (alfa `12`). Encima, grano fino de `feTurbulence`
(frecuencia 0.8, 3 octavas) con opacidad 0.13. Se percibe, pero no compite con el texto.

**Colores.** Texto `#eaf1f3`, secundario `#abbcc2`, acento `#5cd6e9`. Cultivos: gris
`#a3b3b8`, cian `#5cd6e9` y violeta `#b68cf5`.

**Animación.** Tres cultivos simulados. Curvas y barras salen de los mismos parámetros,
así que son coherentes entre sí. Son una ilustración: no llevan números.

| Segundos | Gráfica 1 | Gráfica 2 | Gráfica 3 |
|---|---|---|---|
| 0 a 1.8, se dibujan | Xv | Glucose | Lactate |
| 4.2 a 5.3, la curva se vuelve barra | µ | qGlc | qLac |
| 8 a 8.9, cambian de altura | IVCD | Y Xv/Glc | Y Lac/Glc |
| 11.6 a 12.2, se retiran; ciclo de 12.5 | | | |

Cada gráfica empieza 0.14 s después de la anterior. Se detiene fuera de pantalla y con el
botón. Con movimiento reducido quedan fijas las curvas y el botón desaparece.

**La animación es la misma en todos los programas.** Es la firma del autor, no un resumen
de cada herramienta. Para cambiarla, se edita `signature.js` aquí y se sincroniza.

## 8. Logo

### Idea

**Una letra abierta que contiene el fenómeno que mide el programa.** En Clonalyzer, una C
con dos curvas de crecimiento que terminan a distinta altura. La letra identifica; el
dibujo interior explica. Debe entenderse sin texto y reconocerse a 32 px.

### Construcción

El modelo es [clonalyzer-mark.svg](assets/brand/clonalyzer-mark.svg):

```svg
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 128 128" fill="none">
  <title>Clonalyzer 2</title>
  <desc>An open C surrounding two growth curves.</desc>
  <g stroke="#1a73e8" stroke-linecap="round" stroke-linejoin="round">
    <path d="M98 30a48 48 0 1 0 0 68" stroke-width="9"/>
    <path d="M36 81c27 0 16-39 48-39h22M39 90c31 0 24-30 54-30h13" stroke-width="5.5"/>
  </g>
</svg>
```

- Lienzo de 128 × 128. El dibujo ocupa aproximadamente de 12 a 116 en cada eje.
- Letra: trazo de 9. Si es curva, arco de radio 48 centrado en (64, 64), con una abertura
  de unos 90°.
- Motivo: uno o dos trazos de 5.5. Deja al menos 5 unidades libres entre trazos.
- Solo `#1a73e8`, extremos y uniones redondeados, fondo transparente, coordenadas simples.
- Sin relleno, degradado, sombra, texto, segundo color ni contorno alrededor.

### Proceso

1. Escribe el concepto en una frase: «una *letra* abierta con *fenómeno* dentro».
2. Opcional: explora con un generador de imágenes usando el texto de abajo. El resultado
   es solo un boceto.
3. **Dibuja el SVG a mano** con las reglas anteriores. No vectorices la imagen.
4. Compáralo junto al de Clonalyzer a 180, 32 y 16 px: mismo peso, misma familia.
5. Pide al autor que apruebe la forma antes de publicarla.
6. Exporta `<programa>-icon-180.png` sobre blanco. Si hay `manifest.json`, también 192 y
   512; en los *maskable*, el símbolo ocupa como máximo el 80% central.

```text
A clean minimalist software logo symbol on a pure solid WHITE background.
Exactly one flat BLUE #1A73E8 symbol made from smooth geometric strokes: a large
open [LETTER], and inside it [MOTIF]. This is the icon for [PROGRAM], an app for
[PURPOSE]. The inner strokes must be clearly separated from one another and from the
letter. Broad even strokes, rounded ends, generous negative space, optically balanced.
Flat solid color. A single symbol centered on a square canvas with comfortable margins.
No text, no wordmark, no numbers, no gradients, no shadows, no texture, no mockups.
```

### Propuestas de partida

Sin aprobar. Sirven para empezar, no como decisión.

| Programa | Letra y motivo |
|---|---|
| YSI Processor | Y abierta; dos lecturas que convergen en una |
| PulseGrowth | P abierta; una curva entre dos puntos de muestreo |
| CellSplit | Círculo abierto que se divide en dos, para no repetir la C |
| MolarPrep | M abierta; nivel de líquido en un matraz |
| DiluteIt | D abierta; dos niveles de concentración |
| FlowJo Sweetspot | S abierta; una curva con máximo |
| BioReact Lite | B abierta; una curva que llega al estado estacionario |
| Microbial Kinetics Lab | K abierta; una curva de Monod |
| Kinetic Drive | K abierta; una pendiente, distinta de la anterior |
| Empower Cleaner | E abierta; un pico cromatográfico |

## 9. Gráficas de resultados

Estilo de figura de artículo, definido en `_style_plot` de `clonalyzer.py`:

- Times New Roman en negro: título 16 px negrita, ejes 15, escala 13, leyenda 12.
- Fondo blanco, sin cuadrícula. Ejes negros de 1.4 px solo abajo y a la izquierda, con
  marcas hacia afuera de 5 px.
- Leyenda horizontal, centrada arriba, sin título ni borde.
- Líneas de 1.8 px; puntos de 7 px con borde negro de 1.2 px.
- Barras con borde negro de 1.4 px, réplicas como puntos blancos y DE muestral.
- Control en gris `#8f8d87`. Después `#048f91`, `#511992`, `#b983fa`, `#42627a`,
  `#b46a43`, `#7a8b48` y `#b15b7a`.
- Mapa de calor: `#2166ac`, `#92c5de`, `#efefef`, `#f4a582`, `#b2182b`.
- Altura reservada en el contenedor, para que no salte ni tape nada al redibujarse.
- El título de la tarjeta usa palabras: «Growth rate (µ)», no «Mu_Exp».

## 10. Texto y criterio

- Frases cortas y literales. Si al quitar una línea no se pierde nada, se quita.
- Botones con verbo: *Analyze*, *Download template*, *Add plot*.
- El error dice qué falta y cómo seguir: «Missing required column: t_hr».
- Solo avisa cuando hay algo que corregir.
- Nada de afirmaciones que el programa no cumpla. «Never leaves your browser» solo se usa
  si los datos se procesan en el navegador.

Decisiones ya tomadas por el autor. No las vuelvas a proponer:

| Rechazado | En su lugar |
|---|---|
| Tarjetas de conteos tras cargar un archivo (clonas, muestras, tiempo) | Solo el nombre del archivo |
| Etiquetas con las mediciones detectadas | Avisar únicamente si falta algo |
| Botón de datos de ejemplo en la carga | Download template |
| Dos tarjetas desalineadas para un mismo paso | Un panel con división |
| Encabezado grande con título de portada | Cabecera de 66 px con subtítulo |
| Lema en el pie | Nombre, formación y animación |
| Ecuaciones y código en el pie | Animación de curvas a barras |
| Pie alto o de color plano | Banda baja con textura |
| Botón Methods | What is …? y How it works |

## 11. Comprobación final

- [ ] `hostcell_sync.py <proyecto> --check` termina en 0.
- [ ] La cabecera y el pie, junto a los de Clonalyzer a 1440 px, solo difieren en lo
      permitido por la sección 1.
- [ ] Sin desplazamiento horizontal a 1440, 900 y 390 px.
- [ ] Los dos diálogos abren, pasan de uno a otro y cierran con botón, Escape y clic fuera.
- [ ] La animación recorre las tres etapas, se pausa y respeta el movimiento reducido.
- [ ] Todo se puede usar con teclado y el foco se ve.
- [ ] La consola no muestra errores.
- [ ] Los enlaces del pie responden: sitio, repositorio, licencia y cita.
- [ ] El programa da **los mismos resultados** que antes con los mismos datos.
- [ ] El logo está aprobado por el autor.

## 12. Estado de los proyectos

Revisado el 19 de diciembre de 2026. Vuelve a comprobarlo antes de empezar. **Ninguno
tiene `CITATION.cff`**: créalo a partir del de este repositorio con el título de `citation`.

| Carpeta local | `repo` | Atención |
|---|---|---|
| `ysi-processor` | `ysi-processor` | Usa `.hc-header` y `.hc-footer` propios. Hay otra copia dentro de `HostCell/ysi-processor` |
| `PulseGrowth` | `PulseGrowth` | PWA con `sw.js`, traducción |
| `CellSplit` | `CellSplit` | PWA con `sw.js`, traducción |
| `MolarPrep` | `MolarPrep` | PWA con `sw.js`, traducción |
| `DiluteIt` | `DiluteIt` | PWA con `sw.js`, traducción |
| `flowjo-sweetspot-web` | `flowjo-sweetspot-web` | Sin LICENSE; `.hc-header` propio; un cambio local sin commit |
| `Microbial-Kinetics-Lab` | `MicrobialKineticsLab` | Sin LICENSE; tiene dos `<header>` |
| `Empower-Cleaner` | `Empower-Cleaner` | Se llama EmpowerQuant en la página: confirmar el nombre; cambios locales sin commit |
| `Kinetic-Drive` | `Kinetic-Drive` | Traducción |
| `BioReact-Lite` | `BioReact-Lite` | Streamlit, sin `index.html`; sin LICENSE; un cambio local sin commit |
| `HostCell` | `HostCell` | Es el portal, no una herramienta; tema oscuro propio; sin LICENSE |

- **Sin LICENSE:** el pie enlaza a la licencia MIT. Elegirla corresponde al autor;
  pregúntale y no la añadas por tu cuenta.
- **PWA:** añade los cuatro archivos del kit y el logo a la lista de `sw.js` y cambia el
  nombre de la caché. Si no, los usuarios seguirán viendo la versión anterior.
- **BioReact Lite:** el script no sirve para Streamlit. Necesita una solución propia que
  incruste el HTML de `header.html` y `footer.html`; acuérdala antes con el autor.
- **HostCell:** define con el autor si el portal adopta la cabecera clara o solo el pie.

## 13. Cambiar la identidad

1. Edita el kit o las plantillas en este repositorio, y esta guía si cambia una regla.
2. Ejecuta `python3 scripts/hostcell_sync.py .` y las pruebas.
3. Revisa Clonalyzer en el navegador y sube el valor de `?v=` en sus enlaces.
4. Sincroniza cada proyecto, compruébalo y publícalo por separado.

La lista de programas del pie está en `SUITE`, dentro de `scripts/hostcell_sync.py`.

## Actualización del 23 de diciembre de 2026

La migración de la suite conserva los iconos existentes y añade `compat.css` y
`compat.js` para las pantallas heredadas. `animation: "pending"` reserva el espacio
sin montar animación ni mostrar controles vacíos; las animaciones se revisarán por
programa. YSI y CellBlock conservan sus animaciones aprobadas y quedan excluidos.
El portal documenta la sincronización conjunta en `HostCell/docs/visual-migration.md`.
`license: ""` omite el enlace cuando no existe licencia; `logo_html` y `legacy_mark`
permiten conservar los iconos existentes. `title_id` conserva un identificador de
traducción del título cuando la aplicación ya lo necesita.

## Ajustes aprobados para las barras y el texto

La cabecera y el pie quedan fijos en todas las apps de la suite. `shell.css` se carga
al final de los estilos. `hostcell.js` mide sus alturas para reservar espacio y evitar
que oculten campos o resultados. El pie usa una fila común de enlaces y un menú Apps.

Todos los repositorios de la suite tienen MIT por indicación del autor. Los selectores
de idioma existentes se conservan en `footer_extra`, con su comportamiento original
y un estilo discreto. No se requiere que las apps sean solo en inglés.

La animación original de Clonalyzer se restaura con `animation: "shared"`. El archivo
`signature.js` no cambia. YSI conserva su animación específica. Las nuevas animaciones
de las demás apps siguen pendientes.

La interfaz debe sonar humana y profesional. Usar frases breves, explicaciones
directas y el detalle necesario para la tarea. No usar punto y coma ni guion largo
en el texto visible. No cambiar ecuaciones ni cálculos para abreviar una explicación.

## Márgenes comunes de las aplicaciones

El contenedor principal debe incluir `hc-app-content`. El marco se centra y usa
`--hc-content-max-width: 1480px` y `--hc-content-gutter: 20px`, igual que FlowJo
SweetSpot Web. El contenido y ambas barras quedan alineados. No se aplican límites
adicionales a `#upload-section` o `#setup-section`. En las pantallas pequeñas se
conserva el mismo espacio de 20 px. Los artículos del portal mantienen sus propios
anchos de lectura.

La comprobación común está en `HostCell/scripts/verify-suite-margins.cjs`.
