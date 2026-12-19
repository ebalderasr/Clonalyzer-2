# Comprobaciones del software

El repositorio contiene pruebas con entradas sintéticas construidas en el propio
código de `tests/`. Usan constantes, progresiones y fórmulas sencillas para crear
casos con resultados conocidos. No requieren archivos experimentales, descargas
de datos ni acceso a otros proyectos.

## Ejecución

Desde la raíz del repositorio:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-dev.txt
.venv/bin/python -m pytest -q
node --check app.js
```

Se usa pytest porque descubre tanto las clases `unittest` como las funciones de
prueba independientes. NumPy, pandas y SciPy son las dependencias de cálculo.
Para registrar un entorno concreto, guarda también `python --version` y
`python -m pip freeze` del entorno usado, junto con el commit del software.

## Alcance

- Importación: separadores, decimales, identificadores, columnas opcionales,
  números inválidos y duplicados.
- Cálculos: conversiones, corrección por retiro de volumen, exclusión de saltos
  de alimentación, ausencias e identidades de balance con densidades cambiantes.
- Resúmenes: intervalos completos, ventanas mixtas, cocientes de totales,
  consumos mínimos y diferencias entre estimadores.
- Comparaciones: Welch/Holm, Tukey frente a SciPy, Z-score, cambio porcentual,
  control compartido y actualizaciones atómicas.
- Gráficas y exportación: especificaciones Plotly, posiciones de etiquetas,
  conservación de ajustes y metadatos que describen el estimador usado.

Estas comprobaciones verifican comportamiento del software y relaciones
matemáticas. No demuestran precisión de mediciones, validez experimental,
adecuación de ventanas fisiológicas ni cumplimiento de supuestos estadísticos
para un conjunto concreto. El cierre algebraico de un balance tampoco prueba
que sus datos de entrada sean correctos.

Las pruebas Python no ejecutan el navegador ni verifican por sí solas la carga
de CDN o la generación final de ZIP/PDF. Para comprobar ese flujo, sirve la app
localmente y usa entradas sintéticas creadas para la prueba.

## Contenido distribuido

El árbol actual distribuye código, documentación técnica, pruebas sintéticas y
un [ejemplo sintético](../examples/README.md) para el manual. Las capturas del
manual muestran la app real calculando ese ejemplo; su reproducción y alcance
están documentados en [screenshots](screenshots/README.md).
No incluye conjuntos experimentales, tablas de resultados derivados ni capturas
de mediciones experimentales. Los archivos de entrada de los usuarios se
procesan en su navegador y no se guardan en este repositorio.

Esta descripción corresponde al árbol actual. Eliminar archivos en un commit
no elimina sus versiones anteriores del historial de Git.
