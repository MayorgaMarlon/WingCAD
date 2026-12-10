# WingCAD — tema del proyecto

Desarrollo de un marco CAD paramétrico y evaluación aerodinámica mediante métodos de paneles para la optimización multidisciplinaria de configuraciones alares.

## Presentación de resultados

En **Analysis / FLOWPanel → Results overview** se presentan las condiciones,
coeficientes, fuerzas y gráficas disponibles del caso calculado seleccionado.
Se actualiza al abrir un caso, mostrar resultados o regenerar sus gráficas.
Cambiar geometría o condiciones requiere calcular un nuevo resultado.

**View plots** genera las gráficas con fuente serif (DejaVu Serif), tamaño 11.
**Export presentation (HTML)** guarda un documento independiente con imágenes
incluidas, sin calificar los resultados como buenos o malos. Presión y estela
se identifican por separado y los datos ausentes no se sustituyen por ceros.

El ejecutable local carga estos módulos del proyecto; no necesita recompilarse.
Las pruebas de esta modificación no abren QApplication ni inicializan VTK.
