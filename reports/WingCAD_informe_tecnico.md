# Desarrollo de un marco CAD paramétrico y evaluación aerodinámica mediante métodos de paneles para la optimización multidisciplinaria de configuraciones alares

## Resumen

Se presenta WingCAD, un entorno de modelado paramétrico de configuraciones aeronáuticas y evaluación aerodinámica mediante FLOWPanel. La herramienta integra la construcción geométrica con OpenCascade, el almacenamiento de proyectos, la preparación de casos y la visualización de resultados. Se estudia un ala de referencia con perfil RAE101 y flecha de 45° mediante dos rutas: ejecución del tutorial original y generación independiente de geometría y discretización desde WingCAD. Los ensayos distinguen la resistencia obtenida por integración de presión de la resistencia inducida estimada en el plano de Trefftz. En una serie de refinamientos del modelo independiente, esta última alcanza 0,004830, con una variación de 0,36 % respecto de la malla anterior. Esta estabilización global coexiste con sensibilidad de la presión local en las puntas. Una sustitución controlada del contorno modifica la resistencia de estela aproximadamente un 0,11 %, por lo que no explica por sí sola la diferencia entre rutas. El trabajo establece una base reproducible para integrar posteriormente un modelo estructural y algoritmos de optimización.

Palabras clave: CAD paramétrico; métodos de paneles; FLOWPanel; resistencia inducida; verificación numérica; optimización multidisciplinaria.

## 1. Introducción y motivación

El diseño preliminar de un ala exige relacionar su forma con su comportamiento aerodinámico y con las exigencias estructurales. Modificar la envergadura, la cuerda o la flecha cambia simultáneamente la superficie disponible, la distribución de cargas y los requisitos resistentes. Cuando la construcción geométrica y el análisis se realizan en herramientas desconectadas, cada modificación requiere transferencias y comprobaciones adicionales. La motivación de WingCAD es reducir ese trabajo manual y conservar una relación identificable entre parámetros, geometría, malla y resultados.

La optimización multidisciplinaria proporciona formulaciones para gestionar estas interacciones. Martins y Lambe [1] organizan sus principales arquitecturas y muestran que la coordinación de disciplinas forma parte del problema de diseño. Por su parte, Jasa, Hwang y Martins [2] presentan OpenAeroStruct, que combina un método de red de vórtices con elementos finitos unidimensionales. Este antecedente demuestra una vía de integración aerostructural, aunque sus modelos no son equivalentes al tratamiento de superficie de espesor finito estudiado aquí.

WingCAD utiliza FLOWPanel como base de evaluación aerodinámica. Su tutorial de ala en flecha [3] ofrece un caso reproducible para comprobar la cadena de trabajo. La pregunta central de esta etapa es si una geometría construida de manera independiente puede producir resultados estables y comparables bajo las mismas condiciones nominales. Reproducir un caso nativo verifica la ejecución e intercambio de datos; no demuestra automáticamente que otra discretización tenga el mismo error numérico.

### 1.1 Comparación con herramientas existentes y ventajas de WingCAD

OpenVSP es una herramienta especializada en geometría paramétrica aeronáutica que incorpora análisis mediante VSPAERO y automatización mediante interfaces de programación [4]. Por ello, conectar geometría y análisis no es una característica exclusiva de WingCAD. FreeCAD ofrece modelado paramétrico de propósito general y capacidades de análisis por elementos finitos [5]. OpenAeroStruct, por su parte, combina un método de red de vórtices con un modelo estructural para análisis y optimización aerostructural [2]. Estos antecedentes cubren necesidades distintas y constituyen referencias para el desarrollo del proyecto.

La diferenciación de WingCAD en esta investigación reside en una implementación adaptable que conecta geometría OpenCascade con FLOWPanel y permite examinar por separado construcción del contorno, distribución de paneles, orientación, reconstrucción de presión y procesamiento de resultados. Sus ventajas para el trabajo experimental son conservar modelos editables, registrar cada ejecución, comparar una ruta nativa con otra independiente y estudiar la sensibilidad numérica sin perder la relación entre geometría, malla y resultados. La integración en una misma aplicación facilita el uso de esas capacidades durante el estudio.

El alcance actual se centra en la investigación geométrica y numérica. La integración aerostructural y la optimización se plantean como extensiones del marco desarrollado. La comparación de precisión y coste computacional con otras herramientas requiere estudios específicos bajo condiciones equivalentes.

### 1.2 Ventajas para el desarrollo y la evaluación de configuraciones alares

Frente al empleo de herramientas separadas para modelar, discretizar y consultar resultados, WingCAD reúne estas operaciones en un entorno orientado al estudio de configuraciones alares. Los parámetros geométricos se conservan en proyectos editables y cada generación de malla o simulación se asocia a una configuración identificable. Esta trazabilidad permite comparar modificaciones sin confundir resultados de geometrías o condiciones distintas.

Respecto de un modelador CAD de propósito general, el proyecto ofrece un flujo específico para componentes aeronáuticos, panelización superficial y acceso a FLOWPanel. Respecto de una ejecución aislada del solucionador, incorpora edición geométrica y consulta de resultados desde una misma interfaz. En relación con OpenVSP, la diferenciación de esta implementación es su combinación de construcción CAD mediante OpenCascade y evaluación mediante FLOWPanel, junto con controles desarrollados para investigar la sensibilidad de cada etapa. No se considera exclusiva la posibilidad de automatizar o ampliar el software, también presente en herramientas existentes.

La disponibilidad del código de la cadena de trabajo facilita modificar el muestreo del perfil, la distribución de paneles y la reconstrucción de magnitudes superficiales. Asimismo, la coexistencia de una ruta nativa de referencia y otra basada en geometría independiente permite aislar efectos geométricos y numéricos. Estas capacidades constituyen ventajas operativas para la investigación y una base para el futuro acoplamiento estructural; no equivalen a una superioridad demostrada en exactitud, velocidad o alcance funcional.

## 2. Metodología

### 2.1 Modelado CAD

La aplicación representa la aeronave mediante componentes paramétricos, entre ellos alas, fuselajes y góndolas. Los parámetros geométricos y la posición de cada componente se almacenan en proyectos .wingcad. La construcción de las superficies y sólidos se apoya en OpenCascade. Para las alas, las coordenadas del perfil se transforman en secciones y se utilizan curvas y operaciones de generación de superficies entre secciones. La geometría CAD continua se distingue de su posterior discretización para análisis.

La colección de ejemplos incluye una aeronave convencional, el UAV Manta, un planeador, un UAV de doble fuselaje de cola, un concepto box-wing y configuraciones de transporte. Estos ejemplos demuestran ensamblaje y edición geométrica; no todos disponen de un adaptador aerodinámico específico. Las propiedades de masa e inercia calculadas a partir de geometría y materiales tampoco constituyen un análisis estructural por elementos finitos.

### 2.1.1 Mallado de las geometrías mediante paneles superficiales

FIGURA_CONSTRUCCION

La construcción del ala comienza con las coordenadas del perfil (a). El contorno se escala según la cuerda y se posiciona en estaciones a lo largo de la semienvergadura (b). La flecha y el diedro desplazan las secciones; la torsión se aplica alrededor del cuarto de cuerda. Las curvas de sección se emplean para generar superficies mediante loft. En el modo simétrico se refleja la semiala y se construye el ala completa (c). La figura corresponde a los parámetros del caso Weber; la vista del sólido se representa mediante su discretización superficial.

Se incorporó un mallador genérico de paneles superficiales, accesible desde la pestaña Surface panels. A partir de las caras CAD colocadas en el ensamblaje, el método genera una retícula en las dos direcciones paramétricas de las superficies no planas con dominio rectangular. Cada celda se divide en dos triángulos. De este modo se obtienen filas ordenadas de paneles, en lugar de utilizar exclusivamente la teselación automática de visualización. Las direcciones paramétricas no equivalen necesariamente a distancias uniformes sobre la superficie ni a las direcciones físicas de cuerda y envergadura.

Se ofrecen tres resoluciones: gruesa, media y fina, con 24×12, 48×24 y 72×36 intervalos por cara ordenada, respectivamente. La distribución cosenoidal concentra puntos hacia los extremos de cada dirección paramétrica. Las tapas planas y las caras recortadas conservan triangulación de OpenCascade. Se respetan la posición y orientación de los componentes, se descartan triángulos colapsados y se almacenan coordenadas en metros, conectividad, áreas, normales e identificadores de componente. Este mallador genérico es distinto del adaptador específico empleado en los estudios aerodinámicos del ala Weber.

La tabla siguiente resume las mallas gruesas generadas para los nueve ejemplos. «Ordenados» cuenta los triángulos procedentes de retículas paramétricas; la diferencia respecto del total corresponde a tapas y caras con triangulación automática. Los recuentos son elementos geométricos, no un número de incógnitas de una simulación.

TABLA_PANELES

Las figuras 2–4 muestran las configuraciones Manta, Kestrel y Orbit y sus paneles superficiales en el visor de WingCAD. El color uniforme identifica la geometría; no representa un campo de presión.

FIGURA_CAD_02

FIGURA_CAD_04

FIGURA_CAD_05

El mallado se comprobó en los nueve ejemplos mediante verificaciones de coordenadas finitas, áreas positivas, normales unitarias e índices de conectividad. También se verificaron el aumento de resolución y la respuesta a una traslación física en el ala Weber. Estas comprobaciones no certifican por sí solas la aptitud aerodinámica. Las superficies permanecen independientes: todavía no se sueldan todas las costuras ni se recortan intersecciones entre componentes; tampoco se generan automáticamente las estelas y parejas del borde de salida necesarias para una simulación general. Por tanto, poder mallar todos los ejemplos no significa que todos estén habilitados para calcular CL, CD o Cp.

### 2.1.2 Organización de la aplicación

La interfaz se organiza en el orden Design → Surface panels → Aerodynamics / FLOWPanel. En Design se separan Project, Properties y Export & data para gestionar el proyecto, editar geometría y posición, y consultar propiedades o exportar archivos. El panel lateral es ajustable. Las acciones principales se destacan visualmente y las ayudas explican su propósito. La sección Surface panels permite escoger resolución, generar una malla y revisarla en 3D; la sección aerodinámica conserva la preparación y ejecución de los casos compatibles.

Cada generación de paneles guarda una copia del proyecto utilizado y sus archivos de malla. Los resultados ya guardados no cambian al editar la geometría: debe generarse una nueva malla o ejecutarse una nueva simulación, según corresponda. Esta separación ayuda a identificar qué configuración originó cada resultado.

### 2.1.3 Secuencia de operación de la aplicación

FIGURA_USO_DESIGN

En la vista Design, (1) Open project carga un archivo .wingcad; (2) New wing incorpora un componente alar al documento; (3) el árbol Project permite seleccionar el componente que se desea editar; y (4) Save project conserva los parámetros y posiciones del ensamblaje. Tras seleccionar un componente, la pestaña Properties contiene sus dimensiones, perfil, material y posición. Los cambios geométricos se aplican mediante el botón de reconstrucción del editor. Las opciones Isometric, Top, Front y Side cambian la orientación de la cámara; Fit encuadra el modelo y Edges controla la visualización de aristas.

FIGURA_USO_PANELES

En Surface panels, (1) Resolution determina la densidad de la malla; (2) Generate surface panels crea los paneles de la configuración actual; y (3) Mesh edges activa o desactiva sus bordes. El ratón permite inspeccionar la geometría en 3D y Fit view restablece el encuadre. Export image guarda la vista como PNG. Para representar una modificación del modelo se debe generar una nueva malla. Esta operación prepara una discretización de inspección; no ejecuta automáticamente el solucionador aerodinámico.

FIGURA_USO_ANALYSIS

En Aerodynamics / FLOWPanel, (1) Prepare mesh prepara la malla mediante el adaptador del caso compatible; (2) Configure simulation registra las condiciones de la siguiente ejecución; (3) Run simulation inicia el cálculo; (4) View results muestra el campo y los coeficientes guardados; y (5) View plots presenta las distribuciones de presión y carga. Simulation setup reúne velocidad, ángulo de ataque, densidad y resolución. Task log permite consultar el progreso y los mensajes de ejecución. Open case recupera un caso existente. Los resultados corresponden a la ejecución seleccionada y no se modifican al cambiar únicamente los campos de configuración.

### 2.1.4 Visualización después de la simulación

Al finalizar una ejecución, View results permite consultar el resultado guardado en Analysis 3D. La figura siguiente muestra el ala Weber de WingCAD con 6.144 triángulos, velocidad de 30 m/s y ángulo de ataque de 4,2°. El color representa el coeficiente de presión Cp y la barra lateral relaciona cada color con su valor. En esta ejecución, el intervalo va aproximadamente de −1,013 a 0,686; CL de presión es 0,26061 y CD de presión es 0,00460. Estos valores identifican esta ejecución ilustrativa y no sustituyen los resultados de refinamiento presentados posteriormente.

FIGURA_WEBER_CP

Mesh edges permite mostrar u ocultar los bordes de los paneles; Show wake activa la estela cuando está disponible; Fit view ajusta el encuadre. Limit Cp colors modifica únicamente el intervalo de colores de la visualización. Las tablas Results y Run conditions permiten consultar los coeficientes y las condiciones de la ejecución, mientras que View plots abre las curvas asociadas.

### 2.2 Evaluación aerodinámica con FLOWPanel

El flujo de trabajo comprende seleccionar la geometría, preparar una discretización, definir condiciones, ejecutar el cálculo y consultar campos, coeficientes y gráficas. Se conservan los resultados de cada ejecución para evitar confundir una simulación guardada con parámetros modificados posteriormente en la interfaz.

Se distinguen dos rutas. La referencia ejecuta el ejemplo original de FLOWPanel. La ruta independiente parte de la geometría de WingCAD y utiliza su preparación de malla. En los controles de paneles agrupados se asocian dos triángulos a un panel padre y se emplea una incógnita por grupo. Por tanto, el número de triángulos no equivale necesariamente al número de incógnitas. Una distribución estructurada puede estar triangulada: estructurada y triangular no son categorías excluyentes.

Para el caso de estudio se mantienen b = 2,4892 m, c = 0,49784 m, AR = 5, flecha de 45°, perfil RAE101, ausencia de torsión y diedro, velocidad de 30 m/s, ángulo de ataque de 4,2° y densidad de 1,225 kg/m³. La superficie de referencia es b·c. Se representa el ala completa mediante ambas semialas. La estela es rígida y sus rayos semiinfinitos siguen la dirección de la corriente libre.

Se registran por separado CL y CD obtenidos de la presión y CL y CD derivados de la estela. Para flujo potencial incompresible, Cp = 1 − |U|²/U∞²; las fuerzas de presión se integran sobre los paneles y se normalizan con qS, donde q = ρU∞²/2. La estimación de Trefftz utiliza la circulación de la estela para evaluar resistencia inducida. No representa resistencia total con fricción ni permite describir por sí sola separación o pérdida.

### 2.3 Verificación y comparación

Los controles abarcan coordenadas, conectividad, orientación de normales, simetría, dirección de estela, intensidades, velocidades y normalización. Se comparan campos en posiciones físicas comunes para evitar atribuir a la solución diferencias debidas únicamente al muestreo. Las gráficas deben indicar si muestran valores constantes por celda o el promedio y extracción empleados por el tutorial.

El refinamiento se evalúa mediante circulación Γ(y), CL y CD globales. La variación entre dos mallas se calcula respecto de la anterior. El umbral del 1 % es un criterio de sensibilidad de este estudio, no una cota del error exacto. También se informa e = CL_estela²/(π·AR·CD_Trefftz), como indicador de consistencia con la referencia elíptica; no se impone e = 1 ni se ajustan los resultados para alcanzar el valor del tutorial. Los extremos de Cp se mantienen como diagnóstico local, no como único criterio de convergencia.

### 2.4 Optimización multidisciplinaria: formulación prevista

La integración con un optimizador y con un modelo estructural corresponde a la siguiente etapa. Se propone comenzar con variables de envergadura, cuerda, estrechamiento, flecha y torsión, imponiendo límites geométricos y una sustentación requerida. Un primer objetivo sería minimizar la resistencia inducida bajo condiciones comparables. Posteriormente se incorporaría masa estructural y restricciones de tensión y desplazamiento.

El acoplamiento requerirá transferir cargas aerodinámicas a una discretización estructural y, si se considera deformación, devolver la geometría deformada al análisis aerodinámico. Se prevé comparar métodos basados en gradientes y métodos sin derivadas con un presupuesto de evaluaciones común. No se han obtenido todavía diseños optimizados ni resultados de acoplamiento aerostructural.

## 3. Contribuciones del desarrollo

El proyecto aporta una implementación que conecta edición CAD, preparación de casos y consulta de resultados en una misma aplicación. Mantiene ejemplos editables y permite diferenciar la ejecución nativa de referencia del análisis de una geometría independiente. Los controles desarrollados separan construcción geométrica, solución aerodinámica, reconstrucción de presión y representación gráfica. Finalmente, el estudio conserva métricas de presión y estela por separado, evitando presentar una coincidencia visual o un único coeficiente como validación completa.

## 4. Resultados obtenidos hasta la fecha

### 4.1 Ejemplos y reproducción del caso original

Los ejemplos geométricos permiten estudiar configuraciones convencionales y no convencionales dentro del mismo formato de proyecto. Para la evaluación cuantitativa se utiliza el ala Weber. La ejecución original de 2.880 triángulos produce CL_presión = 0,271561 y CD_presión = 0,006598, coherentes con el redondeo publicado en el tutorial. Esta reproducción desde el entorno de trabajo verifica esa ruta específica, sin convertirla en una validación de todos los ejemplos de WingCAD.

TABLA_COEFICIENTES

La tabla usa datos guardados del estudio de refinamiento y sustitución de perfil. Las dos últimas filas emplean reconstrucción lineal de presión del método agrupado. Los tamaños 8×15 y 18×60 identifican parámetros de generación del tutorial, no una malla rectangular con ese número total de celdas.

FIGURA_SUPERFICIES

FIGURA_PRESION

Las imágenes de referencia corresponden a la ejecución nativa de FLOWPanel, no al ala independiente de WingCAD. Se incluyen para documentar la reproducción y el significado de las salidas. La representación de Cp puede cambiar al pasar de valores por triángulo a una extracción promediada; eso no modifica por sí mismo los coeficientes integrados guardados.

### 4.2 Estabilización global y sensibilidad local

Con 122 divisiones de contorno y distribución cosenoidal en envergadura, los casos de 35.136, 52.704 y 79.056 triángulos producen CD_Trefftz = 0,00479064, 0,00481291 y 0,00483023. Los correspondientes CL de estela son 0,262448, 0,261775 y 0,261347. Las variaciones sucesivas de resistencia son 0,465 % y 0,360 %; en el caso más fino e ≈ 0,900. Se observa estabilización de estas métricas para la familia ensayada. Es incorrecto interpretar ese porcentaje como incertidumbre total o como demostración de exactitud física.

La presión reconstruida cerca de las puntas sigue siendo sensible al refinamiento. En el control cuadrático, los mínimos de Cp se vuelven más negativos y las contribuciones regionales de presión no se estabilizan. Por ello no existe una única afirmación de convergencia aplicable a todas las magnitudes: la estela presenta estabilización global mientras la reconstrucción local mantiene un problema abierto. Tampoco la referencia refinada debe tratarse como un límite exacto.

### 4.3 Refinamiento del tutorial y efecto del perfil

El control 18×36 a 18×60 mantiene el parámetro de cuerda del tutorial y aumenta la resolución en envergadura. CL de estela pasa de 0,275839 a 0,278553 y CD_Trefftz de 0,00539176 a 0,00552792. En este ensayo el CL no desciende hacia 0,262. La alternativa sugerida 10×60 contiene 14.400 triángulos, menos que 18×36; por tanto, no constituye un refinamiento uniforme de aquella malla.

La comparación de contornos a igual x/c encuentra una separación vertical máxima aproximada de 1,228 mm, cerca del borde de ataque. Los espesores máximos son 59,771 mm para el contorno CAD y 59,743 mm para el interpolado del tutorial. Esta distancia vertical no es una distancia de Hausdorff entre superficies. Al sustituir únicamente el contorno en la ruta agrupada y conservar conectividad, configuración y distribución en planta, CL de estela cambia −0,0567 % y CD_Trefftz −0,1085 %. El efecto observado es pequeño respecto de la diferencia entre rutas: el perfil por sí solo no explica dicha diferencia.

FIGURA_CONTORNOS

FIGURA_CIRCULACION

Los resultados no permiten asignar toda la discrepancia a una sola causa. La construcción de la discretización, la formulación agrupada y la reconstrucción superficial deben diferenciarse de un error de comunicación entre programas. La coincidencia del caso nativo demuestra reproducibilidad de esa ejecución; una malla independiente puede tener otra sensibilidad numérica incluso con los mismos parámetros nominales.

## 5. Resultados esperados y trabajo futuro

Se espera consolidar la comparación de circulación en posiciones comunes y cuantificar la sensibilidad de los coeficientes antes de automatizar decisiones de diseño. La siguiente integración debe incorporar un modelo estructural, transferencia conservativa de cargas y comprobaciones de unidades, condiciones de contorno y deformación. Después podrá añadirse un optimizador y comparar algoritmos bajo restricciones y presupuestos equivalentes.

El resultado esperado es un ciclo reproducible parámetros → CAD → malla → análisis aerodinámico y estructural → objetivos y restricciones → actualización del diseño. La mejora de un diseño deberá demostrarse con evaluaciones independientes y refinamiento, no únicamente con la reducción de una función objetivo en una discretización fija. La resistencia viscosa y otros fenómenos ausentes requerirán modelos adicionales si el objetivo evoluciona hacia prestaciones completas de la aeronave.

## 6. Conclusiones

WingCAD dispone de una base funcional de modelado paramétrico y evaluación aerodinámica, de ejemplos geométricos editables y de una ruta que reproduce los coeficientes del tutorial original. Los controles independientes muestran estabilización del CD de Trefftz alrededor de 0,0048 para la familia de mallas estudiada. También delimitan dos cuestiones pendientes: la presión local cerca de las puntas y la diferencia entre la ruta agrupada y la referencia. La sustitución del perfil y el refinamiento adicional del tutorial no eliminan esa diferencia. Estos resultados permiten orientar el desarrollo posterior sin presentar todavía una optimización multidisciplinaria completa ni una validación general de resistencia.

## Referencias

[1] Martins, J. R. R. A., y Lambe, A. B., “Multidisciplinary Design Optimization: A Survey of Architectures”, AIAA Journal, 51(9), 2013, pp. 2049–2075. https://doi.org/10.2514/1.J051895

[2] Jasa, J. P., Hwang, J. T., y Martins, J. R. R. A., “Open-source coupled aerostructural optimization using Python”, Structural and Multidisciplinary Optimization, 57(4), 2018, pp. 1815–1827. https://doi.org/10.1007/s00158-018-1912-8

[3] FLOWPanel, “Swept Wing: 4.2° Angle of Attack”, documentación y ejemplo de código, consulta: 11 de noviembre de 2026. https://flow.byu.edu/FLOWPanel.jl/stable/examples/sweptwing-4p2aoa/

[4] OpenVSP, repositorio oficial y documentación del proyecto. https://github.com/OpenVSP/OpenVSP. NASA, “OpenVSP VSPAERO Basics”. https://www.nasa.gov/reference/openvsp-vspaero-basics/

[5] FreeCAD, “Features”, descripción oficial de capacidades. https://www.freecad.org/features
