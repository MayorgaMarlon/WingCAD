"""Prepare the technical manuscript without editorial working notes."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
source = ROOT / 'reports/WingCAD_articulo_borrador_2026-11-11.md'
text = source.read_text(encoding='utf-8').split('## Anexo:')[0].strip()
blocks = []
for block in text.split('\n\n'):
    if block.startswith(('Autor:', 'Borrador de artículo técnico.')):
        continue
    if block.startswith('Las tres figuras siguientes'):
        block = ('Las figuras 1–3 muestran las configuraciones Manta, Kestrel y Orbit y sus '
                 'paneles superficiales en el visor de WingCAD. El color uniforme identifica '
                 'la geometría; no representa un campo de presión.')
    if block.startswith('Cada generación de paneles guarda'):
        block = block.split(' Las mejoras de distribución')[0]
    if block.startswith('Estas ventajas describen'):
        block = ('El alcance actual se centra en la investigación geométrica y numérica. '
                 'La integración aerostructural y la optimización se plantean como extensiones '
                 'del marco desarrollado. La comparación de precisión y coste computacional '
                 'con otras herramientas requiere estudios específicos bajo condiciones equivalentes.')
    block = block.replace(' Estas contribuciones describen el alcance del proyecto; no se reivindica la invención del método de paneles.', '')
    blocks.append(block)
intro = '''### 1.2 Ventajas para el desarrollo y la evaluación de configuraciones alares

Frente al empleo de herramientas separadas para modelar, discretizar y consultar resultados, WingCAD reúne estas operaciones en un entorno orientado al estudio de configuraciones alares. Los parámetros geométricos se conservan en proyectos editables y cada generación de malla o simulación se asocia a una configuración identificable. Esta trazabilidad permite comparar modificaciones sin confundir resultados de geometrías o condiciones distintas.

Respecto de un modelador CAD de propósito general, el proyecto ofrece un flujo específico para componentes aeronáuticos, panelización superficial y acceso a FLOWPanel. Respecto de una ejecución aislada del solucionador, incorpora edición geométrica y consulta de resultados desde una misma interfaz. En relación con OpenVSP, la diferenciación de esta implementación es su combinación de construcción CAD mediante OpenCascade y evaluación mediante FLOWPanel, junto con controles desarrollados para investigar la sensibilidad de cada etapa. No se considera exclusiva la posibilidad de automatizar o ampliar el software, también presente en herramientas existentes.

La disponibilidad del código de la cadena de trabajo facilita modificar el muestreo del perfil, la distribución de paneles y la reconstrucción de magnitudes superficiales. Asimismo, la coexistencia de una ruta nativa de referencia y otra basada en geometría independiente permite aislar efectos geométricos y numéricos. Estas capacidades constituyen ventajas operativas para la investigación y una base para el futuro acoplamiento estructural; no equivalen a una superioridad demostrada en exactitud, velocidad o alcance funcional.'''
text = '\n\n'.join(blocks).replace('## 2. Metodología', intro+'\n\n## 2. Metodología')
assert all(term not in text for term in ('selecci?n','aplicaci?n','PDF aportado','preparación editorial','[Nombre del autor]'))
(ROOT/'reports/WingCAD_informe_tecnico.md').write_text(text+'\n',encoding='utf-8')
