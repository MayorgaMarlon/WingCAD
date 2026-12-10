"""Readable technical explanation of the saved convergence studies."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'exports/document_tools'))
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

d=Document();s=d.sections[0]
s.top_margin=s.bottom_margin=Inches(.8)
s.left_margin=s.right_margin=Inches(.85)
for name in ('Normal','Title','Heading 1','Heading 2','Caption'):
 st=d.styles[name];st.font.name='Calibri';st.font.size=Pt(11)
 st.paragraph_format.space_after=Pt(7)
d.styles['Title'].font.size=Pt(23)
d.styles['Heading 1'].font.size=Pt(15)
d.styles['Heading 2'].font.size=Pt(12)
d.styles['Normal'].paragraph_format.line_spacing=1.1
def p(t):d.add_paragraph(t)
def h(t):d.add_heading(t,1)
def table(headers,rows):
 t=d.add_table(rows=1,cols=len(headers));t.style='Light Shading Accent 1'
 for c,v in zip(t.rows[0].cells,headers):c.text=v
 t.rows[0]._tr.get_or_add_trPr().append(OxmlElement('w:tblHeader'))
 for values in rows:
  for c,v in zip(t.add_row().cells,values):c.text=str(v)
 for row in t.rows:
  pr=row._tr.get_or_add_trPr();pr.append(OxmlElement('w:cantSplit'))
  for c in row.cells:
   for pp in c.paragraphs:
    pp.paragraph_format.space_after=Pt(4)
    for r in pp.runs:r.font.size=Pt(9)
 d.add_paragraph()

d.add_heading('WingCAD y FLOWPanel\nEstado de la convergencia aerodinámica',0)
p('Explicación del problema, resultados obtenidos y comprobaciones realizadas')
p('10 de diciembre de 2026')
h('Resumen')
p('Hemos conseguido estabilizar algunas magnitudes de WingCAD, pero todavía no hemos demostrado que WingCAD y el tutorial de FLOWPanel se aproximen al mismo resultado. Tampoco se ha estabilizado toda la presión local. La diferencia entre ambos resultados no debe confundirse con la ausencia total de avances: hay comprobaciones que han pasado y una estimación de resistencia inducida que muestra poca variación entre las últimas mallas estudiadas.')
h('1. Qué estamos intentando hacer')
p('WingCAD es una aplicación que permite construir geometrías aeronáuticas mediante parámetros como envergadura, cuerda y flecha, preparar su malla y evaluar su comportamiento aerodinámico.')
p('Para comprobar el procedimiento se eligió un ala del tutorial de FLOWPanel. Se estudia mediante dos rutas: la referencia ejecuta el ejemplo original con su geometría, malla y procedimiento numérico; la ruta WingCAD construye el ala independientemente, genera su propia malla y la evalúa mediante una implementación que utiliza FLOWPanel como base.')
p('No se comparan dos programas aerodinámicos totalmente independientes. Se comparan dos formas de preparar y resolver el mismo caso nominal.')
table(['Parámetro','Valor'],[
('Perfil','RAE101'),('Envergadura total','2,4892 m'),('Cuerda constante','0,49784 m'),('Alargamiento','5'),('Flecha','45°'),('Torsión y diedro','0°'),('Velocidad','30 m/s'),('Ángulo de ataque','4,2°'),('Densidad','1,225 kg/m³')])
p('Se representa el ala completa y se utiliza una estela rígida alineada con la corriente libre. La estela representa la vorticidad que continúa aguas abajo del ala; en estos casos sus filamentos son semiinfinitos y no se calcula su deformación libre.')
h('2. Qué significa el problema de convergencia')
p('La simulación sustituye una superficie continua por pequeños elementos llamados paneles. Al aumentar su número, se espera que los resultados cambien cada vez menos. Deben distinguirse tres conceptos:')
table(['Concepto','Qué se busca comprobar'],[
('Convergencia de malla','Que cada método se estabilice al refinar su propia malla.'),('Acuerdo entre métodos','Que los resultados estabilizados de ambas rutas sean próximos.'),('Validación física','Que los resultados representen adecuadamente la realidad.')])
p('Una simulación puede estabilizarse y, aun así, diferir de otra por su formulación o por un error sistemático. También puede reproducir el tutorial sin demostrar todavía exactitud física. Obtener el mismo número que una referencia no es, por sí solo, una prueba de convergencia.')
h('3. Resultados disponibles')
p('El coeficiente de sustentación, CL, representa la capacidad del ala para generar sustentación. El coeficiente de resistencia, CD, representa la fuerza que se opone al movimiento, normalizada para facilitar comparaciones.')
p('En el estudio se calculan dos resistencias: el CD por presión suma las contribuciones de presión sobre la superficie; el CD de Trefftz estima la resistencia inducida a partir de la circulación de la estela. La circulación describe la intensidad del movimiento aerodinámico asociado a la sustentación a lo largo del ala.')
p('Estas dos métricas no deben mezclarse en una comparación. Ninguna representa por sí sola la resistencia total con fricción.')
d.add_heading('3.1 Estabilización interna de WingCAD',2)
p('En una serie con mayor concentración de paneles hacia la raíz y las puntas se obtuvieron los siguientes resultados. La discretización del contorno se mantuvo fija y se refinó la distribución en envergadura.')
table(['Triángulos','CL de estela','CD de Trefftz','Cambio de CD'],[
('35.136','0,262448','0,00479064','—'),('52.704','0,261775','0,00481291','+0,465 %'),('79.056','0,261347','0,00483023','+0,360 %')])
p('Los cambios se calculan respecto de la malla anterior. Esta serie constituye evidencia de estabilización del CD de Trefftz: ambos cambios sucesivos son inferiores al criterio del 1 % adoptado en el estudio. El 0,360 % es una variación entre mallas, no una estimación del error total ni una garantía de exactitud física.')
d.add_heading('3.2 Comparación con el tutorial',2)
p('Aplicando el mismo estimador de Trefftz a las soluciones guardadas de ambas rutas:')
table(['Caso','Triángulos','CL de estela','CD de Trefftz'],[
('Tutorial original','2.880','0,281395','0,00547313'),('Tutorial 18 × 36','15.552','0,275839','0,00539176'),('Tutorial 18 × 60','25.920','0,278553','0,00552792'),('WingCAD, coseno fino','79.056','0,261347','0,00483023')])
p('Frente al tutorial 18 × 60, WingCAD presenta aproximadamente un 6,18 % menos de CL de estela y un 12,62 % menos de CD de Trefftz. Estos porcentajes usan el valor del tutorial como denominador; expresan diferencias entre casos, no errores respecto de una solución exacta.')
p('Al pasar de 15.552 a 25.920 triángulos, el CD de Trefftz del tutorial cambió +2,53 %. Por tanto, tampoco puede tratarse el último resultado del tutorial como su límite definitivo. Las denominaciones 18 × 36 y 18 × 60 son parámetros de generación de su malla, no el número total de paneles.')
h('4. Por qué puede estar pasando')
p('Todavía no se ha demostrado una causa única. Los controles permiten identificar los siguientes factores y límites de interpretación.')
d.add_heading('4.1 La discretización y la formulación no son idénticas',2)
p('El mismo perfil nominal y las mismas dimensiones no garantizan iguales puntos, normales, posiciones de evaluación ni incógnitas. En el método agrupado de WingCAD, dos triángulos comparten una incógnita y la condición aerodinámica se impone en el centro del panel padre. Esto modifica el problema numérico; no es simplemente una manera diferente de dibujar la malla.')
d.add_heading('4.2 La presión es sensible cerca de las puntas',2)
p('La presión depende de la velocidad superficial, cuya reconstrucción utiliza diferencias entre valores vecinos. Se ha observado que refinar determinadas zonas puede amplificar la sensibilidad de esa reconstrucción.')
p('En la serie coseno, el CD obtenido con reconstrucción cuadrática de presión pasó aproximadamente de 0,003198 a 0,002801 y después a 0,002279, mientras el CD de Trefftz se estabilizaba cerca de 0,0048. La presión y la estela no muestran el mismo comportamiento frente al refinamiento.')
d.add_heading('4.3 Una suma global puede ocultar problemas locales',2)
p('Contribuciones de distintas regiones pueden compensarse. Un CD que cambia poco no demuestra automáticamente que la presión esté bien resuelta en toda el ala. Los controles regionales encontraron compensaciones entre contribuciones de las puntas, la raíz y otras regiones. Los valores extremos de Cp se conservan como diagnóstico; no son el único criterio de aceptación.')
d.add_heading('4.4 La diferencia de sustentación también importa',2)
p('Las dos rutas todavía producen distintas cargas aerodinámicas. No se trata de una discrepancia aislada de CD: también queda por explicar la diferencia en circulación y CL. Estos factores son líneas de investigación respaldadas por controles, no una atribución definitiva del error.')
h('5. Qué se ha hecho para investigarlo')
table(['Comprobación','Qué permitió establecer'],[
('Ejecución del tutorial original','Se reproducen sus coeficientes de presión: CL ≈ 0,271561 y CD ≈ 0,006598. Se verifica esa ruta de ejecución.'),
('Conectividad, normales, simetría y estela','Los controles del método agrupado verificaron esos aspectos en los casos ensayados.'),
('Refinamiento separado de cuerda y envergadura','Se identificó sensibilidad direccional. Aumentar paneles en una dirección no equivale a refinar todo el problema.'),
('Comparación en posiciones físicas comunes','Se evitó confundir cambios de muestreo con cambios de la solución.'),
('Campos conocidos y esfera de referencia','Se comprobaron partes del cálculo. Aprobar un caso suave y cerrado no valida automáticamente un ala con puntas y estela.'),
('Reconstrucciones lineal y cuadrática','Cambiar la reconstrucción modifica la presión, pero no elimina por sí solo la discrepancia con el tutorial.'),
('Paneles agrupados','Se cambió la formulación discreta y se verificaron la cancelación de las diagonales internas y la simetría de velocidades.'),
('Resistencia mediante Trefftz','Se identificó una magnitud global con mayor estabilidad en las series estudiadas.'),
('Concentración de paneles hacia raíz y puntas','Se resolvieron bandas antes contenidas en una sola fila, pero la presión local no se estabilizó.'),
('Sustitución del contorno por el del tutorial','Manteniendo malla y método, el CD de Trefftz cambió solo −0,108 %, insuficiente para explicar la diferencia entre rutas.'),
('Refinamiento adicional del tutorial','Su resultado también cambia: no debe tratarse como una referencia exacta independiente de la malla.')])
p('La comparación geométrica encontró una separación vertical máxima aproximada de 1,228 mm cerca del borde de ataque, comparando a igual posición x/c. No se trata de una distancia máxima tridimensional entre superficies. Los espesores máximos fueron aproximadamente 59,771 mm para el contorno CAD y 59,743 mm para el contorno interpolado del tutorial.')
p('El ensayo de sustitución del contorno, con conectividad, distribución en planta, condiciones y método conservados, modificó el CL de estela en −0,0567 % y el CD de Trefftz en −0,1085 %. Esto indica que la diferencia geométrica ensayada no explica la mayor parte de la discrepancia aerodinámica.')
h('6. Qué podemos afirmar y qué falta')
p('WingCAD reproduce el caso original de FLOWPanel cuando ejecuta su procedimiento nativo. Al construir y discretizar el ala de manera independiente y utilizar paneles agrupados, obtiene resultados distintos. El CD inducido calculado mediante Trefftz muestra estabilización alrededor de 0,0048 en las series ensayadas, pero todavía difiere aproximadamente un 12,6 % del tutorial refinado considerado. La presión local cerca de las puntas sigue siendo sensible al refinamiento. Las comprobaciones realizadas no han identificado una causa única, y la diferencia de contorno no explica por sí sola la separación observada.')
p('Lo pendiente es explicar la diferencia de circulación y sustentación manteniendo controladas las demás decisiones numéricas, y demostrar la estabilidad de ambas rutas con una comparación consistente. No sería correcto ajustar el algoritmo únicamente para acercar CD al número publicado.')
p('El siguiente análisis debe mantener la misma métrica de resistencia, registrar las condiciones de cada caso, comparar la circulación en posiciones físicas comunes y separar cambios de formulación de cambios de malla. Cualquier corrección deberá mejorar los controles independientes y la tendencia de refinamiento, no solo una cifra global.')
p('La conexión reciente del botón Run simulation resolvió un problema de funcionamiento de la aplicación: permitió ejecutar el método agrupado desde la interfaz. No fue una corrección de convergencia aerodinámica. La prueba de integración de 3.072 triángulos se realizó con condiciones diferentes y no se utiliza en las tablas de comparación de este documento.')
h('7. Base documental de los resultados')
p('Los valores de las tablas proceden de los estudios guardados del proyecto. No representan nuevas simulaciones efectuadas el 10 de diciembre de 2026.')
for t in [
'[1] WingCAD. Trefftz-primary study and cosine tip refinement. Estudio de resistencia de estela, refinamiento coseno, comprobaciones de consistencia y diagnóstico regional de presión. 10 de noviembre de 2026.',
'[2] WingCAD. Tutorial refinement and fixed-mesh profile substitution. Control de refinamiento del tutorial y sustitución del contorno a malla fija; tabla de coeficientes y verificaciones geométricas. 11 de noviembre de 2026.',
'[3] WingCAD. Frozen configuration and controlled stage checks. Controles con campos conocidos, reconstrucción independiente y comparación de muestreo. 20 de octubre de 2026.',
'[4] WingCAD. Frozen grouped velocity audit. Comparación de reconstrucciones lineal y cuadrática y contribuciones regionales a las fuerzas. 7 de noviembre de 2026.',
'[5] FLOWPanel. Swept Wing: 4.2° Angle of Attack. Documentación del caso de referencia: https://flow.byu.edu/FLOWPanel.jl/stable/examples/sweptwing-4p2aoa/']:
 p(t)
footer=s.footer.paragraphs[0];footer.alignment=2
footer.add_run('WingCAD · ')
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
d.core_properties.title='WingCAD y FLOWPanel: estado de la convergencia aerodinámica'
d.core_properties.comments='';d.core_properties.author='';d.core_properties.last_modified_by=''
out=ROOT/'reports/WingCAD_explicacion_convergencia_20261210.docx';d.save(out)
assert len(d.tables)==5
print(out)
