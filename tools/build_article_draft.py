"""Build the editable article from the reviewed Markdown and saved results."""
from pathlib import Path
import csv
import json
import re
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'exports/document_tools'))
from docx import Document
from docx.shared import Inches, Pt

source = ROOT / 'reports/WingCAD_informe_tecnico.md'
target = source.with_name('WingCAD_informe_vista_3D.docx')
doc = Document()
normal = doc.styles['Normal']
normal.font.name = 'Times New Roman'
normal.font.size = Pt(11)
normal.paragraph_format.space_after = Pt(6)
for name in ['Title', 'Heading 1', 'Heading 2', 'Caption']:
    doc.styles[name].font.name = 'Times New Roman'
section = doc.sections[0]
section.top_margin = section.bottom_margin = Inches(.8)
section.left_margin = section.right_margin = Inches(.8)
native = ROOT / 'exports/flowpanel/weber/native_plot_check_20261110'
study = ROOT / 'exports/flowpanel/weber/refinement_profile_final_20261111'
figures = {
    'FIGURA_SUPERFICIES': (native / 'native_surfaces.png', 'Figura 1. Cp de la referencia nativa: superficies superior e inferior. La escala de color limita la visualización, no los datos del cálculo.'),
    'FIGURA_PRESION': (native / 'native_pressure.png', 'Figura 2. Distribución de presión de la ejecución nativa. Extracción del tutorial sin superposición de datos experimentales.'),
    'FIGURA_CONTORNOS': (study / 'contours.png', 'Figura 3. Comparación geométrica de los contornos CAD y tutorial del control de sustitución de perfil.'),
    'FIGURA_CIRCULACION': (study / 'circulation.png', 'Figura 4. Distribuciones de circulación del estudio de refinamiento y sustitución del contorno. Las curvas conservan las identificaciones de sus casos.'),
}
rows = list(csv.DictReader((study / 'coefficients.csv').open(encoding='utf-8')))
panel_folder = ROOT / 'reports/ordered_panel_figures'
panel_rows = json.loads((panel_folder / 'checks.json').read_text(encoding='utf-8'))
panel_names = ['Aeronave convencional', 'UAV Manta', 'Planeador Sierra',
               'UAV Kestrel de doble cola', 'Configuración Orbit box-wing',
               'Transporte Atlas', 'Avión regional Aurora',
               'Ala Weber independiente', 'Ala Weber del proyecto de referencia ajustada']
for i, (row, name) in enumerate(zip(panel_rows, panel_names), 1):
    figures[f'FIGURA_CAD_{i:02d}'] = (
        panel_folder / Path(row['example']).with_suffix('.png'),
        f'{name}: malla superficial de WingCAD con {row["triangles"]:,} triángulos '
        f'({row["ordered_triangles"]:,} ordenados). Resolución gruesa; color uniforme sin datos de presión.')
for i in (2, 4, 5):
    row = panel_rows[i-1]
    figures[f'FIGURA_CAD_{i:02d}'] = (
        ROOT / 'reports/app_panel_figures' / Path(row['example']).with_suffix('.png'),
        f'{panel_names[i-1]}. Vista del visor 3D de WingCAD: {row["triangles"]:,} triángulos superficiales; sin campo de presión.')
figure_number = 0
guide = ROOT / 'reports/illustrated_guide'
figures.update({
    'FIGURA_WEBER_CP': (guide/'04_weber_cp.png', 'Resultado guardado del ala Weber independiente en el visor de WingCAD. Distribución de Cp y escala de colores; malla de 6.144 triángulos, 30 m/s y 4,2°.'),
    'FIGURA_CONSTRUCCION': (guide/'geometry_steps.png', 'Construcción paramétrica del ala: perfil, secciones y geometría completa.'),
    'FIGURA_USO_DESIGN': (guide/'01_design.png', 'Vista Design de WingCAD. Los indicadores numerados identifican las operaciones descritas en el texto.'),
    'FIGURA_USO_PANELES': (guide/'02_panels.png', 'Generación e inspección de paneles superficiales en WingCAD.'),
    'FIGURA_USO_ANALYSIS': (guide/'03_analysis.png', 'Configuración y ejecución del análisis aerodinámico en WingCAD.'),
})
for key, name in [('FIGURA_PRESION', 'native_pressure'), ('FIGURA_CONTORNOS', 'contours'), ('FIGURA_CIRCULACION', 'circulation')]:
    figures[key] = (ROOT/'reports/publication_curves'/f'{name}.png', figures[key][1])
for key in ('FIGURA_SUPERFICIES', 'FIGURA_PRESION'):
    path, caption = figures[key]
    figures[key] = (path, caption + ' Caso de referencia: tutorial de FLOWPanel [3].')

table_number = 0
for block in source.read_text(encoding='utf-8').split('\n\n'):
    block = block.strip()
    if not block:
        continue
    if block == 'TABLA_COEFICIENTES':
        table_number += 1
        doc.add_paragraph(f'Tabla {table_number}. Coeficientes guardados; presión y estela son métricas distintas.', 'Caption')
        table = doc.add_table(rows=1, cols=6)
        table.style = 'Light Shading Accent 1'
        headers = ['Caso', 'Triángulos', 'CL presión', 'CD presión', 'CL estela', 'CD Trefftz']
        for cell, value in zip(table.rows[0].cells, headers):
            cell.text = value
        for row in rows:
            vals = [row['case'].replace('tutorial_profile_grouped', 'Agrupado: perfil tutorial').replace('CAD_grouped', 'CAD agrupado').replace('tutorial_', 'Tutorial '), row['triangles']]
            vals += [f"{float(row[k]):.6f}" for k in ['CL_pressure', 'CD_pressure', 'CL_wake', 'CD_trefftz']]
            for cell, value in zip(table.add_row().cells, vals):
                cell.text = value
        for row in table.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    for run in p.runs:
                        run.font.size = Pt(9)
    elif block == 'TABLA_PANELES':
        table_number += 1
        doc.add_paragraph(f'Tabla {table_number}. Mallado superficial de los ejemplos CAD en resolución gruesa.', 'Caption')
        table = doc.add_table(rows=1, cols=3)
        table.style = 'Light Shading Accent 1'
        for cell, text in zip(table.rows[0].cells, ['Configuración', 'Triángulos totales', 'Triángulos ordenados']):
            cell.text = text
        for row, name in zip(panel_rows, panel_names):
            for cell, text in zip(table.add_row().cells, [name, str(row['triangles']), str(row['ordered_triangles'])]):
                cell.text = text
    elif block in figures:
        path, caption = figures[block]
        figure_number += 1
        caption = re.sub(r'^Figura \d+\. ', '', caption)
        # Keep figure and its caption on the same page when laying out in Word.
        width = 4.6 if block.startswith('FIGURA_USO') else 5.2 if block.startswith('FIGURA_CAD') or block == 'FIGURA_WEBER_CP' else 6.4
        doc.add_picture(str(path), width=Inches(width))
        doc.paragraphs[-1].alignment = 1
        doc.paragraphs[-1].paragraph_format.keep_with_next = True
        doc.add_paragraph(f'Figura {figure_number}. {caption}', 'Caption')
    elif block.startswith('# '):
        doc.add_heading(block[2:], 0)
    elif block.startswith('### '):
        doc.add_heading(block[4:], 2)
    elif block.startswith('## '):
        doc.add_heading(block[3:], 1)
    else:
        doc.add_paragraph(block)
doc.core_properties.title = source.read_text(encoding='utf-8').splitlines()[0][2:]
doc.core_properties.subject = 'CAD paramétrico, evaluación aerodinámica y desarrollo multidisciplinario'
doc.core_properties.author = ''
doc.core_properties.last_modified_by = ''
doc.core_properties.comments = ''
doc.save(target)
with zipfile.ZipFile(target) as package:
    assert package.testzip() is None
    assert len([n for n in package.namelist() if n.startswith('word/media/')]) == 12
check = Document(target)
assert len(check.tables) == 2
assert [len(t.rows) for t in check.tables] == [10, 8]
assert not any(p.text.startswith(('FIGURA_', 'TABLA_')) for p in check.paragraphs)
assert figure_number == 12
assert len(check.inline_shapes) == 12
print(f'{target}\nVerified: {len(check.paragraphs)} paragraphs, 2 tables, 12 embedded figures.')
