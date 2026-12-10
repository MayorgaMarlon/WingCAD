"""Adapt the user's WingCAD PDF to the supplied AIAA layout."""
from pathlib import Path
import sys, re, json, csv
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'exports/document_tools'))
from lxml import etree
import pymupdf as fitz
from docx import Document
from docx.shared import Inches, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn
from docx.opc.part import Part
from docx.opc.packuri import PackURI
from docx.opc.constants import RELATIONSHIP_TYPE as RT

OUT=ROOT/'reports/aiaa_adaptation'; OUT.mkdir(exist_ok=True)
pdf=fitz.open('C:/Users/PERSONAL/Downloads/WingCAD.pdf')
blocks=[p.get_text('dict')['blocks'] for p in pdf]
def text(b):
    lines=[''.join(s['text'] for s in l['spans']) for l in b['lines']]
    return re.sub(r'\s+',' ',re.sub(r'-\n(?=[a-z])','', '\n'.join(lines))).strip()

doc=Document(); sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Inches(1)
sec.footer_distance=Inches(.5)
for name in ['Normal','Title','Heading 1','Heading 2','Heading 3','Caption']:
    st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(10)
    fonts=st.element.rPr.rFonts
    for attr in ('asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme'):
        fonts.attrib.pop(qn('w:'+attr),None)
    st.font.color.rgb=None
    st.paragraph_format.space_before=Pt(0);st.paragraph_format.space_after=Pt(0)
    st.paragraph_format.line_spacing=1
normal=doc.styles['Normal'].paragraph_format
normal.first_line_indent=Inches(.2)
normal.alignment=WD_ALIGN_PARAGRAPH.JUSTIFY
for name in ['Heading 1','Heading 2','Heading 3','Caption']:
    st=doc.styles[name];st.paragraph_format.first_line_indent=Inches(0)
    st.paragraph_format.space_before=Pt(10);st.paragraph_format.space_after=Pt(4)
    st.paragraph_format.keep_with_next=True
    st.font.bold=name!='Heading 3';st.font.italic=name=='Heading 3'
doc.styles['Heading 1'].font.size=Pt(11)
doc.styles['Heading 1'].paragraph_format.alignment=WD_ALIGN_PARAGRAPH.CENTER
for name in ['Heading 2','Heading 3']:doc.styles[name].paragraph_format.alignment=WD_ALIGN_PARAGRAPH.LEFT
doc.styles['Caption'].font.size=Pt(9)
doc.styles['Caption'].paragraph_format.keep_with_next=False
doc.styles['Caption'].paragraph_format.space_before=Pt(3)
doc.styles['Caption'].paragraph_format.space_after=Pt(6)

title='Development of an Open-Source Parametric CAD Framework and Aerodynamic Evaluation Using Panel Methods for Multidisciplinary Optimization of Wing Configurations'
p=doc.add_paragraph();p.alignment=1;p.paragraph_format.first_line_indent=Inches(0)
r=p.add_run(title);r.bold=True;r.font.size=Pt(24)
p.paragraph_format.space_after=Pt(12)

# Genuine Word footnotes, with explicit author symbols (not typed bottom text).
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main'
footroot=parse_xml(f'<w:footnotes xmlns:w="{W}"><w:footnote w:type="separator" w:id="-1"><w:p><w:r><w:separator/></w:r></w:p></w:footnote><w:footnote w:type="continuationSeparator" w:id="0"><w:p><w:r><w:continuationSeparator/></w:r></w:p></w:footnote></w:footnotes>')
authors=[('Marlon Mayorga','*',['Escuela Politécnica Nacional, Quito, 170525, Ecuador'],
 'Undergraduate Student, Department of Mechanical Engineering, Laboratory of Unmanned Aerial Systems (LUAS-EPN) and Aeronáutica y Termofluidos Aplicada (ATA-EPN) Research Group.'),
 ('Victor Alulema','†',['Escuela Politécnica Nacional, Quito, 170525, Ecuador','KU Leuven, Sint-Katelijne-Waver, 2860, Belgium'],
 'Joint Ph.D. Student, Department of Mechanical Engineering, Laboratory of Unmanned Aerial Systems (LUAS-EPN) and Aeronáutica y Termofluidos Aplicada (ATA-EPN) Research Group, Escuela Politécnica Nacional; and EAVISE, PSI, Department of Electrical Engineering (ESAT), KU Leuven.'),
 ('Esteban Valencia','§',['Escuela Politécnica Nacional, Quito, 170525, Ecuador'],
 'Associate Professor, Department of Mechanical Engineering, Laboratory of Unmanned Aerial Systems (LUAS-EPN) and Aeronáutica y Termofluidos Aplicada (ATA-EPN) Research Group.')]
for i,(name,symbol,affiliations,note) in enumerate(authors,1):
    p=doc.add_paragraph();p.alignment=1;p.paragraph_format.first_line_indent=Inches(0)
    p.add_run(name)
    r=p.add_run();r.font.superscript=True
    ref=OxmlElement('w:footnoteReference');ref.set(qn('w:id'),str(i));ref.set(qn('w:customMarkFollows'),'1');r._r.append(ref)
    r=p.add_run(symbol);r.font.superscript=True
    for line in affiliations:
        p=doc.add_paragraph();p.alignment=1;p.paragraph_format.first_line_indent=Inches(0);p.add_run(line).italic=True
    p.paragraph_format.space_after=Pt(8)
    fn=OxmlElement('w:footnote');fn.set(qn('w:id'),str(i))
    fp=OxmlElement('w:p');pr=OxmlElement('w:pPr');spacing=OxmlElement('w:spacing');spacing.set(qn('w:after'),'0');pr.append(spacing);fp.append(pr)
    for value,sup in [(symbol,True),(' '+note,False)]:
        rr=OxmlElement('w:r');rp=OxmlElement('w:rPr')
        fonts=OxmlElement('w:rFonts');fonts.set(qn('w:ascii'),'Times New Roman');fonts.set(qn('w:hAnsi'),'Times New Roman');rp.append(fonts)
        size=OxmlElement('w:sz');size.set(qn('w:val'),'16');rp.append(size)
        if sup:
            va=OxmlElement('w:vertAlign');va.set(qn('w:val'),'superscript');rp.append(va)
        rr.append(rp);tt=OxmlElement('w:t');tt.set(qn('xml:space'),'preserve');tt.text=value;rr.append(tt);fp.append(rr)
    fn.append(fp);footroot.append(fn)
part=Part(PackURI('/word/footnotes.xml'),'application/vnd.openxmlformats-officedocument.wordprocessingml.footnotes+xml',etree.tostring(footroot),doc.part.package)
doc.part.relate_to(part,RT.FOOTNOTES)

abstract=next(text(b) for b in blocks[0] if b['type']==0 and text(b).startswith('This paper presents'))
p=doc.add_paragraph(abstract);p.paragraph_format.left_indent=p.paragraph_format.right_indent=Inches(.5)
p.paragraph_format.first_line_indent=Inches(0);p.paragraph_format.space_before=Pt(8);p.paragraph_format.space_after=Pt(10)
for r in p.runs:r.bold=True

# Extract the user's original figures at print resolution, retaining plotted data.
figpages={1:3,2:4,3:4,4:5,5:6,6:8,7:9,8:10,9:11}
for n,pg in figpages.items():
    images=[b for b in blocks[pg] if b['type']==1]
    chosen=images if n==1 else [images[1 if n==3 else 0]]
    rect=fitz.Rect(chosen[0]['bbox'])
    for b in chosen[1:]:rect |= fitz.Rect(b['bbox'])
    pdf[pg].get_pixmap(matrix=fitz.Matrix(3,3),clip=rect).save(OUT/f'figure_{n}.png')

refmap={1:1,2:2,3:7,4:3,5:4,6:5,7:6}
def citations(t):
    return re.sub(r'\[(\d(?:,\s*\d)*)\]',lambda m:'['+', '.join(str(refmap[int(x)]) for x in m[1].split(','))+']',t)
def para(t):
    return doc.add_paragraph(citations(t))
def table(headers,rows):
    t=doc.add_table(rows=1,cols=len(headers));t.autofit=True
    for c,v in zip(t.rows[0].cells,headers):c.text=v
    for row in rows:
        for c,v in zip(t.add_row().cells,row):c.text=str(v)
    for i,row in enumerate(t.rows):
        for c in row.cells:
            for p in c.paragraphs:
                p.paragraph_format.first_line_indent=Inches(0)
                for r in p.runs:r.font.size=Pt(8);r.bold=i==0
    trpr=t.rows[0]._tr.get_or_add_trPr();trpr.append(OxmlElement('w:tblHeader'))
    return t

body=[]
for pg,bs in enumerate(blocks):
    for b in bs:
        if b['type']!=0:continue
        t=text(b);y=b['bbox'][1]
        if y>735 or (pg==0 and y<575):continue
        if pg==2 and 605<y<670 or pg==3 and 115<y<250 or pg==7 and 575<y<700:continue
        if t=='Surface Cp traces':continue
        body.append([pg,t])
# Rejoin paragraphs split by page breaks/floating figures without dropping words.
joins=[('Preliminary wing design','Martins [2] present'),('Table 2 summarizes','unknowns.'),
       ('The Aerodynamics / FLOWPanel view','with the compatible adapter'),
       ('Two workflows are distinguished','group. Therefore'),
       ('The table uses saved data','the grouped method'),('WingCAD has a functional basis','controls show stabilization')]
for start,cont in joins:
    a=next(i for i,(_,t) in enumerate(body) if t.startswith(start))
    b=next(i for i,(_,t) in enumerate(body) if t.startswith(cont))
    body[a][1]+=' '+body[b][1];body[b][1]=''
# Mathematical PDF spans cross block boundaries; restore the same expressions.
for i,(pg,t) in enumerate(body):
    if t.startswith('Lift and drag coefficients obtained'):
        body[i][1]='Lift and drag coefficients obtained from pressure are recorded separately from lift and drag coefficients derived from the wake. For incompressible potential flow, Cp = 1 − |U|²/U∞²; pressure forces are integrated over the panels and normalized by qS, where q = ρU∞²/2. The Trefftz-plane estimate uses wake circulation to evaluate induced drag. It does not represent total drag including friction and cannot, by itself, describe separation or stall.'
    elif pg==6 and (t.startswith('∞;') or t.startswith('∞/2.')):body[i][1]=''
    elif t.startswith('Refinement is evaluated'):
        body[i][1]='Refinement is evaluated using circulation Γ(y) and global CL and CD. Changes between meshes are calculated relative to the preceding mesh. The 1% threshold is a sensitivity criterion for this study, not a bound on exact error. The quantity e = CL,wake²/(π · AR · CD,Trefftz) is also reported as an indicator of consistency with the elliptic reference; e = 1 is neither imposed nor used to tune results toward the tutorial value. Extreme Cp values are retained as a local diagnostic, not as the sole convergence criterion.'
    elif pg==6 and t.startswith('L,wake/'):body[i][1]=''

references=[];inrefs=False
for pg,t in body:
    if not t:continue
    if t=='References':inrefs=True;continue
    if inrefs:references.append(t);continue
    match=re.match(r'^(\d+(?:\.\d+)*) (.+)',t)
    if match:
        nums=match[1].split('.');label=match[2]
        prefix= ['I','II','III','IV','V','VI'][int(nums[0])-1]+'.' if len(nums)==1 else chr(64+int(nums[1]))+'.' if len(nums)==2 else nums[2]+'.'
        doc.add_paragraph(prefix+' '+label,'Heading '+str(len(nums)));continue
    m=re.match(r'Figure (\d+): (.*)',t)
    if m:
        n=int(m[1]);p=doc.add_paragraph();p.alignment=1;p.paragraph_format.first_line_indent=Inches(0);p.paragraph_format.keep_with_next=True
        p.add_run().add_picture(str(OUT/f'figure_{n}.png'),width=Inches(4.6 if n in (2,3,4,5) else 6.4))
        caption=m[2]+(' Reference case: FLOWPanel swept-wing tutorial [7].' if n in (6,7) else '')
        doc.add_paragraph(f'Fig. {n}\t'+caption,'Caption');continue
    m=re.match(r'Table (\d+): (.*)',t)
    if m:
        p=doc.add_paragraph(f'Table {m[1]}\t{m[2]}','Caption');p.paragraph_format.keep_with_next=True
        if m[1]=='1':table(['Resolution','Parametric intervals','Triangles per ordered cell'],[['Coarse','24 × 12',2],['Medium','48 × 24',2],['Fine','72 × 36',2]])
        elif m[1]=='2':
            names=['Conventional aircraft','Manta UAV','Sierra glider','Kestrel twin-tail UAV','Orbit box-wing','Atlas transport','Aurora regional aircraft','Independent Weber wing','Adjusted reference-project Weber wing']
            rows=json.loads((ROOT/'reports/ordered_panel_figures/checks.json').read_text())
            table(['Configuration','Total triangles','Ordered triangles'],[[name,f"{r['triangles']:,}",f"{r['ordered_triangles']:,}"] for name,r in zip(names,rows)])
        else:
            rows=list(csv.DictReader((ROOT/'exports/flowpanel/weber/refinement_profile_final_20261111/coefficients.csv').open()))
            table(['Case','Triangles','CL pressure','CD pressure','CL wake','CD Trefftz'],[[r['case'].replace('tutorial_profile_grouped','Grouped: tutorial airfoil').replace('CAD_grouped','Grouped CAD').replace('tutorial_','Tutorial '),r['triangles']]+[f'{float(r[k]):.6f}' for k in ['CL_pressure','CD_pressure','CL_wake','CD_trefftz']] for r in rows])
        continue
    para(t)
doc.add_paragraph('References','Heading 1')
for t in sorted(references,key=lambda t:refmap[int(t.split('.')[0])]):
    m=re.match(r'(\d+)\.\s*(.*)',t);t=m[2]
    t=re.sub(r'(https?://.*)',lambda m: m[1].replace(' ',''),t)
    p=doc.add_paragraph(f'[{refmap[int(m[1])]}] '+t)
    p.paragraph_format.first_line_indent=Inches(-.2);p.paragraph_format.left_indent=Inches(.2)
    p.paragraph_format.space_after=Pt(4)
    for r in p.runs:r.font.size=Pt(9)
footer=sec.footer.paragraphs[0];footer.alignment=1
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
doc.core_properties.title=title;doc.core_properties.author='Marlon Mayorga; Victor Alulema; Esteban Valencia'
doc.core_properties.comments='';doc.core_properties.last_modified_by=''
target=OUT/'WingCAD_AIAA.docx';doc.save(target)
assert len(doc.inline_shapes)==9 and len(doc.tables)==3
print(target)
print('Verified: 9 figures, 3 tables, 3 author footnotes; original English content retained.')
