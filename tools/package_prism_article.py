"""Package a self-contained, editable LaTeX version of the reviewed article."""
from pathlib import Path
import sys, re, shutil, zipfile, json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'exports/document_tools'))
from docx import Document
from docx.text.paragraph import Paragraph
from docx.table import Table
SOURCE=ROOT/'reports/aiaa_adaptation'
OUT=ROOT/'reports/WingCAD_Prism'
(OUT/'figures').mkdir(parents=True,exist_ok=True)
doc=Document(SOURCE/'WingCAD_AIAA.docx')

def tex(s, citations=True):
    symbols={'&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_',
      '{':r'\{','}':r'\}','\\':r'\textbackslash{}','~':r'\textasciitilde{}','^':r'\textasciicircum{}',
      '−':r'\ensuremath{-}','×':r'\ensuremath{\times}','→':r'\ensuremath{\rightarrow}',
      'Γ':r'\ensuremath{\Gamma}','ρ':r'\ensuremath{\rho}','π':r'\ensuremath{\pi}',
      '∞':r'\ensuremath{\infty}','²':r'\textsuperscript{2}','³':r'\textsuperscript{3}',
      '≈':r'\ensuremath{\approx}','°':r'\ensuremath{^{\circ}}','·':r'\ensuremath{\cdot}',
      '–':'--','—':'---','’':"'",'‘':"`",'“':'``','”':"''",'†':r'\ensuremath{\dagger}',
      '§':r'\S{}',' ':'~'}
    result=''.join(symbols.get(c,c) for c in s)
    if citations:
        result=re.sub(r'\[(\d+(?:,\s*\d+)*)\]',lambda m:r'\cite{'+','.join('ref'+n.strip() for n in m[1].split(','))+'}',result)
    return result

style=r'''% Layout adapted to the supplied AIAA formatting instructions.
% This is a local layout package, not the official AIAA class.
\NeedsTeXFormat{LaTeX2e}
\ProvidesPackage{wingcad-aiaa}[2026/11/12 WingCAD article layout]
\RequirePackage[letterpaper,margin=1in]{geometry}
\RequirePackage[T1]{fontenc}
\RequirePackage[utf8]{inputenc}
\RequirePackage{newtxtext,newtxmath}
\RequirePackage{graphicx,booktabs,tabularx,array}
\RequirePackage{titlesec,caption,float}
\RequirePackage{xurl}
\RequirePackage[hidelinks]{hyperref}
\setlength{\parindent}{0.2in}
\setlength{\parskip}{0pt}
\renewcommand{\thesection}{\Roman{section}}
\renewcommand{\thesubsection}{\Alph{subsection}}
\renewcommand{\thesubsubsection}{\arabic{subsubsection}}
\titleformat{\section}{\centering\bfseries\fontsize{11}{13}\selectfont}{\thesection.}{0.5em}{}
\titleformat{\subsection}{\bfseries}{\thesubsection.}{0.5em}{}
\titleformat{\subsubsection}{\itshape}{\thesubsubsection.}{0.5em}{}
\titlespacing*{\section}{0pt}{10pt}{4pt}
\titlespacing*{\subsection}{0pt}{8pt}{3pt}
\titlespacing*{\subsubsection}{0pt}{6pt}{3pt}
\captionsetup{font={small,bf},labelfont=bf,labelsep=quad}
\captionsetup[figure]{name=Fig.}
\renewcommand{\footnoterule}{\kern-3pt\hrule width .4\columnwidth\kern2.6pt}
\pagestyle{plain}
'''
(OUT/'wingcad-aiaa.sty').write_text(style,encoding='utf-8')

title=doc.paragraphs[0].text
abstract=next(p.text for p in doc.paragraphs if p.text.startswith('This paper presents'))
notes=[
('1','Undergraduate Student, Department of Mechanical Engineering, Laboratory of Unmanned Aerial Systems (LUAS-EPN) and Aeronáutica y Termofluidos Aplicada (ATA-EPN) Research Group.'),
('2','Joint Ph.D. Student, Department of Mechanical Engineering, Laboratory of Unmanned Aerial Systems (LUAS-EPN) and Aeronáutica y Termofluidos Aplicada (ATA-EPN) Research Group, Escuela Politécnica Nacional; and EAVISE, PSI, Department of Electrical Engineering (ESAT), KU Leuven.'),
('4','Associate Professor, Department of Mechanical Engineering, Laboratory of Unmanned Aerial Systems (LUAS-EPN) and Aeronáutica y Termofluidos Aplicada (ATA-EPN) Research Group.')]
head=r'''\documentclass[10pt,letterpaper]{article}
\usepackage{wingcad-aiaa}
\begin{document}
\begin{center}
{\fontsize{24}{27}\selectfont\bfseries '''+tex(title)+r'''\par}
\vspace{12pt}
Marlon Mayorga\textsuperscript{*}\\
\textit{Escuela Politécnica Nacional, Quito, 170525, Ecuador}\\[8pt]
Victor Alulema\textsuperscript{\ensuremath{\dagger}}\\
\textit{Escuela Politécnica Nacional, Quito, 170525, Ecuador}\\
\textit{KU Leuven, Sint-Katelijne-Waver, 2860, Belgium}\\[8pt]
Esteban Valencia\textsuperscript{\S}\\
\textit{Escuela Politécnica Nacional, Quito, 170525, Ecuador}
\end{center}
\begingroup
\renewcommand{\thefootnote}{\fnsymbol{footnote}}
'''
for n,note in notes:head+=f'\\footnotetext[{n}]{{{tex(note)}}}\n'
head+=r'''\endgroup
\vspace{8pt}
\begin{list}{}{\setlength{\leftmargin}{.5in}\setlength{\rightmargin}{.5in}}
\item[]\textbf{'''+tex(abstract)+r'''}
\end{list}
\vspace{8pt}
\input{sections}
\input{references}
\end{document}
'''
(OUT/'main.tex').write_text(head,encoding='utf-8')

parts=[];refs=[];started=False;inrefs=False;tablecaption='';figcount=0;tabcount=0
for el in doc.element.body:
    if el.tag.endswith('}p'):
        p=Paragraph(el,doc);t=p.text.strip()
        if p.style.name=='Heading 1':
            if t=='References':inrefs=True;continue
            started=True
        if not started or not t:continue
        if inrefs:
            m=re.match(r'\[(\d+)\]\s*(.*)',t)
            if m:
                content=m[2];url=re.search(r'https?://\S+',content)
                if url:content=tex(content[:url.start()])+r'\url{'+url[0]+'}'
                else:content=tex(content)
                refs.append(r'\bibitem{ref'+m[1]+'} '+content)
            continue
        if p.style.name.startswith('Heading'):
            level=int(p.style.name[-1]);name=re.sub(r'^[IVXABCDEF0-9]+\.\s*','',t)
            parts.append('\\'+['section','subsection','subsubsection'][level-1]+'{'+tex(name)+'}')
        elif t.startswith('Fig. '):
            m=re.match(r'Fig\. (\d+)\s+(.*)',t);n=int(m[1]);figcount+=1
            shutil.copy2(SOURCE/f'figure_{n}.png',OUT/'figures'/f'figure_{n}.png')
            width='4.6in' if n in (2,3,4,5) else r'\linewidth'
            parts.append(r'\begin{figure}[htbp]'+'\n'+r'\centering'+'\n'+f'\\includegraphics[width={width}]{{figures/figure_{n}.png}}\n'+r'\caption{'+tex(m[2])+f'}}\n\\label{{fig:{n}}}\n\\end{{figure}}')
        elif t.startswith('Table '):tablecaption=re.sub(r'^Table \d+\s+','',t)
        else:parts.append(tex(t))
    elif el.tag.endswith('}tbl'):
        t=Table(el,doc);n=len(t.columns);tabcount+=1
        lines=[r'\begin{table}[htbp]',r'\centering',r'\caption{'+tex(tablecaption)+'}',f'\\label{{tab:{tabcount}}}',r'\small\setlength{\tabcolsep}{3pt}',r'\begin{tabularx}{\linewidth}{@{}>{\raggedright\arraybackslash}X'+'r'*(n-1)+'@{}}',r'\toprule']
        for i,row in enumerate(t.rows):
            lines.append(' & '.join(tex(c.text) for c in row.cells)+r' \\')
            if i==0:lines.append(r'\midrule')
        lines.extend([r'\bottomrule',r'\end{tabularx}',r'\end{table}']);parts.append('\n'.join(lines))

(OUT/'sections.tex').write_text('\n\n'.join(parts)+'\n',encoding='utf-8')
(OUT/'references.tex').write_text(r'\begin{thebibliography}{9}'+'\n'+ '\n\n'.join(refs)+'\n'+r'\end{thebibliography}'+'\n',encoding='utf-8')
(OUT/'README.md').write_text('''# WingCAD — proyecto LaTeX

Archivo principal: `main.tex`. Compilador: pdfLaTeX (dos pasadas).

El ZIP contiene todo el contenido del artículo y las nueve figuras, sin rutas
absolutas ni dependencia del repositorio WingCAD. Importa el ZIP conservando
la estructura de carpetas y selecciona `main.tex` como archivo principal.

- `main.tex`: título, autores, afiliaciones y resumen.
- `sections.tex`: texto, tablas y llamadas a las figuras.
- `references.tex`: siete referencias citadas mediante `\\cite`.
- `wingcad-aiaa.sty`: formato local basado en la plantilla PDF proporcionada;
  no es la clase oficial distribuida por AIAA.
- `figures/`: nueve imágenes originales del PDF WingCAD.
- `WingCAD_AIAA_reference.pdf`: referencia visual exportada desde Word;
  la paginación de LaTeX puede diferir.

Compilación local:
```
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Se verificaron archivos, citas y estructura del paquete. La compilación LaTeX
no se ejecutó en el equipo de preparación, que no tiene instalado ese compilador.
''',encoding='utf-8')
shutil.copy2(SOURCE/'WingCAD_AIAA.pdf',OUT/'WingCAD_AIAA_reference.pdf')
# Structural checks; do not claim a LaTeX compilation.
assert figcount==9 and tabcount==3 and len(refs)==7
alltex='\n'.join(p.read_text(encoding='utf-8') for p in OUT.glob('*.tex'))
cites=set(re.findall(r'\\cite\{([^}]+)\}',alltex))
keys=set(re.findall(r'\\bibitem\{([^}]+)\}',alltex))
assert all(key in keys for group in cites for key in group.split(','))
assert not re.search(r'[A-Z]:[\\/]',alltex)
for p in OUT.glob('*.tex'):
    s=p.read_text(encoding='utf-8');s=re.sub(r'\\[{}]','',s)
    depth=0
    for c in s:
        if c=='{':depth+=1
        elif c=='}':depth-=1
        assert depth>=0,p
    assert depth==0,p
archive=ROOT/'reports/WingCAD_Prism.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.rglob('*')):
        if p.is_file():z.write(p,p.relative_to(OUT))
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
print(archive)
print('Verified: 9 figures, 3 tables, 7 references; self-contained LaTeX package.')
