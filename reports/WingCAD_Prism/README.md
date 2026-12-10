# WingCAD — proyecto LaTeX

Archivo principal: `main.tex`. Compilador: pdfLaTeX (dos pasadas).

El ZIP contiene todo el contenido del artículo y las nueve figuras, sin rutas
absolutas ni dependencia del repositorio WingCAD. Importa el ZIP conservando
la estructura de carpetas y selecciona `main.tex` como archivo principal.

- `main.tex`: título, autores, afiliaciones y resumen.
- `sections.tex`: texto, tablas y llamadas a las figuras.
- `references.tex`: siete referencias citadas mediante `\cite`.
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
