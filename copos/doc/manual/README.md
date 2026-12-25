# Manual de COPOS

[manual.pdf](manual.pdf) explica qué hace cada programa, cómo se usa, qué se espera de él y qué se puede mejorar.

Para cambiarlo, se edita la fuente y se escribe otra vez el PDF. Hacen falta Python y LaTeX con `latexmk`:

```sh
cd copos/doc/manual
python3 generar.py && latexmk -pdf manual.tex
```

- `fichas/`: una ficha por programa, prueba, cabecera y script. Es lo que se cambia cuando cambia un programa.
- `capitulos/`: los capítulos escritos a mano.
- `generar.py`: escribe en `generado/` los capítulos que salen de las fichas. La tabla de pruebas sin ficha la toma de
  [benchmarks/README.md](../../benchmarks/README.md).
