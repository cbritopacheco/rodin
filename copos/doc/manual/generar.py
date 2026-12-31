"""Escribe los capítulos del manual que salen de las fichas.

Cada archivo de fichas/ describe una familia: sus programas y pruebas (`programs`)
y sus archivos de apoyo (`support`). fichas/scripts.json describe los scripts. La
tabla de las pruebas sin ficha se toma de copos/benchmarks/README.md. Los capítulos
quedan en generado/ y manual.tex los incluye.

    python3 generar.py && latexmk -pdf manual.tex

Termina con error si una ficha no aparece en ningún capítulo.
"""

import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
FAMILIES = ("cabeceras", "plana", "lesion3d", "poroelasticas", "auricula3d",
            "coronarias", "fsi", "aneurisma")

# ---- Text to LaTeX ----------------------------------------------------------

SPECIAL = {
    "\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "_": r"\_", "%": r"\%",
    "&": r"\&", "#": r"\#", "$": r"\$", "^": r"\textasciicircum{}",
    "~": r"\textasciitilde{}",
}
MATH = {
    "≤": r"\le", "≥": r"\ge", "≠": r"\ne", "≈": r"\approx", "×": r"\times",
    "→": r"\to", "±": r"\pm", "·": r"\cdot", "−": "-", "∞": r"\infty",
    "∇": r"\nabla", "∂": r"\partial", "∫": r"\int", "√": r"\surd", "½": r"\tfrac12",
    "∝": r"\propto", "∈": r"\in", "∘": r"\circ", "⇒": r"\Rightarrow",
    "⊥": r"\perp", "⟂": r"\perp", "‖": r"\|", "✓": r"\checkmark",
    "α": r"\alpha", "β": r"\beta", "γ": r"\gamma", "ε": r"\varepsilon",
    "η": r"\eta", "θ": r"\theta", "κ": r"\kappa", "λ": r"\lambda", "μ": r"\mu",
    "ν": r"\nu", "ξ": r"\xi", "π": r"\pi", "ρ": r"\rho", "σ": r"\sigma",
    "τ": r"\tau", "φ": r"\varphi", "ψ": r"\psi", "ω": r"\omega",
    "Γ": r"\Gamma", "Δ": r"\Delta", "Ω": r"\Omega",
    "₀": "_0", "₁": "_1", "₂": "_2", "ⁿ": "^n", "⁺": "^+", "⁻": "^{-}",
    **{c: f"^{i}" for i, c in enumerate("⁰¹²³⁴⁵⁶⁷⁸⁹")},
}
SYMBOLS = {
    **{c: f"${m}$" for c, m in MATH.items()},
    "…": r"\dots{}", "°": r"\textdegree{}", "—": "---", "–": "--",
    "\u202f": r"\,", "\u00a0": "~",
}


def escape(text):
    """Escapes the plain text."""
    return "".join(SPECIAL.get(c, SYMBOLS.get(c, c)) for c in text)


def code(text):
    """Typesets a name. A long one may break before a capital letter or after a hyphen."""
    text = "".join(SPECIAL.get(c, r"\dots{}" if c == "…" else c) for c in text)
    text = text.replace("--", "-{}-").replace("'", r"\textquotesingle{}")
    text = re.sub(
        r"[A-Za-z0-9.-]{19,}",
        lambda m: re.sub(r"(?<=[a-z0-9])(?=[A-Z])|(?<=[a-z]-)(?=[a-z])", r"\\allowbreak{}",
                         m.group()), text)
    text = "".join(SYMBOLS.get(c, c) if ord(c) > 255 else c for c in text)
    return f"\\code{{{text}}}"


def tex(text):
    """Translates `code`, $formulas$, **bold** and "quotes" inside a text."""
    out = []
    for part in re.split(r"(`[^`]*`|\$\$[^$]*\$\$|\$[^$]*\$)", text.strip()):
        if part.startswith("`"):
            out.append(code(part[1:-1]))
        elif part.startswith("$") and len(part) > 2:
            out.append("$" + part.strip("$") + "$")
        else:
            part = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", escape(part))
            out.append(re.sub(r'"([^"]*)"', r"«\1»", part))
    return "".join(out)


def paragraphs(text):
    """Translates a text of several paragraphs."""
    return "\n\n".join(tex(p) for p in re.split(r"\n\s*\n", text.strip()))


def name(text):
    """Typesets an option or a file, given with or without its own quotes."""
    return code(text.strip("`")) if "`" not in text.strip("`") else tex(text)


def value(text):
    """Typesets a default value. A long word without spaces may break as code does."""
    text = text.strip()
    if "`" in text or "$" in text:
        return tex(text)
    words = [
        code(w) if "/" in w or (len(w) > 11 and re.search(r"[_.0-9]|[a-z][A-Z]", w))
        else escape(w) for w in text.split()]
    return " ".join(words) or "---"


# ---- Pieces of a chapter ----------------------------------------------------

def table(widths, heads, rows):
    """Table that may continue on the next page."""
    columns = "".join(f"L{{{w}mm}}" for w in widths)
    head = " & ".join(rf"\cabecera{{{h}}}" for h in heads)
    # The last row has no line break, or it could leave an empty table on a new page.
    body = " \\\\\n".join(" & ".join(row) for row in rows)
    return (
        f"{{\\footnotesize\\begin{{longtable}}{{@{{}}{columns}@{{}}}}\n\\toprule\n{head} \\\\\n"
        f"\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n{body}\n\\end{{longtable}}}}\n")


def split_formula(formula):
    """Splits a long line of formulas at the \\qquad outside braces and environments."""
    if len(formula) < 105:
        return [formula]
    pieces, depth, start = [], 0, 0
    for match in re.finditer(r"\\qquad|\\begin\{|[{}]|\\end\{", formula):
        token = match.group()
        if token == "\\qquad" and depth == 0:
            pieces.append(formula[start:match.start()].strip().rstrip(",").strip())
            start = match.end()
        elif token == "\\begin{":
            depth += 2  # its own brace and the environment
        elif token == "{":
            depth += 1
        elif token == "}":
            depth -= 1
    return [p for p in [*pieces, formula[start:].strip()] if p]


def formulas(lines):
    """One displayed formula per line."""
    out = []
    for line in lines:
        line = line.strip().strip("$").strip()
        for piece in [line] if "begin{" in line else split_formula(line):
            out.append(f"\\ecuacion{{{piece}}}\n")
    return "".join(out)


def anchor(program):
    """Label of the card of a program."""
    return "pr:" + re.sub(r"[^A-Za-z0-9]", "", program)


def improvements_list(program):
    """List of what can be improved in a program."""
    items = "".join(
        f"\\item \\prioridad{{{i['priority']}}} {tex(i['what'])} "
        f"\\emph{{Por qué:}} {tex(i['why'])}\n" for i in program["improvements"])
    return f"\\begin{{itemize}}\n{items}\\end{{itemize}}\n"


def card(program, test):
    """Card of a program or of a test. A field without content is left out."""
    options = [[name(o["option"]), value(o["default_value"]), tex(o["meaning"])]
               for o in program["options"][:10 if test else None]]
    outputs = [[name(o["file"]), tex(o["content"])] for o in program["outputs"]]
    problems = [[tex(p[k]) for k in ("symptom", "cause", "remedy")]
                for p in program["problems"]]
    structure = [[tex(p["part"]) if " " in p["part"].strip() else name(p["part"]),
                  tex(p["role"])] for p in program["structure"]]
    option_table = options and table((52, 26, 72), ("Opción", "De fábrica", "Qué cambia"),
                                     options)
    improvements = program["improvements"] and improvements_list(program)
    if test:
        fields = [
            ("Cuándo correrla", paragraphs(program["when_to_use"])),
            ("Qué identidad o solución usa", formulas(program["equations"])),
            ("Cómo lo comprueba", paragraphs(program["method"])),
            ("Qué se espera", paragraphs(program["expected"])),
            ("Qué no cubre", paragraphs(program["limits"])),
            ("Opciones principales", option_table),
            ("Qué se puede mejorar", improvements)]
    else:
        example = program["example"].strip().strip("`")
        fields = [
            ("Cuándo usarlo", paragraphs(program["when_to_use"])),
            ("Qué resuelve", formulas(program["equations"])),
            ("Cómo lo resuelve", paragraphs(program["method"])),
            ("Entradas", paragraphs(program["inputs"])),
            ("Opciones principales", option_table),
            ("Ejemplo", example and f"\\begin{{orden}}\n{example}\n\\end{{orden}}"),
            ("Salidas", outputs and table((50, 103), ("Archivo", "Contenido"), outputs)),
            ("Qué se espera", paragraphs(program["expected"])),
            ("Límites", paragraphs(program["limits"])),
            ("Si algo falla", problems and table(
                (46, 50, 54), ("Qué ves", "Por qué", "Qué hacer"), problems)),
            ("Cómo leer el código", structure and table(
                (56, 97), ("Parte", "Papel"), structure)),
            ("Qué se puede mejorar", improvements)]
    out = [f"\\programa{{{escape(program['name'])}}}{{{tex(program['one_line'])}}}\n"
           f"\\label{{{anchor(program['name'])}}}\n{{\\small\\raggedright "
           + ", ".join(code(f) for f in program["files"]) + "\\par}\n"]
    for title, content in fields:
        if content:
            command = "campotabla" if "longtable" in content else "campo"
            out.append(f"\\{command}{{{title}}}\n{content}\n")
    return "".join(out)


def files(title, label, cards):
    """Section with a table of files: what each one holds and what to know."""
    rows = [[code(c["file"] if "," in c["file"] else c["file"].split("/")[-1]),
             tex(c["role"]) + " " + tex(c["notes"])] for c in cards]
    return (f"\\section{{{title}}}\\label{{sec:{label}}}\n"
            + table((46, 107), ("Archivo", "Qué contiene y qué hay que saber"), rows))


# ---- Chapters ---------------------------------------------------------------

class Manual:
    """The cards, and the chapters written from them."""

    def __init__(self):
        self.families = {
            f: json.loads((HERE / "fichas" / f"{f}.json").read_text()) for f in FAMILIES}
        self.programs = {
            p["name"]: p for f in self.families.values() for p in f["programs"]}
        self.scripts = json.loads((HERE / "fichas" / "scripts.json").read_text())
        self.chapters = {}  # title: names of its programs
        (HERE / "generado").mkdir(exist_ok=True)

    def write(self, file, title, label, intro, *sections):
        """Writes a chapter."""
        text = "\n\n".join([f"\\chapter{{{title}}}\\label{{ch:{label}}}\n{intro}", *sections])
        (HERE / "generado" / f"{file}.tex").write_text(text + "\n")

    def cards(self, chapter, names, test=False):
        """Cards of some programs."""
        self.chapters[chapter] = names
        return "\n\n".join(card(self.programs[n], test) for n in names)

    def support(self, family, *folders):
        """Cards of the supporting files whose path has one of the folders."""
        return [c for c in self.families[family]["support"]
                if any(f in c["file"] for f in folders)]

    def write_programs(self):
        """Chapters of the solvers."""
        self.write(
            "10-ventriculo", "Ventrículo sin geometría (0D)", "ventriculo",
            "Dos modelos de ventrículo como esfera de pared gruesa, unidos a una circulación con "
            "capacitores y resistencias. Corren un latido en menos de un segundo. Dan la presión y "
            "el movimiento que otros programas imponen al flujo.",
            self.cards("Ventrículo 0D", ["CCMLC2014_0D", "PoroelasticSphere_0D"]),
            files("Archivos del modelo", "ventriculo-archivos",
                  self.support("poroelasticas", "Heart/", "ventricle/")))
        self.write(
            "11-coronarias", "Coronarias: flujo y pared", "coronarias",
            "Aquí están el flujo con pared rígida y los dos programas que resuelven solo la pared.",
            self.cards("Coronarias: flujo y pared",
                       ["CoronaryArtery", "CoronarySolid", "CoronaryArterySolid_PETSc_MPI"]),
            files("Archivos de apoyo", "coronarias-archivos",
                  self.support("coronarias", "Coupled", "coronary_tube", "ALE")))
        self.write(
            "12-fsi", "Coronarias: sangre y pared juntas", "fsi",
            "La pared se mueve con la presión y cambia el dominio de la sangre. El acoplamiento "
            "explícito resuelve primero un lado y luego el otro, con una condición de Robin que "
            "mezcla velocidad y esfuerzo. El monolítico resuelve todo a la vez.",
            self.cards("Coronarias: sangre y pared",
                       ["CoronaryArtery_FSI_Theta_PETSc_Seq",
                        "CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq",
                        "CoronaryArtery_FSI_Explicit_PETSc_Seq",
                        "CoronaryArtery_FSI_Explicit_PETSc_MPI", "CoronaryArtery_FSI_PETSc_MPI"]))
        self.write(
            "13-poroelasticas", "Coronarias con pared porosa", "poro",
            "La pared contiene sangre que entra desde la arteria, se guarda en los poros y sale por "
            "las venas. Los tres programas grandes unen esa pared, el flujo coronario y el "
            "ventrículo. Los dos programas de pared son ensayos rápidos sin fluido 3D.",
            self.cards("Coronarias con pared porosa",
                       ["CoronaryArtery_Explicit_PoroElastic",
                        "CoronaryArtery_Explicit_PoroElastic_MPI",
                        "CoronaryArtery_Monolithic_PoroElastic_MPI",
                        "PoroelasticWall_Radial", "PoroelasticWall_Layers"]),
            files("Archivos de apoyo", "poro-archivos",
                  self.support("poroelasticas", "solvers/coronary")))
        self.write(
            "14-arterias", "Arterias con lesión", "arterias",
            "Sangre viscoelástica en un vaso con un estrechamiento o un aneurisma. La incógnita del "
            "esfuerzo es $\\psi=\\log c$, el logaritmo del tensor de conformación. Así $c=e^\\psi$ "
            "es siempre positivo.",
            self.cards("Arterias con lesión",
                       ["ArterialLesion2D_viscous_logarithmic_implicit",
                        "ArterialLesionAxi_viscous_logarithmic_implicit",
                        "ArterialLesion3D_viscous_logarithmic_implicit", "Pathlines3D"]),
            files("Mallas y notas", "arterias-archivos",
                  [c for c in self.support("plana", "arteries") if not c["file"].endswith(".sh")]))
        self.write(
            "14-aneurisma", "Arteria con aneurisma: sangre y pared juntas", "aneurisma",
            "La arteria y el saco se mueven con la sangre. La pared parte de un estado que equilibra "
            "la presión con que se observó su forma, uno por cada material del saco.",
            self.cards("Arteria con aneurisma", ["AneurysmFSI", "KokkosAneurysmFSI"]),
            files("Archivos de apoyo", "aneurisma-archivos",
                  self.support("aneurisma", "solvers/aneurysm")))
        self.write(
            "15-auricula-plana", "Aurícula en un corte plano", "auricula-plana",
            "Cuatro programas con la misma geometría, las mismas presiones y la misma salida. "
            "Cambia la ley de la sangre y la forma de resolver el esfuerzo. La sección "
            "\\ref{ch:elegir} compara sus límites.",
            self.cards("Aurícula plana",
                       ["LeftAtrium2D", "LeftAtrium2D_viscous", "LeftAtrium2D_viscous_logarithmic",
                        "LeftAtrium2D_viscous_logarithmic_implicit"]))
        self.write(
            "16-auricula-3d", "Aurícula en 3D, en CPU y en GPU", "auricula-3d",
            "\\code{Atrium} es el programa principal y tiene dos caminos, uno para CPU y otro para "
            "el dispositivo. Los programas \\code{Kokkos…} corren enteros en el dispositivo.",
            self.cards("Aurícula 3D",
                       ["Atrium", "AtriumFSI_Theta_PETSc_MPI", "KokkosAtriumFlow",
                        "KokkosAtriumFlowPETSc", "KokkosAtriumElectromechanics",
                        "KokkosAtriumRemesh",
                        "TestAtriumFSI_membrane", "TestAtriumFSI_wall", "TestAtriumFSI_ale",
                        "TestAtriumElectromechanics_wall"]),
            files("Archivos de apoyo", "auricula-archivos", self.support("auricula3d", "")))

    def write_headers(self):
        """Chapter of the shared headers."""
        folders = {
            "Aneurysm": "Aneurisma", "Coupling": "Acoplamiento", "Flow": "Flujo", "Coronary": "Coronarias", "Solid": "Paredes", "Transport": "Escalares",
            "Ventricle": "Ventrículo", "Run": "Programas"}
        self.write(
            "18-cabeceras", "Las cabeceras compartidas", "cabeceras",
            "Una fórmula que usan dos programas vive aquí, una sola vez. Antes de escribir una "
            "función nueva en un solver, búscala en esta lista.",
            *[files(f"{title}: \\code{{Copos/{folder}}}", f"cab-{folder}",
                    self.support("cabeceras", f"/Copos/{folder}/"))
              for folder, title in folders.items()])

    def write_tests(self):
        """Chapter of the tests: the ones with a card, and the table of the others."""
        names = [p["name"] for p in self.families["cabeceras"]["programs"]] + ["AtriumRunTest"]
        others, title = [], ""
        for line in (HERE.parents[1] / "benchmarks" / "README.md").read_text().splitlines():
            if line.startswith("## "):
                title = line[3:]
            cells = line.strip().strip("|").split(" | ") if line.startswith("| `") else []
            if len(cells) == 3 and "Energía" not in title and not any(
                    f"`{n}`" in cells[0] for n in names):
                # A list of names may break after each comma.
                cells[0] = re.sub(r"(?<=[\w{]),(?=\w)", ", ", cells[0])
                if not others or others[-1][0] != title:
                    others.append((title, []))
                others[-1][1].append([tex(c) for c in cells])
        heads = ("Prueba", "Qué demuestra", "Control que debe fallar")
        self.write(
            "70-pruebas", "Las pruebas", "pruebas", "\\input{capitulos/70-pruebas-intro}",
            self.cards("Pruebas", names, test=True),
            "\\section{Las demás pruebas}\\label{sec:pruebas-demas}\n" + "\n".join(
                f"\\campotabla{{{t}}}\n" + table((40, 66, 44), heads, r) for t, r in others),
            files("Archivos de apoyo de las pruebas", "pruebas-archivos",
                  self.support("cabeceras", "benchmarks")))

    def write_scripts(self):
        """Chapter of the scripts."""
        folders = {
            "benchmarks": "Pruebas", "coronary": "Coronarias", "ventricle": "Ventrículo",
            "arteries": "Arterias", "aneurysm": "Aneurisma",
            "atrium": "Aurícula", "": "Otros"}
        labels = {"command": "Orden", "needs": "Necesita", "writes": "Escribe", "notes": "Cuidado"}
        sections = {title: [] for title in folders.values()}
        for script in sorted(self.scripts, key=lambda s: s["file"]):
            path = pathlib.PurePosixPath(script["file"].removeprefix("copos/"))
            text = tex(script["role"])
            for key, label in labels.items():
                content = script[key].strip()
                if content not in ("", "---"):
                    plain = key == "command" and "`" not in content
                    text += f" \\dato{{{label}}} " + (code(content) if plain else tex(content))
            title = next(t for f, t in folders.items() if f in str(path))
            sections[title].append(
                f"\\guion{{{code(path.name)}}}{{{code(str(path.parent))}}}{{{text}}}\n")
        self.write(
            "85-scripts", "Scripts", "scripts", "\\input{capitulos/85-scripts-intro}",
            *[f"\\section{{{t}}}\n" + "".join(s) for t, s in sections.items() if s])

    def write_improvements(self):
        """Chapter of what can be improved, by family and by priority."""
        sections = []
        for title, names in self.chapters.items():
            rows = [[level, code(n), tex(i["what"])] for level in ("alta", "media")
                    for n in names for i in self.programs[n]["improvements"]
                    if i["priority"] == level]
            if rows:
                sections.append(f"\\section{{{title}}}\n" + table(
                    (13, 52, 86), ("Prioridad", "Programa", "Qué hacer"), rows))
        self.write("92-mejoras", "Qué se puede mejorar", "mejoras",
                   "\\input{capitulos/92-mejoras-intro}", *sections)


def main():
    manual = Manual()
    manual.write_programs()
    manual.write_headers()
    manual.write_tests()
    manual.write_scripts()
    manual.write_improvements()
    missing = set(manual.programs) - {n for names in manual.chapters.values() for n in names}
    if missing:
        sys.exit("fichas sin capítulo: " + ", ".join(sorted(missing)))


if __name__ == "__main__":
    main()
