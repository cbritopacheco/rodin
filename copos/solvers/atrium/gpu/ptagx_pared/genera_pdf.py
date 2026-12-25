# -*- coding: utf-8 -*-
"""Genera ptagx_pared/modelo_final.pdf: version final del cierre de pared PTAGX-c v2.4."""
from pathlib import Path
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle,
                                KeepTogether)
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

F = "/usr/share/fonts/truetype/dejavu/"
pdfmetrics.registerFont(TTFont("DejaVu", F + "DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("DejaVu-Bold", F + "DejaVuSans-Bold.ttf"))
pdfmetrics.registerFont(TTFont("DejaVuMono", F + "DejaVuSansMono.ttf"))
pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu-Bold",
                              italic="DejaVu", boldItalic="DejaVu-Bold")

GRIS = colors.HexColor("#444444")
AZUL = colors.HexColor("#1a3b5d")
st = dict(
    t=ParagraphStyle("t", fontName="DejaVu-Bold", fontSize=16, leading=20, textColor=AZUL,
                     spaceAfter=2 * mm),
    sub=ParagraphStyle("sub", fontName="DejaVu", fontSize=9.5, leading=13, textColor=GRIS,
                       spaceAfter=5 * mm),
    h1=ParagraphStyle("h1", fontName="DejaVu-Bold", fontSize=12, leading=15, textColor=AZUL,
                      spaceBefore=5 * mm, spaceAfter=2 * mm),
    h2=ParagraphStyle("h2", fontName="DejaVu-Bold", fontSize=10, leading=13,
                      spaceBefore=3 * mm, spaceAfter=1.5 * mm),
    p=ParagraphStyle("p", fontName="DejaVu", fontSize=9.5, leading=13.5, spaceAfter=2 * mm),
    eq=ParagraphStyle("eq", fontName="DejaVu", fontSize=9.5, leading=14, leftIndent=8 * mm,
                      spaceAfter=2 * mm),
    small=ParagraphStyle("small", fontName="DejaVu", fontSize=8, leading=11, textColor=GRIS,
                         spaceAfter=2 * mm),
)


def tabla(datos, anchos=None, align="CENTER"):
    cab = [Paragraph(f"<b>{c}</b>", ParagraphStyle("c", fontName="DejaVu-Bold", fontSize=8.5,
                     leading=10.5, alignment=1)) for c in datos[0]]
    cuerpo = [[Paragraph(str(c), ParagraphStyle("b", fontName="DejaVu", fontSize=8.5,
               leading=10.5, alignment=0 if j == 0 else 1)) for j, c in enumerate(f)]
              for f in datos[1:]]
    t = Table([cab] + cuerpo, colWidths=anchos, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8eef4")),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#b0b8c0")),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f5f7f9")]),
    ]))
    return t


doc = SimpleDocTemplate(str(Path(__file__).with_name("modelo_final.pdf")), pagesize=A4,
                        leftMargin=20 * mm, rightMargin=20 * mm,
                        topMargin=18 * mm, bottomMargin=18 * mm,
                        title="PTAGX-c v2.4: modelo final del cierre de pared",
                        author="Banco ptagx_pared")
S = []
A = S.append

A(Paragraph("PTAGX-c v2.4 · Modelo final del cierre de pared (capa límite)", st["t"]))
A(Paragraph("Película móvil con nodos de Gauss–Legendre y banda exterior con corte fijo. "
            "Síntesis de INFORME.md (§1 y §9–§12) del banco <font face='DejaVuMono'>ptagx_pared/</font>. "
            "Química: <font face='DejaVuMono'>chemistry.inc</font> literal, sha256 711b9c9c…7696. "
            "Diciembre de 2026. Etiquetas: [R] reproducido contra cifras externas, [M] medición de este banco, [E] estimación.", st["sub"]))

A(Paragraph("1. El modelo, por punto de pared a (de la pared hacia la sangre)", st["h1"]))
A(Paragraph("<b>1.1 Película móvil en [0, δ] con r nodos de Gauss–Legendre.</b> Con (q<sub>i</sub>, w<sub>i</sub>) "
            "la regla de Gauss–Legendre en [0, 1]:", st["p"]))
A(Paragraph("posiciones y<sub>i</sub> = q<sub>i</sub> δ · n̂ &nbsp;&nbsp;·&nbsp;&nbsp; masas m<sub>i</sub> = w<sub>i</sub> δ "
            "&nbsp;&nbsp;·&nbsp;&nbsp; conductancias g<sub>i</sub> = D/(y<sub>i+1</sub> − y<sub>i</sub>) "
            "&nbsp;&nbsp;·&nbsp;&nbsp; g<sub>e</sub> = D/(δ − y<sub>r</sub> + y<sub>b1</sub>)", st["eq"]))
A(Paragraph("<b>r = 6 (G6) por omisión</b> y siempre que importe el transitorio temprano (t ≤ 10 s); "
            "<b>r = 4 (G4)</b> como variante económica si los observables son a 40–600 s "
            "(máx 4,0 % frente a 3,0 % a 120 s; a 10 s, 9,7 % frente a 1,7 %). "
            "El estado extra por punto de pared es r × 7 escalares (G4: 28; G6: 42), el mismo que R4/R6 uniformes.", st["p"]))
A(Paragraph("<b>1.2 Espesor δ</b> de <font face='DejaVuMono'>Chemistry::filmThickness</font>, con γ la media del ciclo de |γ(t)| si el flujo es pulsátil:", st["p"]))
A(Paragraph("δ<super>−1</super> = (Γ(2/3)/9<super>1/3</super>) · (γ/(D<sub>X</sub> ξ))<super>1/3</super> + √(k<sub>dX</sub>/D<sub>X</sub>)", st["eq"]))
A(Paragraph("<b>1.3 Fuente y regulación.</b> J<sub>X</sub> = j<sub>X</sub>·E en la cara de pared (celda 1, durante la difusión). "
            "La regulación χ, φ (trombomodulina y proteína C) se aplica <b>solo</b> en [0, δ], con el mismo "
            "<font face='DejaVuMono'>react</font> local de la química. F y C quedan en coordenadas físicas fijas.", st["p"]))
A(Paragraph("<b>1.4 Difusión normal implícita con eliminación local</b> (Schur), idéntica a la de R<sub>r</sub>: "
            "B<super>−1</super> precomputada por punto de pared, v = B<super>−1</super>e<sub>r</sub>, "
            "η = Δt g<sub>e</sub>(1 − Δt g<sub>e</sub> v<sub>r</sub>) añadido a la diagonal del primer nodo de sangre; "
            "η &gt; 0 siempre, pues por Sherman–Morrison v<sub>r</sub> &lt; 1/(Δt g<sub>e</sub>) al ser M + ΔtK definida positiva, "
            "y con m<sub>i</sub> &gt; 0, g<sub>i</sub> &gt; 0 el operador implícito conserva la estructura de M-matriz. "
            "El sistema global sigue siendo solo de sangre. El método es un <b>cierre subresuelto con enriquecimiento normal "
            "y condensación local</b>: reduce la exigencia de resolución normal de la malla volumétrica, sin independencia absoluta de ella.", st["p"]))
A(Paragraph("<b>1.5 Transporte tangencial de la película.</b> Cada nodo se advecta con la velocidad de su nivel, "
            "u(y<sub>i</sub>) (en el banco, u = γ y<sub>i</sub>), con el mismo operador que la sangre. "
            "<b>La película fija es inaceptable con cizalla</b>: 31 % de error de perfil ya a γ = 1 s<super>−1</super> "
            "y más de 4000 % a γ = 100 (§3).", st["p"]))
A(Paragraph("<b>1.6 Primera banda exterior de sangre [δ, δ+b]</b>, cuando la malla de sangre es gruesa: "
            "con b ≈ 160 µm, <b>8 puntos en dos grupos de Gauss de 4 con corte fijo en 2δ</b> («doble_delta», máx 3,0 %); "
            "con 16 puntos (8+8), 1,0 %. Si b ≳ 300 µm, <b>graduación sinh de escala δ</b> («sinh_delta», la más robusta frente al aumento de b: 3,0 %). "
            "Son celdas de sangre normales (sin regulación), también advectadas con u(y<sub>i</sub>). "
            "Después, celdas geométricas (8 µm × 1,25) o la malla graduada del proyecto.", st["p"]))
A(Paragraph("<b>1.7 El nivel de Xa es solo un diagnóstico.</b> La función de nivel "
            "φ<sub>X</sub> = X − X<sub>b</sub> − (X<sub>w</sub> − X<sub>b</sub>)/e es barata y mide el alcance real del Xa "
            "(h<sub>X</sub> ≠ δ: a γ = 1, h<sub>X</sub> ∈ [18, 54] µm con δ = 39,4 µm), pero <b>no debe colocar la cuadratura</b> "
            "(14 % frente a 3 % del corte fijo a cizalla alta) <b>ni sustituir a δ en la regulación</b> "
            "(cambiaría el volumen regulado y reabriría la validación).", st["p"]))

A(Paragraph("2. Precisión en lámina cerrada 1D (sin cizalla) [M]", st["h1"]))
A(Paragraph("240 escenarios (δ ∈ {10; 26,6; 40; 65} µm, 5 flujos, 4 tratamientos, 3 activaciones), N = 48, Δt = 0,1 s, "
            "frente a referencia R64/N192/Δt 0,025. Error máximo en %:", st["p"]))
A(tabla([["Película", "F 120 s", "F 600 s", "F banda 40 s", "F banda 120 s", "t gel", "t act"],
         ["R4 uniforme", "0,67", "0,34", "3,76", "1,90", "2,26", "1,54"],
         ["G4 Gauss", "0,55", "0,32", "1,59", "0,94", "1,30", "0,90"],
         ["R6 uniforme", "0,38", "0,31", "1,76", "0,97", "1,19", "0,77"],
         ["G6 Gauss", "0,37", "0,31", "1,11", "0,49", "0,85", "0,53"]]))
A(Spacer(1, 2 * mm))
A(Paragraph("G4 iguala a R6 con 4 nodos; Gauss supera a uniforme también sin flujo, a igual estado y coste.", st["p"]))

A(Paragraph("3. Precisión en ducto 2D con cizalla [M]", st["h1"]))
A(Paragraph("Canal 10 × 1 mm, u = γy, parche activo [2,5; 7,5] mm (E = 0,8), ξ = 5 mm, anti-IIa 0–68 nM, flujo ×1–×30. "
            "Máxima discrepancia del perfil de F de banda a 120 s frente a la referencia P1 resuelta, por cizalla (s<super>−1</super>):", st["p"]))
A(tabla([["Película", "γ = 0", "γ = 0,1", "γ = 1", "γ = 10", "γ = 100"],
         ["R4 fija", "1,1", "5,3", "31,2", "329,6", "4453,9"],
         ["R4 móvil", "1,1", "0,8", "0,8", "2,1", "9,5"],
         ["G4 móvil", "1,0", "0,6", "0,5", "1,0", "5,2"],
         ["G6 móvil", "0,5", "0,3", "0,3", "0,8", "4,7"],
         ["R64 móvil (ref. alternativa)", "0,1", "0,1", "0,2", "0,6", "4,3"]]))
A(Spacer(1, 2 * mm))
A(Paragraph("R4 móvil no converge al refinar la malla (meseta de 1–6 %); G4 y G6 sí siguen a la referencia. "
            "A γ ≳ 30 el error dominante pasa a ser la malla de sangre: ningún cierre de pared lo corrige. "
            "Con flujo pulsátil e inversión (γ(t) = media + amp·cos 2πt/T), la película móvil mantiene 0,5–9,6 % "
            "donde la fija da 8–345 %. La sensibilidad de F a δ (+45 %/−30 % en ±δ/2) es toda regulación: "
            "sin χ, φ el depósito no depende de δ.", st["p"]))

A(Paragraph("4. Banda exterior: reglas probadas en 40 escenarios [R/M]", st["h1"]))
A(Paragraph("Banco del documento «PTAGX_nivel.md» reproducido con este ducto (sus programas no se ejecutaron): "
            "película G6 móvil + 8 puntos exteriores en [δ, δ+160 µm]; referencia R64 + 48 celdas graduadas. "
            "Mapa de F de banda a 120 s en % (mediana y máximo; entre paréntesis, las cifras del documento):", st["p"]))
A(tabla([["Regla exterior", "Mediana", "Máximo"],
         ["G8: 8 puntos de Gauss en toda la banda", "0,88 (0,89)", "7,4 (7,5)"],
         ["doble_delta: 4+4, corte fijo en 2δ — elegida", "0,43 (0,44)", "3,0 (2,9)"],
         ["doble_nivel: corte en δ+ℓX (nivel de Xa)", "0,44 (0,45)", "14,0 (14,6)"],
         ["doble_pared: corte en δ+hX", "0,50 (0,51)", "5,5 (4,9)"],
         ["doble_XM: corte según máx(ℓX, ℓM)", "0,70 (0,69)", "13,8 (14,6)"],
         ["sinh_delta: graduación suave de escala δ", "0,50 (0,50)", "3,5 (3,6)"],
         ["sinh_nivel: graduación de escala ℓX", "0,48 (0,48)", "3,1 (3,0)"]],
        anchos=[95 * mm, 32 * mm, 32 * mm]))
A(Spacer(1, 2 * mm))
A(Paragraph("Coinciden además con el documento: el corte fijo mejora a G8 en 38/40 casos; ℓ<sub>M</sub> ≥ 160 µm en 15/40; "
            "y el mecanismo del peor caso informado por nivel (a γ = 100, ×30, ℓ<sub>X</sub> ≈ 8 µm concentra 4 de 8 puntos "
            "en 8 µm y desarma el resto de la banda). <b>Conclusión: la cuadratura se coloca con geometría (δ), no con el estado.</b>", st["p"]))

A(Paragraph("5. Pruebas de cierre [M]", st["h1"]))
A(tabla([["Prueba", "Resultado"],
         ["Variantes de la regla (corte 3δ; repartos 5+3 y 3+5)", "Todas peores que 4+4 con corte en 2δ"],
         ["Flujo pulsátil e inversión (4 pulsos, ×1 y ×30)", "doble_delta máx 2,4 %; sinh_delta 1,7 %; sin fallos nuevos"],
         ["Espesor de banda b = 80 / 160 / 320 µm", "A 320 µm: G8 22,7 %, doble 5,1 %, sinh_delta 3,0 % (la más robusta; es error de discretización, no inestabilidad)"],
         ["Refinado separado (γ=100, ×30): Δt 0,1→0,025; nx 80→320", "El error no se mueve (≈3 %): es resolución de banda; 16 puntos → 0,96 %"],
         ["Contraste con familia P1 independiente (γ ≤ 10)", "0,24–1,93 %"],
         ["Mapas de tiempo de activación frente a la referencia", "Mediana 0,07–0,08 %, máx 1,0 %, 0 desajustes de umbral en 480 columnas"],
         ["Invariantes locales de reacción (G+M+F; M+F−C; P+T ≤ P0) y positividad", "≤ 6·10⁻¹⁴ relativo; sin negativos"],
         ["Balance integral de transporte (G+M+F con entrada y salida; F inmóvil)", "defecto ≤ 1,5·10⁻¹³"],
         ["Regresión de la tabla 5.3 del procedimiento (30 cifras)", "0,0007 % máximo"],
         ["h_X a γ=1 (mín/med/máx µm) frente al documento", "18,08/47,07/54,21 frente a 17,99/47,06/54,23"]],
        anchos=[95 * mm, 75 * mm]))

A(Paragraph("6. Fundamento bioquímico de la regulación: la iteración siguiente [M]", st["h1"]))
A(Paragraph("δ hace hoy doble trabajo: alcance del transporte de Xa y extensión de la regulación por trombomodulina (TM) "
            "y proteína C. χ = b·K<sub>TM</sub>/(K<sub>TM</sub>+T) con b = 1 − 0,7E es una <i>partición de equilibrio</i> aplicada "
            "por volumen en [0, δ]: la capacidad total de TM por área resulta Σ<sub>TM</sub> ∝ χ·δ(γ), decreciente con la cizalla. "
            "Fisiológicamente la TM es de membrana: σ<sub>TM</sub> la fija el endotelio, no el flujo. Mediciones "
            "(<font face='DejaVuMono'>regulacion_fundamento.py</font>, sin tocar la química):", st["p"]))
A(tabla([["Prueba", "Resultado"],
         ["Espesor regulado 0,9δ / 1,1δ, cierre actual (γ=10, ×1) [R]", "+7,7 / −6,4 % en F (revisor: +7,8/−6,5); a ×30, ±0,4 %"],
         ["Ídem conservando Σ_TM = χ·δ", "No colapsa a ×1 (−5,3/+5,6 %, cambia de signo); a ×30 sí (±0,13 %)"],
         ["Ancla de Σ_TM: ∝ δ(γ) frente a fija en estasis (χ·ℓ_X)", "F cambia −12 % (γ=1), −80 % (γ=10), −93 % (γ=100)"],
         ["Alcance del freno φ hasta 2δ y 4δ (χ fijo en δ)", "−0,3 %: irrelevante"],
         ["Capacidad finita Γ₀ (fórmula del colaborador), γ≤10 [R]", "Insensibiliza a δ_reg (±0,3 % frente a ±7 %); viene de la partición χ, no de la señal integral de PC"],
         ["Ídem a γ=100, ×30 (alerta reproducida)", "−12/+15 %: S = Γ₀b/H ≈ K_TM; F varía ×12 con Γ₀ ∈ [10,70] fmol/cm²"],
         ["Rama volumétrica de la aplicación (AtriumThrombosis.cpp:759)", "react con χ=0, φ=1 donde la malla resuelve δ: la regulación desaparece (hasta ×6,6 en F según sus datos); corregir"]],
        anchos=[88 * mm, 82 * mm]))
A(Spacer(1, 2 * mm))
A(Paragraph("Lectura: en el régimen marginal (×1) la incertidumbre del cierre bioquímico (±6–8 %) supera el error numérico (&lt;1 %); "
            "en el saturado (×30) es ≤0,4 %. La respuesta de F a la cizalla es en parte una hipótesis sobre la TM "
            "(factores 5–14 entre anclas), no un resultado calculado. <b>Propuesta</b>: reinterpretar la TM como ligadura "
            "superficial de Langmuir — las mismas funciones, aplicadas como condición de contorno en el primer nodo, "
            "con σ<sub>TM</sub> = χ·δ<sub>cal</sub> anclada a la calibración original — sin especies ni constantes nuevas. "
            "Con ello δ deja de arrastrar la bioquímica y queda como longitud de transporte, lo que simplifica además "
            "la pared curva con δ variable. Discriminador experimental: F(γ) en microfluídica con superficie "
            "funcionalizada con TM; identificar Γ₀ sin ajustar a la fibrina del propio modelo. El alcance de φ no es el "
            "problema (≤0,3 %). Decisión propuesta (INFORME §12.5): adoptar la dirección de capacidad finita, aplazar la señal "
            "integral de PC, y corregir primero la rama volumétrica de la aplicación.", st["p"]))

A(Paragraph("7. Límites y no probado", st["h1"]))
A(Paragraph("Todo es contraste entre discretizaciones de la misma hipótesis de modelo, en lámina 1D y ducto 2D idealizados: "
            "<b>sin</b> geometría 3D ni pared curva, <b>sin</b> aurícula, <b>sin</b> datos fisiológicos y <b>sin</b> medición en GPU "
            "(el transporte tangencial de la película exige conectividad de pared en 3D; no se afirma ventaja de coste). "
            "Quedan abiertos: el remapeo conservativo Q<sub>ij</sub> para puntos móviles durante la simulación (aplazado, "
            "como decide el propio documento), el flujo normal en el techo con δ variable, la capacidad dependiente del tiempo, "
            "la sensibilidad de la convención 1/e, la validación del ancla de σ<sub>TM</sub> con datos (§6), y la incertidumbre de forma de la fuente de Xa "
            "(pared frente a repartida: hasta 9,9 % en F global a δ = 65 µm, mayor que el error de cualquier cierre razonable). "
            "La equivalencia con las cifras externas es al operador de advección propio (0,1–0,6 puntos en los máximos).", st["p"]))

A(Paragraph("8. Reproducción", st["h1"]))
A(Paragraph("Carpeta <font face='DejaVuMono'>ptagx_pared/</font> (rama <font face='DejaVuMono'>claude/inspiring-heisenberg-w5xr7x</font>, "
            "commit dc37bb5). Python 3.12 + NumPy/SciPy/pandas, g++ C++17. Detalle completo y orden de ejecución en "
            "<font face='DejaVuMono'>README.md</font>; informe completo con §§1–10 en <font face='DejaVuMono'>INFORME.md</font>. "
            "Banco: <font face='DejaVuMono'>bench1d.py</font> (lámina, película Gauss, bmesh), "
            "<font face='DejaVuMono'>duct2d.py</font> (ducto, advección, pulso), "
            "<font face='DejaVuMono'>nivel_malla.py / nivel_repro.py / nivel_final.py</font> (banda exterior y nivel de Xa), <font face='DejaVuMono'>regulacion_fundamento.py</font> (fundamento bioquímico); "
            "resultados en los CSV incluidos.", st["p"]))
doc.build(S)
print("ok")
