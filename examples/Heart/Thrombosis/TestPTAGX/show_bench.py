#!/usr/bin/env python3
"""Informe HTML de la batería E1-E5 (lo llama bench_mac.sh).

  python3 show_bench.py --tag final                # report_final/index.html
  python3 show_bench.py --tag final --tests E1,E2

Lee <test>/results_<tag>/{verdict.md,summary.md,*.png} y, para comparar, el
veredicto versionado en <test>/results/verdict.md. También imprime en la
terminal una tabla con el veredicto de cada test.
"""
import argparse
import glob
import html
import os
import re
import shutil
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = {
    "E1": ("E1_CAT", "Trombograma CAT (0D)", "lag, pico y ETP a 5 pM de FT"),
    "E2": ("E2_Thrombodynamics", "Thrombodynamics", "onda de trombina desde una superficie con FT"),
    "E3": ("E3_DOAC", "DOAC (ADAGE)", "anti-Xa frente a anti-IIa, pico y valle"),
    "E4": ("E4_PatchThreshold", "Umbral de parche (Kastrup 2006)", "iniciación desde una lesión pequeña"),
    "E5": ("E5_ShearThreshold", "Umbral de cizalle (Shen 2008)", "iniciación contra el lavado"),
}

CSS = """
:root{--ink:#1d2433;--mut:#5b6476;--line:#e3e6ee;--bg:#f6f7fb;--ok:#1a7f4b;--okbg:#e3f4ea;
--bad:#b42318;--badbg:#fde8e6;--na:#8a8f9c}
*{box-sizing:border-box}body{margin:0;font:15px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",
Helvetica,Arial,sans-serif;color:var(--ink);background:var(--bg)}
header{padding:32px 48px 8px}h1{margin:0;font-size:28px}header p{margin:4px 0;color:var(--mut)}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:14px;padding:16px 48px}
.card{background:#fff;border:1px solid var(--line);border-radius:12px;padding:14px 16px;
text-decoration:none;color:inherit;border-top:5px solid var(--na)}
.card.ok{border-top-color:var(--ok)}.card.bad{border-top-color:var(--bad)}
.card b{font-size:18px}.card .sub{color:var(--mut);font-size:13px;min-height:38px}
.badge{display:inline-block;font-weight:700;font-size:12px;letter-spacing:.04em;padding:2px 9px;
border-radius:99px;background:#eceef3;color:var(--na)}
.badge.ok{background:var(--okbg);color:var(--ok)}.badge.bad{background:var(--badbg);color:var(--bad)}
section{background:#fff;border:1px solid var(--line);border-radius:14px;margin:18px 48px;padding:22px 28px}
section h2{margin:0 0 2px;font-size:22px}section .sub{color:var(--mut);margin-bottom:12px}
ul.crit{list-style:none;padding:0;margin:8px 0 14px}ul.crit li{padding:6px 0;border-bottom:1px solid var(--line)}
ul.crit li .badge{margin-right:8px;min-width:58px;text-align:center}
.det{color:var(--mut);font-size:13.5px}
.fig{text-align:center;margin:10px 0}.fig img{max-width:min(100%,1100px);border:1px solid var(--line);border-radius:8px}
table{border-collapse:collapse;margin:8px 0;font-size:13.5px;font-variant-numeric:tabular-nums}
th,td{border-bottom:1px solid var(--line);padding:4px 10px;text-align:right}
th{background:#f1f3f8;text-align:right}td:first-child,th:first-child{text-align:left}
td.si{color:var(--ok)}td.no{color:var(--bad);font-weight:600}
details{margin-top:10px}summary{cursor:pointer;color:var(--mut)}
pre{background:#0f1420;color:#d7dce8;padding:12px;border-radius:8px;overflow:auto;font-size:12px}
.prev{font-size:13px;color:var(--mut)}footer{padding:10px 48px 40px;color:var(--mut);font-size:13px}
"""


def read(path):
    try:
        with open(path, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return None


def verdict(text):
    """(PASA/FALLA/None, [(ok, criterio, detalle)], [notas])"""
    if not text:
        return None, [], []
    m = re.search(r"^#.*?:\s*(PASA|FALLA)", text, re.M)
    crit, notes, in_notes = [], [], False
    for line in text.splitlines():
        c = re.match(r"- \[(PASA|FALLA)\]\s*(.*?)(?:\s+--\s+(.*))?$", line)
        if c:
            crit.append((c.group(1) == "PASA", c.group(2), c.group(3) or ""))
        elif line.startswith("Sensibilidad"):
            in_notes = True
        elif in_notes and line.startswith("- "):
            notes.append(line[2:])
    return (m.group(1) if m else None), crit, notes


def inline(s):
    s = html.escape(s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    return re.sub(r"`(.+?)`", r"<code>\1</code>", s)


def cell(s):
    s = s.strip()
    parts = s.split("/")
    if parts and all(p in ("si", "NO") for p in parts):
        cls = "si" if "NO" not in parts else "no"
        return f'<td class="{cls}">{html.escape(s)}</td>'
    if s in ("si", "yes", "no", "NO"):
        return f'<td class="{"si" if s in ("si", "yes") else "no"}">{html.escape(s)}</td>'
    return f"<td>{inline(s)}</td>"


def markdown(text):
    """Lo justo de markdown para los summary.md: títulos, tablas, listas, párrafos."""
    out, rows, items = [], [], []

    def flush():
        if rows:
            head = "".join(f"<th>{inline(c.strip())}</th>" for c in rows[0])
            body = "".join("<tr>" + "".join(cell(c) for c in r) + "</tr>" for r in rows[1:])
            out.append(f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>")
            rows.clear()
        if items:
            out.append("<ul>" + "".join(f"<li>{inline(i)}</li>" for i in items) + "</ul>")
            items.clear()

    for line in text.splitlines():
        if line.startswith("|"):
            cells = line.strip().strip("|").split("|")
            if not all(re.fullmatch(r"\s*:?-+:?\s*", c) for c in cells):
                rows.append(cells)
            continue
        if line.startswith("- "):
            items.append(line[2:])
            continue
        flush()
        if line.startswith("#"):
            level = min(len(line) - len(line.lstrip("#")) + 2, 5)
            out.append(f"<h{level}>{inline(line.lstrip('#').strip())}</h{level}>")
        elif line.strip():
            out.append(f"<p>{inline(line)}</p>")
    flush()
    return "\n".join(out)


def badge(v):
    cls = {"PASA": "ok", "FALLA": "bad"}.get(v, "")
    return f'<span class="badge {cls}">{v or "SIN DATOS"}</span>'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tag", default="final")
    ap.add_argument("--tests", default="E1,E2,E3,E4,E5")
    ap.add_argument("--out", default=None, help="carpeta del informe (report_<tag>)")
    a = ap.parse_args()
    out = a.out or os.path.join(HERE, f"report_{a.tag}")
    os.makedirs(out, exist_ok=True)

    cards, sections, term = [], [], []
    for t in [s.strip() for s in a.tests.split(",") if s.strip() in TESTS]:
        d, title, what = TESTS[t]
        res = os.path.join(HERE, d, f"results_{a.tag}")
        v, crit, notes = verdict(read(os.path.join(res, "verdict.md")))
        pv, _, _ = verdict(read(os.path.join(HERE, d, "results", "verdict.md")))
        npass = sum(c[0] for c in crit)
        term.append((t, title, v, npass, len(crit), pv))
        cls = {"PASA": "ok", "FALLA": "bad"}.get(v, "")
        cards.append(f'<a class="card {cls}" href="#{t}"><b>{t}</b> {badge(v)}<div class="sub">{title}<br>'
                     f'{what}</div><div class="det">{npass}/{len(crit)} criterios</div></a>')

        body = [f'<section id="{t}"><h2>{t} · {title} {badge(v)}</h2><div class="sub">{what}</div>']
        if crit:
            body.append('<ul class="crit">' + "".join(
                f'<li>{badge("PASA" if ok else "FALLA")}{inline(c)}'
                + (f' <span class="det">· {inline(det)}</span>' if det else "") + "</li>"
                for ok, c, det in crit) + "</ul>")
        else:
            body.append(f'<p class="det">Sin veredicto en {html.escape(os.path.relpath(res, HERE))}: '
                        f'no se ha corrido o falló (ver {d}/run_{a.tag}.log).</p>')
        for png in sorted(glob.glob(os.path.join(res, "*.png"))):
            name = f"{t}_{os.path.basename(png)}"
            shutil.copy2(png, os.path.join(out, name))
            body.append(f'<div class="fig"><img src="{name}" alt="{t}"></div>')
        if notes:
            body.append("<details open><summary>Sensibilidad (no entra en el veredicto)</summary><ul>"
                        + "".join(f"<li>{inline(n)}</li>" for n in notes) + "</ul></details>")
        summ = read(os.path.join(res, "summary.md"))
        if summ:
            body.append(f"<details><summary>Tabla de casos y referencias</summary>{markdown(summ)}</details>")
        log = read(os.path.join(HERE, d, f"run_{a.tag}.log"))
        if log:
            tail = "\n".join(log.splitlines()[-40:])
            body.append(f"<details><summary>Final del log</summary><pre>{html.escape(tail)}</pre></details>")
        if pv:
            body.append(f'<p class="prev">Veredicto guardado en git ({d}/results): {pv}</p>')
        body.append("</section>")
        sections.append("\n".join(body))

    model = os.environ.get("PTAGX_MODEL", a.tag)
    stamp = time.strftime("%Y-%m-%d %H:%M")
    page = f"""<!DOCTYPE html><html lang="es"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PTAGX-c · batería E1–E5 ({html.escape(a.tag)})</title><style>{CSS}</style></head><body>
<header><h1>PTAGX-c · batería de validación E1–E5</h1>
<p>Juego de parámetros <b>{html.escape(model)}</b> · {stamp} · E6 no está implementado en este banco</p></header>
<div class="cards">{''.join(cards)}</div>
{''.join(sections)}
<footer>Generado por show_bench.py a partir de &lt;test&gt;/results_{html.escape(a.tag)}.</footer>
</body></html>"""
    with open(os.path.join(out, "index.html"), "w", encoding="utf-8") as f:
        f.write(page)

    print(f"\n===== Resumen ({a.tag}) =====")
    for t, title, v, n, m, pv in term:
        prev = f"   (en git: {pv})" if pv else ""
        print(f"  {t}  {v or 'SIN DATOS':9s} {n}/{m} criterios  {title}{prev}")
    print(f"Informe: {os.path.join(out, 'index.html')}")


if __name__ == "__main__":
    main()
