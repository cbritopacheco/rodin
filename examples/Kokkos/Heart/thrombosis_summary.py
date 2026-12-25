#!/usr/bin/env python3
"""Tabla comparada de las corridas de AtriumThrombosis.

Lee <dir>/ptagx_<ritmo>_d<dosis>_species.csv y el .log de cada corrida, y
responde las tres preguntas que el modelo sí puede contestar:

  1. ¿Enciende? Y si no, ¿se quedó corta la ventana? La columna que lo decide
     no es el tiempo sino dTdt: si la trombina máxima dejó de crecer y está
     por debajo de 100 nM, ninguna ventana la habría encendido.
  2. ¿Enciende antes la FA que el RS, a la misma dosis? Esa ventana de dosis
     es el punto de operación del modelo; los tiempos absolutos no lo son,
     porque j_X en la aurícula no está medido.
  3. ¿Se queda la fibrina en la orejuela? Fibrina fuera de ella con la pared
     sana es un falso positivo.
"""
import argparse
import csv
import glob
import os
import re
import sys

BURST = 1e-4  # 100 nM


def rows(path):
    with open(path) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def activation(log):
    """Media de E del total, de la región y del cuerpo, de la salida del solver."""
    try:
        text = open(log, encoding="utf8", errors="replace").read()
    except OSError:
        return None
    m = re.search(r"mean E: whole wall ([0-9.eE+-]+)(?:, region ([0-9.eE+-]+), "
                  r"body ([0-9.eE+-]+))?", text)
    tau = re.search(r"(?:mean|median) = ([0-9.eE+-]+) Pa -> tau_a = ([0-9.eE+-]+) Pa", text)
    if not m:
        return None
    return dict(wall=float(m.group(1)),
                region=float(m.group(2)) if m.group(2) else float("nan"),
                body=float(m.group(3)) if m.group(3) else float("nan"),
                tawss=float(tau.group(1)) if tau else float("nan"),
                tau=float(tau.group(2)) if tau else float("nan"))


def summarise(path):
    r = rows(path)
    if not r:
        return None
    end = r[-1]
    ignition = next((x["tBlood"] for x in r if x["maxThrombin"] >= BURST), None)
    # Las últimas filas dicen si todavía sube.
    tail = r[-min(5, len(r)):]
    drift = max(x["dTdt"] for x in tail)
    # Tiempo de duplicación de la trombina máxima al final: una forma robusta
    # de decir "sigue creciendo" sin depender de la escala.
    doubling = end["maxThrombin"] / drift if drift > 0 else float("inf")
    return dict(t=end["tBlood"], maxT=end["maxThrombin"], maxTregion=end["maxThrombinRegion"],
                ignition=ignition, drift=drift, doubling=doubling, fibrin=end["fibrin"],
                fraction=end["fibrinFraction"], hot=end["hotVolume"],
                seconds=end["seconds"],
                gf=end["intFibrinogen"], pt=end["intProthrombin"])


def fmt(x, f="{:.1f}", none="no"):
    if x is None:
        return none
    try:
        if x != x or x in (float("inf"), float("-inf")):
            return "-"
    except TypeError:
        return none
    return f.format(x)


def _reading():
    return ["", "## Cómo leerlo", "",
            "- `¿sigue subiendo?` compara la trombina máxima con lo que creció al final. "
            "Un `sí` con `enciende = no` quiere decir que la ventana se quedó corta, no "
            "que el caso no encienda: cerca de la dosis crítica el tiempo de encendido "
            "diverge (1.1x crítica tarda 1430 s, 10x tarda 180 s). Relanzar con "
            "`SPECIES=1200`.",
            "- `j_X` en la aurícula no está medido. Los tiempos absolutos no son "
            "predicciones; el contraste a dosis fija sí.",
            "- La pared lleva una película de espesor físico (ec. 19: Lévêque y alcance "
            "del Xa) que intercambia con la media de sus vecinos de fluido: su "
            "concentración no escala con la malla. `max T` y la fibrina incluyen la "
            "película; las columnas `*Film` del CSV la dan sola.",
            "- El dominio es fijo: ningún ritmo tiene onda A, y la FA es sólo menos carga "
            "venosa. El contraste es un piso del real."]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".")
    ap.add_argument("--doses", default="")
    ap.add_argument("--rhythms", default="SR FA")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.dir, "ptagx_*_species.csv")))
    if not files:
        sys.exit(f"no hay corridas de especies en {args.dir}")
    data, act = {}, {}
    for f in files:
        name = os.path.basename(f)[: -len("_species.csv")]
        m = re.match(r"ptagx_([A-Za-z]+)_d([0-9.]+)$", name)
        if not m:
            continue
        key = (m.group(1), float(m.group(2)))
        s = summarise(f)
        if s:
            data[key] = s
            act[key] = activation(os.path.join(args.dir, name + ".log"))

    rhythms = args.rhythms.split() or sorted({k[0] for k in data})
    doses = ([float(d) for d in args.doses.split()] if args.doses
             else sorted({k[1] for k in data}))

    L = ["# Coagulación en la aurícula: PTAGX-c sobre el flujo TVE", ""]
    a = next((v for v in act.values() if v), None)
    if a:
        L += [f"Activación del endocardio: TAWSS de referencia del cuerpo {a['tawss']:.4f} Pa, "
              f"umbral tau_a = {a['tau']:.4f} Pa. E media: pared {a['wall']:.2f}, "
              f"orejuela {a['region']:.2f}, cuerpo {a['body']:.2f}.", ""]
        if a["region"] == a["region"] and a["region"] <= a["body"]:
            L += ["**La orejuela no está más activada que el cuerpo.** Con el umbral "
                  "medido en el propio flujo eso quiere decir que su TAWSS no es más "
                  "baja: o la malla no resuelve la orejuela, o el contraste entre "
                  "ritmos tiene que venir del transporte y no de la pared.", ""]
    L += ["| ritmo | j_X/Kastrup | enciende (s) | max T final (nM) | en la orejuela (nM) | "
          "¿sigue subiendo? | fibrina (mol) | en la orejuela | GPU (s) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for rh in rhythms:
        for d in doses:
            s = data.get((rh, d))
            if not s:
                continue
            rising = "sí" if s["doubling"] < 10 * s["t"] else "no"
            L.append(f"| {rh} | {d:g} | {fmt(s['ignition'])} | {1e6 * s['maxT']:.3g} | "
                     f"{1e6 * s['maxTregion']:.3g} | {rising} | {s['fibrin']:.3g} | "
                     f"{100 * s['fraction']:.0f} % | {s['seconds']:.0f} |")

    if not all(any(k[0] == r for k in data) for r in ("SR", "FA")):
        L += _reading()
        print("\n".join(L))
        return
    # La ventana: dosis a la que la FA enciende y el RS no.
    L += [""]
    window = [d for d in doses
              if data.get(("FA", d)) and data.get(("SR", d))
              and data[("FA", d)]["ignition"] is not None
              and data[("SR", d)]["ignition"] is None]
    if window:
        L += [f"**Ventana**: la FA enciende y el RS no para j_X entre {min(window):g} y "
              f"{max(window):g} veces la densidad de Kastrup. Ese es el punto de "
              "operación del modelo, y el resultado reportable es el contraste, no el "
              "tiempo."]
    else:
        both = [d for d in doses if all(
            data.get((r, d)) and data[(r, d)]["ignition"] is not None for r in ("SR", "FA"))]
        none_ = [d for d in doses if all(
            data.get((r, d)) and data[(r, d)]["ignition"] is None for r in ("SR", "FA"))]
        L += ["**No hay ventana en este barrido.** " +
              (f"Encienden los dos desde {min(both):g}x. " if both else "") +
              (f"No enciende ninguno hasta {max(none_):g}x. " if none_ else "") +
              "A dosis fija el modelo no separa los ritmos; antes de concluir nada hay "
              "que mirar la columna de activación de arriba y el contraste de fibrina "
              "en la orejuela, que es más fino que el encendido."]
    # Contraste de fibrina a dosis fija, que existe aunque nada encienda.
    L += ["", "Fibrina en la orejuela, FA contra RS a la misma dosis "
          "(el contraste que no necesita que nada encienda):", "",
          "| j_X/Kastrup | " + " | ".join(f"{r} (mol)" for r in rhythms) + " | FA/RS |",
          "|---" * (len(rhythms) + 2) + "|"]
    for d in doses:
        cells, values = [], {}
        for rh in rhythms:
            s = data.get((rh, d))
            v = s["fibrin"] * s["fraction"] if s else None
            values[rh] = v
            cells.append(fmt(v, "{:.3g}", "-"))
        ratio = "-"
        if values.get("FA") and values.get("SR") and values["SR"] > 0:
            ratio = f"{values['FA'] / values['SR']:.2f}"
        L.append(f"| {d:g} | " + " | ".join(cells) + f" | {ratio} |")

    L += _reading()
    print("\n".join(L))


if __name__ == "__main__":
    main()
