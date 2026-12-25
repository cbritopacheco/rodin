#!/usr/bin/env python3
"""Diseño de la campaña con pared móvil: casos_surrogado_pared.csv.

Seis factores, 20 corridas (16 de un hipercubo latino maximin + 4 anclas),
pensadas para repetirse enteras sobre cada geometría (run_surrogado_pared.sh).
Los tres primeros son los de la campaña rígida (diseno_surrogado.py):

  pla     presión media de las venas pulmonares, 6 a 24 mmHg (clave p_in);
  klv     rigidez diastólica del ventrículo, 0.7 a 4, logarítmica
          (clave lv_stiffness): la presión de salida durante el llenado;
  hct     hematocrito, 25 a 55 % (claves eta_zero y eta_inf, misma ley
          Quemada-Cokelet que la campaña rígida);
  T       período del latido, 0.7 a 1.1 s (clave period), de 86 a 55 latidos
          por minuto; con el mismo dt cambia el número de pasos por ciclo. No
          baja de 0.7 s: la activación del ventrículo 0D (ventricle.inc) tiene
          su sístole en segundos fijos y termina a los 0.6 s, así que un
          período menor la corta y no es el mismo ventrículo más rápido;
  kpared  rigidez de la pared auricular, 0.3 a 3 veces la membrana de
          referencia, logarítmica: multiplica la matriz (wall_a) y las
          fibras (wall_af) juntas, con los exponentes fijos. Una aurícula
          fibrótica es rígida; una dilatada y delgada, blanda;
  mitral  fracción del orificio mitral que deja una estenosis, 0.35 a 1
          (clave mitral_scale): escala la conductancia de la válvula del
          ventrículo 0D, y con ella la impedancia del plano.

La pared es la membrana pasiva (wall=membrane): no hay contracción auricular,
como en fibrilación. Las anclas son la referencia sana, una fibrilación con
pared fibrótica y rápida, una estenosis mitral severa con presión alta, y una
pared blanda con anemia y latido lento.

Uso: python3 diseno_surrogado_pared.py [--out casos_surrogado_pared.csv] [--check]
"""
import argparse
import csv

from diseno_surrogado import CY_A, CY_LAMBDA, CY_N, MMHG, fit, hypercube

# Membrana de referencia (fsi/membrane.inc y claves wall_* del ejecutable).
WALL_A, WALL_AF = 6000.0, 12000.0
RANGES = {
    "pla": (6.0, 24.0), "klv": (0.7, 4.0), "hct": (25.0, 55.0),
    "T": (0.7, 1.1), "kpared": (0.3, 3.0), "mitral": (0.35, 1.0),
}
# Anclas: (nombre, pla mmHg, klv, hct %, T s, kpared, mitral).
ANCHORS = [
    ("referencia", 6.75, 1.0, 45.0, 0.85, 1.0, 1.0),
    ("fa_fibrosa", 12.0, 1.0, 45.0, 0.7, 3.0, 1.0),
    ("estenosis_severa", 20.0, 1.0, 45.0, 0.85, 1.0, 0.35),
    ("blanda_anemia", 6.75, 1.0, 30.0, 1.0, 0.4, 1.0),
]
SAMPLES = 16
SEED = 2027


def cases():
    rows = list(ANCHORS)
    assert all(row[4] >= RANGES["T"][0] for row in rows), "período bajo el del ventrículo"
    unit = hypercube(SAMPLES, 6, SEED)
    r = RANGES
    for i, u in enumerate(unit):
        rows.append((
            f"lhs{i + 1:02d}",
            r["pla"][0] + u[0] * (r["pla"][1] - r["pla"][0]),
            r["klv"][0] * (r["klv"][1] / r["klv"][0]) ** u[1],
            r["hct"][0] + u[2] * (r["hct"][1] - r["hct"][0]),
            r["T"][0] + u[3] * (r["T"][1] - r["T"][0]),
            r["kpared"][0] * (r["kpared"][1] / r["kpared"][0]) ** u[4],
            r["mitral"][0] + u[5] * (r["mitral"][1] - r["mitral"][0]),
        ))
    out = []
    for i, (name, pla, klv, hct, period, kpared, mitral) in enumerate(rows):
        (eta_zero, eta_inf), error = fit(hct / 100)
        out.append({
            "caso": f"p{i + 1:02d}", "tipo": name, "pla_mmHg": f"{pla:.2f}",
            "p_in": f"{pla * MMHG:.1f}", "lv_stiffness": f"{klv:.3f}", "hct": f"{hct:.1f}",
            "eta_zero": f"{eta_zero:.5f}", "eta_inf": f"{eta_inf:.6f}",
            "cy_lambda": f"{CY_LAMBDA}", "cy_n": f"{CY_N}", "cy_a": f"{CY_A}",
            "period": f"{period:.3f}", "kpared": f"{kpared:.3f}",
            "wall_a": f"{WALL_A * kpared:.1f}", "wall_af": f"{WALL_AF * kpared:.1f}",
            "mitral_scale": f"{mitral:.3f}", "ajuste": f"{error:.4f}",
        })
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="casos_surrogado_pared.csv")
    ap.add_argument("--check", action="store_true", help="muestra la tabla del diseño")
    args = ap.parse_args()
    rows = cases()
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{args.out}: {len(rows)} casos")
    if args.check:
        for r in rows:
            print(f"{r['caso']} {r['tipo']:18s} pla {r['pla_mmHg']:>5s} mmHg  "
                  f"klv {r['lv_stiffness']}  hct {r['hct']:>4s} %  T {r['period']} s  "
                  f"kpared {r['kpared']:>5s}  mitral {r['mitral_scale']}")


if __name__ == "__main__":
    main()
