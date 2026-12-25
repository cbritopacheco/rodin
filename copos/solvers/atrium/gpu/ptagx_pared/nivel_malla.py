"""Mallas exteriores por celdas centradas y longitudes de nivel (documento PTAGX_nivel.md).

La sangre se discretiza como en su banco: una primera banda [delta, delta+b] con nb puntos
(uniformes, de Gauss, en dos grupos con corte en `a`, o con graduacion sinh de escala `a`),
y despues celdas geometricas de 8 um con crecimiento 1.25 hasta H. Centros relativos a la
traza y=delta, aptos para Slab(bmesh=...). Las longitudes h_X y l_X son la raiz descendente
de phi_X = X - X_b - (X_w - X_b)/e a lo largo de la normal (convencion 1/e del documento).
"""
import numpy as np

B0 = 160e-6      # espesor de la primera banda exterior (del banco previo)


def gauss01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def rule_split(a_um, n=4, b_um=160.0):
    """Dos grupos de n puntos de Gauss en [0,a] y [a,b] (fracciones de la banda)."""
    z, w = gauss01(n)
    a = a_um / b_um
    return np.r_[z * a, a + z * (1 - a)], np.r_[w * a, w * (1 - a)]


def rule_sinh(a_um, n=8, b_um=160.0):
    """Graduacion suave y = sinh(lam q)/sinh(lam), lam = asinh(b/a), pesos con jacobiano."""
    x, w = gauss01(n)
    lam = np.arcsinh(b_um / a_um)
    w = w * np.cosh(lam * x)
    return np.sinh(lam * x) / np.sinh(lam), w / w.sum()


def rule_graded(nb):
    """Referencia: nb celdas graduadas f(j) = sinh(asinh(4) j/nb)/4 (fracciones de banda)."""
    f = np.sinh(np.arcsinh(4.0) * np.arange(nb + 1) / nb) / 4
    w = np.diff(f)
    return f[:-1] + w / 2, w


def mesh_exterior(delta, H=1e-3, b=B0, rule=None, nb=8):
    """(centros, masas) de la sangre desde la traza: banda [0,b] segun la regla
    (None: nb celdas uniformes; 'graded': graduadas; (q,w): cuadratura en fracciones),
    luego celdas geometricas de 8 um x 1.25; la ultima absorbe el resto hasta H-delta."""
    if rule is None:
        w = np.full(nb, b / nb); cen = (np.arange(nb) + 0.5) * b / nb
    elif isinstance(rule, str) and rule == "graded":
        q, wf = rule_graded(nb); cen = b * q; w = b * wf
    else:
        q, wf = rule; cen = b * np.asarray(q); w = b * np.asarray(wf)
    assert np.all(np.diff(cen) > 0) and np.all(w > 0)
    y, z, out = delta + b, 8e-6, []
    while H - y > 1e-12:
        q2 = H - y if H - y < 1.5 * z else z
        out.append(q2); y += q2; z *= 1.25
    w2 = np.array(out)
    cen2 = b + np.cumsum(w2) - w2 / 2
    return np.r_[cen, cen2], np.r_[w, w2]


def iso_lengths(y, prof, s):
    """Primer cruce descendente de phi = c - c_b - (c(s) - c_b)/e midiendo desde s.
    y ascendente; prof (ny, ncols); c_b = ultimo punto. Devuelve las longitudes validas."""
    out = []
    for col in prof.T:
        xs = np.interp(s, y, col); xb = col[-1]
        if xs <= xb:
            continue
        m = y > s
        q = np.r_[s, y[m]]; f = np.r_[xs, col[m]] - (xb + (xs - xb) / np.e)
        hits = np.flatnonzero((f[:-1] > 0) & (f[1:] <= 0))
        if len(hits) != 1:
            continue
        j = hits[0]
        out.append(q[j] - s + f[j] * (q[j + 1] - q[j]) / (f[j] - f[j + 1]))
    return np.asarray(out)


def lengths_from_duct(d, E=0.8):
    """(h_X, l_X, l_M) en um del estado actual del ducto (columnas activas)."""
    act = d.E > 0
    delta = d.delta
    yq = np.r_[d.sl.yf, d.ybl]                      # posiciones absolutas
    X = np.vstack([d.cf[:, act, 3], d.cb[:, act, 3]])
    M = np.vstack([d.cf[:, act, 4], d.cb[:, act, 4]])
    Xw = X[0] + yq[0] * d.J[act] / d.sl.D           # traza reconstruida en la pared
    y = np.r_[0.0, yq] * 1e6
    Xp = np.vstack([Xw, X])
    hX = iso_lengths(y, Xp, 0.0)
    lX = iso_lengths(y, Xp, delta * 1e6)
    lM = iso_lengths(yq * 1e6, M, delta * 1e6)
    return hX, lX, lM


def med_or(v, fallback):
    """Mediana si hay cruces validos y queda dentro de la banda; si no, el corte fijo."""
    if len(v) == 0:
        return fallback
    m = float(np.median(v))
    return m if 0 < m < 160.0 else fallback
