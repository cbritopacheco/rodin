"""Envoltorio ctypes de chemistry.inc (v2.4). Compila chem_shim.cpp en un
directorio temporal; no modifica ninguna tasa."""
import ctypes, hashlib, os, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HASH = "711b9c9c4198105fa1172e3cb5da89f480c25bc8600abbe12a361d9f3dd87696"
NM = 1e-6            # 1 nM = 1e-6 mol/m^3
SPECIES = ["P", "T", "G", "X", "M"]


def _build():
    h = hashlib.sha256(open(os.path.join(HERE, "chemistry.inc"), "rb").read()).hexdigest()
    assert h == HASH, f"chemistry.inc difiere del de referencia: {h}"
    out = os.path.join(tempfile.gettempdir(), "ptagx_chem_shim.so")
    src = os.path.join(HERE, "chem_shim.cpp")
    if (not os.path.exists(out)) or os.path.getmtime(out) < max(
            os.path.getmtime(src), os.path.getmtime(os.path.join(HERE, "chemistry.inc"))):
        subprocess.check_call(["g++", "-O2", "-std=c++17", "-shared", "-fPIC", "-I", HERE,
                               src, "-o", out])
    return ctypes.CDLL(out)


_lib = _build()
dp = ctypes.POINTER(ctypes.c_double)
_lib.ptagx_config.argtypes = [ctypes.c_double] * 9 + [ctypes.c_int]
_lib.ptagx_const.restype = ctypes.c_double
_lib.ptagx_const.argtypes = [ctypes.c_int]
_lib.ptagx_react.argtypes = [ctypes.c_int, dp, dp, dp, ctypes.c_double, dp, dp, dp, ctypes.c_int]
_lib.ptagx_chiphi.argtypes = [ctypes.c_int, dp, dp, dp, dp]
_lib.ptagx_active.argtypes = [ctypes.c_int, dp, dp]
_lib.ptagx_film.argtypes = [ctypes.c_int, dp, dp, ctypes.c_double, dp, dp, ctypes.c_double, dp]
_lib.ptagx_film_thickness.restype = ctypes.c_double
_lib.ptagx_film_thickness.argtypes = [ctypes.c_double, ctypes.c_double]


def _p(a):
    assert a.dtype == np.float64 and a.flags["C_CONTIGUOUS"]
    return a.ctypes.data_as(dp)


class Treatment:
    """Opciones de chemistry.inc. Defecto: banco de la seccion 5.2 (anti-IIa 34 nM)."""
    def __init__(self, name="antiIIa34", gain=0.035, f=0.2, iia=34.0, kd=10.0, xa_occ=0.0,
                 hep_iia=0.0, hep_xa=0.0, warfarin=0.0, kp=1e3, precursor=True):
        self.name = name
        self.args = (gain, f, iia * NM, kd * NM, xa_occ, hep_iia, hep_xa, warfarin, kp,
                     int(precursor))

    def apply(self):
        _lib.ptagx_config(*self.args)


# Tratamientos del banco (la seccion 5.2 usa anti-IIa 34 nM; los demas son escenarios)
TREATMENTS = {
    "antiIIa34": Treatment("antiIIa34"),
    "control": Treatment("control", iia=0.0),
    "antiIIa43": Treatment("antiIIa43", iia=43.0),
    "antiXa": Treatment("antiXa", iia=0.0, xa_occ=2.4),
    "warfarina": Treatment("warfarina", iia=0.0, warfarin=0.7),
    "heparinaII": Treatment("heparinaII", iia=0.0, hep_iia=2.0),
}


def const(which):
    return _lib.ptagx_const(which)


P0, A0, G0, D0, DX, KDX, BURST, P0PAT, KTM = [const(i) for i in range(9)]


def react(c, F, C, dt, source, chi, phi, xa_done=False):
    """c (n,5), F (n,), C (n,): se modifican en sitio."""
    n = c.shape[0]
    assert c.flags["C_CONTIGUOUS"]
    _lib.ptagx_react(n, _p(c), _p(F), _p(C), dt, _p(np.ascontiguousarray(source, float)),
                     _p(np.ascontiguousarray(chi, float)), _p(np.ascontiguousarray(phi, float)),
                     int(xa_done))


def chiphi(E, T):
    E = np.ascontiguousarray(E, float) * np.ones_like(T)
    T = np.ascontiguousarray(T, float)
    chi = np.empty_like(T); phi = np.empty_like(T)
    _lib.ptagx_chiphi(len(T), _p(E), _p(T), _p(chi), _p(phi))
    return chi, phi


def active(T):
    T = np.ascontiguousarray(T, float)
    d = np.empty_like(T)
    _lib.ptagx_active(len(T), _p(T), _p(d))
    return d


def film_hist(f, cInt, dt, delta, E, flux):
    f = np.ascontiguousarray(f, float); cInt = np.ascontiguousarray(cInt, float)
    n = f.shape[0]
    out = np.empty((n, 5))
    delta = np.ascontiguousarray(delta, float) * np.ones(n)
    E = np.ascontiguousarray(E, float) * np.ones(n)
    _lib.ptagx_film(n, _p(f), _p(cInt), dt, _p(delta), _p(E), flux, _p(out))
    return f, out


def film_thickness(shear, xi):
    return _lib.ptagx_film_thickness(shear, xi)
