// Shim C de ptagx/chemistry.inc (v2.4, sha256 711b9c9c...) para el banco plano.
// No se modifica ninguna tasa: se incluye el archivo tal cual y se exponen
// llamadas por lotes para ctypes.
#include <cmath>
#include <cstring>
#include <algorithm>
#define KOKKOS_INLINE_FUNCTION inline
namespace Kokkos { using std::sqrt; }
using Real = double;
#include "chemistry.inc"

static Chemistry g;

extern "C" {

// Configura el tratamiento. Las opciones que no se pasan quedan en chemistry.inc.
void ptagx_config(double gain, double f, double iiaTotal, double iiaKd, double xaOccupancy,
                  double heparinIIa, double heparinXa, double warfarin, double deposition,
                  int precursor)
{
  g = Chemistry();
  g.setGain(gain, f);
  g.iiaTotal = iiaTotal;
  g.iiaKd = iiaKd;
  g.xaOccupancy = xaOccupancy;
  g.heparinIIa = heparinIIa;
  g.heparinXa = heparinXa;
  g.warfarin = warfarin;
  g.deposition = deposition;
  g.precursor = precursor != 0;
}

double ptagx_const(int which)
{
  switch (which)
  {
    case 0: return g.prothrombin0;
    case 1: return g.antithrombin0;
    case 2: return g.fibrinogen0;
    case 3: return g.diffusivity;
    case 4: return g.diffusivityXa;
    case 5: return g.xaDecay;
    case 6: return g.burst;
    case 7: return g.plasmaProthrombin();
    case 8: return g.thrombomodulinHalf;
    default: return 0;
  }
}

// c: n x 5 (fila a fila), F, C: n. chi, phi, source: n.
void ptagx_react(int n, double* c, double* F, double* C, double dt, const double* source,
                 const double* chi, const double* phi, int xaDone)
{
  for (int i = 0; i < n; ++i)
    g.react(c + 5 * i, F[i], C[i], dt, source[i], chi[i], phi[i], xaDone != 0);
}

// chi y phi con las funciones originales, a partir de E y de la trombina T de la pared.
void ptagx_chiphi(int n, const double* E, const double* T, double* chi, double* phi)
{
  for (int i = 0; i < n; ++i)
  {
    const double x = g.sequestered(E[i], T[i]);
    chi[i] = x;
    phi[i] = g.proteinCBrake(x, g.activeThrombin(T[i]));
  }
}

void ptagx_active(int n, const double* T, double* d)
{
  for (int i = 0; i < n; ++i)
    d[i] = g.activeThrombin(T[i]);
}

// Rutina historica Chemistry::film (intercambio con la sangre retrasada).
// f: n x 7 ; cInt: n x 5 ; out: n x 5.
void ptagx_film(int n, double* f, const double* cInt, double dt, const double* delta,
                const double* E, double flux, double* out)
{
  for (int i = 0; i < n; ++i)
    g.film(f + 7 * i, cInt + 5 * i, dt, delta[i], E[i], flux, out + 5 * i);
}

double ptagx_film_thickness(double shear, double xi) { return g.filmThickness(shear, xi); }

}
