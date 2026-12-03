  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION bool locateFoot(const Real X[3], int& c, Real b[4],
    const Ints& cv, const Ints& neighbours, const Reals& x, int nodes)
  {
    bool opening = false;
    for (int walk = 0; walk < 512; ++walk)
    {
      // Barycentric coordinates of X in the cell c.
      Real P[4][3];
      for (int a = 0; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          P[a][k] = x(cv(4 * c + a) + k * nodes);
      }
      Real J[3][3], r[3];
      for (int k = 0; k < 3; ++k)
      {
        for (int a = 1; a < 4; ++a)
          J[k][a - 1] = P[a][k] - P[0][k];
        r[k] = X[k] - P[0][k];
      }
      const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
        J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
        J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
      b[1] = (r[0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
               J[0][1] * (r[1] * J[2][2] - J[1][2] * r[2]) +
               J[0][2] * (r[1] * J[2][1] - J[1][1] * r[2])) /
        det;
      b[2] = (J[0][0] * (r[1] * J[2][2] - J[1][2] * r[2]) -
               r[0] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
               J[0][2] * (J[1][0] * r[2] - r[1] * J[2][0])) /
        det;
      b[3] = (J[0][0] * (J[1][1] * r[2] - r[1] * J[2][1]) -
               J[0][1] * (J[1][0] * r[2] - r[1] * J[2][0]) +
               r[0] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])) /
        det;
      b[0] = 1 - b[1] - b[2] - b[3];
      int out = 0;
      for (int a = 1; a < 4; ++a)
      {
        if (b[a] < b[out])
          out = a;
      }
      if (b[out] >= -1e-12)
        break;
      const int next = neighbours(4 * c + out);
      if (next >= 0 && walk < 511)
      {
        c = next;
        continue;
      }
      // Beyond the boundary (or a walk that does not end): back to the cell.
      opening = next == -2;
      Real sum = 0;
      for (int a = 0; a < 4; ++a)
      {
        if (b[a] < 0)
          b[a] = 0;
        sum += b[a];
      }
      for (int a = 0; a < 4; ++a)
        b[a] /= sum;
      break;
    }
    return opening;
  }
