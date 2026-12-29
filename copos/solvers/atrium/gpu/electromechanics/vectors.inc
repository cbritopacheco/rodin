  // Small operations on the vectors of space that the pieces of the electromechanical
  // wall share. Included verbatim before them.

  /// @brief out = a x b.
  KOKKOS_INLINE_FUNCTION void crossProduct(const Real a[3], const Real b[3], Real out[3])
  {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
  }

  /// @brief a . b
  KOKKOS_INLINE_FUNCTION Real dotProduct(const Real a[3], const Real b[3])
  {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  }

  /// @brief Area of a triangle times its unit normal.
  KOKKOS_INLINE_FUNCTION void areaVector(const Real x[3][3], Real out[3])
  {
    Real a[3], b[3];
    for (int k = 0; k < 3; ++k)
    {
      a[k] = x[1][k] - x[0][k];
      b[k] = (x[2][k] - x[0][k]) / 2;
    }
    crossProduct(a, b, out);
  }
