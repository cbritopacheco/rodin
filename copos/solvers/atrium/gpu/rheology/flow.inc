  // The flow of AtriumRheology.cpp on the device, shared with
  // AtriumThrombosis.cpp: the vertex data of the rheology, the kernels of the
  // elastic splitting (file header of AtriumRheology.cpp, steps 1 and 3 to 5;
  // step 2 is in rheology/transport.inc), the tracers, the diagnostics, the
  // lumped ventricle and the set-up of the mesh.
  // Included verbatim inside the anonymous namespace of the drivers, after
  // rheology/owens.inc and ptagx/foot.inc.

  /// @brief Fluid model.
  enum class Fluid
  {
    Newtonian,
    CarreauYasuda,
    Viscoelastic,
    Thixotropic,
    Multimode
  };

  /// @return Whether the fluid carries conformation tensors.
  constexpr bool isElastic(Fluid fluid)
  {
    return fluid == Fluid::Viscoelastic || fluid == Fluid::Thixotropic ||
      fluid == Fluid::Multimode;
  }

  /**
   * @brief Vertex and cell data of the rheology, in device memory. Vector
   *        fields are stored as the P1 spaces of Rodin, component r of vertex
   *        i at i + r nodes.
   */
  struct FlowData
  {
      int nodes = 0;
      int cells = 0;
      IntView cellVertices;   ///< Four vertices per cell.
      IntView cellNeighbours; ///< Cell across the face opposite to each vertex;
                              ///< -1 beyond the wall, -2 beyond an opening.
      RealView coordinates;
      IntView nodeOffsets; ///< Cells of a vertex, compressed rows.
      IntView nodeCells;
      RealView volume;     ///< Lumped volume of a vertex.
      RealView wallNormal; ///< Unit normal at the vertices of the wall, zero elsewhere.
      RealView veinNormal; ///< Unit normal at the vertices of the veins, zero elsewhere.
      RealView cellGradient; ///< By cell, L_ij at 3 i + j and the volume at 9.
      RealView velocity; ///< Velocity read by recoverGradient() and advect().
      RealView previous; ///< u^{n-1}.
      RealView next;     ///< u^{n+1}, the solution of the step.
      RealView gradient; ///< By vertex, L_ij at 3 i + j.
      RealView shearRate;
      RealView viscosity; ///< Implicit viscosity: the data of its grid function.
      RealView increment; ///< eta_d, the part of it that acts on u^{n+1} - u^n.
      RealView relaxation;
      RealView size; ///< Aggregate size n.
      RealView psi; ///< Components xx, yy, zz, xy, xz, yz of every mode.
      int psiComponents = 6; ///< Six per mode.
      RealView sizeAdvected; ///< n and psi at the feet of the characteristics.
      RealView psiAdvected;
      RealView sizePredicted; ///< n and psi predicted with the gradient of u^n.
      RealView psiPredicted;
      RealView sizeIn; ///< Values taken by a foot beyond an opening.
      RealView psiIn;
      RealView trace;
      RealView stress; ///< Frobenius norm of tau_p.
      RealView polymer; ///< tau_p of diagnose() (xx, yy, zz, xy, xz, yz).
      RealView effective; ///< eta_plasma + tau_p:D/gd^2, where the driver allocates it.
      RealView extra0, extra1, extra2; ///< Rows of the explicit stress E (grid function data).
      RealView tracer; ///< Age, accumulation, maximum at i + k nodes.
      RealView tracerAdvected;
      RealView scalarStress; ///< tau_s.
      RealView tracerIn; ///< Tracers of a foot beyond an opening: zero on the veins.
      RealView wallStress;   ///< tau_w at i + k nodes, where the driver allocates it.
      RealView wallSum; ///< Time integral of tau_w, by accumulateWallStress(),
      RealView wallAbs; ///< and that of its magnitude.
      // Feet of the characteristics, x - dt u (rheology/transport.inc).
      IntView footCell;
      IntView footState;      ///< As Foot.
      RealView footWeights;   ///< Barycentric coordinates in footCell, 4 i + a.
      RealView cellBasis;     ///< Of cellGeometry(), for the second order.
      RealView cellVolume;
      RealView fieldGradient; ///< Vertex gradients of the field being advected.
  };

  /// @brief Volume integrals and maxima of the vertex fields.
  struct Diagnostics
  {
      Real solventDissipation = 0;
      Real polymerPower = 0;
      Real elasticEnergy = 0;
      Real meanSize = 0;
      Real maxWeissenberg = 0;
      Real maxTrace = 0;
  };

  /// @brief Uploads host values. @return Device copy.
  template <class T>
  ::Kokkos::View<T*, Memory> upload(const std::string& name, const T* data, size_t n)
  {
    ::Kokkos::View<T*, Memory> device(
      ::Kokkos::view_alloc(name, ::Kokkos::WithoutInitializing), n);
    ::Kokkos::View<const T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
      data, n);
    ::Kokkos::deep_copy(device, host);
    return device;
  }

  /// @brief Copies host values to a device view of the same size.
  void toDevice(const Real* data, const RealView& device)
  {
    ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
      data, device.extent(0));
    ::Kokkos::deep_copy(device, host);
  }

  /// @brief Copies a device view to the host. @return Host copy.
  Rodin::Math::Vector<Real> toHost(const RealView& device)
  {
    Rodin::Math::Vector<Real> res(device.extent(0));
    ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
      res.data(), res.size());
    ::Kokkos::deep_copy(host, device);
    return res;
  }

  /// @brief Scalars of the flow problem of a step.
  struct FlowCoefficients
  {
      Real rho;
      Real dtEff;           ///< dt, or 2 dt/3 for BDF2.
      Real pIn, pOut;       ///< Pressures of the veins and the mitral plane.
      Real inletImpedance;  ///< Of the veins.
      Real mitralImpedance; ///< Of the mitral plane; 0 without the ventricle.
      Fluid fluid;
      bool residual;               ///< stab=asgs
      bool membrane = false;       ///< wall=membrane: the wall moves (fsi/wall.inc).
  };

  /// @brief out = a x + b y, entry by entry.
  void combine(const RealView& out, Real a, const RealView& x, Real b, const RealView& y)
  {
    ::Kokkos::parallel_for(
      "Flow::combine", ::Kokkos::RangePolicy<Exec>(0, out.extent(0)),
      KOKKOS_LAMBDA(const int i) { out(i) = a * x(i) + b * y(i); });
  }

  /// @brief Copies a sequential PETSc vector, where PETSc keeps it, to a view.
  void copy(::Vec from, const RealView& to)
  {
    const PetscScalar* data = nullptr;
    PetscMemType type;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayReadAndMemType(from, &data, &type));
    if (PetscMemTypeHost(type))
    {
      ::Kokkos::deep_copy(to,
        ::Kokkos::View<const Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
          data, to.extent(0)));
    }
    else
    {
      ::Kokkos::deep_copy(
        to, ::Kokkos::View<const Real*, Memory, ::Kokkos::MemoryUnmanaged>(data, to.extent(0)));
    }
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayReadAndMemType(from, &data));
  }

  /// @brief Copies a view into a sequential PETSc vector, where PETSc keeps it.
  void copy(const RealView& from, ::Vec to)
  {
    PetscScalar* data = nullptr;
    PetscMemType type;
    PetscCallAbort(PETSC_COMM_SELF, VecGetArrayWriteAndMemType(to, &data, &type));
    if (PetscMemTypeHost(type))
    {
      ::Kokkos::deep_copy(
        ::Kokkos::View<Real*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged>(
          data, from.extent(0)),
        from);
    }
    else
    {
      ::Kokkos::deep_copy(
        ::Kokkos::View<Real*, Memory, ::Kokkos::MemoryUnmanaged>(data, from.extent(0)), from);
    }
    PetscCallAbort(PETSC_COMM_SELF, VecRestoreArrayWriteAndMemType(to, &data));
  }

  /// @return The coefficients of a grid function, in device memory.
  template <class GridFunction>
  RealView coefficients(GridFunction& f)
  {
    return f.getData().getView();
  }

  /**
   * @brief Step 1: velocity gradient at the vertices, from FlowData::velocity.
   *
   * The volume-weighted mean of the cell gradients, made trace free; at the
   * vertices of the wall, (du/dn) n^T with du/dn tangent.
   *
   * @param d Vertex data; cellGradient, gradient and shearRate are written.
   */
  void recoverGradient(const FlowData& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    const auto u = d.velocity;
    const auto cg = d.cellGradient;
    ::Kokkos::parallel_for(
      "Flow::cellGradient", ::Kokkos::RangePolicy<Exec>(0, d.cells),
      KOKKOS_LAMBDA(const int c) {
        Real X[4][3], U[4][3];
        for (int a = 0; a < 4; ++a)
        {
          const int i = cv(4 * c + a);
          for (int k = 0; k < 3; ++k)
          {
            X[a][k] = x(i + k * nodes);
            U[a][k] = u(i + k * nodes);
          }
        }
        // Columns of J are the edges from vertex 0; rows of its inverse are
        // the gradients of the barycentric coordinates 1, 2, 3.
        Real J[3][3];
        for (int k = 0; k < 3; ++k)
        {
          for (int a = 1; a < 4; ++a)
            J[k][a - 1] = X[a][k] - X[0][k];
        }
        const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        Real g[4][3];
        g[1][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
        g[1][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
        g[1][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
        g[2][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
        g[2][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
        g[2][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
        g[3][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
        g[3][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
        g[3][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
        for (int k = 0; k < 3; ++k)
          g[0][k] = -(g[1][k] + g[2][k] + g[3][k]);
        for (int i = 0; i < 3; ++i)
        {
          for (int j = 0; j < 3; ++j)
          {
            cg(10 * c + 3 * i + j) = U[0][i] * g[0][j] + U[1][i] * g[1][j] +
              U[2][i] * g[2][j] + U[3][i] * g[3][j];
          }
        }
        cg(10 * c + 9) = ::Kokkos::fabs(det) / 6;
      });
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto wallNormal = d.wallNormal;
    ::Kokkos::parallel_for(
      "Flow::vertexGradient", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real L[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        Real weight = 0;
        for (int k = offsets(i); k < offsets(i + 1); ++k)
        {
          const int c = incident(k);
          const Real volume = cg(10 * c + 9);
          for (int m = 0; m < 9; ++m)
            L[m] += volume * cg(10 * c + m);
          weight += volume;
        }
        for (int m = 0; m < 9; ++m)
          L[m] /= weight;
        const Real n[3] = {
          wallNormal(i), wallNormal(i + nodes), wallNormal(i + 2 * nodes)};
        if (n[0] * n[0] + n[1] * n[1] + n[2] * n[2] > 0.5)
        {
          // No-slip wall: grad u = (du/dn) n^T with du/dn tangent to the wall.
          Real a[3];
          Real an = 0;
          for (int r = 0; r < 3; ++r)
          {
            a[r] = L[3 * r] * n[0] + L[3 * r + 1] * n[1] + L[3 * r + 2] * n[2];
            an += a[r] * n[r];
          }
          for (int r = 0; r < 3; ++r)
          {
            for (int c = 0; c < 3; ++c)
              L[3 * r + c] = (a[r] - an * n[r]) * n[c];
          }
        }
        else
        {
          // div u = 0.
          const Real third = (L[0] + L[4] + L[8]) / 3;
          L[0] -= third;
          L[4] -= third;
          L[8] -= third;
        }
        for (int m = 0; m < 9; ++m)
          gradient(9 * i + m) = L[m];
        Real s2 = 0;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            const Real e = 0.5 * (L[3 * a + b] + L[3 * b + a]);
            s2 += e * e;
          }
        }
        shearRate(i) = ::Kokkos::sqrt(2 * s2);
      });
  }

  /**
   * @brief Aggregate size and psi of every vertex over dt from the advected
   *        state, with the velocity gradient of recoverGradient() frozen.
   * The modes of the multimode fluid are independent; their relaxation times
   * are constants, and relaxation is left to diagnose().
   *
   * @param d Vertex data; psiAdvected and sizeAdvected are read, relaxation
   *        is written.
   * @param psiTo Receives psi. @param sizeTo Receives the aggregate size.
   * @param model Fluid constants.
   * @param thixotropic Whether n is transported (TVE) or n = n_st (VE).
   * @param dt Time step.
   * @param epsilon Linear PTT factor of advance() for Owens' fluids.
   */
  void advanceStructure(const FlowData& d, const RealView& psiTo, const RealView& sizeTo,
    const Rheology& model, bool thixotropic, Real dt, Real epsilon)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto relaxation = d.relaxation;
    const auto psiFrom = d.psiAdvected;
    const auto sizeFrom = d.sizeAdvected;
    ::Kokkos::parallel_for(
      "Flow::advanceStructure", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real gd = shearRate(i);
        Tensor L;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
            L.a[a][b] = gradient(9 * i + 3 * a + b);
        }
        Real s[6];
        if (model.modes > 0)
        {
          sizeTo(i) = 1;
          for (int m = 0; m < model.modes; ++m)
          {
            for (int k = 0; k < 6; ++k)
              s[k] = psiFrom(i + (6 * m + k) * nodes);
            advance(s, L, model.modeLambda[m], dt, model.modeEpsilon[m]);
            for (int k = 0; k < 6; ++k)
              psiTo(i + (6 * m + k) * nodes) = s[k];
          }
          return;
        }
        Real lambda;
        if (thixotropic)
        {
          const Real nst = model.steadySize(gd);
          const Real b = model.fragmentation(gd);
          const Real n0 = sizeFrom(i) < 1 ? Real(1) : sizeFrom(i);
          lambda = model.relaxation(aggregateSize(n0, nst, b, 0.5 * dt), gd);
          const Real n = aggregateSize(n0, nst, b, dt);
          sizeTo(i) = n < 1 ? Real(1) : n;
        }
        else
        {
          sizeTo(i) = model.steadySize(gd);
          lambda = model.steadyRelaxation(gd);
        }
        relaxation(i) = lambda;
        for (int k = 0; k < 6; ++k)
          s[k] = psiFrom(i + k * nodes);
        advance(s, L, lambda, dt, epsilon);
        for (int k = 0; k < 6; ++k)
          psiTo(i + k * nodes) = s[k];
      });
  }

  /**
   * @brief Values taken by the characteristics that come from beyond an
   *        opening: developed blood on the veins.
   *
   * At a vertex of a vein with unit normal n, the shear of the axial velocity
   * across the section, S = n g^T with g = (I - n n^T) L^T n, has the shear
   * rate |g|, and for it the steady conformation of the model is
   * c = I + lambda (S + S^T) + 2 lambda^2 S S^T, with lambda and the aggregate
   * size n_st at that shear rate. Relaxed blood entering at the ring where a
   * vein meets the wall is sheared at once by the wall, a stress that blood
   * coming from a vein has built over centimetres. At the other vertices the
   * values are the current ones, so that a backflow on the mitral plane
   * carries the psi found there (as the CPU driver does).
   *
   * @param d Vertex data, with the gradient of recoverGradient(); psiIn and
   *        sizeIn are written.
   * @param model Fluid constants.
   * @param thixotropic Whether lambda is that of n_st (TVE) or of eta_CY (VE).
   * @param developed Whether the veins carry developed blood; otherwise
   *        psi = 0 and the aggregate size @p relaxedSize.
   * @param relaxedSize Aggregate size on the veins without @p developed.
   * @param epsilon Linear PTT factor of advance() for Owens' fluids; every
   *        factor divides its lambda by steadyPTTFactor().
   */
  void inflowValues(const FlowData& d, const Rheology& model, bool thixotropic,
    bool developed, Real relaxedSize, Real epsilon)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto normal = d.veinNormal;
    const auto psi = d.psi;
    const auto size = d.size;
    const auto psiIn = d.psiIn;
    const auto sizeIn = d.sizeIn;
    const int components = d.psiComponents;
    ::Kokkos::parallel_for(
      "Flow::inflowValues", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real n[3] = {normal(i), normal(i + nodes), normal(i + 2 * nodes)};
        if (n[0] * n[0] + n[1] * n[1] + n[2] * n[2] < 0.5)
        {
          for (int k = 0; k < components; ++k)
            psiIn(i + k * nodes) = psi(i + k * nodes);
          sizeIn(i) = size(i);
          return;
        }
        if (!developed)
        {
          for (int k = 0; k < components; ++k)
            psiIn(i + k * nodes) = 0;
          sizeIn(i) = thixotropic ? relaxedSize : size(i);
          return;
        }
        Real q[3], qn = 0;
        for (int j = 0; j < 3; ++j)
        {
          q[j] = n[0] * gradient(9 * i + j) + n[1] * gradient(9 * i + 3 + j) +
            n[2] * gradient(9 * i + 6 + j);
          qn += q[j] * n[j];
        }
        Real g[3], gd2 = 0;
        for (int j = 0; j < 3; ++j)
        {
          g[j] = q[j] - qn * n[j];
          gd2 += g[j] * g[j];
        }
        const Real gd = ::Kokkos::sqrt(gd2);
        // The steady simple shear of every mode, with its time lambda/f.
        const Real nst = model.modes > 0 ? Real(1) : model.steadySize(gd);
        for (int m = 0; m < model.tensors(); ++m)
        {
          Real lambda = model.modes > 0
            ? model.modeLambda[m]
            : (thixotropic ? model.relaxation(nst, gd) : model.steadyRelaxation(gd));
          lambda /= steadyPTTFactor(
            lambda * gd, model.modes > 0 ? model.modeEpsilon[m] : epsilon);
          Real s[6];
          steadyShear(n, g, lambda, s);
          for (int k = 0; k < 6; ++k)
            psiIn(i + (6 * m + k) * nodes) = s[k];
        }
        sizeIn(i) = thixotropic ? nst : size(i);
      });
  }

  /**
   * @brief tau_s, tau_w and the tracers at the end of the step, from the
   *        advected tracers, the vertex gradient of recoverGradient() and, for
   *        the elastic fluids, the stress tau_p of diagnose().
   * @param d Vertex data; scalarStress, wallStress (where allocated) and
   *        tracer are written.
   * @param model Fluid constants.
   * @param fluid Fluid model.
   * @param mu Viscosity of the Newtonian fluid.
   * @param dt Time step.
   * @param withTracers Whether the tracers are carried.
   */
  void updateTracers(const FlowData& d, const Rheology& model, Fluid fluid, Real mu, Real dt,
    bool withTracers = true)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto viscosity = d.viscosity;
    const auto polymer = d.polymer;
    const auto from = d.tracerAdvected;
    const auto to = d.tracer;
    const auto scalar = d.scalarStress;
    const auto wall = d.wallNormal;
    const auto traction = d.wallStress;
    const bool withTraction = traction.extent(0) > 0;
    const bool elastic = isElastic(fluid);
    const bool newtonian = fluid == Fluid::Newtonian;
    ::Kokkos::parallel_for(
      "Flow::updateTracers", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Real eta = elastic ? model.etaPlasma : (newtonian ? mu : viscosity(i));
        Real t[3][3];
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
            t[a][b] = eta * (gradient(9 * i + 3 * a + b) + gradient(9 * i + 3 * b + a));
        }
        if (elastic)
        {
          for (int a = 0; a < 3; ++a)
            t[a][a] += polymer(i + a * nodes);
          for (int k = 3; k < 6; ++k)
          {
            const int a = k == 5 ? 1 : 0, b = k == 3 ? 1 : 2;
            t[a][b] += polymer(i + k * nodes);
            t[b][a] += polymer(i + k * nodes);
          }
        }
        const Real third = (t[0][0] + t[1][1] + t[2][2]) / 3;
        Real j2 = 0;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            const Real dev = t[a][b] - (a == b ? third : Real(0));
            j2 += dev * dev;
          }
        }
        const Real ts = ::Kokkos::sqrt(0.5 * j2);
        scalar(i) = ts;
        if (withTraction)
        {
          // tau_w = t n - (n . t n) n; zero off the wall, where n is zero.
          const Real n[3] = {wall(i), wall(i + nodes), wall(i + 2 * nodes)};
          Real tn[3], normal = 0;
          for (int a = 0; a < 3; ++a)
          {
            tn[a] = t[a][0] * n[0] + t[a][1] * n[1] + t[a][2] * n[2];
            normal += tn[a] * n[a];
          }
          for (int a = 0; a < 3; ++a)
            traction(i + a * nodes) = tn[a] - normal * n[a];
        }
        if (!withTracers)
          return;
        to(i) = from(i) + dt;
        to(i + nodes) = from(i + nodes) + dt * ts;
        to(i + 2 * nodes) = from(i + 2 * nodes) > ts ? from(i + 2 * nodes) : ts;
      });
  }

  /// Whether the vertex v has a wall normal.
  template <class Reals>
  KOKKOS_INLINE_FUNCTION bool onWall(const Reals& wall, int v, int nodes)
  {
    return wall(v) != 0 || wall(v + nodes) != 0 || wall(v + 2 * nodes) != 0;
  }

  /**
   * @brief Tracers on the wall: the mean of the neighbours off the wall, after
   *        updateTracers().
   * @param d Vertex data; tracer is read off the wall and written on it.
   */
  void wallTracers(const FlowData& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto wall = d.wallNormal;
    const auto tracer = d.tracer;
    ::Kokkos::parallel_for(
      "Flow::wallTracers", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (!onWall(wall, i, nodes))
          return;
        Real sum[3] = {0, 0, 0};
        int count = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * incident(j) + a);
            if (onWall(wall, v, nodes))
              continue;
            for (int k = 0; k < 3; ++k)
              sum[k] += tracer(v + k * nodes);
            ++count;
          }
        }
        if (count > 0)
        {
          for (int k = 0; k < 3; ++k)
            tracer(i + k * nodes) = sum[k] / count;
        }
      });
  }

  /**
   * @brief Adds dt tau_w and dt |tau_w| to the integrals of the cycle, for
   *        TAWSS and OSI.
   * @param d Vertex data; wallStress of updateTracers() is read, wallSum and
   *        wallAbs are updated. tau_w is zero off the wall.
   * @param dt Time step.
   */
  void accumulateWallStress(const FlowData& d, Real dt)
  {
    const int nodes = d.nodes;
    const auto traction = d.wallStress;
    const auto sum = d.wallSum;
    const auto magnitude = d.wallAbs;
    ::Kokkos::parallel_for(
      "Flow::accumulateWallStress", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real norm2 = 0;
        for (int a = 0; a < 3; ++a)
        {
          const Real t = traction(i + a * nodes);
          sum(i + a * nodes) += dt * t;
          norm2 += t * t;
        }
        magnitude(i) += dt * ::Kokkos::sqrt(norm2);
      });
  }

  /**
   * @brief init=steady: the structure of a steady flow with the vertex
   *        gradient, in place of c = I and n = n_init. TVE: n = n_st(gd).
   *        PTT: every mode is advanced three of its relaxation times with the
   *        gradient frozen (the PTT factor bounds it). The Hookean dumbbells
   *        of Owens have no steady state where lambda times the extension rate
   *        exceeds 1/2, and their memory is short: psi stays 0.
   * @param d Vertex data, with the gradient of recoverGradient(); psi and size
   *        are written.
   * @param model Fluid constants. @param thixotropic Whether n is transported.
   */
  void steadyStructure(const FlowData& d, const Rheology& model, bool thixotropic)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto psi = d.psi;
    const auto size = d.size;
    ::Kokkos::parallel_for(
      "Flow::steadyStructure", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (thixotropic)
          size(i) = model.steadySize(shearRate(i));
        Tensor L;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
            L.a[a][b] = gradient(9 * i + 3 * a + b);
        }
        for (int m = 0; m < model.modes; ++m)
        {
          Real s[6] = {0, 0, 0, 0, 0, 0};
          for (int k = 0; k < 30; ++k)
          {
            advance(
              s, L, model.modeLambda[m], 0.1 * model.modeLambda[m], model.modeEpsilon[m]);
          }
          for (int k = 0; k < 6; ++k)
            psi(i + (6 * m + k) * nodes) = s[k];
        }
      });
  }

  /**
   * @brief Viscosity and explicit stress E of the momentum equation, from
   *        the gradient of recoverGradient() and psi.
   *
   * N: the viscosity mu. CY: eta_CY(gd) and E = eta (L^T - tr(L) I). VE and
   * TVE: E = G (c - I) - eta_a L and the viscosity eta_plasma + eta_a + eta_d,
   * with eta_a = alpha G lambda and eta_d = beta G dt_e lambda_max(c),
   * dt_e = lambda (1 - exp(-dt/lambda)). PTT: the sums over the modes, lambda
   * divided by the PTT factor of the mode.
   *
   * @param d Vertex data; viscosity, increment, extra0..2 are written.
   * @param psi psi of the stress (elastic fluids).
   * @param model Fluid constants.
   * @param fluid Fluid model.
   * @param mu Viscosity of the Newtonian fluid.
   * @param dt Time step.
   * @param alpha Factor of eta_a.
   * @param beta Factor of eta_d.
   */
  void momentumStress(const FlowData& d, const RealView& psi, const Rheology& model,
    Fluid fluid, Real mu, Real dt, Real alpha, Real beta)
  {
    const int nodes = d.nodes;
    const auto gradient = d.gradient;
    const auto shearRate = d.shearRate;
    const auto viscosity = d.viscosity;
    const auto increment = d.increment;
    const auto relaxation = d.relaxation;
    const auto e0 = d.extra0;
    const auto e1 = d.extra1;
    const auto e2 = d.extra2;
    const bool elastic = isElastic(fluid);
    const bool shearThinning = fluid == Fluid::CarreauYasuda;
    ::Kokkos::parallel_for(
      "Flow::momentumStress", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real E[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        Real eta = mu, etaD = 0;
        if (shearThinning)
        {
          Real L[3][3];
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
              L[a][b] = gradient(9 * i + 3 * a + b);
          }
          eta = model.viscosity(shearRate(i));
          const Real divergence = L[0][0] + L[1][1] + L[2][2];
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
              E[a][b] = eta * (L[b][a] - (a == b ? divergence : Real(0)));
          }
        }
        else if (elastic)
        {
          Real etaA = 0;
          for (int m = 0; m < model.tensors(); ++m)
          {
            Real s[6];
            for (int k = 0; k < 6; ++k)
              s[k] = psi(i + (6 * m + k) * nodes);
            Real largest;
            const Tensor c = conformation(s, largest);
            const Real modulus = model.elasticity(m);
            const Real lambda = model.modes > 0
              ? model.modeRelaxation(m, c.a[0][0] + c.a[1][1] + c.a[2][2] - 3)
              : relaxation(i);
            etaA += alpha * modulus * lambda;
            etaD += beta * modulus * lambda * (1 - ::Kokkos::exp(-dt / lambda)) * largest;
            for (int a = 0; a < 3; ++a)
            {
              for (int b = 0; b < 3; ++b)
                E[a][b] += modulus * (c.a[a][b] - (a == b ? Real(1) : Real(0)));
            }
          }
          eta = model.etaPlasma + etaA + etaD;
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
              E[a][b] -= etaA * gradient(9 * i + 3 * a + b);
          }
        }
        viscosity(i) = eta;
        increment(i) = etaD;
        for (int b = 0; b < 3; ++b)
        {
          e0(i + b * nodes) = E[0][b];
          e1(i + b * nodes) = E[1][b];
          e2(i + b * nodes) = E[2][b];
        }
      });
  }

  /**
   * @brief Volume integrals and maxima of the vertex fields in one pass, with
   *        the gradient of recoverGradient(); trace, stress and, for the
   *        elastic fluids, polymer, effective (where allocated) and the
   *        relaxation time of the modes are written. The trace, the Weissenberg
   *        number and relaxation are those of the first mode, the slowest.
   */
  struct Diagnose
  {
      /// @brief Integrals, the volume and the maxima.
      struct value_type
      {
          Real dissipation, power, energy, size, volume, weissenberg, trace;
      };

      int nodes;
      Rheology model;
      bool elastic;
      RealView gradient, shearRate, viscosity, relaxation, size, psi, trace, stress, volume;
      RealView polymer, effective;

      KOKKOS_INLINE_FUNCTION void init(value_type& v) const
      {
        v = {0, 0, 0, 0, 0, 0, 0};
      }

      KOKKOS_INLINE_FUNCTION void join(value_type& v, const value_type& w) const
      {
        v.dissipation += w.dissipation;
        v.power += w.power;
        v.energy += w.energy;
        v.size += w.size;
        v.volume += w.volume;
        v.weissenberg = v.weissenberg > w.weissenberg ? v.weissenberg : w.weissenberg;
        v.trace = v.trace > w.trace ? v.trace : w.trace;
      }

      KOKKOS_INLINE_FUNCTION void operator()(const int i, value_type& v) const
      {
        const Real gd = shearRate(i);
        Real power = 0, energy = 0, tr = 3, norm = 0;
        if (elastic)
        {
          Real T[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
          for (int m = 0; m < model.tensors(); ++m)
          {
            Real s[6];
            for (int k = 0; k < 6; ++k)
              s[k] = psi(i + (6 * m + k) * nodes);
            const Tensor c = conformation(s);
            const Real modulus = model.elasticity(m);
            const Real stretch = c.a[0][0] + c.a[1][1] + c.a[2][2];
            for (int a = 0; a < 3; ++a)
            {
              for (int b = 0; b < 3; ++b)
                T[a][b] += modulus * (c.a[a][b] - (a == b ? Real(1) : Real(0)));
            }
            energy += 0.5 * modulus * (stretch - 3 - (s[0] + s[1] + s[2]));
            if (m == 0)
              tr = stretch;
          }
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
            {
              const Real rate =
                0.5 * (gradient(9 * i + 3 * a + b) + gradient(9 * i + 3 * b + a));
              power += T[a][b] * rate;
              norm += T[a][b] * T[a][b];
            }
          }
          for (int a = 0; a < 3; ++a)
            polymer(i + a * nodes) = T[a][a];
          polymer(i + 3 * nodes) = T[0][1];
          polymer(i + 4 * nodes) = T[0][2];
          polymer(i + 5 * nodes) = T[1][2];
          if (effective.extent(0) > 0)
            effective(i) = model.etaPlasma + (gd > 1e-6 ? power / (gd * gd) : Real(0));
          if (model.modes > 0)
            relaxation(i) = model.modeRelaxation(0, tr - 3);
          const Real wi = relaxation(i) * gd;
          v.weissenberg = v.weissenberg > wi ? v.weissenberg : wi;
          v.trace = v.trace > tr ? v.trace : tr;
        }
        trace(i) = tr;
        stress(i) = ::Kokkos::sqrt(norm);
        const Real w = volume(i);
        // 2 eta D:D, eta the viscosity of the solvent for the elastic fluids.
        v.dissipation += w * (elastic ? model.etaPlasma : viscosity(i)) * gd * gd;
        v.power += w * power;
        v.energy += w * energy;
        v.size += w * size(i);
        v.volume += w;
      }
  };

  /// @return Volume integrals and maxima of the vertex fields.
  Diagnostics diagnose(const FlowData& d, const Rheology& model, bool elastic)
  {
    Diagnose::value_type v;
    ::Kokkos::parallel_reduce("Flow::diagnose", ::Kokkos::RangePolicy<Exec>(0, d.nodes),
      Diagnose{d.nodes, model, elastic, d.gradient, d.shearRate, d.viscosity, d.relaxation,
        d.size, d.psi, d.trace, d.stress, d.volume, d.polymer, d.effective},
      v);
    Diagnostics res;
    res.solventDissipation = v.dissipation;
    res.polymerPower = v.power;
    res.elasticEnergy = v.energy;
    res.meanSize = v.size / v.volume;
    res.maxWeissenberg = v.weissenberg;
    res.maxTrace = v.trace;
    return res;
  }

  /**
   * @brief Flow rates, mean pressures, largest velocity component, kinetic
   *        energy and the energy removed by the time scheme, in one pass over
   *        the device data of the step.
   */
  struct FlowSums
  {
      struct value_type
      {
          Real veinFlux, mitralFlux, veinPressure, mitralPressure, kinetic, jump, speed;
      };

      int nodes;
      bool second; ///< BDF2: the jump is u^{n+1} - 2 u^n + u^{n-1}.
      RealView next, current, previous, pressure, volume;
      RealView veinFlux, mitralFlux, veinMean, mitralMean;

      KOKKOS_INLINE_FUNCTION void init(value_type& v) const
      {
        v = {0, 0, 0, 0, 0, 0, 0};
      }

      KOKKOS_INLINE_FUNCTION void join(value_type& v, const value_type& w) const
      {
        v.veinFlux += w.veinFlux;
        v.mitralFlux += w.mitralFlux;
        v.veinPressure += w.veinPressure;
        v.mitralPressure += w.mitralPressure;
        v.kinetic += w.kinetic;
        v.jump += w.jump;
        // A NaN wins, so that a diverged step is seen.
        v.speed = (v.speed >= w.speed || v.speed != v.speed) ? v.speed : w.speed;
      }

      KOKKOS_INLINE_FUNCTION void operator()(const int i, value_type& v) const
      {
        for (int c = 0; c < 3; ++c)
        {
          const int k = i + c * nodes;
          const Real u = next(k);
          const Real jump = second ? u - 2 * current(k) + previous(k) : u - current(k);
          v.veinFlux += veinFlux(k) * u;
          v.mitralFlux += mitralFlux(k) * u;
          v.kinetic += volume(i) * u * u;
          v.jump += volume(i) * jump * jump;
          const Real a = u < 0 ? -u : u;
          v.speed = (v.speed >= a || v.speed != v.speed) ? v.speed : a;
        }
        v.veinPressure += veinMean(i) * pressure(i);
        v.mitralPressure += mitralMean(i) * pressure(i);
      }
  };

  /// @brief Smooth step on [0, 1].
  Real smooth(Real s)
  {
    s = s < 0 ? 0 : (s > 1 ? 1 : s);
    return s * s * (3 - 2 * s);
  }

  /// Time of the cycle at which the ventricle starts to contract (s).
  constexpr Real activationOnset = 0.15;

  /// @brief Ventricular activation of Atrium/Fluid, periodic.
  Real activation(Real period, Real t)
  {
    constexpr Real rampStart = activationOnset, rampEnd = 0.21, plateauEnd = 0.36,
                   relaxEnd = 0.45, negativeEnd = 0.6, positive = 35, negative = -20;
    const Real tau = t - period * std::floor(t / period);
    if (tau < rampStart)
      return 0;
    if (tau < rampEnd)
      return positive * smooth((tau - rampStart) / (rampEnd - rampStart));
    if (tau < plateauEnd)
      return positive;
    if (tau < relaxEnd)
    {
      return positive +
        (negative - positive) * smooth((tau - plateauEnd) / (relaxEnd - plateauEnd));
    }
    if (tau < negativeEnd)
      return negative;
    return negative * (1 - smooth((tau - negativeEnd) / (period - negativeEnd)));
  }

  /**
   * @brief Lumped ventricle of Atrium/Fluid, its parameters unchanged.
   * @param period Cardiac period.
   * @param atrialPressure Mean pressure of the mitral plane, read at every step.
   * @param stiffness Factor on C0 and C2 of the passive law: the diastolic
   *        stiffness of the chamber, 1 for that of Atrium/Fluid.
   */
  Ventricle::Input ventricleInput(Real period, const Real* atrialPressure, Real stiffness = 1)
  {
    Ventricle::Input input;
    input.rho = 1.0e3;
    input.R0 = 2.45e-2;
    input.d0 = 1.4e-2;
    input.Es = 3.0e6;
    input.mu = 70.0;
    input.eta = 70.0;
    input.alpha = 1.5;
    input.alphaR = 0.12;
    input.k0 = 1.0e5;
    input.sigma0 = 1.2e5;
    input.Rp = 5.0e7;
    input.Cp = 5.0e-9;
    input.Rd = 1.0e8;
    input.Cd = 5.0e-10;
    input.proximalRadius = 0.0125;
    input.proximalLength = 0.4;
    input.distalRadius = 0.00175;
    input.distalLength = 0.2;
    input.mu_0 = 0.301;
    input.mu_Inf = 0.0055;
    input.lambda = 16.152;
    input.n = 0.21;
    input.yasuda = 0.77;
    input.Kat = 1.0e-6;
    input.Kp = 5.0e-10;
    input.Kar = 2.0e-7;
    input.cavityCapacity = 5.0e-12;
    input.localTolerance = 1.0e-12;
    input.localMaxIterations = 50;
    input.localDamping = 1.0;
    input.absRegularization = 1.0e-14;
    input.pSv = [](Real) { return Real(1.0e3); };
    input.pAt = [atrialPressure](Real) { return *atrialPressure; };
    input.u = [period](Real t) { return activation(period, t); };
    input.m0 = [](Real ec) {
      constexpr Real low = 1.6, high = 1.0, lowEc = 0.0, highEc = 2.0;
      if (ec >= highEc)
        return high;
      if (ec <= lowEc)
        return low;
      const Real s = (ec - lowEc) / (highEc - lowEc);
      return (1 - s) * low + s * high;
    };
    input.dm0 = [](Real ec) {
      constexpr Real low = 1.6, high = 1.0, lowEc = 0.0, highEc = 2.0;
      if (ec <= lowEc || ec >= highEc)
        return Real(0);
      return (high - low) / (highEc - lowEc);
    };
    using PassiveEnergy = std::decay_t<decltype(input.passiveEnergy)>;
    typename PassiveEnergy::Parameters hp;
    hp.C0 = 1.9e3 * stiffness;
    hp.C1 = 1.1e-1;
    hp.C2 = 1.9e3 * stiffness;
    hp.C3 = 1.1e-1;
    input.passiveEnergy = PassiveEnergy(hp);
    return input;
  }


  // Labels of the Atrium meshes.
  constexpr Rodin::Geometry::Attribute wall = 4;
  constexpr Rodin::Geometry::Attribute mitral = 6;
  constexpr std::array<Rodin::Geometry::Attribute, 4> veins{1, 2, 3, 5};

  /// @brief Host data of the mesh kept by the drivers.
  struct FlowMesh
  {
      Rodin::Math::Vector<Real> lumpedVolume; ///< Lumped volume of a vertex.
      std::vector<char> interior; ///< 1 off the wall.
      std::vector<char> region;   ///< 1 in the sphere of the key region.
      std::vector<int> offsets, incident, cellVertices; ///< As FlowData, on the host.
      std::vector<Real> wallArea; ///< Area of the wall at a vertex, a third of its faces.
  };

  /**
   * @brief Fills the geometry of the flow and allocates its vertex data,
   *        indexed as the data of the grid functions: by the degree of
   *        freedom of the vertex in the scalar space, which is numbered by
   *        cell and is not the index of the vertex. The views that alias grid
   *        functions (viscosity, increment, extra0..2) are left to the driver.
   * @param nodal Receives the geometry and the work views.
   * @param host Mesh on the host, with its incidences computed.
   * @param qh Scalar P1 space. @param vh Vector P1 space.
   * @param scale Scale of the mesh coordinates to metres.
   * @param region Centre and radius of the key region, mesh units.
   * @param tracers Whether the tracers are carried.
   * @param scalarStress Whether tau_s is computed.
   * @param modes Conformation tensors of a vertex: more than one for PTT.
   * @return The host data, or nothing (with a message) on a mesh that is not
   *         an atrium.
   */
  template <class Mesh, class ScalarSpace, class VectorSpace>
  std::optional<FlowMesh> setupFlow(FlowData& nodal, const Mesh& host, const ScalarSpace& qh,
    const VectorSpace& vh, Real scale, const std::array<Real, 4>& region, bool tracers,
    bool scalarStress, int modes = 1)
  {
    using Rodin::Index;
    using Rodin::Geometry::Attribute;
    const size_t nodes = host.getVertexCount();
    const size_t cells = host.getCellCount();
    FlowMesh res;
    res.lumpedVolume = Rodin::Math::Vector<Real>::Zero(nodes);
    res.interior.assign(nodes, 1);
    res.region.assign(nodes, 0);
    std::vector<int> dof(nodes);
    {
      std::vector<char> taken(nodes, 0);
      for (size_t i = 0; i < nodes; ++i)
      {
        const auto& scalar = qh.getDOFs(0, i);
        const auto& vector = vh.getDOFs(0, i);
        const size_t d = static_cast<size_t>(scalar(0));
        bool valid = scalar.size() == 1 && vector.size() == 3 && d < nodes && !taken[d];
        for (size_t r = 0; valid && r < 3; ++r)
          valid = static_cast<size_t>(vector(r)) == d + r * nodes;
        if (!valid)
        {
          std::cerr << "Unexpected numbering of the P1 spaces at vertex " << i
                    << std::endl;
          return std::nullopt;
        }
        taken[d] = 1;
        dof[i] = static_cast<int>(d);
      }
    }
    std::vector<int> cv(4 * cells);
    std::vector<Real> x(3 * nodes);
    std::vector<int> offsets(nodes + 1, 0);
    for (size_t c = 0; c < cells; ++c)
    {
      const auto& key = host.getConnectivity().getPolytope(3, c);
      for (std::uint8_t a = 0; a < 4; ++a)
      {
        cv[4 * c + a] = dof[key(a)];
        ++offsets[dof[key(a)] + 1];
      }
    }
    for (size_t i = 0; i < nodes; ++i)
    {
      const auto X = host.getVertexCoordinates(i);
      for (size_t k = 0; k < 3; ++k)
        x[dof[i] + k * nodes] = X(k);
      offsets[i + 1] += offsets[i];
    }
    std::vector<int> incident(4 * cells);
    std::vector<int> next(offsets.begin(), offsets.end() - 1);
    for (size_t c = 0; c < cells; ++c)
    {
      Real e[3][3];
      for (int a = 1; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          e[a - 1][k] = x[cv[4 * c + a] + k * nodes] - x[cv[4 * c] + k * nodes];
      }
      const Real det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
        e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
        e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
      for (int a = 0; a < 4; ++a)
      {
        incident[next[cv[4 * c + a]]++] = static_cast<int>(c);
        res.lumpedVolume(cv[4 * c + a]) += std::abs(det) / 24;
      }
    }
    nodal.nodes = static_cast<int>(nodes);
    nodal.cells = static_cast<int>(cells);
    nodal.cellVertices = upload("Flow::cellVertices", cv.data(), cv.size());
    nodal.coordinates = upload("Flow::coordinates", x.data(), x.size());
    nodal.nodeOffsets =
      upload("Flow::nodeOffsets", offsets.data(), offsets.size());
    nodal.nodeCells =
      upload("Flow::nodeCells", incident.data(), incident.size());
    nodal.volume = upload("Flow::volume", res.lumpedVolume.data(), nodes);
    res.offsets = offsets;
    res.incident = incident;
    res.cellVertices = cv;
    // Cell across each face, for the walk of locateFeet(): faces are matched by
    // their sorted vertices; the unmatched ones are on the boundary.
    if (nodes >= (size_t(1) << 21))
    {
      std::cerr << "More than 2^21 vertices." << std::endl;
      return std::nullopt;
    }
    const auto faceKey = [](std::uint64_t a, std::uint64_t b, std::uint64_t c) {
      if (a > b)
        std::swap(a, b);
      if (b > c)
        std::swap(b, c);
      if (a > b)
        std::swap(a, b);
      return (a << 42) | (b << 21) | c;
    };
    std::vector<int> neighbours(4 * cells, -1);
    {
      std::unordered_map<std::uint64_t, int> open;
      open.reserve(2 * cells);
      for (size_t c = 0; c < cells; ++c)
      {
        for (int a = 0; a < 4; ++a)
        {
          const std::uint64_t key = faceKey(
            cv[4 * c + (a + 1) % 4], cv[4 * c + (a + 2) % 4], cv[4 * c + (a + 3) % 4]);
          const auto found = open.find(key);
          if (found == open.end())
            open.emplace(key, static_cast<int>(4 * c + a));
          else
          {
            neighbours[4 * c + a] = found->second / 4;
            neighbours[found->second] = static_cast<int>(c);
            open.erase(found);
          }
        }
      }
      for (Index f = 0; f < host.getFaceCount(); ++f)
      {
        if (!host.isBoundary(f))
          continue;
        const auto attribute = host.getAttribute(2, f);
        if (!attribute || *attribute == wall)
          continue;
        const auto& key = host.getConnectivity().getPolytope(2, f);
        const auto found = open.find(faceKey(dof[key(0)], dof[key(1)], dof[key(2)]));
        if (found != open.end())
          neighbours[found->second] = -2;
      }
    }
    nodal.cellNeighbours =
      upload("Flow::cellNeighbours", neighbours.data(), neighbours.size());
    // Normal of a boundary at its vertices: the dominant direction of the
    // sum of |f| n n^T over its faces at the vertex, which needs no
    // orientation of the faces.
    const auto vertexNormals = [&](auto&& selected, size_t& count) {
      std::vector<Real> spread(6 * nodes, 0);
      for (Index f = 0; f < host.getFaceCount(); ++f)
      {
        if (!host.isBoundary(f))
          continue;
        const auto attribute = host.getAttribute(2, f);
        if (!attribute || !selected(*attribute))
          continue;
        const auto& key = host.getConnectivity().getPolytope(2, f);
        Real a[3], b[3];
        for (int k = 0; k < 3; ++k)
        {
          a[k] = x[dof[key(1)] + k * nodes] - x[dof[key(0)] + k * nodes];
          b[k] = x[dof[key(2)] + k * nodes] - x[dof[key(0)] + k * nodes];
        }
        const Real n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
        const Real twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        if (!(twice > 0))
          continue;
        for (std::uint8_t c = 0; c < 3; ++c)
        {
          Real* t = &spread[6 * dof[key(c)]];
          t[0] += n[0] * n[0] / twice;
          t[1] += n[1] * n[1] / twice;
          t[2] += n[2] * n[2] / twice;
          t[3] += n[0] * n[1] / twice;
          t[4] += n[0] * n[2] / twice;
          t[5] += n[1] * n[2] / twice;
        }
      }
      std::vector<Real> normals(3 * nodes, 0);
      count = 0;
      for (size_t i = 0; i < nodes; ++i)
      {
        const Real* t = &spread[6 * i];
        if (!(t[0] + t[1] + t[2] > 0))
          continue;
        Tensor m, vectors;
        m.a[0][0] = t[0];
        m.a[1][1] = t[1];
        m.a[2][2] = t[2];
        m.a[0][1] = m.a[1][0] = t[3];
        m.a[0][2] = m.a[2][0] = t[4];
        m.a[1][2] = m.a[2][1] = t[5];
        Real values[3];
        eigen(m, values, vectors);
        const int k = values[0] >= values[1] && values[0] >= values[2]
          ? 0
          : (values[1] >= values[2] ? 1 : 2);
        for (int c = 0; c < 3; ++c)
          normals[i + c * nodes] = vectors.a[c][k];
        ++count;
      }
      return normals;
    };
    size_t wallNodes = 0, veinNodes = 0;
    const auto wallNormal =
      vertexNormals([&](Attribute attribute) { return attribute == wall; }, wallNodes);
    const auto veinNormal = vertexNormals(
      [&](Attribute attribute) {
        return std::find(veins.begin(), veins.end(), attribute) != veins.end();
      },
      veinNodes);
    nodal.wallNormal =
      upload("Flow::wallNormal", wallNormal.data(), wallNormal.size());
    for (size_t i = 0; i < nodes; ++i)
    {
      res.interior[i] = wallNormal[i] == 0 && wallNormal[i + nodes] == 0 &&
        wallNormal[i + 2 * nodes] == 0;
      Real r2 = 0;
      for (int k = 0; k < 3; ++k)
      {
        const Real dx = x[i + k * nodes] - scale * region[k];
        r2 += dx * dx;
      }
      res.region[i] = region[3] > 0 && r2 < scale * scale * region[3] * region[3];
    }
    nodal.veinNormal =
      upload("Flow::veinNormal", veinNormal.data(), veinNormal.size());
    res.wallArea.assign(nodes, 0);
    for (Index f = 0; f < host.getFaceCount(); ++f)
    {
      const auto attribute = host.getAttribute(2, f);
      if (!host.isBoundary(f) || !attribute || *attribute != wall)
        continue;
      const auto& key = host.getConnectivity().getPolytope(2, f);
      Real a[3], b[3];
      for (int k = 0; k < 3; ++k)
      {
        a[k] = x[dof[key(1)] + k * nodes] - x[dof[key(0)] + k * nodes];
        b[k] = x[dof[key(2)] + k * nodes] - x[dof[key(0)] + k * nodes];
      }
      const Real n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]};
      const Real twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      for (std::uint8_t c = 0; c < 3; ++c)
        res.wallArea[dof[key(c)]] += twice / 6;
    }
    nodal.psiComponents = 6 * modes;
    const size_t components = 6 * static_cast<size_t>(modes);
    nodal.psiIn = RealView("Flow::psiIn", components * nodes);
    nodal.sizeIn = RealView("Flow::sizeIn", nodes);
    if (tracers && region[3] > 0)
    {
      size_t inside = 0;
      for (size_t i = 0; i < nodes; ++i)
        inside += res.region[i] ? 1 : 0;
      std::cout << "[tracers] region: " << inside << " vertices" << std::endl;
    }
    if (tracers)
    {
      std::cout << "[tracers] wall vertices take the mean of their neighbours off the wall"
                << std::endl;
    }
    std::cout << "[mesh] wall vertices = " << wallNodes
              << "  vein vertices = " << veinNodes << std::endl;
    nodal.cellGradient = RealView("Flow::cellGradient", 10 * cells);
    nodal.velocity = RealView("Flow::velocity", 3 * nodes);
    nodal.previous = RealView("Flow::previous", 3 * nodes);
    nodal.next = RealView("Flow::next", 3 * nodes);
    nodal.gradient = RealView("Flow::gradient", 9 * nodes);
    nodal.shearRate = RealView("Flow::shearRate", nodes);
    nodal.sizeAdvected = RealView("Flow::sizeAdvected", nodes);
    nodal.psiAdvected = RealView("Flow::psiAdvected", components * nodes);
    nodal.sizePredicted = RealView("Flow::sizePredicted", nodes);
    nodal.psiPredicted = RealView("Flow::psiPredicted", components * nodes);
    nodal.relaxation = RealView("Flow::relaxation", nodes);
    nodal.size = RealView("Flow::size", nodes);
    nodal.psi = RealView("Flow::psi", components * nodes);
    nodal.trace = RealView("Flow::trace", nodes);
    nodal.stress = RealView("Flow::stress", nodes);
    nodal.polymer = RealView("Flow::polymer", 6 * nodes);
    nodal.footCell = IntView("Flow::footCell", nodes);
    nodal.footState = IntView("Flow::footState", nodes);
    nodal.footWeights = RealView("Flow::footWeights", 4 * nodes);
    if (tracers)
    {
      nodal.tracer = RealView("Flow::tracer", 3 * nodes);
      nodal.tracerAdvected = RealView("Flow::tracerAdvected", 3 * nodes);
      nodal.tracerIn = RealView("Flow::tracerIn", 3 * nodes);
    }
    if (tracers || scalarStress)
      nodal.scalarStress = RealView("Flow::scalarStress", nodes);
    return res;
  }
