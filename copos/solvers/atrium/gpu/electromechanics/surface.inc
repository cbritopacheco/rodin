  // The wall of the atrium as a surface, on the host: read from the labelled faces of a
  // MEDIT mesh of the blood or of the wall. Included verbatim by
  // AtriumElectromechanics.cpp and by test_electromechanics.cpp, after
  // fsi/prestress.inc.

  /// Labels of the faces of the meshes of the atrium.
  constexpr int endocardiumLabel = 4;
  constexpr int mitralLabel = 6;
  constexpr int epicardiumLabel = 7;

  /// @brief Faces of a mesh with their labels.
  struct LabelledFaces
  {
      std::vector<Real> x;       ///< Three per vertex.
      std::vector<int> vertices; ///< Of the faces, one after another.
      std::vector<int> sizes;    ///< Vertices of each face.
      std::vector<int> labels;
  };

  /**
   * @brief Reads the vertices, triangles and quadrilaterals of a MEDIT mesh in text.
   *        The cells, which the wall does not need, are skipped.
   * @param path Mesh. @param scale Of its coordinates to metres.
   */
  inline LabelledFaces readFaces(const std::string& path, Real scale)
  {
    std::ifstream in(path);
    if (!in)
      throw std::runtime_error("Cannot open the mesh " + path + ".");
    const auto fail = [&](const std::string& what) {
      throw std::runtime_error(path + ": " + what);
    };
    LabelledFaces m;
    const auto count = [&]() {
      long n = -1;
      if (!(in >> n) || n < 0)
        fail("a section without its number of entries.");
      return static_cast<size_t>(n);
    };
    const auto readFaceSection = [&](int corners) {
      const size_t n = count();
      for (size_t f = 0; f < n; ++f)
      {
        for (int a = 0; a <= corners; ++a)
        {
          int value = 0;
          if (!(in >> value))
            fail("a face is not complete.");
          (a < corners ? m.vertices : m.labels).push_back(a < corners ? value - 1 : value);
        }
        m.sizes.push_back(corners);
      }
    };
    std::string word;
    while (in >> word && word != "End")
    {
      if (word == "Dimension")
      {
        int dimension = 0;
        if (!(in >> dimension) || dimension != 3)
          fail("the mesh is not of three dimensions.");
      }
      else if (word == "Vertices")
      {
        const size_t n = count();
        m.x.resize(3 * n);
        for (size_t v = 0; v < n; ++v)
        {
          Real label = 0;
          if (!(in >> m.x[3 * v] >> m.x[3 * v + 1] >> m.x[3 * v + 2] >> label))
            fail("a vertex is not complete.");
          for (int k = 0; k < 3; ++k)
            m.x[3 * v + k] *= scale;
        }
      }
      else if (word == "Triangles")
        readFaceSection(3);
      else if (word == "Quadrilaterals")
        readFaceSection(4);
      // Another word, or a number of a section that is not read, is passed over.
    }
    if (m.x.empty() || m.sizes.empty())
      fail("no vertices or no faces (a Git LFS pointer or a binary mesh?).");
    for (const int v : m.vertices)
    {
      if (v < 0 || 3 * static_cast<size_t>(v) >= m.x.size())
        fail("a face has a vertex that the mesh does not have.");
    }
    return m;
  }

  /// @brief The wall of a cavity whose openings are closed with cones.
  struct CavityWall
  {
      WallMesh surface;           ///< Clamped at the veins; its fibres are not set.
      std::vector<char> ring;     ///< 1 at the vertices of the mitral ring.
      std::vector<int> rim;       ///< Edges of the openings: two vertices each, in the
                                  ///< sense of their triangle.
      std::vector<Real> apex;     ///< Fixed vertex of the cone of each edge.
      std::vector<Real> rimLength; ///< Of the mitral ring, lumped at its vertices.
      size_t veins = 0;
      std::array<Real, 3> ringNormal{0, 0, 0}; ///< Mean normal of the mitral ring, out.
      std::vector<int> source;    ///< Vertex of the file of each vertex.
  };

  /// @brief Volume of a cavity with its openings closed (m^3).
  inline Real cavityVolume(const CavityWall& w)
  {
    const auto& x = w.surface.x;
    const auto product = [](const Real* a, const Real* b, const Real* c) {
      Real n[3];
      crossProduct(b, c, n);
      return dotProduct(a, n) / 6;
    };
    Real sum = 0;
    const auto& t = w.surface.triangles;
    for (size_t e = 0; e < t.size(); e += 3)
      sum += product(&x[3 * t[e]], &x[3 * t[e + 1]], &x[3 * t[e + 2]]);
    for (size_t e = 0; 2 * e < w.rim.size(); ++e)
      sum += product(&w.apex[3 * e], &x[3 * w.rim[2 * e + 1]], &x[3 * w.rim[2 * e]]);
    return sum;
  }

  /**
   * @brief Takes the wall of the cavity from the faces of a mesh: the triangles of
   *        label 4, with their normals away from the blood, and the edges where they
   *        end, which belong to a vein or to the mitral ring by the faces beyond them.
   */
  inline CavityWall makeCavityWall(const LabelledFaces& faces)
  {
    const size_t all = faces.x.size() / 3;
    CavityWall w;
    WallMesh& m = w.surface;
    std::vector<char> mitral(all, 0), vein(all, 0);
    std::vector<int> local(all, -1);
    for (size_t f = 0, start = 0; f < faces.sizes.size(); start += faces.sizes[f], ++f)
    {
      const int label = faces.labels[f];
      if (label == endocardiumLabel && faces.sizes[f] == 3)
      {
        for (int a = 0; a < 3; ++a)
        {
          const int v = faces.vertices[start + a];
          if (local[v] < 0)
          {
            local[v] = static_cast<int>(w.source.size());
            w.source.push_back(v);
            m.x.insert(m.x.end(), &faces.x[3 * v], &faces.x[3 * v] + 3);
          }
          m.triangles.push_back(local[v]);
        }
      }
      else if (label != endocardiumLabel && label != epicardiumLabel)
      {
        for (int a = 0; a < faces.sizes[f]; ++a)
          (label == mitralLabel ? mitral : vein)[faces.vertices[start + a]] = 1;
      }
    }
    const size_t nv = m.vertexCount(), nt = m.triangleCount();
    if (nt == 0)
      throw std::runtime_error("The mesh has no triangles of label 4, the wall.");

    // The triangles of an edge, to give all of them the same side.
    std::map<std::pair<int, int>, std::vector<int>> edges;
    for (size_t t = 0; t < nt; ++t)
    {
      for (int a = 0; a < 3; ++a)
        edges[std::minmax(m.triangles[3 * t + a], m.triangles[3 * t + (a + 1) % 3])]
          .push_back(static_cast<int>(t));
    }
    const auto follows = [&](int t, int a, int b) {
      for (int k = 0; k < 3; ++k)
      {
        if (m.triangles[3 * t + k] == a && m.triangles[3 * t + (k + 1) % 3] == b)
          return true;
      }
      return false;
    };
    std::vector<char> done(nt, 0);
    std::vector<int> pending{0};
    done[0] = 1;
    size_t reached = 0;
    while (!pending.empty())
    {
      const int t = pending.back();
      pending.pop_back();
      ++reached;
      for (int a = 0; a < 3; ++a)
      {
        const int i = m.triangles[3 * t + a], j = m.triangles[3 * t + (a + 1) % 3];
        const auto& pair = edges[std::minmax(i, j)];
        if (pair.size() > 2)
          throw std::runtime_error("An edge of the wall has more than two triangles.");
        for (const int n : pair)
        {
          if (done[n])
            continue;
          if (follows(n, i, j))
            std::swap(m.triangles[3 * n + 1], m.triangles[3 * n + 2]);
          done[n] = 1;
          pending.push_back(n);
        }
      }
    }
    if (reached != nt)
      throw std::runtime_error("The wall is not one connected surface.");

    // The openings: the loops of the edges with one triangle.
    std::map<int, int> next; // of a vertex of a rim, along its triangle
    for (size_t t = 0; t < nt; ++t)
    {
      for (int a = 0; a < 3; ++a)
      {
        const int i = m.triangles[3 * t + a], j = m.triangles[3 * t + (a + 1) % 3];
        if (edges[std::minmax(i, j)].size() == 1 && !next.emplace(i, j).second)
          throw std::runtime_error("Two openings of the wall share a vertex.");
      }
    }
    w.ring.assign(nv, 0);
    m.clamped.assign(nv, 0);
    w.rimLength.assign(nv, 0);
    std::map<int, char> visited;
    size_t rings = 0;
    for (const auto& [start, unused] : next)
    {
      if (visited[start])
        continue;
      std::vector<int> loop;
      for (int v = start; !visited[v]; v = next.at(v))
      {
        visited[v] = 1;
        loop.push_back(v);
      }
      size_t ofMitral = 0, ofVein = 0;
      Real centre[3] = {0, 0, 0};
      for (const int v : loop)
      {
        ofMitral += mitral[w.source[v]] ? 1 : 0;
        ofVein += vein[w.source[v]] ? 1 : 0;
        for (int k = 0; k < 3; ++k)
          centre[k] += m.x[3 * v + k] / static_cast<Real>(loop.size());
      }
      if (ofMitral + ofVein == 0)
      {
        throw std::runtime_error("The wall has a hole of " + std::to_string(loop.size()) +
          " edges at " + std::to_string(centre[0]) + ", " + std::to_string(centre[1]) +
          ", " + std::to_string(centre[2]) + " m, without faces of a vein (1, 2, 3, 5) or of "
          "the mitral ring (6) beyond it.");
      }
      const bool isRing = ofMitral > ofVein;
      w.veins += isRing ? 0 : 1;
      rings += isRing ? 1 : 0;
      for (const int v : loop)
      {
        const int to = next.at(v);
        w.rim.insert(w.rim.end(), {v, to});
        w.apex.insert(w.apex.end(), centre, centre + 3);
        (isRing ? w.ring : m.clamped)[v] = 1;
        if (!isRing)
          continue;
        const Real a[3] = {m.x[3 * v] - centre[0], m.x[3 * v + 1] - centre[1],
          m.x[3 * v + 2] - centre[2]};
        const Real b[3] = {m.x[3 * to] - centre[0], m.x[3 * to + 1] - centre[1],
          m.x[3 * to + 2] - centre[2]};
        Real n[3], length = 0;
        crossProduct(b, a, n);
        for (int k = 0; k < 3; ++k)
        {
          w.ringNormal[k] += n[k];
          length += (b[k] - a[k]) * (b[k] - a[k]);
        }
        w.rimLength[v] += std::sqrt(length) / 2;
        w.rimLength[to] += std::sqrt(length) / 2;
      }
    }
    if (rings != 1)
      throw std::runtime_error("The wall has " + std::to_string(rings) +
        " mitral rings: the faces beyond one of its openings need the label 6.");
    // Outwards: a positive volume.
    if (cavityVolume(w) < 0)
    {
      for (size_t t = 0; t < nt; ++t)
        std::swap(m.triangles[3 * t + 1], m.triangles[3 * t + 2]);
      for (size_t e = 0; e < w.rim.size(); e += 2)
        std::swap(w.rim[e], w.rim[e + 1]);
      for (Real& n : w.ringNormal)
        n = -n;
    }
    const Real size = std::sqrt(dotProduct(w.ringNormal.data(), w.ringNormal.data()));
    for (Real& n : w.ringNormal)
      n /= size;
    return w;
  }

  /// @brief Splits every triangle into four with the midpoints of its edges. The vertices
  ///        keep their numbers and the parts the fibre of their triangle.
  inline WallMesh refineSurface(const WallMesh& m)
  {
    WallMesh fine;
    fine.x = m.x;
    std::map<std::pair<int, int>, int> middle;
    const auto between = [&](int a, int b) {
      const auto [found, added] =
        middle.try_emplace(std::minmax(a, b), static_cast<int>(fine.vertexCount()));
      if (added)
      {
        for (int k = 0; k < 3; ++k)
          fine.x.push_back((m.x[3 * a + k] + m.x[3 * b + k]) / 2);
      }
      return found->second;
    };
    for (size_t t = 0; t < m.triangleCount(); ++t)
    {
      const int* v = &m.triangles[3 * t];
      const int e[3] = {between(v[0], v[1]), between(v[1], v[2]), between(v[2], v[0])};
      fine.triangles.insert(fine.triangles.end(),
        {v[0], e[0], e[2], v[1], e[1], e[0], v[2], e[2], e[1], e[0], e[1], e[2]});
      for (int part = 0; part < 4; ++part)
        fine.fiber.insert(fine.fiber.end(), &m.fiber[3 * t], &m.fiber[3 * t] + 3);
    }
    fine.clamped.assign(fine.vertexCount(), 0);
    return fine;
  }
