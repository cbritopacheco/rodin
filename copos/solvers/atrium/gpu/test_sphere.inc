// A sphere for the tests of the wall of the atrium. Included after fsi/prestress.inc;
// needs <array> and <map>.

/// Sphere of radius R from an icosahedron split `levels` times, normals out.
static WallMesh sphere(Real R, int levels)
{
  const Real t = (1 + std::sqrt(5.0)) / 2;
  std::vector<std::array<Real, 3>> p = {
    {-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0}, {0, -1, t}, {0, 1, t},
    {0, -1, -t}, {0, 1, -t}, {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
  std::vector<std::array<int, 3>> f = {
    {0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
    {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8},
    {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
  for (int level = 0; level < levels; ++level)
  {
    std::map<std::pair<int, int>, int> middle;
    const auto mid = [&](int a, int b) {
      const auto key = std::minmax(a, b);
      const auto found = middle.find(key);
      if (found != middle.end())
        return found->second;
      p.push_back({(p[a][0] + p[b][0]) / 2, (p[a][1] + p[b][1]) / 2, (p[a][2] + p[b][2]) / 2});
      return middle[key] = static_cast<int>(p.size()) - 1;
    };
    std::vector<std::array<int, 3>> next;
    for (const auto& tri : f)
    {
      const int a = mid(tri[0], tri[1]), b = mid(tri[1], tri[2]), c = mid(tri[2], tri[0]);
      next.push_back({tri[0], a, c});
      next.push_back({tri[1], b, a});
      next.push_back({tri[2], c, b});
      next.push_back({a, b, c});
    }
    f = next;
  }
  WallMesh m;
  for (const auto& q : p)
  {
    const Real size = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    for (int k = 0; k < 3; ++k)
      m.x.push_back(R * q[k] / size);
  }
  for (const auto& tri : f)
    m.triangles.insert(m.triangles.end(), {tri[0], tri[1], tri[2]});
  m.clamped.assign(p.size(), 0);
  m.fiber.assign(3 * f.size(), 0);
  for (size_t k = 0; k < f.size(); ++k)
    m.fiber[3 * k] = 1; // overwritten by the tests that use fibres
  return m;
}
