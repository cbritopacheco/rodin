  // Files of the electromechanical wall: one VTK surface per frame (.vtp, binary) and the
  // list of them with their times (.pvd), which ParaView opens. Included verbatim by
  // AtriumElectromechanics.cpp.

  /// @brief Writes the surface of the wall with its fields.
  class SurfaceWriter
  {
    public:
      /// @brief A field and its number of components.
      struct Field
      {
        std::string name;
        int components;
        std::vector<Real> values;
      };

      /// @param name Of the files, without extension. @param triangles Of the surface.
      SurfaceWriter(const std::string& name, const std::vector<int>& triangles)
        : m_name(name),
          m_triangles(triangles)
      {}

      /**
       * @brief Writes a frame.
       * @param time Of the frame (s). @param positions Three per vertex (m).
       * @param points Fields by vertex. @param cells Fields by triangle.
       */
      void write(Real time, const std::vector<Real>& positions,
        const std::vector<Field>& points, const std::vector<Field>& cells)
      {
        char number[16];
        std::snprintf(number, sizeof(number), "_%05zu.vtp", m_frames.size());
        const std::string path = m_name + number;
        std::ofstream out(path, std::ios::binary);
        const size_t count = m_triangles.size() / 3;
        std::string data;
        const auto append = [&](const void* values, size_t bytes) {
          const std::uint32_t size = static_cast<std::uint32_t>(bytes);
          data.append(reinterpret_cast<const char*>(&size), sizeof(size));
          data.append(static_cast<const char*>(values), bytes);
        };
        const auto array = [&](const std::string& name, const char* type, int components,
                             const void* values, size_t bytes) {
          out << "<DataArray type=\"" << type << "\" Name=\"" << name
              << "\" NumberOfComponents=\"" << components
              << "\" format=\"appended\" offset=\"" << data.size() << "\"/>\n";
          append(values, bytes);
        };
        const auto reals = [&](const Field& field) {
          const std::vector<float> values(field.values.begin(), field.values.end());
          array(field.name, "Float32", field.components, values.data(),
            values.size() * sizeof(float));
        };
        out << "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" "
               "byte_order=\"LittleEndian\" header_type=\"UInt32\">\n<PolyData>\n"
            << "<Piece NumberOfPoints=\"" << positions.size() / 3
            << "\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\" "
               "NumberOfPolys=\"" << count << "\">\n<Points>\n";
        reals({"position", 3, positions});
        out << "</Points>\n<Polys>\n";
        const std::vector<std::int32_t> corners(m_triangles.begin(), m_triangles.end());
        std::vector<std::int32_t> ends(count);
        for (size_t t = 0; t < count; ++t)
          ends[t] = static_cast<std::int32_t>(3 * t + 3);
        array("connectivity", "Int32", 1, corners.data(), corners.size() * sizeof(ends[0]));
        array("offsets", "Int32", 1, ends.data(), ends.size() * sizeof(ends[0]));
        out << "</Polys>\n<PointData>\n";
        for (const Field& field : points)
          reals(field);
        out << "</PointData>\n<CellData>\n";
        for (const Field& field : cells)
          reals(field);
        out << "</CellData>\n</Piece>\n</PolyData>\n<AppendedData encoding=\"raw\">\n_"
            << data << "\n</AppendedData>\n</VTKFile>\n";
        if (!out)
          throw std::runtime_error("Cannot write " + path + ".");
        m_frames.emplace_back(time, path.substr(path.find_last_of('/') + 1));
        std::ofstream list(m_name + ".pvd");
        list << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"1.0\">\n"
                "<Collection>\n";
        for (const auto& [when, file] : m_frames)
          list << "<DataSet timestep=\"" << when << "\" file=\"" << file << "\"/>\n";
        list << "</Collection>\n</VTKFile>\n";
      }

    private:
      const std::string m_name;
      const std::vector<int> m_triangles;
      std::vector<std::pair<Real, std::string>> m_frames;
  };
