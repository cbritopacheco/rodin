/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string_view>

#include "XDMF.h"
#include "HDF5.h"
#include "Rodin/Alert/Exception.h"
#include "Rodin/Alert/MemberFunctionException.h"

#ifdef RODIN_USE_MPI
#include <mpi.h>
#include <array>
#endif

namespace Rodin::IO
{
  /**
   * @brief Escapes XML text and attribute values without changing filesystem names.
   * @param value Unescaped UTF-8 name or HDF5 filename.
   * @returns XML representation preserving the original decoded string.
   */
  static std::string escapeXML(const std::string& value)
  {
    std::string result;
    result.reserve(value.size());
    for (const char character : value)
    {
      switch (character)
      {
        case '&':
          result += "&amp;";
          break;
        case '<':
          result += "&lt;";
          break;
        case '>':
          result += "&gt;";
          break;
        case '"':
          result += "&quot;";
          break;
        case '\'':
          result += "&apos;";
          break;
        default:
          result += character;
          break;
      }
    }
    return result;
  }

  /**
   * @brief Formats an index with leading zeros.
   * @param index Degree-of-freedom index.
   * @param width Minimum number of decimal digits.
   * @returns Decimal index padded to at least the requested width.
   */

  static std::string padIndex(size_t index, size_t width)
  {
    std::ostringstream oss;
    oss << std::setw(static_cast<int>(width)) << std::setfill('0') << index;
    return oss.str();
  }

  /**
   * @brief Formats the optional MPI rank suffix.
   * @param rank Rank identifier; an empty string omits the rank suffix.
   * @returns An empty string for an empty rank, otherwise the rank prefixed by .r.
   */

  static std::string makeRankSuffix(const std::string& rank)
  {
    return rank.empty() ? std::string() : ".r" + rank;
  }

  /**
   * @brief Expands XDMF filename placeholders and normalizes separators.
   * @param pattern Filename pattern containing named placeholders.
   * @param stem Value replacing the stem placeholder.
   * @param grid Value replacing the grid placeholder.
   * @param name Value replacing the name placeholder.
   * @param index Value replacing the index placeholder.
   * @param rank Rank identifier; an empty string omits the rank suffix.
   * @returns Expanded filename with separators introduced by empty placeholders normalized.
   */

  static std::string expandPattern(const std::string& pattern, const std::string& stem,
    const std::string& grid, const std::string& name, const std::string& index,
    const std::string& rank = "")
  {
    std::string result = pattern;

    auto replace = [&](const std::string& placeholder, const std::string& value) {
      for (std::string::size_type pos = 0;;)
      {
        pos = result.find(placeholder, pos);
        if (pos == std::string::npos)
          break;
        result.replace(pos, placeholder.size(), value);
        pos += value.size();
      }
    };

    replace("{stem}", stem);
    replace("{grid}", grid);
    replace("{name}", name);
    replace("{index}", index);
    replace("{rank}", rank);
    replace("{rank_suffix}", makeRankSuffix(rank));

    // Normalize repeated separators introduced by empty placeholders.
    while (result.find("..") != std::string::npos)
      result.replace(result.find(".."), 2, ".");

    while (result.find("/./") != std::string::npos)
      result.replace(result.find("/./"), 3, "/");

    while (result.find("//") != std::string::npos)
      result.replace(result.find("//"), 2, "/");

    // Remove a remaining dot just before ".h5"
    const auto dotExt = result.find(".h5");
    if (dotExt != std::string::npos && dotExt > 0 && result[dotExt - 1] == '.')
      result.erase(dotExt - 1, 1);

    if (!result.empty() && result.back() == '.')
      result.pop_back();

    return result;
  }

  /**
   * @brief Writes the XDMF XML declaration and root opening tag.
   * @param os Output stream receiving the formatted data.
   */

  static void writeXMLHeader(std::ostream& os)
  {
    os << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
    os << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n";
    os << "<Xdmf Version=\"3.0\" xmlns:xi=\"http://www.w3.org/2001/XInclude\">\n";
  }

  /**
   * @brief Writes the XDMF root closing tag.
   * @param os Output stream receiving the formatted data.
   */

  static void writeXMLFooter(std::ostream& os)
  {
    os << "</Xdmf>\n";
  }

  /**
   * @brief Constructs indentation for an XML nesting level.
   * @param level Indentation level, with two spaces per level.
   * @returns A string containing two spaces per nesting level.
   */

  static std::string indent(size_t level)
  {
    return std::string(level * 2, ' ');
  }

  /**
   * @brief Selects the XDMF coordinate-layout name.
   * @param sdim Spatial coordinate dimension, from one to three.
   * @returns X, XY, or XYZ for spatial dimensions one, two, or three.
   */

  static const char* getGeometryType(size_t sdim)
  {
    switch (sdim)
    {
      case 1:
        return "X";
      case 2:
        return "XY";
      case 3:
        return "XYZ";
      default:
        Alert::Exception() << "Unsupported space dimension for XDMF geometry: " << sdim
                           << Alert::Raise;
    }
    assert(false);
    return nullptr;
  }

  /**
   * @brief Constructs a grid-piece name for an MPI rank.
   * @param gridName Grid name, possibly empty.
   * @param rank MPI rank identifying the grid piece.
   * @returns Grid name followed by _r and the rank, or r and the rank when the grid name is empty.
   */

  static std::string makeGridPieceName(const std::string& gridName, size_t rank)
  {
    if (gridName.empty())
      return "r" + std::to_string(rank);
    return gridName + "_r" + std::to_string(rank);
  }

  // ---- XDMF::Grid ----------------------------------------------------------

  XDMF::Grid::Grid(XDMF& owner, size_t index)
    : m_owner(&owner),
      m_index(index)
  {
    if (index >= owner.m_grids.size())
    {
      Alert::MemberFunctionException(*this, __func__)
        << "XDMF grid index " << index << " is not registered." << Alert::Raise;
    }
  }

  std::string_view XDMF::Grid::getName() const noexcept
  {
    return m_owner->m_grids[m_index].name;
  }

  XDMF::Grid& XDMF::Grid::setOptions(const GridOptions& options)
  {
    auto& gr = m_owner->m_grids[m_index];
    gr.options = options;
    gr.xml.clear();
    gr.serialized = 0;
    m_owner->m_flushed.rewrite = true;
    return *this;
  }

  const XDMF::GridOptions& XDMF::Grid::getOptions() const noexcept
  {
    return m_owner->m_grids[m_index].options;
  }

  bool XDMF::Grid::hasMesh() const noexcept
  {
    return m_owner->m_grids[m_index].sourceMesh != nullptr;
  }

  size_t XDMF::Grid::getAttributeCount() const noexcept
  {
    return m_owner->m_grids[m_index].attributes.size();
  }

  XDMF::Grid& XDMF::Grid::reset()
  {
    auto& gr = m_owner->m_grids[m_index];
    gr.mesh = nullptr;
    gr.mirror = nullptr;
    gr.mirrorMesh.reset();
    gr.sourceMesh = nullptr;
    gr.options = GridOptions{};
    gr.staticMeshWritten = false;
    gr.staticMeshFile.clear();
    gr.attributes.clear();
    gr.snapshots.clear();
    gr.xml.clear();
    gr.serialized = 0;
    m_owner->m_flushed.rewrite = true;
    return *this;
  }

  XDMF::Grid& XDMF::Grid::clear()
  {
    m_owner->m_grids[m_index].attributes.clear();
    return *this;
  }

  // ---- XDMF ----------------------------------------------------------------

  XDMF::XDMF(const boost::filesystem::path& stem)
    : m_stem(stem)
  {}

#ifdef RODIN_USE_MPI
  XDMF::XDMF(MPI_Comm comm, const boost::filesystem::path& stem, size_t rootRank)
    : m_stem(stem),
      m_distributed(true),
      m_rootRank(rootRank),
      m_comm(comm)
  {
    int rank = 0, numRanks = 0;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &numRanks);
    m_rank = static_cast<size_t>(rank);
    m_numRanks = static_cast<size_t>(numRanks);

    // Use {rank_suffix} so that the same expansion logic can omit the rank
    // cleanly when rank == "".
    m_patterns.staticMesh = "{stem}.{grid}{rank_suffix}.mesh.h5";
    m_patterns.transientMesh = "{stem}.{grid}{rank_suffix}.mesh.{index}.h5";
    m_patterns.attribute = "{stem}.{grid}.{name}{rank_suffix}.{index}.h5";
    m_patterns.staticAttribute = "{stem}.{grid}.{name}{rank_suffix}.h5";
  }
#endif

  const boost::filesystem::path& XDMF::getStem() const noexcept
  {
    return m_stem;
  }

  XDMF& XDMF::setFilePatterns(const FilePatterns& patterns)
  {
    m_patterns = patterns;
    for (auto& gr : m_grids)
    {
      gr.xml.clear();
      gr.serialized = 0;
    }
    m_flushed.rewrite = true;
    return *this;
  }

  const XDMF::FilePatterns& XDMF::getFilePatterns() const noexcept
  {
    return m_patterns;
  }

  XDMF& XDMF::setPadding(size_t digits)
  {
    m_padding = digits;
    for (auto& gr : m_grids)
    {
      gr.xml.clear();
      gr.serialized = 0;
    }
    m_flushed.rewrite = true;
    return *this;
  }

  size_t XDMF::getPadding() const noexcept
  {
    return m_padding;
  }

  XDMF::Grid XDMF::grid()
  {
    return grid("");
  }

  XDMF::Grid XDMF::grid(const std::string& name)
  {
    for (size_t i = 0; i < m_grids.size(); ++i)
    {
      if (m_grids[i].name == name)
        return Grid(*this, i);
    }

    m_grids.push_back(GridRecord{});
    m_grids.back().name = name;
    return Grid(*this, m_grids.size() - 1);
  }

  XDMF& XDMF::setOptions(const GridOptions& options)
  {
    grid().setOptions(options);
    return *this;
  }

  XDMF& XDMF::write()
  {
    return write(static_cast<Real>(m_snapshotCount));
  }

  XDMF::Grid& XDMF::Grid::write(Real time)
  {
    auto& grid = m_owner->m_grids[m_index];
    m_owner->writeGrid(m_index, time, grid.snapshots.size());
    m_owner->m_snapshotCount = std::max(m_owner->m_snapshotCount, grid.snapshots.size());
    return *this;
  }

  XDMF::Grid& XDMF::Grid::add(
    const std::string& name, size_t dimension, NodeSampler sample, AttributePolicy policy)
  {
    auto& grid = m_owner->m_grids[m_index];
    if (!grid.sourceMesh || dimension == 0 || !sample)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Indexed nodal output requires a mesh, positive dimension and a sampler."
        << Alert::Raise;
    }
    for (const auto& attribute : grid.attributes)
    {
      if (attribute.name == name)
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Duplicate XDMF attribute name \"" << name << "\"." << Alert::Raise;
      }
    }
    AttributeRecord attribute;
    attribute.name = name;
    attribute.sourceMesh = grid.sourceMesh;
    attribute.dimension = dimension;
    attribute.policy = policy;
    attribute.write = [owner = m_owner, index = m_index, dimension,
                        sample = std::move(sample)](
                        const boost::filesystem::path& path, Center) {
      HDF5::writeXDMFNodeAttribute(path,
        HDF5::getXDMFVisualizationVertexCount(*owner->m_grids[index].mesh), dimension,
        sample);
    };
    grid.attributes.push_back(std::move(attribute));
    return *this;
  }

  XDMF& XDMF::write(Real time)
  {
    if (m_closed)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Cannot write to a closed XDMF writer." << Alert::Raise;
    }
    for (size_t index = 0; index < m_grids.size(); ++index)
      writeGrid(index, time, m_snapshotCount);
    ++m_snapshotCount;
    return *this;
  }

  void XDMF::writeGrid(size_t gridIndex, Real time, size_t snapshotIndex)
  {
    if (m_closed)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Cannot write to a closed XDMF writer." << Alert::Raise;
    }
    const std::string stemStr = m_stem.filename().string();
    const std::string indexStr = padIndex(snapshotIndex, m_padding);
    const std::string rankStr = m_distributed ? std::to_string(m_rank) : std::string();
    auto& gr = m_grids[gridIndex];
    // A transient device mesh may have moved since the last snapshot.
    if (gr.mirror && (!gr.mirrorMesh || gr.options.meshPolicy == MeshPolicy::Transient))
    {
      gr.mirrorMesh = gr.mirror();
      gr.mesh = gr.mirrorMesh.get();
    }
    if (!gr.mesh)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Grid \"" << gr.name << "\" has no mesh set." << Alert::Raise;
    }

    const auto& patterns = gr.options.patterns ? *gr.options.patterns : m_patterns;
    SnapshotRecord snapshot;
    snapshot.time = time;
    snapshot.vertexCount = HDF5::getXDMFVisualizationVertexCount(*gr.mesh);
    // In distributed (per-rank) mode, the rank's mesh is its shard.
    // The XDMF cell stream emits only OWNED cells (ghosts belong to
    // some other rank), so the cell count exposed in the XML must
    // match.
    snapshot.cellCount = HDF5::getXDMFRenderedCellCount(*gr.mesh);
    snapshot.meshDimension = gr.mesh->getDimension();
    snapshot.spaceDimension = gr.mesh->getSpaceDimension();
    const auto topologyLayout = HDF5::getXDMFTopologyLayout(*gr.mesh, !m_distributed);
    snapshot.topologySize = topologyLayout.entryCount;
    snapshot.topologyIsUniform = topologyLayout.isUniform;
    snapshot.topologyType = topologyLayout.topologyType;
    snapshot.topologyRows = topologyLayout.rowCount;
    snapshot.topologyColumns = topologyLayout.columnCount;

    gatherPieceMeta(snapshot);

    if (gr.options.meshPolicy == MeshPolicy::Static)
    {
      if (!gr.staticMeshWritten)
      {
        const auto meshFile =
          expandPattern(patterns.staticMesh, stemStr, gr.name, "", "", rankStr);
        const auto meshPath = m_stem.parent_path() / meshFile;

        HDF5::writeXDMFMesh(meshPath, *gr.mesh, !m_distributed);

        gr.staticMeshFile = meshFile;
        gr.staticMeshWritten = true;
      }

      snapshot.meshFile = gr.staticMeshFile;
    }
    else
    {
      const auto meshFile =
        expandPattern(patterns.transientMesh, stemStr, gr.name, "", indexStr, rankStr);
      const auto meshPath = m_stem.parent_path() / meshFile;

      HDF5::writeXDMFMesh(meshPath, *gr.mesh, !m_distributed);

      snapshot.meshFile = meshFile;
    }

    if (gr.options.exportMeshAttribute)
    {
      SnapshotRecord::MeshAttributeRecord meshAttr;
      meshAttr.name = "Attribute";
      meshAttr.center = Center::Cell;
      meshAttr.topologicalDimension = snapshot.meshDimension;
      snapshot.meshAttributes.push_back(std::move(meshAttr));
    }

    snapshot.attributes.clear();
    snapshot.attributes.reserve(gr.attributes.size());

    for (auto& attr : gr.attributes)
    {
      SnapshotRecord::AttributeRecord snapAttr;
      snapAttr.name = attr.name;
      snapAttr.center = attr.center;
      snapAttr.dimension = attr.dimension;
      snapAttr.rows = attr.rows;
      snapAttr.columns = attr.columns;

      if (attr.policy == AttributePolicy::Static)
      {
        if (!attr.staticWritten)
        {
          const auto attrFile = expandPattern(
            patterns.staticAttribute, stemStr, gr.name, attr.name, "", rankStr);
          const auto attrPath = m_stem.parent_path() / attrFile;

          attr.write(attrPath, attr.center);

          attr.staticFile = attrFile;
          attr.staticWritten = true;
        }

        snapAttr.file = attr.staticFile;
        snapAttr.isStatic = true;
      }
      else
      {
        const auto attrFile = expandPattern(
          patterns.attribute, stemStr, gr.name, attr.name, indexStr, rankStr);
        const auto attrPath = m_stem.parent_path() / attrFile;

        attr.write(attrPath, attr.center);

        snapAttr.file = attrFile;
        snapAttr.isStatic = false;
      }

      snapshot.attributes.push_back(std::move(snapAttr));
    }

    gr.snapshots.push_back(std::move(snapshot));
  }

  void XDMF::writeUniformGrid(std::ostream& os, const std::string& gridName,
    const SnapshotRecord& snap, size_t bi) const
  {
    const auto meshH5 = snap.meshFile.string();

    os << indent(bi) << "<Grid Name=\"" << escapeXML(gridName)
       << "\" GridType=\"Uniform\">\n";
    os << indent(bi + 1) << "<Time Value=\"" << snap.time << "\" />\n";

    os << indent(bi + 1) << "<Topology TopologyType=\"" << snap.topologyType
       << "\" NumberOfElements=\"" << snap.cellCount << "\">\n";
    // Precision="8" is required here because the HDF5 topology dataset is U64.
    // Without Precision, some XDMF readers may assume 32-bit UInt and misread
    // the dataset.
    os << indent(bi + 2)
       << "<DataItem Format=\"HDF\" NumberType=\"UInt\" Precision=\"8\" Dimensions=\"";
    if (snap.topologyIsUniform)
      os << snap.topologyRows << " " << snap.topologyColumns;
    else
      os << snap.topologySize;
    os << "\">" << escapeXML(meshH5) << ":" << HDF5::Path::MeshXDMFTopology
       << "</DataItem>\n";
    os << indent(bi + 1) << "</Topology>\n";

    os << indent(bi + 1) << "<Geometry GeometryType=\""
       << getGeometryType(snap.spaceDimension) << "\">\n";
    os << indent(bi + 2)
       << "<DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"8\" Dimensions=\""
       << snap.vertexCount << " " << snap.spaceDimension << "\">" << escapeXML(meshH5)
       << ":" << HDF5::Path::MeshGeometryVertices << "</DataItem>\n";
    os << indent(bi + 1) << "</Geometry>\n";

    for (const auto& attr : snap.meshAttributes)
    {
      const char* centerStr = (attr.center == Center::Node) ? "Node" : "Cell";
      std::ostringstream dimStr;
      dimStr << ((attr.center == Center::Node) ? snap.vertexCount : snap.cellCount);

      os << indent(bi + 1) << "<Attribute Name=\"" << escapeXML(attr.name)
         << "\" AttributeType=\"Scalar\" Center=\"" << centerStr << "\">\n";
      // Same reason as topology: the mesh attribute is stored as U64 in HDF5.
      os << indent(bi + 2)
         << "<DataItem Format=\"HDF\" NumberType=\"UInt\" Precision=\"8\" Dimensions=\""
         << dimStr.str() << "\">" << escapeXML(meshH5) << ":"
         << HDF5::attributePath(attr.topologicalDimension) << "</DataItem>\n";
      os << indent(bi + 1) << "</Attribute>\n";
    }

    for (const auto& attr : snap.attributes)
    {
      const auto attrH5 = attr.file.string();
      const char* centerStr = (attr.center == Center::Node) ? "Node" : "Cell";
      const char* attrType = attr.rows
        ? (attr.rows == 3 && attr.columns == 3 ? "Tensor" : "Matrix")
        : ((attr.dimension == 1) ? "Scalar" : "Vector");

      std::ostringstream dimStr;
      const size_t count =
        (attr.center == Center::Node) ? snap.vertexCount : snap.cellCount;
      if (attr.rows)
        dimStr << count << " " << attr.rows << " " << attr.columns;
      else if (attr.dimension == 1)
        dimStr << count;
      else
        dimStr << count << " " << attr.dimension;

      os << indent(bi + 1) << "<Attribute Name=\"" << escapeXML(attr.name)
         << "\" AttributeType=\"" << attrType << "\" Center=\"" << centerStr << "\">\n";
      os << indent(bi + 2)
         << "<DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"8\" Dimensions=\""
         << dimStr.str() << "\">" << escapeXML(attrH5) << ":"
         << HDF5::Path::GridFunctionValuesData << "</DataItem>\n";
      os << indent(bi + 1) << "</Attribute>\n";
    }

    os << indent(bi) << "</Grid>\n";
  }

  void XDMF::writeSnapshot(std::ostream& os, const GridRecord& gr, size_t s) const
  {
    const std::string gridName = gr.name.empty() ? "mesh" : gr.name;
    if (!m_distributed)
    {
      writeUniformGrid(os, gridName, gr.snapshots[s], 3);
      return;
    }

    const std::string stemStr = m_stem.filename().string();
    const auto& patterns = gr.options.patterns ? *gr.options.patterns : m_patterns;
    const auto& snap = gr.snapshots[s];
    const std::string indexStr = padIndex(s, m_padding);

    os << indent(3) << "<Grid Name=\"Step_" << s
       << "\" GridType=\"Collection\" CollectionType=\"Spatial\">\n";
    os << indent(4) << "<Time Value=\"" << snap.time << "\" />\n";

    for (size_t r = 0; r < m_numRanks; ++r)
    {
      const std::string rStr = std::to_string(r);

      const std::string meshH5 = (gr.options.meshPolicy == MeshPolicy::Static)
        ? expandPattern(patterns.staticMesh, stemStr, gr.name, "", "", rStr)
        : expandPattern(patterns.transientMesh, stemStr, gr.name, "", indexStr, rStr);

      const auto& meta = snap.pieces[r];

      os << indent(5) << "<Grid Name=\"" << escapeXML(makeGridPieceName(gridName, r))
         << "\" GridType=\"Uniform\">\n";

      os << indent(6) << "<Topology TopologyType=\"Mixed\" NumberOfElements=\""
         << meta.cellCount << "\">\n";
      os << indent(7)
         << "<DataItem Format=\"HDF\" NumberType=\"UInt\" Precision=\"8\" "
            "Dimensions=\""
         << meta.topologySize << "\">" << escapeXML(meshH5) << ":"
         << HDF5::Path::MeshXDMFTopology << "</DataItem>\n";
      os << indent(6) << "</Topology>\n";

      os << indent(6) << "<Geometry GeometryType=\""
         << getGeometryType(meta.spaceDimension) << "\">\n";
      os << indent(7)
         << "<DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"8\" "
            "Dimensions=\""
         << meta.vertexCount << " " << meta.spaceDimension << "\">" << escapeXML(meshH5)
         << ":" << HDF5::Path::MeshGeometryVertices << "</DataItem>\n";
      os << indent(6) << "</Geometry>\n";

      for (const auto& attr : snap.meshAttributes)
      {
        const char* centerStr = (attr.center == Center::Node) ? "Node" : "Cell";
        std::ostringstream dimStr;
        dimStr << ((attr.center == Center::Node) ? meta.vertexCount : meta.cellCount);

        os << indent(6) << "<Attribute Name=\"" << escapeXML(attr.name)
           << "\" AttributeType=\"Scalar\" Center=\"" << centerStr << "\">\n";
        os << indent(7)
           << "<DataItem Format=\"HDF\" NumberType=\"UInt\" Precision=\"8\" "
              "Dimensions=\""
           << dimStr.str() << "\">" << escapeXML(meshH5) << ":"
           << HDF5::attributePath(attr.topologicalDimension) << "</DataItem>\n";
        os << indent(6) << "</Attribute>\n";
      }

      for (const auto& attr : snap.attributes)
      {
        const auto attrH5 = attr.isStatic
          ? expandPattern(patterns.staticAttribute, stemStr, gr.name, attr.name, "", rStr)
          : expandPattern(
              patterns.attribute, stemStr, gr.name, attr.name, indexStr, rStr);

        const char* centerStr = (attr.center == Center::Node) ? "Node" : "Cell";
        const char* attrType = attr.rows
          ? (attr.rows == 3 && attr.columns == 3 ? "Tensor" : "Matrix")
          : ((attr.dimension == 1) ? "Scalar" : "Vector");

        std::ostringstream dimStr;
        const std::uint64_t count =
          (attr.center == Center::Node) ? meta.vertexCount : meta.cellCount;
        if (attr.rows)
          dimStr << count << " " << attr.rows << " " << attr.columns;
        else if (attr.dimension == 1)
          dimStr << count;
        else
          dimStr << count << " " << attr.dimension;

        os << indent(6) << "<Attribute Name=\"" << escapeXML(attr.name)
           << "\" AttributeType=\"" << attrType << "\" Center=\"" << centerStr << "\">\n";
        os << indent(7)
           << "<DataItem Format=\"HDF\" NumberType=\"Float\" Precision=\"8\" "
              "Dimensions=\""
           << dimStr.str() << "\">" << escapeXML(attrH5) << ":"
           << HDF5::Path::GridFunctionValuesData << "</DataItem>\n";
        os << indent(6) << "</Attribute>\n";
      }

      os << indent(5) << "</Grid>\n";
    }

    os << indent(3) << "</Grid>\n";
  }

  void XDMF::flush()
  {
    if (m_distributed)
    {
#ifdef RODIN_USE_MPI
      if (m_comm == MPI_COMM_NULL)
      {
        Alert::MemberFunctionException(*this, __func__)
          << "Distributed flush requires a valid MPI communicator." << Alert::Raise;
      }
      MPI_Barrier(m_comm);
      if (m_rank != m_rootRank)
        return;
#else
      Alert::MemberFunctionException(*this, __func__)
        << "Distributed XDMF requires MPI support (RODIN_USE_MPI)." << Alert::Raise;
#endif
    }

    const std::string stemStr = m_stem.filename().string();
    const auto xdmfFile = expandPattern(m_patterns.xdmf, stemStr, "", "", "");
    const auto xdmfPath = m_stem.parent_path() / xdmfFile;

    // Snapshots are serialized once. A flush rewrites the document from
    // the end of the text it last wrote that is still current, so a writer
    // flushing after each step appends its new snapshots and the closing
    // tags instead of rewriting the whole document.
    for (auto& gr : m_grids)
    {
      std::ostringstream text;
      for (size_t s = gr.serialized; s < gr.snapshots.size(); ++s)
        writeSnapshot(text, gr, s);
      gr.xml += text.str();
      gr.serialized = gr.snapshots.size();
    }

    std::ostringstream headerStream;
    writeXMLHeader(headerStream);
    headerStream << indent(1) << "<Domain>\n";
    const std::string header = headerStream.str();

    const auto open = [](const GridRecord& gr) {
      const std::string gridName = gr.name.empty() ? "mesh" : gr.name;
      std::ostringstream os;
      os << indent(2) << "<Grid Name=\"" << escapeXML(gridName)
         << "\" GridType=\"Collection\" CollectionType=\"Temporal\">\n";
      return os.str();
    };
    const std::string close = indent(2) + "</Grid>\n";

    boost::system::error_code ec;
    const bool append = !m_flushed.rewrite && m_flushed.path == xdmfPath &&
      m_flushed.grids.size() <= m_grids.size() &&
      boost::filesystem::file_size(xdmfPath, ec) == m_flushed.size && !ec;

    // First grid whose text changed since the last flush, and the offset
    // in the document of the end of its text then.
    size_t first = 0;
    std::uintmax_t offset = 0;
    if (append)
    {
      offset = header.size();
      while (first < m_flushed.grids.size() &&
        m_grids[first].xml.size() == m_flushed.grids[first])
      {
        offset += open(m_grids[first]).size() + m_grids[first].xml.size() + close.size();
        ++first;
      }
      if (first < m_flushed.grids.size())
        offset += open(m_grids[first]).size() + m_flushed.grids[first];
    }

    std::fstream os;
    if (append)
      os.open(xdmfPath.string(), std::ios::in | std::ios::out | std::ios::binary);
    else
      os.open(xdmfPath.string(), std::ios::out | std::ios::trunc | std::ios::binary);
    if (!os)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Failed to open XDMF output file: " << xdmfPath << Alert::Raise;
    }

    if (append)
    {
      os.seekp(static_cast<std::streamoff>(offset));
      if (first < m_flushed.grids.size())
      {
        os << std::string_view(m_grids[first].xml).substr(m_flushed.grids[first])
           << close;
        ++first;
      }
    }
    else
    {
      os << header;
    }

    for (size_t g = first; g < m_grids.size(); ++g)
      os << open(m_grids[g]) << m_grids[g].xml << close;

    os << indent(1) << "</Domain>\n";
    writeXMLFooter(os);
    os.flush();

    if (!os)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Failed while writing XDMF output file: " << xdmfPath << Alert::Raise;
    }

    const auto size = static_cast<std::uintmax_t>(os.tellp());
    os.close();
    if (append && size < m_flushed.size)
      boost::filesystem::resize_file(xdmfPath, size);

    m_flushed.rewrite = false;
    m_flushed.path = xdmfPath;
    m_flushed.size = size;
    m_flushed.grids.resize(m_grids.size());
    for (size_t g = 0; g < m_grids.size(); ++g)
      m_flushed.grids[g] = m_grids[g].xml.size();
  }

  void XDMF::close()
  {
    if (m_closed)
      return;

    flush();
    m_closed = true;
  }

  bool XDMF::isClosed() const noexcept
  {
    return m_closed;
  }

  size_t XDMF::getSnapshotCount() const noexcept
  {
    return m_snapshotCount;
  }

  size_t XDMF::getGridCount() const noexcept
  {
    return m_grids.size();
  }

  bool XDMF::isDistributed() const noexcept
  {
    return m_distributed;
  }

  size_t XDMF::getRank() const noexcept
  {
    return m_rank;
  }

  size_t XDMF::getNumRanks() const noexcept
  {
    return m_numRanks;
  }

  size_t XDMF::getRootRank() const noexcept
  {
    return m_rootRank;
  }

  void XDMF::gatherPieceMeta(SnapshotRecord& snap) const
  {
    SnapshotRecord::PieceMeta local;
    local.vertexCount = static_cast<std::uint64_t>(snap.vertexCount);
    local.cellCount = static_cast<std::uint64_t>(snap.cellCount);
    local.meshDimension = static_cast<std::uint64_t>(snap.meshDimension);
    local.spaceDimension = static_cast<std::uint64_t>(snap.spaceDimension);
    local.topologySize = static_cast<std::uint64_t>(snap.topologySize);

    if (!m_distributed)
    {
      snap.pieces = {local};
      return;
    }

#ifdef RODIN_USE_MPI
    if (m_comm == MPI_COMM_NULL)
    {
      Alert::MemberFunctionException(*this, __func__)
        << "Distributed write requires a valid MPI communicator." << Alert::Raise;
    }

    // Pack 5 uint64_t values
    std::array<std::uint64_t, 5> localBuf = {local.vertexCount, local.cellCount,
      local.meshDimension, local.spaceDimension, local.topologySize};

    std::vector<std::uint64_t> recvBuf;
    if (m_rank == m_rootRank)
      recvBuf.resize(5 * m_numRanks);

    MPI_Gather(localBuf.data(), 5, MPI_UINT64_T, recvBuf.data(), 5, MPI_UINT64_T,
      static_cast<int>(m_rootRank), m_comm);

    if (m_rank == m_rootRank)
    {
      snap.pieces.resize(m_numRanks);
      for (size_t r = 0; r < m_numRanks; ++r)
      {
        auto& p = snap.pieces[r];
        p.vertexCount = recvBuf[r * 5 + 0];
        p.cellCount = recvBuf[r * 5 + 1];
        p.meshDimension = recvBuf[r * 5 + 2];
        p.spaceDimension = recvBuf[r * 5 + 3];
        p.topologySize = recvBuf[r * 5 + 4];
      }
    }
#else
    Alert::MemberFunctionException(*this, __func__)
      << "Distributed XDMF requires MPI support (RODIN_USE_MPI)." << Alert::Raise;
#endif
  }
}
