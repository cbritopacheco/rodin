/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Fields.h
 * @brief Spaces of the lesion in space, symmetric tensors in two blocks and values
 *        kept at the points of quadrature.
 *
 * A symmetric tensor has six components and a vector space of Rodin at most three, so
 * it is carried by two vector fields, the diagonal block D = (xx, yy, zz) and the
 * off-diagonal block O = (xy, xz, yz):
 *
 *   psi = sum_c psi_D,c E_c + sum_c psi_O,c E_{3+c},
 *   E_0..2 = e_i e_i,  E_3 = e_x e_y + e_y e_x,  E_4 = e_x e_z + e_z e_x,
 *   E_5 = e_y e_z + e_z e_y.
 *
 * Every pairing psi : chi is a sum over the two blocks, and E_i : E_{3+k} = 0: the mass
 * and the advection do not mix them. The plane counterpart is PlanarLogConformation.h.
 */
#ifndef COPOS_ARTERIALLESION3D_FIELDS_H
#define COPOS_ARTERIALLESION3D_FIELDS_H

#include <algorithm>
#include <array>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/MPI.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Flow/Combination.h"
#include "Copos/Flow/LogConformation.h"
#include "Copos/Run/GhostedVector.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  using MeshType = Mesh<Context::MPI>;
  using VectorSpace = H1<1, Math::SpatialVector<Real>, MeshType>;
  using ScalarSpace = H1<1, Real, MeshType>;
  using CellSpace = P0<Real, MeshType>;
  using VectorField = PETSc::Variational::GridFunction<VectorSpace>;
  using ScalarField = PETSc::Variational::GridFunction<ScalarSpace>;
  using CellField = PETSc::Variational::GridFunction<CellSpace>;

  // ---- Functions given by a callable ---------------------------------------

  /// @brief Degree of a pointwise tensor. It is not a polynomial; quadratic is enough.
  inline constexpr size_t PointwiseOrder = 2;

  /// @brief A 3x3 tensor field given by a callable, of fixed size: the products with a
  ///        Math::Matrix allocate memory at every evaluation.
  template <class F>
  class PointwiseTensor final : public MatrixFunctionBase<Real, PointwiseTensor<F>>
  {
    public:
      using Parent = MatrixFunctionBase<Real, PointwiseTensor<F>>;

      explicit PointwiseTensor(F f, size_t order = PointwiseOrder)
        : m_f(std::move(f)),
          m_order(order)
      {}

      PointwiseTensor(const PointwiseTensor& other)
        : Parent(other),
          m_f(other.m_f),
          m_order(other.m_order)
      {}

      PointwiseTensor(PointwiseTensor&& other)
        : Parent(std::move(other)),
          m_f(std::move(other.m_f)),
          m_order(other.m_order)
      {}

      Math::SpatialMatrix<Real> getValue(const Point& p) const
      {
        return Math::SpatialMatrix<Real>(m_f(p));
      }

      size_t getRows() const
      {
        return 3;
      }

      size_t getColumns() const
      {
        return 3;
      }

      Optional<size_t> getOrder(const Polytope&) const noexcept
      {
        return m_order;
      }

      PointwiseTensor* copy() const noexcept override
      {
        return new PointwiseTensor(*this);
      }

    private:
      F m_f;
      size_t m_order;
  };

  /// @brief A 3-vector field given by a callable that returns an Eigen::Vector3d. It
  ///        declares no degree: the integral needs an order.
  template <class F>
  auto pointwiseVector(F f)
  {
    return VectorFunction(size_t(3), [f](const Point& p) -> Math::SpatialVector<Real> {
      const Eigen::Vector3d v = f(p);
      return Math::SpatialVector<Real>{{v(0), v(1), v(2)}};
    });
  }

  /// @brief A vector of Rodin as one of Eigen.
  inline Eigen::Vector3d toEigen(const Math::SpatialVector<Real>& v)
  {
    return {v(0), v(1), v(2)};
  }

  /// @brief The gradient of a vector field at a point, L_ij = d_j v_i.
  inline Eigen::Matrix3d getGradient(const VectorField& v, const Point& p)
  {
    const auto J = Jacobian(v).getValue(p);
    Eigen::Matrix3d L;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        L(i, j) = J(i, j);
    return L;
  }

  /// @brief |u| at a point.
  inline Real getSpeed(const VectorField& u, const Point& p)
  {
    const auto value = u.getValue(p);
    return std::sqrt(Math::dot(value, value));
  }

  // ---- Symmetric tensors in two blocks --------------------------------------

  /// @brief Diagonal (xx, yy, zz) and off-diagonal (xy, xz, yz) block.
  enum class Block : size_t
  {
    D,
    O
  };

  /// @brief The two blocks, for the loops.
  inline constexpr std::array Blocks{Block::D, Block::O};

  /// @brief The other block.
  constexpr Block other(Block b)
  {
    return b == Block::D ? Block::O : Block::D;
  }

  /// @brief Position of component c of a block among E_0..5.
  constexpr size_t voigtIndex(Block b, size_t c)
  {
    return 3 * static_cast<size_t>(b) + c;
  }

  /// @brief w_B in tensor(B, a) : tensor(B, b) = w_B a . b.
  constexpr Real getWeight(Block b)
  {
    return b == Block::D ? 1.0 : 2.0;
  }

  /// @brief The tensor of its two blocks.
  template <class Diagonal, class OffDiagonal>
  Eigen::Matrix3d unpack(const Diagonal& d, const OffDiagonal& o)
  {
    Eigen::Matrix3d m;
    m << d(0), o(0), o(1), o(0), d(1), o(2), o(1), o(2), d(2);
    return m;
  }

  /// @brief A block of a symmetric tensor.
  template <class Matrix>
  Eigen::Vector3d pack(Block b, const Matrix& m)
  {
    return b == Block::D ? Eigen::Vector3d(m(0, 0), m(1, 1), m(2, 2))
                         : Eigen::Vector3d(m(0, 1), m(0, 2), m(1, 2));
  }

  /**
   * @brief The two blocks of a symmetric tensor: fields, unknowns, test functions or
   *        projections.
   * @tparam Part Type of a block.
   */
  template <class Part>
  class SymmetricTensor
  {
    public:
      /// @param[in] arguments Those of the constructor of each block.
      template <class... Arguments>
        requires(!(std::is_same_v<Arguments, SymmetricTensor> || ...))
      explicit SymmetricTensor(const Arguments&... arguments)
        : m_blocks{{Part(arguments...), Part(arguments...)}}
      {}

      Part& operator[](Block b)
      {
        return m_blocks[static_cast<size_t>(b)];
      }

      const Part& operator[](Block b) const
      {
        return m_blocks[static_cast<size_t>(b)];
      }

      /// @brief The tensor at a point, of fields or of projections.
      Eigen::Matrix3d getValue(const Point& p) const
      {
        if constexpr (requires { m_blocks[0].getValue(p); })
          return unpack(m_blocks[0].getValue(p), m_blocks[1].getValue(p));
        else
          return unpack(m_blocks[0].get().getValue(p), m_blocks[1].get().getValue(p));
      }

      /// @brief The derivatives of the tensor at a point.
      std::array<Eigen::Matrix3d, 3> getGradient(const Point& p) const
      {
        const Eigen::Matrix3d d = ViscoelasticFluids::getGradient(m_blocks[0], p);
        const Eigen::Matrix3d o = ViscoelasticFluids::getGradient(m_blocks[1], p);
        return {unpack(d.col(0), o.col(0)), unpack(d.col(1), o.col(1)),
          unpack(d.col(2), o.col(2))};
      }

    private:
      std::array<Part, 2> m_blocks;
  };

  /// @brief Copies the values of a field.
  template <class Field>
  void copyField(const Field& from, Field& to)
  {
    to.setData(from.getData());
  }

  template <class Part>
  void copyField(const SymmetricTensor<Part>& from, SymmetricTensor<Part>& to)
  {
    for (const Block b : Blocks)
      copyField(from[b], to[b]);
  }

  /// @brief result = a x + b y.
  template <class Field>
  void combineFields(Real a, const Field& x, Real b, const Field& y, Field& result)
  {
    Copos::Run::combine(a, x.getData(), b, y.getData(), result.getData());
  }

  template <class Part>
  void combineFields(Real a, const SymmetricTensor<Part>& x, Real b,
    const SymmetricTensor<Part>& y, SymmetricTensor<Part>& result)
  {
    for (const Block block : Blocks)
      combineFields(a, x[block], b, y[block], result[block]);
  }

  /// @brief E_{B,c} as a constant function.
  inline auto basisTensor(Block b, size_t c)
  {
    const Eigen::Matrix3d E = Copos::Flow::voigtBasisEigen()[voigtIndex(b, c)];
    return PointwiseTensor([E](const Point&) { return E; }, 0);
  }

  /// @brief The part of a tensor that a block carries: sum_c E_{B,c} s_c.
  template <class S>
  auto tensor(Block b, const S& s)
  {
    return Copos::Flow::combine(s, [b](size_t c) { return basisTensor(b, c); });
  }

  /// @brief The part of div chi that a block carries: sum_c E_{B,c} grad chi_c.
  template <class S>
  auto divergence(Block b, const S& s)
  {
    return Copos::Flow::combine(
      Transpose(Jacobian(s)), [b](size_t c) { return basisTensor(b, c); });
  }

  /// @brief A block of a symmetric tensor function, for the projections.
  template <class Tensor>
  auto blockOf(Block b, const Tensor& t)
  {
    return pointwiseVector([b, t](const Point& p) { return pack(b, t.getValue(p)); });
  }

  // ---- Values at the points of quadrature --------------------------------------

  /**
   * @brief Values kept at the points of quadrature of the whole mesh.
   *
   * The assembly goes over the mesh once per integral, so what several integrals read is
   * computed once and kept. They share one rule, so a cell or a face holds a few points,
   * told apart by their reference coordinates. A value does not move when others are
   * added. The assembly of a process has one thread, and so has this.
   */
  template <class Value>
  class PointTable
  {
    public:
      /// @brief The value at a point, null if there is none.
      Value* find(const Point& p) const
      {
        const auto& polytope = p.getPolytope();
        const auto& cells = m_cells[polytope.getDimension()];
        const size_t index = polytope.getIndex();
        if (index >= cells.size())
          return nullptr;
        const auto x = getCoordinates(p);
        for (const auto& [point, value] : cells[index])
        {
          if (point == x)
            return value.get();
        }
        return nullptr;
      }

      /// @brief The value at a point, added if there is none.
      Value& operator[](const Point& p)
      {
        if (Value* value = find(p))
          return *value;
        auto& cells = m_cells[p.getPolytope().getDimension()];
        const size_t index = p.getPolytope().getIndex();
        if (index >= cells.size())
          cells.resize(index + 1);
        m_isEmpty = false;
        return *cells[index]
                  .emplace_back(getCoordinates(p), std::make_unique<Value>())
                  .second;
      }

      bool empty() const
      {
        return m_isEmpty;
      }

      void clear()
      {
        m_cells = {};
        m_isEmpty = true;
      }

    private:
      using Coordinates = std::array<Real, 3>;

      static Coordinates getCoordinates(const Point& p)
      {
        const auto& x = p.getReferenceCoordinates();
        return {x(0), x.size() > 1 ? x(1) : 0.0, x.size() > 2 ? x(2) : 0.0};
      }

      /// The points of each cell or face, by dimension and index.
      std::array<std::vector<std::vector<std::pair<Coordinates, std::unique_ptr<Value>>>>,
        4>
        m_cells;
      bool m_isEmpty = true;
  };
}

#endif
