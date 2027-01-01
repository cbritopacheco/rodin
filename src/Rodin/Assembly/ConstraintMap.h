/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ASSEMBLY_CONSTRAINTMAP_H
#define RODIN_ASSEMBLY_CONSTRAINTMAP_H

#include <algorithm>
#include <cassert>
#include <span>
#include <unordered_map>
#include <variant>
#include <vector>

#include "Rodin/Alert/MemberFunctionException.h"
#include "Rodin/Alert/Raise.h"
#include "Rodin/Types.h"
#include "Rodin/Variational/ForwardDecls.h"

namespace Rodin::Assembly
{
  /**
   * @brief Read-only expansion map for value and identification constraints.
   *
   * Identification constraints are stored as rows of the expansion map
   * @f$ x_s = \sum_k c_k x_{m_k} + d_s @f$. For unconstrained DOFs,
   * expand() returns the identity row `{ { i, 1 } }`.
   *
   * The map supports canonicalization of identification constraints:
   * - duplicate masters are merged;
   * - zero coefficients are pruned;
   * - self-references are removed algebraically;
   * - identity constraints are ignored;
   * - constraints such as @f$ x_s = c x_s + d_s @f$, @f$ c \ne 1 @f$,
   *   are converted to fixed constraints;
   * - transitive identifications are flattened by @ref finalize.
   *
   * Only the identified DOFs own an expansion. The rows of the others are
   * entries of one array, so the map of a field without identifications
   * allocates a fixed number of times, whatever its size.
   *
   * After calling @ref finalize, this object can be shared by OpenMP assembly
   * loops as a read-only expansion map.
   */
  template <class Scalar>
  class ConstraintMap
  {
    public:
      /// @brief One master DOF contribution in an expansion row.
      struct Entry
      {
        /// @brief Master DOF index.
        Index index;

        /// @brief Coefficient multiplying the master DOF.
        Scalar coefficient;
      };

      /// @brief Expansion row for a constrained DOF.
      using Expansion = std::vector<Entry>;

      ConstraintMap() = default;

      /**
       * @brief Constructs an identity constraint map.
       * @param size Number of DOFs represented by the map.
       */
      explicit ConstraintMap(size_t size)
      {
        reset(size);
      }

      /**
       * @brief Resets the map to the identity expansion on @p size DOFs.
       * @param size Number of DOFs represented by the map.
       */
      void reset(size_t size)
      {
        m_fixed.assign(size, Optional<Scalar>{});
        m_expansions.clear();
        m_identity.resize(size);
        m_isIdentified.assign(size, false);
        m_identificationValues.assign(size, Scalar(0));
        m_identifiedRows.clear();
        m_nonzeroFixed = 0;

        for (Index i = 0; i < static_cast<Index>(size); i++)
          m_identity[static_cast<size_t>(i)] = {i, Scalar(1)};
      }

      /**
       * @brief Gets the number of DOFs represented by the map.
       * @return Number of expansion rows.
       */
      size_t size() const
      {
        return m_identity.size();
      }

      /**
       * @brief Tests whether a DOF is fixed to a value.
       * @param i DOF index.
       * @returns Whether the degree of freedom has a prescribed value.
       */
      bool isFixed(Index i) const
      {
        return static_cast<size_t>(i) < m_fixed.size() &&
          m_fixed[static_cast<size_t>(i)].has_value();
      }

      /**
       * @brief Tests whether a DOF is identified with master DOFs.
       * @param i DOF index.
       * @returns Whether the degree of freedom is identified with master degrees of freedom.
       */
      bool isIdentified(Index i) const
      {
        return static_cast<size_t>(i) < m_identity.size() &&
          m_isIdentified[static_cast<size_t>(i)];
      }

      /**
       * @brief Gets the prescribed value for a fixed DOF.
       * @param i Fixed DOF index.
       * @return Prescribed scalar value.
       */
      Scalar getFixedValue(Index i) const
      {
        assert(isFixed(i));
        return *m_fixed[static_cast<size_t>(i)];
      }

      /**
       * @brief Tests whether the zero vector satisfies all constraints.
       * @returns True if all fixed values and identification constants vanish.
       */
      bool isHomogeneous() const
      {
        return m_nonzeroFixed == 0 &&
          std::all_of(m_identifiedRows.begin(), m_identifiedRows.end(),
            [&](Index i) { return getIdentificationValue(i) == Scalar(0); });
      }

      /**
       * @brief Tests the constraint rows of an element at the zero vector.
       *
       * After finalize(), the constants include contributions from fixed
       * masters and transitive identifications.
       * @param dofs Indices in the space of the field.
       * @param offset Index of the first DOF of the field.
       * @returns True if every selected constraint has zero constant term.
       */
      template <class DOFs>
      bool isHomogeneous(const DOFs& dofs, size_t offset = 0) const
      {
        return std::all_of(dofs.begin(), dofs.end(), [&](Index local) {
          const Index i = static_cast<Index>(offset) + local;
          if (isFixed(i))
            return getFixedValue(i) == Scalar(0);
          return getIdentificationValue(i) == Scalar(0);
        });
      }

      /**
       * @brief Expands a DOF into its master DOF row.
       * @param i DOF index.
       * @return Expansion row for @p i, valid until the map changes.
       */
      std::span<const Entry> expand(Index i) const
      {
        assert(static_cast<size_t>(i) < m_identity.size());
        if (!m_isIdentified[static_cast<size_t>(i)])
          return {&m_identity[static_cast<size_t>(i)], 1};
        return m_expansions.at(i);
      }

      /**
       * @brief Gets the indices of rows carrying identification constraints.
       * @return Identified slave DOF indices.
       */
      const std::vector<Index>& getIdentifiedRows() const
      {
        return m_identifiedRows;
      }

      /**
       * @brief Gets the affine defect value for an identified DOF.
       * @param i Identified slave DOF index.
       * @return Constant term in the identification row.
       */
      Scalar getIdentificationValue(Index i) const
      {
        check(i);
        return m_identificationValues[static_cast<size_t>(i)];
      }

      /**
       * @brief Marks a DOF as fixed to a prescribed value.
       * @param i DOF index.
       * @param value Prescribed scalar value.
       */
      void setFixed(Index i, Scalar value)
      {
        check(i);

        if (isIdentified(i))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Conflict detected. A DOF cannot be both value-prescribed and identified."
            << Alert::Raise;
        }

        auto& fixed = m_fixed[static_cast<size_t>(i)];
        if (fixed && *fixed != Scalar(0))
          --m_nonzeroFixed;
        fixed = value;
        if (value != Scalar(0))
          ++m_nonzeroFixed;
      }

      /**
       * @brief Sets a homogeneous identification row.
       * @param slave Slave DOF index.
       * @param entries Master expansion entries.
       */
      template <class Entries>
      void setIdentification(Index slave, const Entries& entries)
      {
        setIdentification(slave, entries, Scalar(0));
      }

      /**
       * @brief Sets an affine identification row.
       * @param slave Slave DOF index.
       * @param entries Master expansion entries.
       * @param value Constant term in the identification.
       */
      template <class Entries>
      void setIdentification(Index slave, const Entries& entries, Scalar value)
      {
        check(slave);

        if (isFixed(slave))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Conflict detected. A DOF cannot be both value-prescribed and identified."
            << Alert::Raise;
        }

        if (isIdentified(slave))
        {
          Alert::MemberFunctionException(*this, __func__)
            << "Conflict detected. A DOF cannot have multiple identification constraints."
            << Alert::Raise;
        }

        Expansion canonical = canonicalize(slave, entries, value);

        if (canonical.empty())
          return;

        if (isFixed(slave))
          return;

        m_expansions[slave] = std::move(canonical);
        m_identificationValues[static_cast<size_t>(slave)] = value;
        m_isIdentified[static_cast<size_t>(slave)] = true;
        m_identifiedRows.push_back(slave);
      }

      /**
       * @brief Adds the constraints of an assembled Dirichlet condition.
       * @param condition Condition that prescribes values or identifies DOFs.
       * @param offset Index of the first DOF of the constrained field.
       * @param masterOffset Index of the first DOF of the field of the masters.
       */
      void add(const Variational::DirichletBCBase<Scalar>& condition, size_t offset = 0,
        size_t masterOffset = 0)
      {
        using Condition = Variational::DirichletBCBase<Scalar>;
        const auto& dofs = condition.getDOFs();
        if (const auto* values = std::get_if<typename Condition::ValueDOFs>(&dofs))
        {
          for (const auto& [local, value] : *values)
            setFixed(offset + local, value);
          return;
        }
        const auto& defects = condition.getIdentificationValues();
        for (const auto& [slave, masters] :
          std::get<typename Condition::IdentifiedDOFs>(dofs))
        {
          const auto defect = defects.find(slave);
          identify(offset + slave, masters, masterOffset,
            defect == defects.end() ? Scalar(0) : defect->second);
        }
      }

      /**
       * @brief Adds the constraints of an assembled periodic condition.
       * @param condition Condition that identifies DOFs of one field.
       * @param offset Index of the first DOF of the field.
       */
      void add(const Variational::PeriodicBCBase<Scalar>& condition, size_t offset = 0)
      {
        for (const auto& [slave, masters] : condition.getDOFs())
          identify(offset + slave, masters, offset, Scalar(0));
      }

      /**
       * @brief Flattens transitive identification constraints.
       *
       * The following example illustrates this operation.
       * @f[
       *   x_1 = x_2, \qquad x_2 = x_3
       * @f]
       * becomes
       * @f[
       *   x_1 = x_3, \qquad x_2 = x_3.
       * @f]
       *
       * Cycles such as @f$ x_1 = x_2 @f$, @f$ x_2 = x_1 @f$ are rejected.
       */
      void finalize()
      {
        enum class State
        {
          Unvisited,
          Visiting,
          Done
        };

        std::vector<State> state(size(), State::Unvisited);

        auto flatten = [&](auto&& self, Index i) -> Expansion {
          check(i);

          const size_t idx = static_cast<size_t>(i);

          if (!m_isIdentified[idx])
            return Expansion{Entry{i, Scalar(1)}};

          if (state[idx] == State::Visiting)
          {
            Alert::MemberFunctionException(*this, __func__)
              << "Invalid identification constraints: cyclic dependency involving DOF "
              << i << "." << Alert::Raise;
          }

          if (state[idx] == State::Done)
            return m_expansions.at(i);

          state[idx] = State::Visiting;

          Expansion flattened;
          Scalar value = m_identificationValues[idx];
          for (const auto& e : m_expansions.at(i))
          {
            check(e.index);

            if (e.coefficient == Scalar(0))
              continue;

            const Expansion masterExpansion = self(self, e.index);
            if (isFixed(e.index))
            {
              value += e.coefficient * getFixedValue(e.index);
              continue;
            }
            value += e.coefficient * getIdentificationValue(e.index);
            for (const auto& me : masterExpansion)
            {
              if (me.coefficient == Scalar(0))
                continue;

              accumulate(flattened, me.index, e.coefficient * me.coefficient);
            }
          }

          m_identificationValues[idx] = value;
          canonicalize(i, flattened);

          state[idx] = State::Done;
          return isIdentified(i) ? m_expansions.at(i) : Expansion{Entry{i, Scalar(1)}};
        };

        const std::vector<Index> rows = m_identifiedRows;
        for (const Index row : rows)
        {
          if (isIdentified(row))
            flatten(flatten, row);
        }

        rebuild();
      }

    private:
      /**
       * @brief Checks that a degree-of-freedom index is in range.
       * @param i Degree-of-freedom index to validate.
       */
      void check(Index i) const
      {
        if (static_cast<size_t>(i) >= m_identity.size())
        {
          Alert::MemberFunctionException(*this, __func__)
            << "ConstraintMap index out of range: " << i << " is not in [0, "
            << m_identity.size() << ")." << Alert::Raise;
        }
      }

      /**
       * @brief Identifies a DOF with the masters given by a boundary condition.
       * @param slave Slave DOF index.
       * @param masters Indices of the masters in their field, and their coefficients.
       * @param offset Index of the first DOF of the field of the masters.
       * @param value Constant term in the identification.
       */
      template <class Masters>
      void identify(Index slave, const Masters& masters, size_t offset, Scalar value)
      {
        const auto& [indices, coefficients] = masters;
        Expansion entries;
        entries.reserve(static_cast<size_t>(indices.size()));
        for (Index k = 0; k < static_cast<Index>(indices.size()); ++k)
          entries.push_back({offset + indices[k], coefficients[k]});
        setIdentification(slave, entries, value);
      }

      /**
       * @brief Adds a coefficient to the matching constraint entry.
       * @param expansion Constraint expansion to update.
       * @param index Degree-of-freedom index.
       * @param coefficient Coefficient of the constraint entry.
       */

      static void accumulate(Expansion& expansion, Index index, Scalar coefficient)
      {
        if (coefficient == Scalar(0))
          return;

        auto it = std::find_if(expansion.begin(), expansion.end(),
          [&](const Entry& entry) { return entry.index == index; });

        if (it == expansion.end())
        {
          expansion.push_back({index, coefficient});
        }
        else
        {
          it->coefficient += coefficient;
        }
      }

      /**
       * @brief Removes constraint entries with zero coefficients.
       * @param expansion Constraint expansion to update.
       */

      static void prune(Expansion& expansion)
      {
        expansion.erase(std::remove_if(expansion.begin(), expansion.end(),
                          [](const Entry& e) { return e.coefficient == Scalar(0); }),
          expansion.end());
      }

      /**
       * @brief Combines repeated constraint entries and removes zero coefficients.
       * @param entries Constraint entries to combine or canonicalize.
       * @returns Merged constraint expansion containing the nonzero combined entries.
       */

      template <class Entries>
      Expansion merge(const Entries& entries)
      {
        Expansion expansion;

        for (const auto& e : entries)
        {
          check(e.index);

          if (e.coefficient == Scalar(0))
            continue;

          accumulate(expansion, e.index, e.coefficient);
        }

        prune(expansion);
        return expansion;
      }

      /**
       * @brief Canonicalizes the row
       *        @f$ x_s = \sum_k c_k x_{m_k} + d_s @f$.
       *
       * If the row contains a self term,
       * @f[
       *   x_s = c_s x_s + \sum_m c_m x_m + d_s,
       * @f]
       * it is rewritten as
       * @f[
       *   x_s = \sum_m \frac{c_m}{1 - c_s} x_m
       *       + \frac{d_s}{1 - c_s}.
       * @f]
       *
       * Special cases:
       * - @f$ x_s = x_s @f$ is ignored when @f$ d_s=0 @f$;
       * - @f$ x_s = x_s + d_s @f$ with @f$ d_s\ne 0 @f$ is rejected;
       * - @f$ x_s = c x_s + d_s @f$, @f$ c \ne 1 @f$, becomes
       *   @f$ x_s = d_s/(1-c) @f$;
       * - @f$ x_s = x_s + \sum_m c_m x_m + d_s @f$ is rejected.
       * @param slave Index of the constrained degree of freedom.
       * @param entries Constraint entries to combine or canonicalize.
       * @param value Affine offset, updated during row canonicalization.
       * @returns Canonical constraint expansion with self terms eliminated; the affine offset is updated separately.
       */
      template <class Entries>
      Expansion canonicalize(Index slave, const Entries& entries, Scalar& value)
      {
        Expansion expansion = merge(entries);

        Expansion reduced;
        reduced.reserve(expansion.size());

        Scalar selfCoefficient = Scalar(0);

        for (const auto& e : expansion)
        {
          if (e.coefficient == Scalar(0))
            continue;

          if (e.index == slave)
            selfCoefficient += e.coefficient;
          else
            reduced.push_back(e);
        }

        prune(reduced);

        const Scalar scale = Scalar(1) - selfCoefficient;

        if (scale == Scalar(0))
        {
          if (reduced.empty())
          {
            if (value == Scalar(0))
            {
              // x_s = x_s. Identity constraint: ignore.
              return {};
            }

            Alert::MemberFunctionException(*this, __func__)
              << "Invalid affine identification: slave DOF " << slave
              << " is constrained by x_s = x_s + d with nonzero d." << Alert::Raise;
          }

          Alert::MemberFunctionException(*this, __func__)
            << "Invalid identification: slave DOF " << slave
            << " appears as a master with coefficient exactly 1 alongside "
            << "other masters or a nonzero defect." << Alert::Raise;
        }

        if (selfCoefficient != Scalar(0))
        {
          for (auto& e : reduced)
            e.coefficient /= scale;
          value /= scale;
        }

        prune(reduced);

        if (reduced.empty())
        {
          // x_s = c x_s with c != 1, or all non-self terms cancelled:
          // (1 - c) x_s = d, hence x_s = d / (1 - c).
          setFixed(slave, value);
          return {};
        }

        return reduced;
      }

      /**
       * @brief Canonicalizes and stores an already merged expansion row.
       *
       * Used by @ref finalize after recursive flattening.
       * @param slave Index of the constrained degree of freedom.
       * @param expansion Constraint expansion to update.
       */
      void canonicalize(Index slave, Expansion& expansion)
      {
        Scalar value = m_identificationValues[static_cast<size_t>(slave)];
        m_isIdentified[static_cast<size_t>(slave)] = false;
        Expansion canonical = canonicalize(slave, expansion, value);

        if (canonical.empty())
        {
          m_expansions.erase(slave);
          m_isIdentified[static_cast<size_t>(slave)] = false;
          m_identificationValues[static_cast<size_t>(slave)] = Scalar(0);
          return;
        }

        m_expansions[slave] = std::move(canonical);
        m_identificationValues[static_cast<size_t>(slave)] = value;
        m_isIdentified[static_cast<size_t>(slave)] = true;
      }

      void rebuild()
      {
        m_identifiedRows.clear();

        for (Index i = 0; i < static_cast<Index>(m_isIdentified.size()); i++)
        {
          if (m_isIdentified[static_cast<size_t>(i)])
            m_identifiedRows.push_back(i);
        }
      }

      std::vector<Optional<Scalar>> m_fixed;
      std::vector<Entry> m_identity;                     // Row {i, 1} of each DOF.
      std::unordered_map<Index, Expansion> m_expansions; // Rows of the identified DOFs.
      std::vector<bool> m_isIdentified;
      std::vector<Scalar> m_identificationValues;
      std::vector<Index> m_identifiedRows;
      size_t m_nonzeroFixed = 0;
  };
}

#endif
