/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArteryOutput.h
 * @brief Files with the fields of an artery, for ParaView.
 */
#ifndef COPOS_CORONARY_ARTERYOUTPUT_H
#define COPOS_CORONARY_ARTERYOUTPUT_H

#include <string>
#include <type_traits>

#include <Rodin/Geometry.h>
#include <Rodin/IO/XDMF.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>

#include "Copos/Coronary/ArteryBlood.h"
#include "Copos/Coronary/ArteryWall.h"

namespace Copos::Coronary
{
  /**
   * @brief Writes the blood in `<stem>fluid.xdmf`, the wall in `<stem>solid.xdmf` and the
   *        two harmonic fields of the wall, which do not change, in
   *        `<stem>laplacian.xdmf`.
   *
   * @tparam MeshType Type of the meshes, of one process or of several.
   */
  template <class MeshType>
  class ArteryOutput
  {
    public:
      using Blood = ArteryBlood<MeshType>;
      using Wall = ArteryWall<MeshType>;

      /**
       * @brief Opens the files and writes the reference position.
       * @param[in] stem Start of the names of the files.
       * @param[in,out] blood Blood. It must outlive this object.
       * @param[in,out] wall Wall. It must outlive this object.
       * @param[in] interfaceTraction Traction of a Robin coupling, or null without it.
       */
      ArteryOutput(const std::string& stem, Blood& blood, Wall& wall,
        const typename Blood::VectorField* interfaceTraction = nullptr)
        : m_blood(blood),
          m_fluid(open(stem + "fluid")),
          m_solid(open(stem + "solid"))
      {
        m_fluid.setMesh(blood.mesh);
        m_fluid.add("FluidVelocity", blood.oldVelocity);
        m_fluid.add("FluidPressure", blood.oldPressure);
        m_fluid.add("ALEMeshVelocity", blood.meshVelocity);
        m_fluid.add("FluidTraction", blood.stress.getTraction());
        if (interfaceTraction)
          m_fluid.add("InterfaceTraction", *interfaceTraction);
        m_fluid.add("ALEDisp", blood.motion.getDisplacement());
        m_fluid.add("shearStress", blood.stress.getShear());
        m_fluid.write(0.0).flush();

        const auto& solidMesh = wall.displacement.getFiniteElementSpace().getMesh();
        m_solid.setMesh(solidMesh);
        m_solid.add("Displacement", wall.displacement);
        m_solid.add("SolidVelocity", wall.newmark.getVelocity());
        m_solid.write(0.0).flush();

        Rodin::IO::XDMF harmonic = open(stem + "laplacian");
        harmonic.setMesh(solidMesh);
        harmonic.add("laplacian", wall.contactWeight);
        harmonic.add("xi", wall.depth);
        harmonic.write().flush();
        harmonic.close();
      }

      /**
       * @brief Writes the fields at the end of a step, after the commits.
       * @param[in] time Time (s).
       */
      void write(Rodin::Real time)
      {
        m_blood.stress.update();
        m_fluid.write(time).flush();
        m_solid.write(time).flush();
      }

    private:
      /**
       * @brief Opens a file, which all the processes write when there are several.
       * @param[in] name Name without extension.
       * @return Writer of the file.
       */
      static Rodin::IO::XDMF open(const std::string& name)
      {
        if constexpr (std::is_same_v<MeshType, LocalMesh>)
          return Rodin::IO::XDMF(name);
        else
          return Rodin::IO::XDMF(PETSC_COMM_WORLD, name);
      }

      Blood& m_blood;
      Rodin::IO::XDMF m_fluid;
      Rodin::IO::XDMF m_solid;
  };
}

#endif
