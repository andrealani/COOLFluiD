// Copyright (C) 2026 KU Leuven CmPA, Belgium
//
// This software is distributed under the terms of the
// GNU Lesser General Public License version 3 (LGPLv3).
// See doc/lgpl.txt and doc/gpl.txt for the license text.

#ifndef COOLFluiD_FluxReconstructionMethod_DiffRHSJacobFluxReconstructionMHD_hh
#define COOLFluiD_FluxReconstructionMethod_DiffRHSJacobFluxReconstructionMHD_hh

//////////////////////////////////////////////////////////////////////////////

#include "FluxReconstructionMethod/DiffRHSJacobFluxReconstruction.hh"
#include "MHD/MHDProjectionDiffVarSet.hh"

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {
  namespace FluxReconstructionMethod {

//////////////////////////////////////////////////////////////////////////////

/**
 * Diffusive residual and Jacobian of the FR scheme for resistive and viscous
 * MHD, for implicit schemes with separate convective and diffusive commands.
 * It adds the diffusive contribution to the time step: the dynamic diffusivity
 * of the diffusive variable set divided by the density (for resistive and
 * viscous MHD: max(eta, nu)).
 *
 * @author Rayan Dhib
 */
class DiffRHSJacobFluxReconstructionMHD : public DiffRHSJacobFluxReconstruction {

public: // functions

  /// Constructor
  explicit DiffRHSJacobFluxReconstructionMHD(const std::string& name);

  /// Destructor
  virtual ~DiffRHSJacobFluxReconstructionMHD() {}

  /**
   * Set up private data and data of the aggregated classes
   * in this command before processing phase
   */
  virtual void setup();

protected: // functions

  /**
   * compute the wave speed updates (diffusive time step contribution) for this face
   */
  void computeWaveSpeedUpdates(std::vector< CFreal >& waveSpeedUpd);

  /// prepare the computation of the diffusive flux
  void prepareFluxComputation();

protected: // data

  /// diffusive variable set
  Common::SafePtr< Physics::MHD::MHDProjectionDiffVarSet > m_diffusiveVarSetMHD;

}; // class DiffRHSJacobFluxReconstructionMHD

//////////////////////////////////////////////////////////////////////////////

  }  // namespace FluxReconstructionMethod
}  // namespace COOLFluiD

//////////////////////////////////////////////////////////////////////////////

#endif // COOLFluiD_FluxReconstructionMethod_DiffRHSJacobFluxReconstructionMHD_hh
