// Copyright (C) 2026 KU Leuven CmPA, Belgium
//
// This software is distributed under the terms of the
// GNU Lesser General Public License version 3 (LGPLv3).
// See doc/lgpl.txt and doc/gpl.txt for the license text.

#include "Framework/MethodCommandProvider.hh"

#include "FluxReconstructionMHD/DiffRHSJacobFluxReconstructionMHD.hh"
#include "FluxReconstructionMHD/FluxReconstructionMHD.hh"
#include "MHD/MHDProjectionDiffVarSet.hh"

//////////////////////////////////////////////////////////////////////////////

using namespace std;
using namespace COOLFluiD::Common;
using namespace COOLFluiD::Framework;
using namespace COOLFluiD::Physics::MHD;

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {
  namespace FluxReconstructionMethod {

//////////////////////////////////////////////////////////////////////////////

MethodCommandProvider< DiffRHSJacobFluxReconstructionMHD,
                       FluxReconstructionSolverData,
                       FluxReconstructionMHDModule >
diffRHSJacobMHDFluxReconstructionProvider("DiffRHSJacobMHD");

//////////////////////////////////////////////////////////////////////////////

DiffRHSJacobFluxReconstructionMHD::DiffRHSJacobFluxReconstructionMHD(const std::string& name) :
  DiffRHSJacobFluxReconstruction(name),
  m_diffusiveVarSetMHD(CFNULL)
{
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSJacobFluxReconstructionMHD::computeWaveSpeedUpdates(vector< CFreal >& waveSpeedUpd)
{
  cf_assert(waveSpeedUpd.size() == 2);

  // the generic command selects the face integration coefficients of the face type (prisms) and sums with a unit
  // viscosity; the sum is redone below with the MHD diffusivity
  DiffRHSJacobFluxReconstruction::computeWaveSpeedUpdates(waveSpeedUpd);

  const CFreal dynVisc = m_diffusiveVarSetMHD->getCurrDynViscosity();

  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    waveSpeedUpd[iSide] = 0.0;
    for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
    {
      const CFreal jacobXJacobXIntCoef = m_faceJacobVecAbsSizeFlxPnts[iFlx]*
                                         m_faceJacobVecAbsSizeFlxPnts[iFlx]*
                                         (*m_faceIntegrationCoefs)[iFlx]*
                                         m_cflConvDiffRatio;
      const CFreal rho = m_diffusiveVarSetMHD->getDensity(*(m_cellStatesFlxPnt[iSide][iFlx]));

      waveSpeedUpd[iSide] += dynVisc/rho*jacobXJacobXIntCoef/m_cellVolume[iSide];
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSJacobFluxReconstructionMHD::prepareFluxComputation()
{
  const bool isPerturb = this->getMethodData().isPerturb();
  const CFuint iPerturbVar = this->getMethodData().iPerturbVar();

  m_diffusiveVarSetMHD->setComposition(m_avgSol, isPerturb, iPerturbVar);
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSJacobFluxReconstructionMHD::setup()
{
  CFAUTOTRACE;

  // setup parent class
  DiffRHSJacobFluxReconstruction::setup();

  // get the diffusive varset
  m_diffusiveVarSetMHD = (getMethodData().getDiffusiveVar()).d_castTo< MHDProjectionDiffVarSet >();
}

//////////////////////////////////////////////////////////////////////////////

  }  // namespace FluxReconstructionMethod
}  // namespace COOLFluiD
