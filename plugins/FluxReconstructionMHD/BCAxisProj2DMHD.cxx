#include "Common/BadValueException.hh"

#include "Framework/MethodStrategyProvider.hh"
#include "Framework/PhysicalModel.hh"

#include "FluxReconstructionMHD/FluxReconstructionMHD.hh"
#include "FluxReconstructionMHD/BCAxisProj2DMHD.hh"

//////////////////////////////////////////////////////////////////////////////

using namespace std;
using namespace COOLFluiD::Framework;
using namespace COOLFluiD::Common;

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {

  namespace FluxReconstructionMethod {

//////////////////////////////////////////////////////////////////////////////

Framework::MethodStrategyProvider<
    BCAxisProj2DMHD,FluxReconstructionSolverData,BCStateComputer,FluxReconstructionMHDModule >
  BCAxisProj2DMHDProvider("AxisProj2DMHD");

//////////////////////////////////////////////////////////////////////////////

BCAxisProj2DMHD::BCAxisProj2DMHD(const std::string& name) :
  BCStateComputer(name),
  m_ghostSign()
{
  CFAUTOTRACE;

  addConfigOptionsTo(this);
}

//////////////////////////////////////////////////////////////////////////////

BCAxisProj2DMHD::~BCAxisProj2DMHD()
{
  CFAUTOTRACE;
}

//////////////////////////////////////////////////////////////////////////////

void BCAxisProj2DMHD::defineConfigOptions(Config::OptionList& options)
{
}

//////////////////////////////////////////////////////////////////////////////

void BCAxisProj2DMHD::computeGhostStates(const vector< State* >& intStates,
                                          vector< State* >& ghostStates,
                                          const std::vector< RealVector >& normals,
                                          const std::vector< RealVector >& coords)
{
  const CFuint nbrStates = ghostStates.size();
  cf_assert(nbrStates == intStates.size());
  cf_assert(coords.size() >= nbrStates);

  for (CFuint iState = 0; iState < nbrStates; ++iState)
  {
    if (std::abs(coords[iState][YY]) > 1e-10)
    {
      throw Common::BadValueException (FromHere(),"BCAxisProj2DMHD: a flux point of the axis boundary is not on y = 0");
    }

    const State& intState = *intStates[iState];
    State& ghostState = *ghostStates[iState];

    for (CFuint iEq = 0; iEq < 9; ++iEq)
    {
      ghostState[iEq] = m_ghostSign[iEq]*intState[iEq];
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void BCAxisProj2DMHD::computeGhostGradients(const std::vector< std::vector< RealVector* > >& intGrads,
                                             std::vector< std::vector< RealVector* > >& ghostGrads,
                                             const std::vector< RealVector >& normals,
                                             const std::vector< RealVector >& coords)
{
  const CFuint nbrStateGrads = intGrads.size();
  cf_assert(nbrStateGrads == ghostGrads.size());

  for (CFuint iState = 0; iState < nbrStateGrads; ++iState)
  {
    const CFuint nbrGradVars = intGrads[iState].size();
    cf_assert(nbrGradVars == 9);

    for (CFuint iGradVar = 0; iGradVar < nbrGradVars; ++iGradVar)
    {
      const RealVector& gradInt = *intGrads[iState][iGradVar];
      RealVector& gradGhost = *ghostGrads[iState][iGradVar];

      // copied variable: (d/dx, -d/dy); sign-changed variable: (-d/dx, d/dy)
      gradGhost[XX] =  m_ghostSign[iGradVar]*gradInt[XX];
      gradGhost[YY] = -m_ghostSign[iGradVar]*gradInt[YY];
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void BCAxisProj2DMHD::setup()
{
  CFAUTOTRACE;

  BCStateComputer::setup();

  if (PhysicalModelStack::getActive()->getDim() != DIM_2D)
  {
    throw Common::BadValueException (FromHere(),"BCAxisProj2DMHD: needs a 2D (axisymmetric) case");
  }
  if (PhysicalModelStack::getActive()->getNbEq() != 9)
  {
    throw Common::BadValueException (FromHere(),"BCAxisProj2DMHD: needs the 9 equations of MHD2DProjection");
  }

  // flux point coordinates are needed to check that the faces lie on y = 0
  m_needsSpatCoord = true;

  // rho, v_x, v_R, v_phi, B_x, B_R, B_phi, p, phi
  const CFreal ghostSign[9] = {1., 1., -1., -1., 1., -1., -1., 1., 1.};
  m_ghostSign.assign(ghostSign, ghostSign + 9);
}

//////////////////////////////////////////////////////////////////////////////

  }  // namespace FluxReconstructionMethod

}  // namespace COOLFluiD
