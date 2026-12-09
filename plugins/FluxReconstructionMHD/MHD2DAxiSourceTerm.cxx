#include "Common/CFLog.hh"
#include "Common/BadValueException.hh"

#include "Framework/MethodCommandProvider.hh"
#include "Framework/PhysicalModel.hh"

#include "MHD/MHDProjectionTerm.hh"
#include "MHD/MHDProjectionDiffPrimRes.hh"

#include "FluxReconstructionMHD/FluxReconstructionMHD.hh"
#include "FluxReconstructionMHD/MHD2DAxiSourceTerm.hh"

//////////////////////////////////////////////////////////////////////////////

using namespace std;
using namespace COOLFluiD::Framework;
using namespace COOLFluiD::Common;
using namespace COOLFluiD::Physics::MHD;

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {

  namespace FluxReconstructionMethod {

//////////////////////////////////////////////////////////////////////////////

MethodCommandProvider<MHD2DAxiSourceTerm, FluxReconstructionSolverData, FluxReconstructionMHDModule>
MHD2DAxiSourceTermProvider("MHD2DAxiSourceTerm");

//////////////////////////////////////////////////////////////////////////////

void MHD2DAxiSourceTerm::defineConfigOptions(Config::OptionList& options)
{
}

//////////////////////////////////////////////////////////////////////////////

MHD2DAxiSourceTerm::MHD2DAxiSourceTerm(const std::string& name) :
  StdSourceTerm(name),
  socket_gradients("gradients"),
  m_mhdTerm(CFNULL),
  m_diffVarSet(CFNULL),
  m_srcTerm()
{
  addConfigOptionsTo(this);
}

//////////////////////////////////////////////////////////////////////////////

MHD2DAxiSourceTerm::~MHD2DAxiSourceTerm()
{
}

//////////////////////////////////////////////////////////////////////////////

void MHD2DAxiSourceTerm::addSourceTerm(RealVector& resUpdates)
{
  const CFreal gamma = m_mhdTerm->getGamma();
  const CFreal ch2 = m_mhdTerm->getRefSpeed()*m_mhdTerm->getRefSpeed();

  const CFuint nbrSol = m_cellStates->size();
  for (CFuint iSol = 0; iSol < nbrSol; ++iSol)
  {
    const State& state = *(*m_cellStates)[iSol];
    const CFreal R = state.getCoordinates()[YY];

    if (!(R > 0.))
    {
      throw Common::BadValueException (FromHere(),"MHD2DAxiSourceTerm: solution point with R <= 0, use GaussLegendre solution points and a mesh with y >= 0");
    }

    const CFreal rho  = state[0];
    const CFreal u    = state[1];
    const CFreal v    = state[2];
    const CFreal w    = state[3];
    const CFreal Bx   = state[4];
    const CFreal BR   = state[5];
    const CFreal Bphi = state[6];
    const CFreal p    = state[7];

    const CFreal B2 = Bx*Bx + BR*BR + Bphi*Bphi;
    const CFreal VdotB = u*Bx + v*BR + w*Bphi;
    const CFreal E = p/(gamma - 1.) + 0.5*(rho*(u*u + v*v + w*w) + B2);
    const CFreal P = p + 0.5*B2;

    // convective part (R times the source)
    m_srcTerm[0] = -rho*v;
    m_srcTerm[1] = -(rho*v*u - BR*Bx);
    m_srcTerm[2] = -(rho*v*v - BR*BR) + (rho*w*w - Bphi*Bphi);
    m_srcTerm[3] = -2.*(rho*v*w - BR*Bphi);
    m_srcTerm[4] = -(v*Bx - u*BR);
    m_srcTerm[5] = 0.;
    m_srcTerm[6] = 0.;
    m_srcTerm[7] = -(v*(E + P) - BR*VdotB);
    m_srcTerm[8] = -ch2*BR;

    // diffusive part (R times the source), from the planar fluxes of MHDProjectionDiffPrimRes
    if (m_diffVarSet.isNotNull())
    {
      const CFreal eta = m_diffVarSet->getEta();
      const CFreal mu = m_diffVarSet->getNu()*rho;

      DataHandle< vector< RealVector > > gradients = socket_gradients.getDataHandle();
      const vector< RealVector >& grad = gradients[state.getLocalID()];

      const CFreal dRu    = grad[1][YY];
      const CFreal dRv    = grad[2][YY];
      const CFreal dRw    = grad[3][YY];
      const CFreal dRBx   = grad[4][YY];
      const CFreal dxBR   = grad[5][XX];
      const CFreal dRBphi = grad[6][YY];

      m_srcTerm[1] += mu*dRu;
      m_srcTerm[2] += mu*(dRv - v/R);
      m_srcTerm[3] += mu*(dRw - w/R);
      m_srcTerm[4] += eta*(dRBx - dxBR);
      m_srcTerm[6] += eta*(dRBphi - Bphi/R);
      m_srcTerm[7] += mu*(u*dRu + v*dRv + w*dRw) + eta*(Bx*(dRBx - dxBR) + 3.*Bphi*dRBphi);
    }

    const CFreal invR = 1./R;
    for (CFuint iEq = 0; iEq < 9; ++iEq)
    {
      resUpdates[m_nbrEqs*iSol + iEq] = m_srcTerm[iEq]*invR;
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void MHD2DAxiSourceTerm::setup()
{
  CFAUTOTRACE;
  StdSourceTerm::setup();

  if (PhysicalModelStack::getActive()->getDim() != DIM_2D)
  {
    throw Common::BadValueException (FromHere(),"MHD2DAxiSourceTerm: needs a 2D (axisymmetric) case");
  }
  if (m_nbrEqs != 9)
  {
    throw Common::BadValueException (FromHere(),"MHD2DAxiSourceTerm: needs the 9 equations of MHD2DProjection");
  }
  if (getMethodData().getUpdateVarStr() != "Prim")
  {
    throw Common::BadValueException (FromHere(),"MHD2DAxiSourceTerm: needs UpdateVar = Prim");
  }

  m_mhdTerm = PhysicalModelStack::getActive()->getImplementor()->getConvectiveTerm().d_castTo<MHDProjectionTerm>();

  if (getMethodData().hasDiffTerm())
  {
    m_diffVarSet = getMethodData().getDiffusiveVar().d_castTo<MHDProjectionDiffPrimRes>();
    if (m_diffVarSet.isNull())
    {
      throw Common::BadValueException (FromHere(),"MHD2DAxiSourceTerm: the diffusive variable set must be MHD2DProjectionDiffPrimRes");
    }
    CFLog(INFO, "MHD2DAxiSourceTerm: axisymmetric convective, resistive and viscous terms\n");
  }
  else
  {
    m_diffVarSet = CFNULL;
    CFLog(INFO, "MHD2DAxiSourceTerm: axisymmetric convective terms (ideal MHD)\n");
  }

  m_srcTerm.resize(m_nbrEqs);
}

//////////////////////////////////////////////////////////////////////////////

void MHD2DAxiSourceTerm::unsetup()
{
  CFAUTOTRACE;
  StdSourceTerm::unsetup();
}

//////////////////////////////////////////////////////////////////////////////

std::vector< Common::SafePtr< BaseDataSocketSink > >
    MHD2DAxiSourceTerm::needsSockets()
{
  std::vector< Common::SafePtr< BaseDataSocketSink > > result = StdSourceTerm::needsSockets();

  result.push_back(&socket_gradients);

  return result;
}

//////////////////////////////////////////////////////////////////////////////

  } // namespace FluxReconstructionMethod

} // namespace COOLFluiD
