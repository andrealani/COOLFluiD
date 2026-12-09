#ifndef COOLFluiD_Numerics_FluxReconstructionMethod_MHD2DAxiSourceTerm_hh
#define COOLFluiD_Numerics_FluxReconstructionMethod_MHD2DAxiSourceTerm_hh

//////////////////////////////////////////////////////////////////////////////

#include "FluxReconstructionMethod/StdSourceTerm.hh"

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {

  namespace Physics {
    namespace MHD {
      class MHDProjectionTerm;
      class MHDProjectionDiffPrimRes;
    }
  }

  namespace FluxReconstructionMethod {

//////////////////////////////////////////////////////////////////////////////

/**
 * Geometric source term of the 2.5D axisymmetric MHD equations (GLM projection,
 * primitive update variables rho, u, v, w, Bx, By, Bz, p, phi). x is the axial
 * coordinate, y = R > 0 the cylindrical radius; w and Bz are v_phi and B_phi.
 *
 * The term is S = s/R. In ideal MHD s is (P = p + |B|^2/2, E the total energy,
 * c_h = refSpeed):
 *  - rho:   -rho v
 *  - rho u: -(rho v u - B_R B_x)
 *  - rho v: -(rho v^2 - B_R^2) + (rho w^2 - B_phi^2)
 *  - rho w: -2 (rho v w - B_R B_phi)
 *  - B_x:   -(v B_x - u B_R)
 *  - E:     -(v (E + P) - B_R (v.B))
 *  - phi:   -c_h^2 B_R
 * With resistivity eta and kinematic viscosity nu (mu = nu rho), s also gets
 * (dR = d/dR, dx = d/dx):
 *  - rho u: mu dRu
 *  - rho v: mu (dRv - v/R)
 *  - rho w: mu (dRw - w/R)
 *  - B_x:   eta (dR B_x - dx B_R)
 *  - B_phi: eta (dR B_phi - B_phi/R)
 *  - E:     mu (u dRu + v dRv + w dRw) + eta (B_x (dR B_x - dx B_R) + 3 B_phi dR B_phi)
 *
 * The solution points must not lie on the axis.
 *
 * @author Rayan Dhib
 */
class MHD2DAxiSourceTerm : public StdSourceTerm {
public:

  /**
   * Defines the Config Option's of this class
   * @param options a OptionList where to add the Option's
   */
  static void defineConfigOptions(Config::OptionList& options);

  /**
   * Constructor.
   */
  explicit MHD2DAxiSourceTerm(const std::string& name);

  /**
   * Destructor.
   */
  ~MHD2DAxiSourceTerm();

  /**
   * Set up the member data
   */
  virtual void setup();

  /**
   * UnSet up private data and data of the aggregated classes
   * in this command after processing phase
   */
  virtual void unsetup();

  /**
   * Returns the DataSocket's that this command needs as sinks
   * @return a vector of SafePtr with the DataSockets
   */
  std::vector< Common::SafePtr< Framework::BaseDataSocketSink > >
      needsSockets();

protected:

  /**
   * add the source term
   */
  void addSourceTerm(RealVector& resUpdates);

protected: // data

  /// socket for gradients
  Framework::DataSocketSink< std::vector< RealVector > > socket_gradients;

  /// convective MHD term (gamma, refSpeed)
  Common::SafePtr<Physics::MHD::MHDProjectionTerm> m_mhdTerm;

  /// resistive-viscous diffusive variable set, null for ideal MHD
  Common::SafePtr<Physics::MHD::MHDProjectionDiffPrimRes> m_diffVarSet;

  /// the source term s (times R) for one solution point
  RealVector m_srcTerm;

}; // class MHD2DAxiSourceTerm

//////////////////////////////////////////////////////////////////////////////

    } // namespace FluxReconstructionMethod

} // namespace COOLFluiD

//////////////////////////////////////////////////////////////////////////////

#endif // COOLFluiD_Numerics_FluxReconstructionMethod_MHD2DAxiSourceTerm_hh
