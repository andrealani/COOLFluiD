#ifndef COOLFluiD_Numerics_FluxReconstructionMethod_BCAxisProj2DMHD_hh
#define COOLFluiD_Numerics_FluxReconstructionMethod_BCAxisProj2DMHD_hh

//////////////////////////////////////////////////////////////////////////////

#include "Framework/BaseMethodStrategyProvider.hh"

#include "FluxReconstructionMethod/BCStateComputer.hh"
#include "FluxReconstructionMethod/FluxReconstructionSolverData.hh"

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {

  namespace FluxReconstructionMethod {

//////////////////////////////////////////////////////////////////////////////

/**
 * Symmetry axis y = 0 of the 2.5D axisymmetric MHD equations (x axial, y = R).
 * The ghost state is the mirror image of the interior state: it copies the
 * interior state and changes the sign of v_R, v_phi, B_R and B_phi. The ghost
 * gradients are mirrored too: d/dy changes sign for the copied variables, d/dx
 * for the sign-changed ones. All flux points of the boundary faces must lie on
 * y = 0.
 *
 * @author Rayan Dhib
 */
class BCAxisProj2DMHD : public BCStateComputer {

public:  // methods

  /// Constructor
  BCAxisProj2DMHD(const std::string& name);

  /// Destructor
  ~BCAxisProj2DMHD();

  /// Gets the Class name
  static std::string getClassName()
  {
    return "BCAxisProj2DMHD";
  }

  /**
   * Defines the Config Option's of this class
   * @param options a OptionList where to add the Option's
   */
  static void defineConfigOptions(Config::OptionList& options);

  /// Set up private data and data
  void setup();

  /**
   * Sets the ghost states in all the boundary points
   */
  void computeGhostStates(const std::vector< Framework::State* >& intStates,
                          std::vector< Framework::State* >& ghostStates,
                          const std::vector< RealVector >& normals,
                          const std::vector< RealVector >& coords);

  /**
   * Sets the ghost gradients in all the boundary points
   */
  void computeGhostGradients(const std::vector< std::vector< RealVector* > >& intGrads,
                             std::vector< std::vector< RealVector* > >& ghostGrads,
                             const std::vector< RealVector >& normals,
                             const std::vector< RealVector >& coords);

private: // data

  /// sign of each variable in the ghost state: +1 copied, -1 sign changed
  std::vector<CFreal> m_ghostSign;

}; // class BCAxisProj2DMHD

//////////////////////////////////////////////////////////////////////////////

  }  // namespace FluxReconstructionMethod

}  // namespace COOLFluiD

//////////////////////////////////////////////////////////////////////////////

#endif  // COOLFluiD_Numerics_FluxReconstructionMethod_BCAxisProj2DMHD_hh
