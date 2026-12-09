#ifndef COOLFluiD_FluxReconstructionMethod_MHDPrimACASourceTerm_hh
#define COOLFluiD_FluxReconstructionMethod_MHDPrimACASourceTerm_hh

//////////////////////////////////////////////////////////////////////////////

#include "Framework/VectorialFunction.hh"
#include "Common/SafePtr.hh"
#include "FluxReconstructionMethod/StdSourceTerm.hh"
#include "MathTools/RealVector.hh"


//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {

  namespace Framework {
    class GeometricEntity;
  }
  
    namespace FluxReconstructionMethod {
      
//////////////////////////////////////////////////////////////////////////////

/**
 * This class represents the MHD Source Term for FR
 *
 * @author Rayan Dhib
 *
 */
class MHDPrimACASourceTerm : public StdSourceTerm {
  
public:
  
  /**
   * Constructor
   */
  MHDPrimACASourceTerm(const std::string& name);

  /**
   * Default destructor
   */
  ~MHDPrimACASourceTerm();
  
  /**
   * Defines the Config Option's of this class
   * @param options a OptionList where to add the Option's
   */
  static void defineConfigOptions(Config::OptionList& options);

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
   * add the source term
   */
  void addSourceTerm(RealVector& resUpdates);
  
  /// Returns the DataSocket's that this command provides as sources
  /// @return a vector of SafePtr with the DataSockets
  virtual std::vector< Common::SafePtr< Framework::BaseDataSocketSource > >
    providesSockets();
  
  /// Returns the DataSocket's that this command needs as sinks
  /// @return a vector of SafePtr with the DataSockets
  std::vector< Common::SafePtr< Framework::BaseDataSocketSink > >
    needsSockets();
  
  virtual void getSToStateJacobian(const CFuint iState);
  
  virtual void getSToGradJacobian(const CFuint iState){};
  
  virtual bool isGradDependent(){return m_deCompE;};
  
private: //data
  
  /// denominators of the coefficients for the update
  Framework::DataSocketSink<CFreal > socket_updateCoeff;
    
  /// socket for gravity values
  Framework::DataSocketSource<CFreal> socket_gravity;
  
  /// socket for gradients
  Framework::DataSocketSink< std::vector< RealVector > > socket_gradients;
    
  bool  m_gravity;
  bool  m_rotation;
  bool   m_addUpdateCoeff;
  CFuint m_order;
  
  /// normalization type: "Corona" or "Heliosphere"
  std::string m_normalizationType;
  
  /// reference values for normalization
  CFreal m_rho0;
  CFreal m_B0;
  CFreal m_V0;
  CFreal m_p0;
  CFreal m_l0;
  CFreal m_g0;

  /// rotation rate [rad/s] of the frame
  CFreal m_rotationRate;

  /// length scale overriding the normalization default when > 0
  CFreal m_refLength;
  
  /// flag for decomposed energy equation source term
  bool m_deCompE;
  
  /// mu0 constant
  CFreal m_mu0;

}; // end of class MHDPrimACASourceTerm

//////////////////////////////////////////////////////////////////////////////

    } // namespace FluxReconstructionMethod

} // namespace COOLFluiD

//////////////////////////////////////////////////////////////////////////////

#endif // COOLFluiD_FluxReconstructionMethod_MHDPrimACASourceTerm_hh