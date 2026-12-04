// Copyright (C) 2016 KU Leuven, Belgium
//
// This software is distributed under the terms of the
// GNU Lesser General Public License version 3 (LGPLv3).
// See doc/lgpl.txt and doc/gpl.txt for the license text.

#include "Common/BadValueException.hh"

#include "Framework/MethodCommandProvider.hh"

#include "Framework/CFSide.hh"
#include "Framework/MeshData.hh"
#include "Framework/BaseTerm.hh"

#include "MathTools/MathFunctions.hh"

#include "FluxReconstructionMethod/DiffRHSFluxReconstruction.hh"
#include "FluxReconstructionMethod/FluxReconstruction.hh"
#include "FluxReconstructionMethod/FluxReconstructionElementData.hh"
#include "FluxReconstructionMethod/GradientVariables.hh"
#include "FluxReconstructionMethod/BCStateComputer.hh"

//////////////////////////////////////////////////////////////////////////////

using namespace std;
using namespace COOLFluiD::Common;
using namespace COOLFluiD::Framework;
using namespace COOLFluiD::MathTools;
using namespace COOLFluiD::Common;

//////////////////////////////////////////////////////////////////////////////

namespace COOLFluiD {
  namespace FluxReconstructionMethod {
    
//////////////////////////////////////////////////////////////////////////////

MethodCommandProvider< DiffRHSFluxReconstruction,
               FluxReconstructionSolverData,
               FluxReconstructionModule >
diffRHSFluxReconstructionProvider("DiffRHS");

//////////////////////////////////////////////////////////////////////////////
  
DiffRHSFluxReconstruction::DiffRHSFluxReconstruction(const std::string& name) :
  FluxReconstructionSolverCom(name),
  socket_gradients("gradients"),
  socket_gradientsAV("gradientsAV"),
  socket_posPrev("posPrev"),
  socket_rhs("rhs"),
  socket_updateCoeff("updateCoeff"),
  socket_faceJacobVecSizeFaceFlxPnts("faceJacobVecSizeFaceFlxPnts"),
  m_diffusiveVarSet(CFNULL),
  m_cellBuilder(CFNULL),
  m_iElemType(),
  m_cell(),
  m_cellStates(),
  m_cellStatesFlxPnt(),
  m_cellFlx(),
  m_solPntsLocalCoords(CFNULL),
  m_flxPntsLocalCoords(CFNULL),
  m_faceFlxPntConnPerOrient(CFNULL),
  m_faceFlxPntConn(CFNULL),
  m_faceConnPerOrient(CFNULL),
  m_faceBuilder(CFNULL),
  m_nbrEqs(),
  m_dim(),
  m_ndimplus(),
  m_orient(),
  m_nbrSolPnts(),
  m_nbrFaceFlxPnts(),
  m_nbFaceFlxPntsMax(),
  m_face(),
  m_cells(),
  m_riemannFluxComputer(CFNULL),
  m_corrFctComputer(CFNULL),
  m_corrFct(),
  m_corrFctDiv(),
  m_states(),
  m_flxPntRiemannFlux(),
  m_contFlx(),
  m_divContFlx(),
  m_waveSpeedUpd(),
  m_faceJacobVecAbsSizeFlxPnts(),
  m_faceIntegrationCoefs(CFNULL),
  m_faceIntegrationCoefsPerType(CFNULL),
  m_faceMappedCoordDir(CFNULL),
  m_faceLocalDir(CFNULL),
  m_unitNormalFlxPnts(),
  m_faceJacobVecSizeFlxPnts(),
  m_flxPntCoords(),
  m_axisymmetric(false),
  m_flxPntRadius(),
  m_cellFluxProjVects(),
  m_cellGrads(),
  m_cellGradFlxPnt(),
  m_solPolyValsAtFlxPnts(CFNULL),
  m_solPolyDerivAtSolPnts(CFNULL),
  m_faceInvCharLengths(),
  m_cellVolume(),
  m_cflConvDiffRatio(),
  m_faceFlxPntCellMappedCoords(CFNULL),
  m_extrapolatedFluxes(),
  m_flxPntFlxDim(CFNULL),
  m_avgSol(),
  m_avgGrad(),
  m_flxLocalCoords(CFNULL),
  m_faceFlxPntsLocalCoordsPerType(CFNULL),
  m_flxSolDep(CFNULL),
  m_solSolDep(CFNULL),
  m_solFlxDep(CFNULL),
  m_nbrSolDep(),
  m_nbrFlxDep(),
  m_nbrSolSolDep(),
  m_dimList(),
  m_tempGrad(),
  m_nbrTotalFlxPnts(),
  m_faceJacobVecs(),
  m_mappedFaceNormalDir(),
  m_jacobDets(),
  m_order(),
  elemShape(),
  m_br2Eta(),
  m_solJacobDet(),
  m_neighbCellFluxProjVects(),
  m_faceCellMetricsPrepared(false),
  m_compactGradsSolPnts(),
  m_projectedCorr(),
  m_gradVarsSolPnts(),
  m_gradVarsFlxPnt(),
  m_flxPntGradVars(),
  m_gradVarStatePtrs()
  {
    addConfigOptionsTo(this);
    
    m_addRiemannToGradJacob = true;
    //setParameter( "AddRiemannToGradJacob", &m_addRiemannToGradJacob);
    
    m_addRiemannToGradCrossCellJacob = true;
    //setParameter( "AddRiemannToGradCrossCellJacob", &m_addRiemannToGradCrossCellJacob);
    
    m_addFluxToGradCrossCellJacob = true;
    //setParameter( "AddFluxToGradCrossCellJacob", &m_addFluxToGradCrossCellJacob);
  }
  
  
//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::defineConfigOptions(Config::OptionList& options)
{
  //options.addConfigOption< bool >("AddRiemannToGradJacob","Boolean telling whether to add Riemann Flux Jacobian to the Gradient.");
  
  //options.addConfigOption< bool >("AddRiemannToGradCrossCellJacob","Boolean telling whether to add the Riemann Flux Jacobian to the cross-cell gradient.");
  
  //options.addConfigOption< bool >("AddFluxToGradCrossCellJacob","Boolean telling whether to add the discontinuous flux Jacobian to the cross-cell gradient.");
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::configure ( Config::ConfigArgs& args )
{
  FluxReconstructionSolverCom::configure(args);
}
  
//////////////////////////////////////////////////////////////////////////////

std::vector< Common::SafePtr< BaseDataSocketSink > >
DiffRHSFluxReconstruction::needsSockets()
{
  std::vector< Common::SafePtr< BaseDataSocketSink > > result;
  result.push_back(&socket_gradients);
  result.push_back(&socket_gradientsAV);
  result.push_back(&socket_posPrev);
  result.push_back(&socket_rhs);
  result.push_back(&socket_updateCoeff);
  result.push_back(&socket_faceJacobVecSizeFaceFlxPnts);
  return result;
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::execute()
{
  CFAUTOTRACE;
  
  CFLog(VERBOSE, "DiffRHSFluxReconstruction::execute()\n");
  
  // get the elementTypeData
  SafePtr< vector<ElementTypeData> > elemType = MeshDataStack::getActive()->getElementTypeData();

  // get InnerCells TopologicalRegionSet
  SafePtr<TopologicalRegionSet> cells = MeshDataStack::getActive()->getTrs("InnerCells");

  // get the geodata of the geometric entity builder and set the TRS
  StdTrsGeoBuilder::GeoData& geoDataCell = m_cellBuilder->getDataGE();
  geoDataCell.trs = cells;
  
  // get InnerFaces TopologicalRegionSet
  SafePtr<TopologicalRegionSet> faces = MeshDataStack::getActive()->getTrs("InnerFaces");

  // get the face start indexes
  vector< CFuint >& innerFacesStartIdxs = getMethodData().getInnerFacesStartIdxs();

  // get number of face orientations
  const CFuint nbrFaceOrients = innerFacesStartIdxs.size()-1;

  // get the geodata of the face builder and set the TRSs
  FaceToCellGEBuilder::GeoData& geoDataFace = m_faceBuilder->getDataGE();
  geoDataFace.cellsTRS = cells;
  geoDataFace.facesTRS = faces;
  geoDataFace.isBoundary = false;
  
  //// Loop over faces to calculate fluxes and interface fluxes in the flux points
  
  // loop over different orientations
  for (m_orient = 0; m_orient < nbrFaceOrients; ++m_orient)
  {
    CFLog(VERBOSE, "Orient = " << m_orient << "\n");
    // start and stop index of the faces with this orientation
    const CFuint faceStartIdx = innerFacesStartIdxs[m_orient  ];
    const CFuint faceStopIdx  = innerFacesStartIdxs[m_orient+1];
      
    // Reset the value of m_nbrFaceFlxPnts in case it is not the same for all faces (Prism)
    m_nbrFaceFlxPnts = (*m_faceFlxPntConnPerOrient)[m_orient][0].size();

    // loop over faces with this orientation
    for (CFuint faceID = faceStartIdx; faceID < faceStopIdx; ++faceID)
    {
      // build the face GeometricEntity
      geoDataFace.idx = faceID;
      m_face = m_faceBuilder->buildGE();
      
      // get the neighbouring cells
      m_cells[LEFT ] = m_face->getNeighborGeo(LEFT );
      m_cells[RIGHT] = m_face->getNeighborGeo(RIGHT);

      // get the states in the neighbouring cells
      m_states[LEFT ] = m_cells[LEFT ]->getStates();
      m_states[RIGHT] = m_cells[RIGHT]->getStates();
      
      // compute volume
      m_cellVolume[LEFT] = m_cells[LEFT]->computeVolume();
      m_cellVolume[RIGHT] = m_cells[RIGHT]->computeVolume();
      
      cf_assert(m_cellVolume[LEFT] > 0.0);
      cf_assert(m_cellVolume[RIGHT] > 0.0);
      
      // fill the per-side cell metrics the compact face gradient needs
      prepareFaceCellMetrics();
      
      // set the face data
      setFaceData(m_face->getID());//faceID
    
      // compute the left and right states and gradients in the flx pnts
      computeFlxPntStatesAndGrads();
    
      // compute the common interface flux
      computeInterfaceFlxCorrection();

      // compute the wave speed updates
      computeWaveSpeedUpdates(m_waveSpeedUpd);

      // update the wave speed
      updateWaveSpeed();
    
    // if one of the neighbouring cells is parallel updatable, compute the correction flux
      if ((*m_states[LEFT ])[0]->isParUpdatable() || (*m_states[RIGHT])[0]->isParUpdatable())
      {

    // compute the correction for the left neighbour
    computeCorrection(LEFT, m_divContFlx);

    // update RHS
    updateRHS();
    
    // compute the correction for the right neighbour
    computeCorrection(RIGHT, m_divContFlx);
    
    // update RHS
    updateRHS();
      }

      // the metrics belong to the cells of this face
      m_faceCellMetricsPrepared = false;

      // release the GeometricEntity
      m_faceBuilder->releaseGE();
    }
  }
  
  //// Loop over the elements to calculate the divergence of the continuous flux
  
  // loop over element types, for the moment there should only be one
  const CFuint nbrElemTypes = elemType->size();
  cf_assert(nbrElemTypes == 1);
  for (m_iElemType = 0; m_iElemType < nbrElemTypes; ++m_iElemType)
  {
    // get start and end indexes for this type of element
    const CFuint startIdx = (*elemType)[m_iElemType].getStartIdx();
    const CFuint endIdx   = (*elemType)[m_iElemType].getEndIdx();

    // loop over cells
    for (CFuint elemIdx = startIdx; elemIdx < endIdx; ++elemIdx)
    {
      // build the GeometricEntity
      geoDataCell.idx = elemIdx;
      m_cell = m_cellBuilder->buildGE();

      // get the states in this cell
      m_cellStates = m_cell->getStates();
      
      // if the states in the cell are parallel updatable, compute the resUpdates (-divFC)
      if ((*m_cellStates)[0]->isParUpdatable())
      {
    // set the cell data
    setCellData();

    // compute the divergence of the discontinuous flux (-divFD+divhFD)
    computeDivDiscontFlx(m_divContFlx);
      
    // update RHS
        updateRHS();
      }
      
      // divide by the Jacobian to transform the residuals back to the physical domain
      //divideByJacobDet();
      
      // print out the residual updates for debugging
      if(m_cell->getID() == 35)
      {
    CFLog(VERBOSE, "ID  = " << (*m_cellStates)[0]->getLocalID() << "\n");
        CFLog(VERBOSE, "TotalUpdate = \n");
        // get the datahandle of the rhs
        DataHandle< CFreal > rhs = socket_rhs.getDataHandle();
        for (CFuint iState = 0; iState < m_nbrSolPnts; ++iState)
        {
          CFuint resID = m_nbrEqs*( (*m_cellStates)[iState]->getLocalID() );
          for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
          {
            CFLog(VERBOSE, "" << rhs[resID+iVar] << " ");
          }
          //if (abs(rhs[resID+1])>1e-3) CFLog(INFO, "state: " << (*m_cellStates)[iState]->getLocalID() << ", resU: " << rhs[resID+1] << "\n");
          CFLog(VERBOSE,"\n");
          DataHandle<CFreal> updateCoeff = socket_updateCoeff.getDataHandle();
          CFLog(VERBOSE, "UpdateCoeff: " << updateCoeff[(*m_cellStates)[iState]->getLocalID()] << "\n");
        }
      }
      //release the GeometricEntity
      m_cellBuilder->releaseGE();
    }
  }
  
//  DataHandle<CFreal> rhs = socket_rhs.getDataHandle();
//
//    for (CFuint i = 0; i < rhs.size()/4; ++i)
//    {
//    CFLog(INFO, "stateID: " << i << ", resV: " << rhs[i*4+2] << "\n");
//    }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeInterfaceFlxCorrection()
{
  // gradient variables at the solution points of both cells and extrapolated to the flux points of the face
  computeCellGradVars(*m_states[LEFT],m_gradVarsSolPnts[LEFT]);
  computeCellGradVars(*m_states[RIGHT],m_gradVarsSolPnts[RIGHT]);

  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    const CFuint flxIdxL = (*m_faceFlxPntConnPerOrient)[m_orient][LEFT][iFlx];
    const CFuint flxIdxR = (*m_faceFlxPntConnPerOrient)[m_orient][RIGHT][iFlx];

    extrapolateGradVarsToFlxPnt(m_gradVarsSolPnts[LEFT],(*m_flxSolDep)[flxIdxL],(*m_solPolyValsAtFlxPnts)[flxIdxL],m_nbrEqs,m_flxPntGradVars);

    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      m_gradVarsFlxPnt[LEFT](iEq,iFlx) = m_flxPntGradVars[iEq];
    }

    extrapolateGradVarsToFlxPnt(m_gradVarsSolPnts[RIGHT],(*m_flxSolDep)[flxIdxR],(*m_solPolyValsAtFlxPnts)[flxIdxR],m_nbrEqs,m_flxPntGradVars);

    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      m_gradVarsFlxPnt[RIGHT](iEq,iFlx) = m_flxPntGradVars[iEq];
    }
  }

  // compact BR2 gradients of the face, which depend on the two cells of the face only
  computeCompactBR2FaceGradients(m_gradVarsSolPnts[LEFT],m_gradVarsSolPnts[RIGHT],m_gradVarsFlxPnt[LEFT],m_gradVarsFlxPnt[RIGHT]);

  // Loop over the flux points to calculate FI
  for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrFaceFlxPnts; ++iFlxPnt)
  {
    // average state and average compact face gradient
    for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
    {
      *(m_avgGrad[iVar]) = (*(m_cellGradFlxPnt[LEFT][iFlxPnt][iVar]) + *(m_cellGradFlxPnt[RIGHT][iFlxPnt][iVar]))/2.0;
             
      m_avgSol[iVar] = ((*(m_cellStatesFlxPnt[LEFT][iFlxPnt]))[iVar] + (*(m_cellStatesFlxPnt[RIGHT][iFlxPnt]))[iVar])/2.0;
    }
    
    prepareFlxPntFluxComputation(iFlxPnt);
     
    // compute the common diffusive flux
    computeFlux(m_avgSol,m_avgGrad,m_unitNormalFlxPnts[iFlxPnt],m_flxPntRadius[iFlxPnt],m_flxPntRiemannFlux[iFlxPnt]);
     
    // compute FI in the mapped coord frame
    m_cellFlx[LEFT][iFlxPnt] = (m_flxPntRiemannFlux[iFlxPnt])*m_faceJacobVecSizeFlxPnts[iFlxPnt][LEFT];
    m_cellFlx[RIGHT][iFlxPnt] = (m_flxPntRiemannFlux[iFlxPnt])*m_faceJacobVecSizeFlxPnts[iFlxPnt][RIGHT];
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::prepareFaceCellMetrics()
{
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    // solution point Jacobian determinants
    m_solJacobDet[iSide] = m_cells[iSide]->computeGeometricShapeFunctionJacobianDeterminant(*m_solPntsLocalCoords);

    // mapped coordinate plane normals in the solution points
    for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
    {
      m_neighbCellFluxProjVects[iSide][iDim] = m_cells[iSide]->computeMappedCoordPlaneNormalAtMappedCoords(m_dimList[iDim],*m_solPntsLocalCoords);
    }
  }

  m_faceCellMetricsPrepared = true;
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeCellGradVars(const std::vector< State* >& states, RealMatrix& gradVars)
{
  for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
  {
    m_gradVarStatePtrs[iSol] = states[iSol]->getData();
  }

  m_diffusiveVarSet->setGradientVars(m_gradVarStatePtrs,gradVars,m_nbrSolPnts);
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeCompactBR2FaceGradients(const RealMatrix& gradVarsSolPntsL,
                                                               const RealMatrix& gradVarsSolPntsR,
                                                               const RealMatrix& gradVarsFlxPntL,
                                                               const RealMatrix& gradVarsFlxPntR,
                                                               std::vector< std::vector< std::vector< RealVector* > > >* faceGrads)
{
  cf_assert(m_faceCellMetricsPrepared);

  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    const RealMatrix& gradVarsSolPnts = (iSide == LEFT) ? gradVarsSolPntsL : gradVarsSolPntsR;

    // reset this side's face gradient
    for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
    {
      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        m_compactGradsSolPnts[iSide][iSol][iEq] = 0.0;
      }
    }

    // volume term D g of this cell
    addGradVarsVolumeTerm(gradVarsSolPnts,m_neighbCellFluxProjVects[iSide],*m_solSolDep,*m_solPolyDerivAtSolPnts,m_nbrSolSolDep,
                          m_nbrSolPnts,m_nbrEqs,m_dim,m_projectedCorr,m_compactGradsSolPnts[iSide]);

    // eta times the lifting of this face only, with the jump g_avg - g_own
    for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
    {
      const CFuint flxIdx = (*m_faceFlxPntConnPerOrient)[m_orient][iSide][iFlx];

      m_nbrSolDep = ((*m_flxSolDep)[flxIdx]).size();

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        const CFreal avgGradVars = 0.5*(gradVarsFlxPntL(iEq,iFlx) + gradVarsFlxPntR(iEq,iFlx));
        const CFreal ownGradVars = (iSide == LEFT) ? gradVarsFlxPntL(iEq,iFlx) : gradVarsFlxPntR(iEq,iFlx);
        const CFreal gradVarsJump = m_br2Eta*(avgGradVars - ownGradVars);

        addGradVarsLifting(gradVarsJump,m_faceJacobVecSizeFlxPnts[iFlx][iSide],m_unitNormalFlxPnts[iFlx],
                           (*m_flxSolDep)[flxIdx],m_nbrSolDep,m_corrFctDiv,flxIdx,iEq,m_projectedCorr,m_compactGradsSolPnts[iSide]);
      }
    }

    // divide by the Jacobian determinant
    for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
    {
      const CFreal invJacobDet = 1.0/m_solJacobDet[iSide][iSol];

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        m_compactGradsSolPnts[iSide][iSol][iEq] *= invJacobDet;
      }
    }

    // extrapolate to the flux points of this face
    extrapolateGradsToFlxPnts(m_compactGradsSolPnts[iSide],(*m_faceFlxPntConnPerOrient)[m_orient][iSide],m_nbrFaceFlxPnts,
                              *m_flxSolDep,*m_solPolyValsAtFlxPnts,m_nbrEqs,(faceGrads ? (*faceGrads)[iSide] : m_cellGradFlxPnt[iSide]));
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::addGradientFaceCorrections(const bool artificialViscosity)
{
  DataHandle< vector< RealVector > > gradients = artificialViscosity ? socket_gradientsAV.getDataHandle() : socket_gradients.getDataHandle();

  // gradient variables at the solution points of both cells
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    if (artificialViscosity)
    {
      setAVGradientVars(*m_states[iSide],m_nbrSolPnts,m_gradVarsSolPnts[iSide]);
    }
    else
    {
      computeCellGradVars(*m_states[iSide],m_gradVarsSolPnts[iSide]);
    }

    for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
    {
      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        m_compactGradsSolPnts[iSide][iSol][iEq] = 0.0;
      }
    }
  }

  // liftings of the face: L_f (g_avg - g_own) for both cells
  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    for (CFuint iSide = 0; iSide < 2; ++iSide)
    {
      const CFuint flxIdx = (*m_faceFlxPntConnPerOrient)[m_orient][iSide][iFlx];

      extrapolateGradVarsToFlxPnt(m_gradVarsSolPnts[iSide],(*m_flxSolDep)[flxIdx],(*m_solPolyValsAtFlxPnts)[flxIdx],m_nbrEqs,m_flxPntGradVars);

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        m_gradVarsFlxPnt[iSide](iEq,iFlx) = m_flxPntGradVars[iEq];
      }
    }

    for (CFuint iSide = 0; iSide < 2; ++iSide)
    {
      const CFuint otherSide = (iSide == LEFT) ? RIGHT : LEFT;
      const CFuint flxIdx = (*m_faceFlxPntConnPerOrient)[m_orient][iSide][iFlx];

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        const CFreal gradVarsJump = interiorGradVarsJump(m_gradVarsFlxPnt[iSide](iEq,iFlx),m_gradVarsFlxPnt[otherSide](iEq,iFlx));

        addGradVarsLifting(gradVarsJump,m_faceJacobVecSizeFlxPnts[iFlx][iSide],m_unitNormalFlxPnts[iFlx],(*m_flxSolDep)[flxIdx],
                           (*m_flxSolDep)[flxIdx].size(),m_corrFctDiv,flxIdx,iEq,m_projectedCorr,m_compactGradsSolPnts[iSide]);
      }
    }
  }

  // add them to the gradients
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
    {
      const CFuint solID = (*m_states[iSide])[iSol]->getLocalID();

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        gradients[solID][iEq] += m_compactGradsSolPnts[iSide][iSol][iEq];
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::addGradientVolumeTerm(const bool artificialViscosity)
{
  // Jacobian determinants and mapped coordinate plane normals at the solution points
  const std::valarray< CFreal > jacobDet = m_cell->computeGeometricShapeFunctionJacobianDeterminant(*m_solPntsLocalCoords);

  for (CFuint iDim = 0; iDim < m_dim; ++iDim)
  {
    m_cellFluxProjVects[iDim] = m_cell->computeMappedCoordPlaneNormalAtMappedCoords(m_dimList[iDim],*m_solPntsLocalCoords);
  }

  DataHandle< vector< RealVector > > gradients = artificialViscosity ? socket_gradientsAV.getDataHandle() : socket_gradients.getDataHandle();

  // gradient variables at the solution points
  if (artificialViscosity)
  {
    setAVGradientVars(*m_cellStates,m_nbrSolPnts,m_gradVarsSolPnts[LEFT]);
  }
  else
  {
    computeCellGradVars(*m_cellStates,m_gradVarsSolPnts[LEFT]);
  }

  // volume term D g
  for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
  {
    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      m_compactGradsSolPnts[LEFT][iSol][iEq] = 0.0;
    }
  }

  addGradVarsVolumeTerm(m_gradVarsSolPnts[LEFT],m_cellFluxProjVects,*m_solSolDep,*m_solPolyDerivAtSolPnts,m_nbrSolSolDep,
                        m_nbrSolPnts,m_nbrEqs,m_dim,m_projectedCorr,m_compactGradsSolPnts[LEFT]);

  // add it to the lifted gradients and divide by the Jacobian determinant
  for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
  {
    const CFuint solID = (*m_cellStates)[iSol]->getLocalID();

    const CFreal invJacobDet = 1.0/jacobDet[iSol];

    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      gradients[solID][iEq] += m_compactGradsSolPnts[LEFT][iSol][iEq];
      gradients[solID][iEq] *= invJacobDet;
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::setAVGradientVars(const std::vector< State* >& states, const CFuint nbrStates, RealMatrix& values)
{
  const bool isSet = FluxReconstructionMethod::setAVGradientVars(states,nbrStates,true,getMethodData().getUpdateVarStr(),
                                                                getMethodData().getUpdateToSolutionVecTrans(),m_nbrEqs,values);

  if (!isSet)
  {
    throw Common::BadValueException(FromHere(),"Artificial viscosity gradients are not implemented for update variables "+getMethodData().getUpdateVarStr()+": use Cons, Puvt or RhoivtTv.");
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeCompactBR2FaceGradientsAV(std::vector< std::vector< std::vector< RealVector* > > >* faceGrads)
{
  // artificial viscosity gradient variables at the solution points and extrapolated to the flux points of the face
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    setAVGradientVars(*m_states[iSide],m_nbrSolPnts,m_gradVarsSolPnts[iSide]);

    for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
    {
      const CFuint flxIdx = (*m_faceFlxPntConnPerOrient)[m_orient][iSide][iFlx];

      extrapolateGradVarsToFlxPnt(m_gradVarsSolPnts[iSide],(*m_flxSolDep)[flxIdx],(*m_solPolyValsAtFlxPnts)[flxIdx],m_nbrEqs,m_flxPntGradVars);

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        m_gradVarsFlxPnt[iSide](iEq,iFlx) = m_flxPntGradVars[iEq];
      }
    }
  }

  computeCompactBR2FaceGradients(m_gradVarsSolPnts[LEFT],m_gradVarsSolPnts[RIGHT],m_gradVarsFlxPnt[LEFT],m_gradVarsFlxPnt[RIGHT],faceGrads);
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeCompactBR2BndFaceGradientAV(GeometricEntity& cell,
                                                                   GeometricEntity& face,
                                                                   const CFuint iFace,
                                                                   Common::SafePtr< BCStateComputer > bc,
                                                                   const std::vector< RealVector >& unitNormals,
                                                                   const std::vector< RealVector >& flxPntCoords,
                                                                   std::vector< std::vector< RealVector* > >& faceGrads)
{
  const std::vector< CFuint >& flxPntConn = (*m_faceFlxPntConn)[iFace];
  const CFuint nbrFaceFlxPnts = flxPntConn.size();
  const std::vector< State* >& cellStates = *(cell.getStates());

  // artificial viscosity gradient variables at the solution points
  setAVGradientVars(cellStates,m_nbrSolPnts,m_gradVarsSolPnts[LEFT]);

  // states extrapolated to the flux points of this face, their unit normals and coordinates
  std::vector< State* >& intStates = m_bndIntStatesFlxPnt[nbrFaceFlxPnts];
  std::vector< State* >& ghostStates = m_bndGhostStatesFlxPnt[nbrFaceFlxPnts];
  std::vector< RealVector >& bndUnitNormals = m_bndUnitNormalFlxPnts[nbrFaceFlxPnts];
  std::vector< RealVector >& bndFlxPntCoords = m_bndFlxPntCoords[nbrFaceFlxPnts];

  for (CFuint iFlx = 0; iFlx < nbrFaceFlxPnts; ++iFlx)
  {
    *(intStates[iFlx]) = 0.0;
    *(ghostStates[iFlx]) = 0.0;

    for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
    {
      *(intStates[iFlx]) += (*m_solPolyValsAtFlxPnts)[flxPntConn[iFlx]][iSol]*(*(cellStates[iSol]));
    }

    bndUnitNormals[iFlx] = unitNormals[iFlx];
    bndFlxPntCoords[iFlx] = flxPntCoords[iFlx];
  }

  // ghost states of the boundary condition and their gradient variables
  bc->setFace(&face);
  bc->computeGhostStates(intStates,ghostStates,bndUnitNormals,bndFlxPntCoords);

  setAVGradientVars(ghostStates,nbrFaceFlxPnts,m_bndGhostGradVars);

  // metrics of the cell
  for (CFuint iDim = 0; iDim < m_dim; ++iDim)
  {
    m_bndCellFluxProjVects[iDim] = cell.computeMappedCoordPlaneNormalAtMappedCoords(m_dimList[iDim],*m_solPntsLocalCoords);
  }

  m_bndSolJacobDet = cell.computeGeometricShapeFunctionJacobianDeterminant(*m_solPntsLocalCoords);

  // volume term D g
  for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
  {
    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      m_compactGradsSolPnts[LEFT][iSol][iEq] = 0.0;
    }
  }

  addGradVarsVolumeTerm(m_gradVarsSolPnts[LEFT],m_bndCellFluxProjVects,*m_solSolDep,*m_solPolyDerivAtSolPnts,m_nbrSolSolDep,
                        m_nbrSolPnts,m_nbrEqs,m_dim,m_projectedCorr,m_compactGradsSolPnts[LEFT]);

  // eta times the lifting of this face, with the jump 0.5*(g + g_ghost) - g
  DataHandle< vector< CFreal > > faceJacobVecSizeFaceFlxPnts = socket_faceJacobVecSizeFaceFlxPnts.getDataHandle();

  for (CFuint iFlx = 0; iFlx < nbrFaceFlxPnts; ++iFlx)
  {
    const CFuint flxIdx = flxPntConn[iFlx];

    extrapolateGradVarsToFlxPnt(m_gradVarsSolPnts[LEFT],(*m_flxSolDep)[flxIdx],(*m_solPolyValsAtFlxPnts)[flxIdx],m_nbrEqs,m_flxPntGradVars);

    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      const CFreal gradVarsJump = m_br2Eta*interiorGradVarsJump(m_flxPntGradVars[iEq],m_bndGhostGradVars(iEq,iFlx));

      addGradVarsLifting(gradVarsJump,faceJacobVecSizeFaceFlxPnts[face.getID()][iFlx]*(*m_faceLocalDir)[iFace],bndUnitNormals[iFlx],
                         (*m_flxSolDep)[flxIdx],(*m_flxSolDep)[flxIdx].size(),m_corrFctDiv,flxIdx,iEq,m_projectedCorr,m_compactGradsSolPnts[LEFT]);
    }
  }

  // divide by the Jacobian determinant
  for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
  {
    const CFreal invJacobDet = 1.0/m_bndSolJacobDet[iSol];

    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      m_compactGradsSolPnts[LEFT][iSol][iEq] *= invJacobDet;
    }
  }

  // extrapolate to the flux points of this face
  extrapolateGradsToFlxPnts(m_compactGradsSolPnts[LEFT],flxPntConn,nbrFaceFlxPnts,*m_flxSolDep,*m_solPolyValsAtFlxPnts,m_nbrEqs,faceGrads);
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeBndFacesAVResidual(GeometricEntity& cell,
                                                          const std::vector< bool >& isFaceOnBoundary,
                                                          const std::vector< CFuint >& faceBCIdx,
                                                          const std::vector< CFreal >& epsilons,
                                                          RealVector& residual)
{
  cf_assert(residual.size() == m_nbrSolPnts*m_nbrEqs);

  residual = 0.0;

  const std::vector< GeometricEntity* >* faces = cell.getNeighborGeos();
  const CFuint nbrFaces = faces->size();

  DataHandle< vector< CFreal > > faceJacobVecSizeFaceFlxPnts = socket_faceJacobVecSizeFaceFlxPnts.getDataHandle();

  for (CFuint iFace = 0; iFace < nbrFaces; ++iFace)
  {
    // internal faces, and partition faces (neighbour cell on another process), have no boundary flux
    if (!isFaceOnBoundary[iFace] || FluxReconstructionSolverData::isPartitionFaceBCIdx(faceBCIdx[iFace]))
    {
      continue;
    }

    GeometricEntity& face = *(*faces)[iFace];

    const std::vector< CFuint >& flxPntConn = (*m_faceFlxPntConn)[iFace];
    const CFuint nbrFaceFlxPnts = flxPntConn.size();

    // local coordinates of the flux points, depending on the face type
    const std::vector< RealVector >& flxLocalCoords = m_dim > 2 ? (*m_faceFlxPntsLocalCoordsPerType)[face.getShape() == CFGeoShape::TRIAG ? 0 : 1] : *m_flxLocalCoords;

    // unit normals and coordinates of the flux points
    const std::vector< RealVector > faceJacobVecs = face.computeFaceJacobDetVectorAtMappedCoords(flxLocalCoords);

    std::vector< RealVector >& unitNormals = m_bndUnitNormalFlxPnts[nbrFaceFlxPnts];
    std::vector< RealVector >& flxPntCoords = m_bndFlxPntCoords[nbrFaceFlxPnts];

    for (CFuint iFlx = 0; iFlx < nbrFaceFlxPnts; ++iFlx)
    {
      unitNormals[iFlx] = m_mappedFaceNormalDir*faceJacobVecs[iFlx]/faceJacobVecSizeFaceFlxPnts[face.getID()][iFlx];
      flxPntCoords[iFlx] = face.computeCoordFromMappedCoord(flxLocalCoords[iFlx]);
    }

    // compact BR2 gradient of the artificial viscosity variables on this face
    computeCompactBR2BndFaceGradientAV(cell,face,iFace,getMethodData().getFaceBCStateComputer(faceBCIdx[iFace]),unitNormals,flxPntCoords,m_bndFaceGradPtrsAV);

    for (CFuint iFlx = 0; iFlx < nbrFaceFlxPnts; ++iFlx)
    {
      const CFuint flxIdx = flxPntConn[iFlx];

      // artificial viscosity extrapolated to the flux point
      CFreal epsilon = 0.0;

      for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
      {
        epsilon += (*m_solPolyValsAtFlxPnts)[flxIdx][iSol]*epsilons[iSol];
      }

      // common flux eps*q_b.n in the mapped coordinate frame
      m_bndFlxPntFluxAV = 0.0;

      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        for (CFuint iDim = 0; iDim < m_dim; ++iDim)
        {
          m_bndFlxPntFluxAV[iEq] += epsilon*m_bndFaceGradsAV[iFlx][iEq][iDim]*unitNormals[iFlx][iDim];
        }
      }

      m_bndFlxPntFluxAV *= faceJacobVecSizeFaceFlxPnts[face.getID()][iFlx]*(*m_faceLocalDir)[iFace];

      // lift it with the correction functions
      for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
      {
        for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
        {
          residual[iSol*m_nbrEqs+iEq] += m_corrFctDiv[iSol][flxIdx]*m_bndFlxPntFluxAV[iEq];
        }
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::setFaceData(CFuint faceID)
{
  // get the correct flxPntsLocalCoords depending on the face type (only applied for Prism for now @todo but also needed if hybrid grids)
  if (m_dim>2)
  {
    // get face geo
    const CFGeoShape::Type geo = m_face->getShape(); 

    if (geo == CFGeoShape::TRIAG) // triag face
    {
      (*m_flxLocalCoords) = (*m_faceFlxPntsLocalCoordsPerType)[0];
    }
    else  // quad face
    {
      (*m_flxLocalCoords) = (*m_faceFlxPntsLocalCoordsPerType)[1];
    } 

  }

  // compute face Jacobian vectors
  m_faceJacobVecs = m_face->computeFaceJacobDetVectorAtMappedCoords(*m_flxLocalCoords);
  
  // radius of the flux points (axisymmetric only)
  setFlxPntRadii();

  // Loop over flux points to set the normal vectors
  for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrFaceFlxPnts; ++iFlxPnt)
  {
    // get face Jacobian vector sizes in the flux points
    DataHandle< vector< CFreal > > faceJacobVecSizeFaceFlxPnts = socket_faceJacobVecSizeFaceFlxPnts.getDataHandle();
  
    // get face Jacobian vector size
    m_faceJacobVecAbsSizeFlxPnts[iFlxPnt] = faceJacobVecSizeFaceFlxPnts[faceID][iFlxPnt];

    // set face Jacobian vector size with sign depending on mapped coordinate direction
    m_faceJacobVecSizeFlxPnts[iFlxPnt][LEFT] = m_faceJacobVecAbsSizeFlxPnts[iFlxPnt]*(*m_faceMappedCoordDir)[m_orient][LEFT];
    m_faceJacobVecSizeFlxPnts[iFlxPnt][RIGHT] = m_faceJacobVecAbsSizeFlxPnts[iFlxPnt]*(*m_faceMappedCoordDir)[m_orient][RIGHT];

    // set unit normal vector
    m_unitNormalFlxPnts[iFlxPnt] = m_mappedFaceNormalDir*m_faceJacobVecs[iFlxPnt]/m_faceJacobVecAbsSizeFlxPnts[iFlxPnt];
  }
  
  // compute Jacobian determinants
  // Find a way to avoid havin to compute this!
  m_jacobDets[LEFT] = m_cells[LEFT]->computeGeometricShapeFunctionJacobianDeterminant((*m_faceFlxPntCellMappedCoords)[m_orient][LEFT]);
  m_jacobDets[RIGHT] = m_cells[RIGHT]->computeGeometricShapeFunctionJacobianDeterminant((*m_faceFlxPntCellMappedCoords)[m_orient][RIGHT]);

  // compute inverse characteristic lengths
  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    m_faceInvCharLengths[iFlx] = m_faceJacobVecAbsSizeFlxPnts[iFlx]/(m_jacobDets[LEFT][iFlx] + m_jacobDets[RIGHT][iFlx]);
  }
  
  // get the gradients datahandle
  DataHandle< vector< RealVector > > gradients = socket_gradients.getDataHandle();

  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    for (CFuint iState = 0; iState < m_nbrSolPnts; ++iState)
    {
      const CFuint stateID = (*(m_states[iSide]))[iState]->getLocalID();
      m_cellGrads[iSide][iState] = &gradients[stateID];
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::setFlxPntRadii()
{
  if (!m_axisymmetric) return;
  
  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    m_flxPntRadius[iFlx] = m_face->computeCoordFromMappedCoord((*m_flxLocalCoords)[iFlx])[YY];
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeFlxPntStatesAndGrads()
{
  // loop over flx pnts to extrapolate the states to the flux points
  for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrFaceFlxPnts; ++iFlxPnt)
  {
    // local flux point indices in the left and right cell
    const CFuint flxPntIdxL = (*m_faceFlxPntConnPerOrient)[m_orient][LEFT][iFlxPnt];
    const CFuint flxPntIdxR = (*m_faceFlxPntConnPerOrient)[m_orient][RIGHT][iFlxPnt];
    
    // reset states in flx pnt
    *(m_cellStatesFlxPnt[LEFT][iFlxPnt]) = 0.0;
    *(m_cellStatesFlxPnt[RIGHT][iFlxPnt]) = 0.0;

    // reset the grads in the flx pnts
    for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
    {
      *(m_cellGradFlxPnt[LEFT][iFlxPnt][iVar]) = 0.0;
      *(m_cellGradFlxPnt[RIGHT][iFlxPnt][iVar]) = 0.0;
    }

    // extrapolate the left and right states to the flx pnts
    m_nbrSolDep = ((*m_flxSolDep)[flxPntIdxL]).size();
    for (CFuint iSol = 0; iSol < m_nbrSolDep; ++iSol)
    {
      const CFuint solIdxL = (*m_flxSolDep)[flxPntIdxL][iSol];
      const CFuint solIdxR = (*m_flxSolDep)[flxPntIdxR][iSol];
 
      // add the contributions of the current sol pnt
      *(m_cellStatesFlxPnt[LEFT][iFlxPnt]) += (*m_solPolyValsAtFlxPnts)[flxPntIdxL][solIdxL]*(*((*(m_states[LEFT]))[solIdxL]));
      *(m_cellStatesFlxPnt[RIGHT][iFlxPnt]) += (*m_solPolyValsAtFlxPnts)[flxPntIdxR][solIdxR]*(*((*(m_states[RIGHT]))[solIdxR]));

      for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
      {
        *(m_cellGradFlxPnt[LEFT][iFlxPnt][iVar]) += (*m_solPolyValsAtFlxPnts)[flxPntIdxL][solIdxL]*((*(m_cellGrads[LEFT][solIdxL]))[iVar]);
    *(m_cellGradFlxPnt[RIGHT][iFlxPnt][iVar]) += (*m_solPolyValsAtFlxPnts)[flxPntIdxR][solIdxR]*((*(m_cellGrads[RIGHT][solIdxR]))[iVar]);
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeDivDiscontFlx(vector< RealVector >& residuals)
{
  // reset the extrapolated fluxes
  for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrTotalFlxPnts; ++iFlxPnt)
  {
    m_extrapolatedFluxes[iFlxPnt] = 0.0;
  }

  // Loop over solution points to calculate the discontinuous flux.
  for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
  {
    for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
    {
      *(m_tempGrad[iVar]) = (*(m_cellGrads[0][iSolPnt]))[iVar];
    }

    m_avgSol = *((*m_cellStates)[iSolPnt]->getData());

    prepareSolPntFluxComputation((*m_cellStates)[iSolPnt]->getLocalID());

    // calculate the discontinuous flux projected on x, y, z-directions
    for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
    {
//       m_contFlx[iSolPnt][iDim] = m_diffusiveVarSet->getFlux(m_avgSol,grad,m_cellFluxProjVects[iDim][iSolPnt],0);
       computeFlux(m_avgSol,m_tempGrad,m_cellFluxProjVects[iDim][iSolPnt],getSolPntRadius(*(*m_cellStates)[iSolPnt]),m_contFlx[iSolPnt][iDim]);
//       for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
//        {
//       if (m_cell->getID() == 11) CFLog(INFO,"iSol: " << iSolPnt << ", iDir: " << iDim << ", iEq: " << iEq << ", state: " << m_avgSol[iEq] <<
//               ", grad: " << (*(m_tempGrad[iEq]))[iDim] << ", n: " << m_cellFluxProjVects[iDim][iSolPnt] << ", flx: " << m_contFlx[iSolPnt][iDim][iEq] << "\n");
//       }

    }

    for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrFlxDep; ++iFlxPnt)
    {
      const CFuint flxIdx = (*m_solFlxDep)[iSolPnt][iFlxPnt];
      const CFuint dim = (*m_flxPntFlxDim)[flxIdx];

      m_extrapolatedFluxes[flxIdx] += (*m_solPolyValsAtFlxPnts)[flxIdx][iSolPnt]*(m_contFlx[iSolPnt][dim]);
    }
  }

  // Loop over solution pnts to calculate the divergence of the discontinuous flux
  for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
  {
    // reset the divergence of FC
    residuals[iSolPnt] = 0.0;

    // Loop over solution pnt to count factor of all sol pnt polys
    for (CFuint jSolPnt = 0; jSolPnt < m_nbrSolSolDep; ++jSolPnt)
    {
      const CFuint jSolIdx = (*m_solSolDep)[iSolPnt][jSolPnt];

      // Loop over deriv directions and sum them to compute divergence
      for (CFuint iDir = 0; iDir < m_dim; ++iDir)
      {
        const CFreal polyCoef = (*m_solPolyDerivAtSolPnts)[iSolPnt][iDir][jSolIdx];

        // Loop over conservative fluxes
        for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
        {
          // Store divFD in the vector that will be divFC
          residuals[iSolPnt][iEq] += polyCoef*(m_contFlx[jSolIdx][iDir][iEq]);
          //if (m_cell->getID() == 11) CFLog(INFO,"State: " << iSolPnt << ", jSol: " << jSolIdx << ", iDir: " << iDir << ", var: " << iEq << ", flx: " << m_contFlx[jSolIdx][iDir][iEq] << "\n");
    }
      }
    }

    for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrFlxDep; ++iFlxPnt)
    {
      const CFuint flxIdx = (*m_solFlxDep)[iSolPnt][iFlxPnt];

      // get the divergence of the correction function
      const CFreal divh = m_corrFctDiv[iSolPnt][flxIdx];
  
      // Fill in the corrections
      for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
      {
        residuals[iSolPnt][iVar] += -m_extrapolatedFluxes[flxIdx][iVar] * divh;
//if (m_cell->getID() == 11 && iVar == 2) CFLog(INFO,"State: " << iSolPnt << ", iFlx: " << flxIdx << ", var: "
//        << iVar << ", up: " << -m_extrapolatedFluxes[flxIdx][iVar] * divh << ", flux: " << -m_extrapolatedFluxes[flxIdx][iVar] << ", divh: " << divh << "\n");
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::setCellData()
{
  // create a list of the dimensions in which the deriv will be calculated
  for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
  {
    m_cellFluxProjVects[iDim] = m_cell->computeMappedCoordPlaneNormalAtMappedCoords(m_dimList[iDim],*m_solPntsLocalCoords);
  }
  
  // get the gradients datahandle
  DataHandle< vector< RealVector > > gradients = socket_gradients.getDataHandle();

  // get the grads in the current cell
  for (CFuint iState = 0; iState < m_nbrSolPnts; ++iState)
  {
    const CFuint stateID = (*(m_cellStates))[iState]->getLocalID();
    m_cellGrads[0][iState] = &gradients[stateID];
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::updateRHS()
{
  // get the datahandle of the rhs
  DataHandle< CFreal > rhs = socket_rhs.getDataHandle();

  // get residual factor
  const CFreal resFactor = getMethodData().getResFactor();

  // update rhs
  for (CFuint iState = 0; iState < m_nbrSolPnts; ++iState)
  {
    CFuint resID = m_nbrEqs*( (*m_cellStates)[iState]->getLocalID() );
    for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
    {
      rhs[resID+iVar] += resFactor*m_divContFlx[iState][iVar];
    }
  }
}


//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::updateWaveSpeed()
{
  // get the datahandle of the update coefficients
  DataHandle<CFreal> updateCoeff = socket_updateCoeff.getDataHandle();

  // loop over the sol pnts of both sides to update the wave speeds
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    const CFuint nbrSolPnts = m_states[iSide]->size();
    for (CFuint iSol = 0; iSol < nbrSolPnts; ++iSol)
    {
      const CFuint solID = (*m_states[iSide])[iSol]->getLocalID();
      updateCoeff[solID] += m_waveSpeedUpd[iSide]*(2.0*m_order+1);
      CFLog(DEBUG_MIN, "updateCoeff = " << updateCoeff[solID] << "\n");
    }
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeCorrection(CFuint side, vector< RealVector >& corrections)
{
  cf_assert(corrections.size() == m_nbrSolPnts);

  for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
  {
    // reset the corrections which will be stored in divContFlx in order to be able to reuse updateRHS()
    corrections[iSolPnt] = 0.0;
  }
  
  // loop over sol pnts to compute the corrections
  for (CFuint iFlxPnt = 0; iFlxPnt < m_nbrFaceFlxPnts; ++iFlxPnt)
  {
    const CFuint flxIdx = (*m_faceFlxPntConnPerOrient)[m_orient][side][iFlxPnt];

    // the current correction factor (stored in cellFlx)
    const RealVector& currentCorrFactor = m_cellFlx[side][iFlxPnt];

    // compute the term due to each flx pnt
    m_nbrSolDep = ((*m_flxSolDep)[flxIdx]).size();
    for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolDep; ++iSolPnt)
    {
      const CFuint solIdx = (*m_flxSolDep)[flxIdx][iSolPnt];

      // divergence of the correction function
      const CFreal divh = m_corrFctDiv[solIdx][flxIdx];
    
      // Fill in the corrections
      for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
      {
        corrections[solIdx][iVar] += currentCorrFactor[iVar] * divh;
//if (m_cells[side]->getID() == 11 && iVar == 2 && flxIdx == 1) CFLog(INFO, "State: " << solIdx << ", flx: " << flxIdx << ", var: " << iVar << ", up: " << currentCorrFactor[iVar] * divh << ", divh: " << divh << "\n");
      }
    }
  }
  
  // in order to use updateRHS, m_cellStates should have the correct states
  m_cellStates = m_cells[side]->getStates();
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::divideByJacobDet()
{
  // this is achieved by multiplying the update coefs with the Jacobian determinant
  // (and dividing by the cell volume)

  // get the updateCoeff
  DataHandle< CFreal > updateCoeff = socket_updateCoeff.getDataHandle();

  // get the cell volume
  const CFreal invCellVolume = 1.0/m_cell->computeVolume();

  // get jacobian determinants at solution points
  const std::valarray<CFreal> jacobDet =
      m_cell->computeGeometricShapeFunctionJacobianDeterminant(*m_solPntsLocalCoords);

  // get number of solution points
  const CFuint nbrSolPnts = m_cellStates->size();

  // loop over residuals
  for (CFuint iSol = 0; iSol < nbrSolPnts; ++iSol)
  {
    // get solution point ID
    const CFuint solID = (*m_cellStates)[iSol]->getLocalID();

    // divide update coeff by volume
    updateCoeff[solID] *= jacobDet[iSol]*invCellVolume;
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeWaveSpeedUpdates(vector< CFreal >& waveSpeedUpd)
{
  // compute the wave speed updates for the neighbouring cells
  cf_assert(waveSpeedUpd.size() == 2);
  CFreal visc = 1.0;

  // get the correct m_faceIntegrationCoefs depending on the face type (only applicable for Prism for now) @todo should be updated for hybrid grid
  if (m_dim>2)
  {
    // get face geo
    const CFGeoShape::Type geo = m_face->getShape(); 

    if (geo == CFGeoShape::TRIAG) // triag face
    {
      //(*m_faceIntegrationCoefs).resize(m_nbrFaceFlxPnts);
      (m_faceIntegrationCoefs) = &(*m_faceIntegrationCoefsPerType)[0];
    }
    else  // quad face
    {
      //(*m_faceIntegrationCoefs).resize(m_nbrFaceFlxPnts);
      (m_faceIntegrationCoefs) = &(*m_faceIntegrationCoefsPerType)[1];
    } 
  }
  
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    waveSpeedUpd[iSide] = 0.0;
    //for (CFuint iFlx = 0; iFlx < m_cellFlx[iSide].size(); ++iFlx)
    for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
    {
      const CFreal jacobXJacobXIntCoef = m_faceJacobVecAbsSizeFlxPnts[iFlx]*
                                 m_faceJacobVecAbsSizeFlxPnts[iFlx]*
                                   (*m_faceIntegrationCoefs)[iFlx]*
                                   m_cflConvDiffRatio;
      
      // transform update states to physical data to calculate eigenvalues
      waveSpeedUpd[iSide] += visc*jacobXJacobXIntCoef/m_cellVolume[iSide];
    }
    //if (waveSpeedUpd[iSide] > 10.0) CFLog(INFO, "wvspDiff: " << waveSpeedUpd[iSide] << "\n");
  }
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::computeFlux(const RealVector& values, const std::vector< RealVector* >& gradients, const RealVector& normal, const CFreal& radius, RealVector& flux)
{
  flux = m_diffusiveVarSet->getFlux(values,gradients,normal,radius);
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::setup()
{
  CFAUTOTRACE;
  CFLog(VERBOSE, "Diff setup\n");
  // setup parent class
  FluxReconstructionSolverCom::setup();
  
  // get the diffusive varset, the Null one gives the states themselves
  m_diffusiveVarSet = getMethodData().getDiffusiveVar();

  // multiplier of the face lifting in the compact BR2 face gradient
  m_br2Eta = getMethodData().getBR2Eta();
  
  // get face builder
  m_faceBuilder = getMethodData().getFaceBuilder();
  
  // get cell builder
  m_cellBuilder = getMethodData().getStdTrsGeoBuilder();
  
  // get the Riemann flux
  m_riemannFluxComputer = getMethodData().getRiemannFlux();
  
  // get the correction function computer
  m_corrFctComputer = getMethodData().getCorrectionFunction();
  
  m_waveSpeedUpd.resize(2);
  
  // get the local spectral FD data
  vector< FluxReconstructionElementData* >& frLocalData = getMethodData().getFRLocalData();
  cf_assert(frLocalData.size() > 0);
  // for now, there should be only one type of element
  cf_assert(frLocalData.size() == 1);
  
  const CFPolyOrder::Type order = frLocalData[0]->getPolyOrder();
  
  m_order = static_cast<CFuint>(order);

  elemShape = frLocalData[0]->getShape();
  
  //Setting ndimplus, needed for Triag (and tetra, prism)
  if (elemShape == CFGeoShape::TRIAG || elemShape == CFGeoShape::TETRA || elemShape == CFGeoShape::PRISM)
    {
      m_ndimplus=1;
    }
  else
    {
      m_ndimplus=0;
    }

  if (elemShape == CFGeoShape::TETRA)  // numbering convention in tetra requires face->computeFaceJacobDetVectorAtMappedCoords with -1 factor
    {
      m_mappedFaceNormalDir= -1.;
    }
  else
    {
      m_mappedFaceNormalDir= 1.;
    }
  // compute flux point coordinates
  SafePtr< vector<RealVector> > flxLocalCoords = frLocalData[0]->getFaceFlxPntsFaceLocalCoords();
  m_nbrFaceFlxPnts = flxLocalCoords->size();

   if (elemShape == CFGeoShape::PRISM)  // (Max number of face flx pnts)
    {
      m_nbrFaceFlxPnts=(order+1)*(order+1);
    }
  
  //Max number of flux points per face (relevant only for Prisms)
  m_nbFaceFlxPntsMax= m_nbrFaceFlxPnts; 
  // number of sol points
  m_nbrSolPnts = frLocalData[0]->getNbrOfSolPnts();

  cf_assert(m_nbrSolPnts == (frLocalData[0]->getSolPntsLocalCoords())->size());

  // dimensionality and number of equations
  m_dim   = PhysicalModelStack::getActive()->getDim();
  m_nbrEqs = PhysicalModelStack::getActive()->getNbEq();
  
  // get solution point local coordinates
  m_solPntsLocalCoords = frLocalData[0]->getSolPntsLocalCoords();
    
  // get flux point local coordinates
  m_flxPntsLocalCoords = frLocalData[0]->getFlxPntsLocalCoords();
   
  // get the face - flx pnt connectivity per orient
  m_faceFlxPntConnPerOrient = frLocalData[0]->getFaceFlxPntConnPerOrient();
    
  // get the face connectivity per orientation
  m_faceConnPerOrient = frLocalData[0]->getFaceConnPerOrient();
  
  // get the face integration coefficient
  m_faceIntegrationCoefs = frLocalData[0]->getFaceIntegrationCoefs();

  // get the face integration coefficient depending on the face type
  m_faceIntegrationCoefsPerType = frLocalData[0]->getFaceIntegrationCoefsPerType();  
  
  // get flux point mapped coordinate directions per orient
  m_faceMappedCoordDir = frLocalData[0]->getFaceMappedCoordDirPerOrient();
  
  // get flux point mapped coordinate directions
  m_faceLocalDir = frLocalData[0]->getFaceMappedCoordDir();
    
  // get the face - flx pnt connectivity
  m_faceFlxPntConn = frLocalData[0]->getFaceFlxPntConn();
  
  // get convective/diffusive CFL ratio
  m_cflConvDiffRatio = frLocalData[0]->getCFLConvDiffRatio();
  
  // get the coefs for extrapolation of the states to the flx pnts
  m_solPolyValsAtFlxPnts = frLocalData[0]->getCoefSolPolyInFlxPnts();
  
  // get the coefs for derivation of the states in the sol pnts
  m_solPolyDerivAtSolPnts = frLocalData[0]->getCoefSolPolyDerivInSolPnts();
  
  // get face flux point cell mapped coordinates
  m_faceFlxPntCellMappedCoords = frLocalData[0]->getFaceFlxPntCellMappedCoordsPerOrient();
  
  // get the dimension on which to project the flux in a flux point
  m_flxPntFlxDim = frLocalData[0]->getFluxPntFluxDim();

  // get the face local coords of the flux points on one face
  m_flxLocalCoords = frLocalData[0]->getFaceFlxPntsFaceLocalCoords();

  // get the face local coords of the flux points on one face depending on the face type
  m_faceFlxPntsLocalCoordsPerType = frLocalData[0]->getFaceFlxPntsLocalCoordsPerType();

  m_flxSolDep = frLocalData[0]->getFlxPntSolDependency();
  
  m_solSolDep = frLocalData[0]->getSolPntSolDependency();

  m_solFlxDep = frLocalData[0]->getSolPntFlxDependency();

  m_nbrSolDep = ((*m_flxSolDep)[0]).size();
  m_nbrFlxDep = ((*m_solFlxDep)[0]).size();
  m_nbrSolSolDep = ((*m_solSolDep)[0]).size();
  
  // create internal and ghost states
  m_cellStatesFlxPnt.resize(2);
  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    m_cellStatesFlxPnt[LEFT].push_back(new State());
    m_cellStatesFlxPnt[RIGHT].push_back(new State());
  }
  
  RealVector dummyCoord;
  dummyCoord.resize(m_dim);
  dummyCoord = 0.0;

  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    m_cellStatesFlxPnt[LEFT][iFlx]->setLocalID(iFlx);
    m_cellStatesFlxPnt[RIGHT][iFlx]->setLocalID(iFlx);
    
    m_cellStatesFlxPnt[LEFT][iFlx]->setSpaceCoordinates(new Node(dummyCoord,false));
    m_cellStatesFlxPnt[RIGHT][iFlx]->setSpaceCoordinates(new Node(dummyCoord,false));
  }
  
  for (CFuint iFlxPnt = 0; iFlxPnt < m_flxPntsLocalCoords->size(); ++iFlxPnt)
  {
    RealVector temp(m_nbrEqs);
    m_extrapolatedFluxes.push_back(temp);
  }
  
  // Resize vectors
  m_cells.resize(2);
  m_states.resize(2);
  m_cellFlx.resize(2);
  m_cellGrads.resize(2);
  m_cellGradFlxPnt.resize(2);
  m_cellVolume.resize(2);
  m_jacobDets.resize(2);
  m_faceJacobVecAbsSizeFlxPnts.resize(m_nbrFaceFlxPnts);
  m_cellGrads[LEFT].resize(m_nbrSolPnts);
  m_cellGrads[RIGHT].resize(m_nbrSolPnts);
  m_cellGradFlxPnt[LEFT].resize(m_nbrFaceFlxPnts);
  m_cellGradFlxPnt[RIGHT].resize(m_nbrFaceFlxPnts);
  m_cellFlx[LEFT].resize(m_nbrFaceFlxPnts);
  m_cellFlx[RIGHT].resize(m_nbrFaceFlxPnts);
  m_jacobDets[LEFT].resize(m_nbrFaceFlxPnts);
  m_jacobDets[RIGHT].resize(m_nbrFaceFlxPnts);
  m_faceJacobVecSizeFlxPnts.resize(m_nbrFaceFlxPnts);
  m_unitNormalFlxPnts.resize(m_nbrFaceFlxPnts);
  m_flxPntRiemannFlux.resize(m_nbrFaceFlxPnts);
  m_contFlx.resize(m_nbrSolPnts);
  m_divContFlx.resize(m_nbrSolPnts);
  m_corrFctDiv.resize(m_nbrSolPnts);
  m_cellFluxProjVects.resize(m_dim+m_ndimplus);
  m_flxPntCoords.resize(m_nbrFaceFlxPnts);
  m_axisymmetric = getMethodData().isAxisymmetric();
  m_flxPntRadius.assign(m_nbrFaceFlxPnts, 0.);
  m_faceInvCharLengths.resize(m_nbrFaceFlxPnts);
  m_avgSol.resize(m_nbrEqs);
  m_avgGrad.resize(m_nbrEqs);
  m_tempGrad.resize(m_nbrEqs);
  m_faceJacobVecs.resize(m_nbrFaceFlxPnts);
  
  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    m_flxPntCoords[iFlx].resize(m_dim);
    m_faceJacobVecSizeFlxPnts[iFlx].resize(2);
    m_unitNormalFlxPnts[iFlx].resize(m_dim);
    m_cellFlx[LEFT][iFlx].resize(m_nbrEqs);
    m_cellFlx[RIGHT][iFlx].resize(m_nbrEqs);
    m_flxPntRiemannFlux[iFlx].resize(m_nbrEqs);
    m_faceJacobVecs[iFlx].resize(m_dim);
    for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
    {
      m_cellGradFlxPnt[LEFT][iFlx].push_back(new RealVector(m_dim));
      m_cellGradFlxPnt[RIGHT][iFlx].push_back(new RealVector(m_dim));
    }
  }

  for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
  {
    m_contFlx[iSolPnt].resize(m_dim+m_ndimplus);
    m_divContFlx[iSolPnt].resize(m_nbrEqs);
    m_corrFctDiv[iSolPnt].resize(m_flxPntsLocalCoords->size());
    for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
    {
      m_contFlx[iSolPnt][iDim].resize(m_nbrEqs);
    }
  }
  
  for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
  {
    m_cellFluxProjVects[iDim].resize(m_nbrSolPnts);
    for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
    {
      m_cellFluxProjVects[iDim][iSolPnt].resize(m_dim);
    }
  }
  
  for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
  {
    m_avgGrad[iVar] = new RealVector(m_dim);
    m_tempGrad[iVar] = new RealVector(m_dim);
  }
  
  // compute the divergence of the correction function
  m_corrFctComputer->computeDivCorrectionFunction(frLocalData[0],m_corrFctDiv);

  // create a list of the dimensions in which the deriv will be calculated
  m_dimList.resize(m_dim+m_ndimplus);
  for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
  {
    m_dimList[iDim].resize(m_nbrSolPnts);
    for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
    {
      m_dimList[iDim][iSolPnt] = iDim;
    }
  }

  m_nbrTotalFlxPnts = m_flxPntsLocalCoords->size();

  // data of the compact BR2 face gradient
  m_solJacobDet.resize(2);
  m_neighbCellFluxProjVects.resize(2);
  m_compactGradsSolPnts.resize(2);
  m_gradVarsSolPnts.resize(2);
  m_gradVarsFlxPnt.resize(2);
  for (CFuint iSide = 0; iSide < 2; ++iSide)
  {
    m_solJacobDet[iSide].resize(m_nbrSolPnts);

    m_neighbCellFluxProjVects[iSide].resize(m_dim+m_ndimplus);
    for (CFuint iDim = 0; iDim < m_dim+m_ndimplus; ++iDim)
    {
      m_neighbCellFluxProjVects[iSide][iDim].resize(m_nbrSolPnts);
      for (CFuint iSolPnt = 0; iSolPnt < m_nbrSolPnts; ++iSolPnt)
      {
        m_neighbCellFluxProjVects[iSide][iDim][iSolPnt].resize(m_dim);
      }
    }

    m_compactGradsSolPnts[iSide].resize(m_nbrSolPnts);
    for (CFuint iSol = 0; iSol < m_nbrSolPnts; ++iSol)
    {
      m_compactGradsSolPnts[iSide][iSol].resize(m_nbrEqs);
      for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
      {
        m_compactGradsSolPnts[iSide][iSol][iEq].resize(m_dim);
      }
    }

    m_gradVarsSolPnts[iSide].resize(m_nbrEqs,m_nbrSolPnts);
    m_gradVarsFlxPnt[iSide].resize(m_nbrEqs,m_nbrFaceFlxPnts);
  }
  m_projectedCorr.resize(m_dim);
  m_flxPntGradVars.resize(m_nbrEqs);
  m_gradVarStatePtrs.resize(m_nbrSolPnts);

  // data of the artificial viscosity compact gradient of a boundary face
  for (CFuint iFlx = 0; iFlx < m_nbFaceFlxPntsMax; ++iFlx)
  {
    m_bndIntStates.push_back(new State(RealVector(m_nbrEqs)));
    m_bndGhostStates.push_back(new State(RealVector(m_nbrEqs),true));
  }

  m_bndIntStatesFlxPnt.resize(m_nbFaceFlxPntsMax+1);
  m_bndGhostStatesFlxPnt.resize(m_nbFaceFlxPntsMax+1);
  m_bndUnitNormalFlxPnts.resize(m_nbFaceFlxPntsMax+1);
  m_bndFlxPntCoords.resize(m_nbFaceFlxPntsMax+1);
  for (CFuint nbrFlxPnts = 0; nbrFlxPnts < m_nbFaceFlxPntsMax+1; ++nbrFlxPnts)
  {
    m_bndIntStatesFlxPnt[nbrFlxPnts].resize(nbrFlxPnts);
    m_bndGhostStatesFlxPnt[nbrFlxPnts].resize(nbrFlxPnts);
    m_bndUnitNormalFlxPnts[nbrFlxPnts].resize(nbrFlxPnts);
    m_bndFlxPntCoords[nbrFlxPnts].resize(nbrFlxPnts);
    for (CFuint iFlx = 0; iFlx < nbrFlxPnts; ++iFlx)
    {
      m_bndIntStatesFlxPnt[nbrFlxPnts][iFlx] = m_bndIntStates[iFlx];
      m_bndGhostStatesFlxPnt[nbrFlxPnts][iFlx] = m_bndGhostStates[iFlx];
      m_bndUnitNormalFlxPnts[nbrFlxPnts][iFlx].resize(m_dim);
      m_bndFlxPntCoords[nbrFlxPnts][iFlx].resize(m_dim);
    }
  }

  m_bndGhostGradVars.resize(m_nbrEqs,m_nbFaceFlxPntsMax);
  m_bndCellFluxProjVects.resize(m_dim);

  m_bndFaceGradsAV.resize(m_nbFaceFlxPntsMax);
  m_bndFaceGradPtrsAV.resize(m_nbFaceFlxPntsMax);
  for (CFuint iFlx = 0; iFlx < m_nbFaceFlxPntsMax; ++iFlx)
  {
    m_bndFaceGradsAV[iFlx].resize(m_nbrEqs);
    m_bndFaceGradPtrsAV[iFlx].resize(m_nbrEqs);
    for (CFuint iEq = 0; iEq < m_nbrEqs; ++iEq)
    {
      m_bndFaceGradsAV[iFlx][iEq].resize(m_dim);
      m_bndFaceGradPtrsAV[iFlx][iEq] = &m_bndFaceGradsAV[iFlx][iEq];
    }
  }
  m_bndFlxPntFluxAV.resize(m_nbrEqs);
}

//////////////////////////////////////////////////////////////////////////////

void DiffRHSFluxReconstruction::unsetup()
{
  CFAUTOTRACE;
  
  for (CFuint iFlx = 0; iFlx < m_nbrFaceFlxPnts; ++iFlx)
  {
    deletePtr(m_cellStatesFlxPnt[LEFT][iFlx]);
    deletePtr(m_cellStatesFlxPnt[RIGHT][iFlx]);
    for (CFuint iGrad = 0; iGrad < m_nbrEqs; ++iGrad)
    {
      deletePtr(m_cellGradFlxPnt[LEFT][iFlx][iGrad]);
      deletePtr(m_cellGradFlxPnt[RIGHT][iFlx][iGrad]);
    }
    m_cellGradFlxPnt[LEFT][iFlx].clear();
    m_cellGradFlxPnt[RIGHT][iFlx].clear();
  }
  for (CFuint iVar = 0; iVar < m_nbrEqs; ++iVar)
  {
    deletePtr(m_avgGrad[iVar]);
  }
  m_avgGrad.clear();
  m_tempGrad.clear();
  m_cellStatesFlxPnt[LEFT].clear();
  m_cellStatesFlxPnt[RIGHT].clear();
  m_cellStatesFlxPnt.clear();
  m_cellGradFlxPnt[LEFT].clear();
  m_cellGradFlxPnt[RIGHT].clear();
  m_cellGradFlxPnt.clear();

  for (CFuint iFlx = 0; iFlx < m_bndIntStates.size(); ++iFlx)
  {
    deletePtr(m_bndIntStates[iFlx]);
    deletePtr(m_bndGhostStates[iFlx]);
  }
  m_bndIntStates.clear();
  m_bndGhostStates.clear();
  m_bndIntStatesFlxPnt.clear();
  m_bndGhostStatesFlxPnt.clear();
  
  // unsetup parent class
  FluxReconstructionSolverCom::unsetup();
}


//////////////////////////////////////////////////////////////////////////////

  }  // namespace FluxReconstructionMethod
}  // namespace COOLFluiD

