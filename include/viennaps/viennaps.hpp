#pragma once

#include <psConstants.hpp>
#include <psDomain.hpp>
#include <psExtrude.hpp>
#include <psModelDb.hpp>
#include <psReader.hpp>
#include <psSlice.hpp>
#include <psUnits.hpp>
#include <psWriter.hpp>

#include <psPlanarize.hpp>

#include <geometries/psMakeFin.hpp>
#include <geometries/psMakeHole.hpp>
#include <geometries/psMakePlane.hpp>
#include <geometries/psMakeStack.hpp>
#include <geometries/psMakeTrench.hpp>

#include <gds/psGDSReader.hpp>

#include <process/psProcess.hpp>
#include <process/psSurfaceDiffusion.hpp>

#include <models/psAnalyticImplant.hpp>
#include <models/psAnneal.hpp>
#include <models/psAnalyticImplant.hpp>
#include <models/psAnnealParams.hpp>
#include <models/psAnnealSetup.hpp>
#include <models/psCF4O2Etching.hpp>
#include <models/psCMP.hpp>
#include <models/psCSVFileProcess.hpp>
#include <models/psDirectionalProcess.hpp>
#include <models/psFaradayCageEtching.hpp>
#include <models/psFluorocarbonEtching.hpp>
#include <models/psGeometricDistributionModels.hpp>
#include <models/psHBrO2Etching.hpp>
#include <models/psImplantParams.hpp>
#include <models/psImplantProfile.hpp>
#include <models/psImplantSetup.hpp>
#include <models/psIonBeamEtching.hpp>
#include <models/psIonImplantation.hpp>
#include <models/psIsotropicProcess.hpp>
#include <models/psModelDbLookup.hpp>
#include <models/psMultiParticleProcess.hpp>
#include <models/psNeutralTransport.hpp>
#include <models/psOxidation.hpp>
#include <models/psOxideRegrowth.hpp>
#include <models/psSF6C4F8Etching.hpp>
#include <models/psSF6O2Etching.hpp>
#include <models/psSelectiveEpitaxy.hpp>
#include <models/psSingleParticleALD.hpp>
#include <models/psSingleParticleProcess.hpp>
#include <models/psTEOSDeposition.hpp>
#include <models/psTEOSPECVD.hpp>
#include <models/psWetEtching.hpp>

#include <ProcessOrchestrator.hpp>
#include <fields/AmgclSolver.hpp>
#include <fields/BandLimitedSolver.hpp>
#include <fields/ChargedReactKernel.hpp>
#include <fields/DefectClusterKernel.hpp>
#include <fields/DiffusionKernel.hpp>
#include <fields/FermiDiffusionKernel.hpp>
#include <fields/GeometryFieldCoupler.hpp>
#include <fields/LocosDopingValidator.hpp>
#include <fields/MaterialPropertySystem.hpp>
#include <fields/MfemElasticityKernel.hpp>
#include <fields/PairDiffusionKernel.hpp>
#include <fields/ParameterDatabase.hpp>
#include <fields/PhysicsField.hpp>
#include <fields/PhysicsKernel.hpp>
#include <fields/SPERKernel.hpp>
#include <fields/SimpleDiffusionKernel.hpp>
#include <fields/StressKernel.hpp>
#include <fields/SundialsTimeIntegrator.hpp>
#include <models/psBasicDiffusion.hpp>
#include <models/psLithography.hpp>
#include <models/psMCBcaImplant.hpp>
#include <models/psSilicidation.hpp>
#include <process/psPhysicsFieldAdapter.hpp>

#include <fields/AdaptiveMeshRefiner.hpp>
#include <fields/BandgapModel.hpp>
#include <fields/DiffusionModel.hpp>
#include <fields/DiffusionPhysics.hpp>
#include <fields/DiffusivityMaterial.hpp>
#include <fields/GrainBoundaryMesh.hpp>
#include <fields/GrainModel.hpp>
#include <fields/IntrinsicCarrier.hpp>
#include <fields/KernelTerm.hpp>
#include <fields/KernelTerms.hpp>
#include <fields/MaterialConverter.hpp>
#include <fields/MeshAttributes.hpp>
#include <fields/MovingMeshHandler.hpp>
#include <fields/PdeApi.hpp>
#include <fields/PointDefectEquilibrium.hpp>
#include <fields/SolutionTransfer.hpp>
#include <fields/kmc/KmcAtomisticEngine.hpp>
#include <fields/kmc/KmcEpitaxy.hpp>
#include <fields/kmc/KmcEvent.hpp>
#include <fields/kmc/KmcLattice.hpp>
#include <fields/models/CarbonDiffusion.hpp>
#include <fields/models/CddDiffusion.hpp>
#include <fields/models/ChargedEquilibriumDiffusion.hpp>
#include <fields/models/ChargedFermiDiffusion.hpp>
#include <fields/models/ChargedPairDiffusion.hpp>
#include <fields/models/ChargedReactDiffusion.hpp>
#include <fields/models/Cluster311.hpp>
#include <fields/models/ConstantDiffusion.hpp>
#include <fields/models/CopperDiffusion.hpp>
#include <fields/models/DislocationLoop.hpp>
#include <fields/models/DoseLossBC.hpp>
#include <fields/models/FermiDiffusion.hpp>
#include <fields/models/FlashLaserAnneal.hpp>
#include <fields/models/IIIVDiffusion.hpp>
#include <fields/models/ImpurityCluster.hpp>
#include <fields/models/LinearReactionDiffusion.hpp>
#include <fields/models/MobileImpurity.hpp>
#include <fields/models/NeutralReactDiffusion.hpp>
#include <fields/models/NitrogenDiffusion.hpp>
#include <fields/models/OedSource.hpp>
#include <fields/models/PairDiffusion.hpp>
#include <fields/models/PolysiliconDiffusion.hpp>
#include <fields/models/ReactDiffusion.hpp>
#include <fields/models/Segregation.hpp>
#include <fields/models/SiGeCDiffusion.hpp>
#include <fields/models/SiGeDiffusion.hpp>
#include <fields/models/SolidSolubility.hpp>
#include <fields/models/TedInitializer.hpp>
#include <fields/models/VacancyCluster.hpp>
#ifdef VIENNAPS_HAS_MFEM
#include <fields/DiffusionEngine.hpp>
#include <fields/FlashAnnealFlow.hpp>
#include <fields/ImplantDamageCoupler.hpp>
#include <fields/LevelSetToMesh.hpp>
#endif

// These macros might be defined on some systems (MSCV), undefine them to avoid
// conflicts
#ifdef ERROR
#undef ERROR
#endif
#ifdef WARNING
#undef WARNING
#endif
#ifdef INFO
#undef INFO
#endif
#ifdef DEBUG
#undef DEBUG
#endif
