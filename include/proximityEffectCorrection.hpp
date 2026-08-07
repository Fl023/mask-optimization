#pragma once

#include "DistanceVelocityField.hpp"
#include "proximityDatabase.hpp"

#include <vcLogger.hpp>
#include <vcTimer.hpp>
#include <vcSmartPointer.hpp>
#include <lsDomain.hpp>
#include "CustomViennaLS/lsCompareSparseField.hpp" // <lsCompareSparseField.hpp>
#include <lsAdvect.hpp>
#include <CustomViennaPS/psGDSGeometry.hpp> // <gds/psGDSGeometry.hpp>
#include <CustomViennaPS/psGDSReader.hpp> // <gds/psGDSReader.hpp>
#include <lsFromSurfaceMesh.hpp>
#include <lsMesh.hpp>
#include <lsToSurfaceMesh.hpp>
#include <lsToMesh.hpp>
#include <lsExpand.hpp>
#include <lsVTKWriter.hpp>
#include <filesystem>
#include <fstream>
#include <string>
#include <algorithm>

namespace viennaps {

template<class NumericType>
class MaskOptimizer {
	using DomainType2D = viennacore::SmartPointer<viennals::Domain<NumericType, 2>>;
	using MeshType = viennals::SmartPointer<viennals::Mesh<NumericType>>;
	using GeometryType = viennacore::SmartPointer<viennaps::GDSGeometry<NumericType, 2>>;

	struct SimulationParameters {
		// PSF Parameters
		PSFParameters<NumericType> psfParams;

		// Geometry Parameters
		int gdsLayer = 0;
		NumericType targetGridDelta = 0.0;
		NumericType gridDelta = 0.0;
		NumericType beamDelta = 0.0;
		int gridRefinement = 1;

		// Algorithm Control Flags
		bool useDirectLookupMethod = true;
		bool saveDifferencesOnTarget = false;
		bool useFixedNormalization = true;
		bool useBacktracking = true;

		// Algorithm Parameters
		int maxIterations = 10;
		int patience = 10;
		int maxPatienceCap = 10;
		NumericType patienceExponent = 0.0;
		NumericType velocityGain = 1.0;
		NumericType minGainLimit = 1.0;
		NumericType velocityGainDecay = 1.0;
		NumericType velocityGainAcceleration = 1.0;
		NumericType momentumBeta = 0.0;
		NumericType minVelocity = 0;
		NumericType maxVelocity = std::numeric_limits<NumericType>::max();

	} m_SimParams;

	GeometryType m_Geometry = nullptr;
	GeometryType m_TargetGeometry = nullptr;
	DomainType2D m_TargetLevelSet = nullptr;
	DomainType2D m_TargetLevelSetExpanded = nullptr;
	std::string m_OutputDir = std::string(PROJECT_ROOT_DIR) + "/output";

public:
	MaskOptimizer(const std::string& gdsFile, const std::string& configFile) {
		loadSimulationParameters(configFile);
		m_Geometry = buildGeometry(gdsFile, m_SimParams.gridDelta);
		m_TargetGeometry = buildGeometry(gdsFile, m_SimParams.targetGridDelta);
		m_TargetLevelSet = m_TargetGeometry->layerToLevelSet(m_SimParams.gdsLayer, false);
	}

	void setOutputDirectory(const std::string& outputDir) {
		m_OutputDir = outputDir;
	}

	DomainType2D optimizeMask() {
		if (viennacore::Logger::hasIntermediate()) {
			saveLSasSurface(m_TargetLevelSet, "targetLevelSet");
		}

		DomainType2D maskLevelSet = m_Geometry->layerToLevelSet(m_SimParams.gdsLayer, false);

		std::ofstream metricsFile = initializeMetricsCSV();
		viennacore::Timer<> iterationTimer;

		int requiredLayers = calculateRequiredLayers();
		VIENNACORE_LOG_INFO("Expanding level-set by " + std::to_string(requiredLayers) + " layers.");

		m_TargetLevelSetExpanded = DomainType2D::New(m_TargetLevelSet);
		viennals::Expand<NumericType, 2>(m_TargetLevelSetExpanded, requiredLayers).apply();
		viennals::Reduce<NumericType, 2>(m_TargetLevelSet, 1).apply();

		NumericType currentGain = m_SimParams.velocityGain;
		NumericType bestRMSE = std::numeric_limits<NumericType>::max();
		NumericType previousRMSE = std::numeric_limits<NumericType>::max();

		DomainType2D bestMaskLevelSet = DomainType2D::New(maskLevelSet);
		DomainType2D previousMaskLevelSet = DomainType2D::New(maskLevelSet);

		DomainType2D previousExposureLS = nullptr;
		MeshType differencesMesh = nullptr;
		MeshType bestDifferencesMesh = nullptr;
		MeshType previousDifferencesMesh = nullptr;

		int iterationsSinceImprovement = 0;

		for (int i = 1; i <= m_SimParams.maxIterations; i++) {
			iterationTimer.start();
			differencesMesh = MeshType::New();

			DomainType2D exposureOutlineLS = simulateExposureLevelSet(maskLevelSet);
			NumericType rmse = computeDifferences(exposureOutlineLS, differencesMesh, requiredLayers);

			if (viennacore::Logger::hasIntermediate()) {
				saveLSasSurface(maskLevelSet, "maskLevelSet" + std::to_string(i));
				saveLSasSurface(exposureOutlineLS, "exposureOutlineLS" + std::to_string(i));
				saveMesh(differencesMesh, "differencesMesh" + std::to_string(i));
			}

			if (rmse < bestRMSE) {
				bestRMSE = rmse;
				bestMaskLevelSet = DomainType2D::New(maskLevelSet);
				bestDifferencesMesh = differencesMesh;
				iterationsSinceImprovement = 0;

				currentGain = std::min(m_SimParams.velocityGain, currentGain * m_SimParams.velocityGainAcceleration);
			}
			else {
				iterationsSinceImprovement++;
			}

			NumericType gainRatio = m_SimParams.velocityGain / currentGain;
			int calculatedPatience = static_cast<int>(m_SimParams.patience * std::pow(gainRatio, m_SimParams.patienceExponent));
			int effectivePatience = std::min(calculatedPatience, m_SimParams.maxPatienceCap);

			if (iterationsSinceImprovement >= effectivePatience) {
				NumericType nextGain = currentGain * m_SimParams.velocityGainDecay;

				if (nextGain < m_SimParams.minGainLimit) {
					VIENNACORE_LOG_INFO("Minimum gain threshold reached (" + std::to_string(currentGain) + ").");
					break;
				}
				
				if (m_SimParams.useBacktracking) {
					maskLevelSet = DomainType2D::New(bestMaskLevelSet);
					differencesMesh = bestDifferencesMesh;
					rmse = bestRMSE;
					previousDifferencesMesh = nullptr;
				}

				currentGain = nextGain;
				iterationsSinceImprovement = 0;

				VIENNACORE_LOG_INFO("Patience limit reached. Reducing velocityGain to " +
					std::to_string(currentGain) + ".");
			}

			previousMaskLevelSet = DomainType2D::New(maskLevelSet);
			previousRMSE = rmse;

			auto velocityField = createVelocityField(
				exposureOutlineLS, previousExposureLS,
				differencesMesh, previousDifferencesMesh,
				requiredLayers, currentGain);

			advectMask(maskLevelSet, velocityField);

			iterationTimer.finish();
			double runtimeSec = iterationTimer.totalDuration * 1e-9;

			VIENNACORE_LOG_INFO("Iteration " + std::to_string(i) +
				" - RMSE: " + std::to_string(rmse) +
				" - Current Gain: " + std::to_string(currentGain) +
				" - Runtime: " + std::to_string(runtimeSec) + " s");

			if (metricsFile.is_open()) {
				metricsFile << i << "," << rmse << "," << currentGain << "," << runtimeSec << std::endl;
			}

			previousDifferencesMesh = differencesMesh;
			previousExposureLS = DomainType2D::New(exposureOutlineLS);
		}

		if (metricsFile.is_open()) {
			metricsFile.close();
			VIENNACORE_LOG_INFO("Saved optimization metrics to " + m_OutputDir + "/metrics.csv");
		}

		return bestMaskLevelSet;
	}

	void saveLSasSurface(DomainType2D LS, const std::string& fileName) {
		auto outputMesh = ls::SmartPointer<ls::Mesh<NumericType>>::New();
		ls::ToSurfaceMesh<NumericType, 2>(LS, outputMesh).apply();

		std::filesystem::create_directories(m_OutputDir);
		std::string fullFilePath = m_OutputDir + "/" + fileName + ".vtp";

		ls::VTKWriter<NumericType>(outputMesh, fullFilePath).apply();
	}

	void saveLSasMesh(DomainType2D LS, const std::string& fileName) {
		auto outputMesh = ls::SmartPointer<ls::Mesh<NumericType>>::New();
		ls::ToMesh<NumericType, 2>(LS, outputMesh).apply();

		std::filesystem::create_directories(m_OutputDir);
		std::string fullFilePath = m_OutputDir + "/" + fileName + ".vtp";

		ls::VTKWriter<NumericType>(outputMesh, fullFilePath).apply();
	}

	void saveMesh(MeshType mesh, const std::string& fileName) {
		std::filesystem::create_directories(m_OutputDir);
		std::string fullFilePath = m_OutputDir + "/" + fileName + ".vtp";

		ls::VTKWriter<NumericType>(mesh, fullFilePath).apply();
	}

private:
	int calculateRequiredLayers() const {
		NumericType sigmaF = m_SimParams.psfParams.forwardSigma;
		constexpr NumericType k = 6.0;
		NumericType physicalLimit = k * sigmaF;
		int layers = 2 * static_cast<int>(std::ceil(physicalLimit / m_SimParams.targetGridDelta));
		return std::max(std::min(layers, 5000), 50);
	}

	std::ofstream initializeMetricsCSV() const {
		std::filesystem::create_directories(m_OutputDir);
		std::string csvPath = m_OutputDir + "/metrics.csv";

		std::ofstream metricsFile(csvPath);
		if (metricsFile.is_open()) {
			metricsFile << "Iteration,RMSE,VelocityGain,Runtime\n";
		}
		else {
			VIENNACORE_LOG_WARNING("Could not open metrics file: " + csvPath);
		}
		return metricsFile;
	}

	NumericType computeDifferences(DomainType2D exposureOutlineLS, MeshType& differencesMesh, int requiredLayers) {

		auto exposureDelta = exposureOutlineLS->getGrid().getGridDelta();
		auto targetDelta = m_TargetLevelSet->getGrid().getGridDelta();
		if (exposureDelta != targetDelta) {
			exposureOutlineLS = resampleLS(exposureOutlineLS, targetDelta);
		}

		if (exposureOutlineLS->getLevelSetWidth() > 1) {
			viennals::Reduce<NumericType, 2>(exposureOutlineLS, 1).apply();
		}
		// get RMSE always exposureOutlineLS as iterated LS, 
		// but fill mesh with the chosen order of iterated and expanded LS
		viennals::CompareSparseField<NumericType, 2> compareField;
		compareField.setLevelSetExpanded(m_TargetLevelSetExpanded);
		compareField.setLevelSetIterated(exposureOutlineLS);
		compareField.setExpandedLevelSetWidth(requiredLayers);
		if (m_SimParams.saveDifferencesOnTarget == false) {
			compareField.setOutputMesh(differencesMesh);
		}
		compareField.apply();
		NumericType RMSE = compareField.getRMSE();

		if (m_SimParams.saveDifferencesOnTarget) {
			viennals::Expand<NumericType, 2>(exposureOutlineLS, requiredLayers).apply();
			compareField.setLevelSetExpanded(exposureOutlineLS);
			compareField.setLevelSetIterated(m_TargetLevelSet);
			compareField.setOutputMesh(differencesMesh);
			compareField.apply();
		}

		return RMSE;
	}

	viennacore::SmartPointer<viennals::VelocityField<NumericType>> createVelocityField(
		DomainType2D exposureOutlineLS,
		DomainType2D previousExposureLS,
		MeshType differencesMesh,
		MeshType previousDifferencesMesh,
		int requiredLayers,
		NumericType currentGain)
	{
		viennacore::SmartPointer<viennals::VelocityField<NumericType>> velocityField;

		if (m_SimParams.useDirectLookupMethod) {
			viennals::Expand<NumericType, 2>(m_TargetLevelSetExpanded, requiredLayers).apply();
			viennals::Expand<NumericType, 2>(exposureOutlineLS, requiredLayers).apply();
			if (previousExposureLS != nullptr) {
				viennals::Expand<NumericType, 2>(previousExposureLS, requiredLayers).apply();
			}
			auto customVelocityField = viennacore::SmartPointer<DirectLookupVelocityField<NumericType>>::New(
				m_TargetLevelSetExpanded, exposureOutlineLS, previousExposureLS);
			customVelocityField->setGain(currentGain);
			customVelocityField->setBeta(m_SimParams.momentumBeta);
			customVelocityField->setMinVelocity(m_SimParams.minVelocity);
			customVelocityField->setMaxVelocity(m_SimParams.maxVelocity);
			velocityField = customVelocityField;
		}
		else {
			auto customVelocityField = viennacore::SmartPointer<DistanceVelocityFieldKDTree<NumericType>>::New(differencesMesh, previousDifferencesMesh);
			customVelocityField->setGain(currentGain);
			customVelocityField->setBeta(m_SimParams.momentumBeta);
			customVelocityField->setMinVelocity(m_SimParams.minVelocity);
			customVelocityField->setMaxVelocity(m_SimParams.maxVelocity);
			if (m_SimParams.saveDifferencesOnTarget) {
				customVelocityField->setDirectionPositive();
			}
			else {
				customVelocityField->setDirectionNegative();
			}
			velocityField = customVelocityField;
		}
		return velocityField;
	}

	void advectMask(DomainType2D maskLevelSet, viennacore::SmartPointer<viennals::VelocityField<NumericType>> velocityField) {
		viennals::Advect<NumericType, 2> advect(maskLevelSet, velocityField);
		advect.setTimeStepRatio(0.4999);
		advect.setAdvectionTime(1.0);
		advect.apply();
	}

	DomainType2D simulateExposureLevelSet(DomainType2D maskLevelSet) {
		viennals::BoundaryConditionEnum bc[2];
		for (int i = 0; i < 2; ++i) {
			bc[i] = maskLevelSet->getGrid().getBoundaryConditions(i);
		}

		auto exposureLS = DomainType2D::New(m_Geometry->getBounds(), bc, m_SimParams.gridDelta);
		auto maskLSwithBeamDelta = resampleLS(maskLevelSet, m_SimParams.beamDelta);
		auto pointData = m_Geometry->applyBlur(maskLSwithBeamDelta);
		exposureLS->insertPoints(pointData);
		exposureLS->finalize(2);

		return exposureLS;
	}

	DomainType2D resampleLS(DomainType2D LS, NumericType newGridDelta) {
		auto mesh = MeshType::New();
		viennals::ToSurfaceMesh<NumericType, 2>(LS, mesh).apply();
		viennals::BoundaryConditionEnum bc[2];
		for (int i = 0; i < 2; ++i) {
			bc[i] = LS->getGrid().getBoundaryConditions(i);
		}

		auto resampledLS = DomainType2D::New(m_TargetGeometry->getBounds(), bc, newGridDelta);

		viennals::FromSurfaceMesh<NumericType, 2>(resampledLS, mesh).apply();
		return resampledLS;
	}

	void loadSimulationParameters(const std::string& configFile) {
		viennacore::util::Parameters params;
		params.readConfigFile(configFile);

		// Load PSF Parameters
		const std::string dbFilename = std::string(PROJECT_ROOT_DIR) + "/data/psfDatabase.csv";
		ProximityDatabase<NumericType> proxDB(dbFilename);

		const int beamEnergy_keV = params.get<int>("beamEnergy_keV");
		const int resistThickness_nm = params.get<int>("resistThickness_nm");
		const std::string resist = params.get<std::string>("resist");
		const std::string substrate = params.get<std::string>("substrate");
		const NumericType initialBeamWidth = params.get<NumericType>("initialBeamWidth");

		proxDB.setInitialBeamWidth(initialBeamWidth);
		m_SimParams.psfParams = proxDB.getPSFParameters(beamEnergy_keV, resistThickness_nm, resist, substrate);


		// Load Geometry Parameters
		m_SimParams.gdsLayer = params.get<int>("gdsLayer");
		m_SimParams.targetGridDelta = params.get<NumericType>("targetGridDelta");
		m_SimParams.gridDelta = params.get<NumericType>("gridDelta");
		m_SimParams.beamDelta = params.get<NumericType>("beamDelta");
		m_SimParams.gridRefinement = params.get<int>("gridRefinement");

		// Load Algorithm Control Flags
		m_SimParams.useDirectLookupMethod = params.get<bool>("useDirectLookupMethod");
		m_SimParams.saveDifferencesOnTarget = params.get<bool>("saveDifferencesOnTarget");
		m_SimParams.useFixedNormalization = params.get<bool>("useFixedNormalization");
		m_SimParams.useBacktracking = params.get<bool>("useBacktracking");

		// Load Algorithm Parameters
		m_SimParams.maxIterations = params.get<int>("maxIterations");
		m_SimParams.patience = params.get<int>("patience");
		m_SimParams.patienceExponent = params.get<NumericType>("patienceExponent");
		m_SimParams.maxPatienceCap = params.get<int>("maxPatienceCap");
		m_SimParams.velocityGain = params.get<NumericType>("velocityGain");
		m_SimParams.minGainLimit = params.get<NumericType>("minGainLimit");
		m_SimParams.velocityGainDecay = params.get<NumericType>("velocityGainDecay");
		m_SimParams.velocityGainAcceleration = params.get<NumericType>("velocityGainAcceleration");
		m_SimParams.momentumBeta = params.get<NumericType>("momentumBeta");
		m_SimParams.minVelocity = params.get<NumericType>("minVelocity");
		m_SimParams.maxVelocity = params.get<NumericType>("maxVelocity");
		
		VIENNACORE_LOG_INFO("Sigma Forward: " + std::to_string(m_SimParams.psfParams.forwardSigma));
		VIENNACORE_LOG_INFO("Sigma Backward: " + std::to_string(m_SimParams.psfParams.backwardSigma));
		VIENNACORE_LOG_INFO("Weight Forward: " + std::to_string(m_SimParams.psfParams.forwardWeight));
		VIENNACORE_LOG_INFO("Weight Backward: " + std::to_string(m_SimParams.psfParams.backwardWeight));


	}

	GeometryType buildGeometry(const std::string& gdsFile, NumericType gridDelta) {
		auto geometry = GeometryType::New(gridDelta);
		viennacore::SmartPointer<GDSReader<NumericType, 2>>::New(geometry, gdsFile)->apply();

		auto bounds = geometry->getBounds();
		NumericType maxExtent = std::max(bounds[1] - bounds[0], bounds[3] - bounds[2]);
		NumericType maxSigma = std::max(m_SimParams.psfParams.forwardSigma, m_SimParams.psfParams.backwardSigma);
		NumericType padding = std::min(10.0 * maxSigma, maxExtent / 2.0);

		geometry->setBoundaryPadding(padding, padding);
		geometry->finalize();

		std::vector<NumericType> sigmas = { m_SimParams.psfParams.forwardSigma, m_SimParams.psfParams.backwardSigma };
		std::vector<NumericType> weights = { m_SimParams.psfParams.forwardWeight, m_SimParams.psfParams.backwardWeight };
		geometry->addBlur(sigmas, weights, 0.5, m_SimParams.beamDelta, m_SimParams.gridRefinement);
		geometry->setUseFixedNormalization(m_SimParams.useFixedNormalization);
		return geometry;
	}
};

} // namespace viennaps