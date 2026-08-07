#pragma once

#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

#include "psDomain.hpp"

#include <lsDomain.hpp>

#include <vcSmartPointer.hpp>

#include <hrleDenseIterator.hpp>
#include <hrleGrid.hpp>

namespace ls = viennals;

namespace viennaps {

template <typename NumericType> class GDSMaskProximity {
  using DomainType2D = SmartPointer<ls::Domain<NumericType, 2>>;
  using Grid2D = std::vector<std::vector<NumericType>>;
  
  // CHANGE: Only iterate over active intervals
  struct Interval {
      int start;
      int end;
  };

public:
  GDSMaskProximity(DomainType2D inputLS, int delta,
                   const std::vector<NumericType> &sigmas,
                   const std::vector<NumericType> &weights)
      : sigmas(sigmas), weights(weights), deltaRatio(delta),
        inputLevelSet(inputLS) {
    assert(sigmas.size() == weights.size());
    assert(inputLS != nullptr);
    initializeGrid();
  }

  GDSMaskProximity(int delta,
                   const std::vector<NumericType>& sigmas,
                   const std::vector<NumericType>& weights)
      : sigmas(sigmas), weights(weights), deltaRatio(delta) {
    assert(sigmas.size() == weights.size());
  }


  // CHANGE: Allow changing the input level set after construction, so the grids don't get reallocated unnecessarily
  void setInputLevelSet(DomainType2D inputLS) {
      assert(inputLS != nullptr);
      inputLevelSet = inputLS;
      initializeGrid();
  }

  void setFixedNormalizationValue(NumericType normValue) {
      fixedNormValue = normValue;
  }

  NumericType getLastComputedMaxValue() const {
      return lastComputedMaxValue;
  }

  void apply() {
	// CHANGE: Accumulate Gaussian blur results directly into finalGrid to save allocations
    const int fineGridSizeY = gridSizeY * deltaRatio;
    const int fineGridSizeX = gridSizeX * deltaRatio;

    m_activeNyMin = fineGridSizeY;
    m_activeNyMax = -1;

    if (finalGrid.size() != static_cast<size_t>(fineGridSizeY) || 
        finalGrid[0].size() != static_cast<size_t>(fineGridSizeX)) {
      finalGrid.assign(fineGridSizeY, std::vector<NumericType>(fineGridSizeX, 0.0));
    } else {
      for (int y = 0; y < fineGridSizeY; ++y) {
        std::fill(finalGrid[y].begin(), finalGrid[y].end(), static_cast<NumericType>(0.0));
      }
    }

    for (size_t i = 0; i < sigmas.size(); ++i) {
      accumulateGaussianBlur(sigmas[i], weights[i]);
    }

    normalize();
  }

  const Grid2D &getExposedGrid() const { return finalGrid; }

  const Grid2D &getExposureMap() const { return exposureMap; }

  // Save the final grid
  void saveGridToCSV(const std::string &filename) {
    saveGridToCSV(filename, finalGrid);
  }

  void saveGridToCSV(const std::string &filename, Grid2D grid) {
    std::ofstream file(filename);
    if (!file.is_open()) {
      std::cerr << "Error: Cannot open file '" << filename << "' for writing!"
                << std::endl;
      return;
    }

    for (const auto &row : grid) {
      for (size_t i = 0; i < row.size(); ++i) {
        file << row[i];
        if (i < row.size() - 1)
          file << ",";
      }
      file << "\n";
    }

    file.close();
  }

  double exposureAt(double xReal, double yReal) {
    auto boundaryConds = inputLevelSet->getGrid().getBoundaryConditions();

    double xExpId = xReal * invFineDelta;
    double yExpId = yReal * invFineDelta;

    int x0 = static_cast<int>(std::floor(xExpId));
    int x1 = x0 + 1;
    int y0 = static_cast<int>(std::floor(yExpId));
    int y1 = y0 + 1;

    int maxY = static_cast<int>(finalGrid.size()) - 1;
    int maxX = static_cast<int>(finalGrid[0].size()) - 1;

    double dx = xExpId - x0;
    double dy = yExpId - y0;

    // Check if all four points are in-bounds
	// CHANGE: x1 <= maxX instead of x0 <= maxX, y1 <= maxY instead of y0 <= maxY
    if (x0 >= 0 && x1 <= maxX && y0 >= 0 && y1 <= maxY) {
      double v00 = finalGrid[y0][x0];
      double v10 = finalGrid[y0][x1];
      double v01 = finalGrid[y1][x0];
      double v11 = finalGrid[y1][x1];

      return (1 - dx) * (1 - dy) * v00 + dx * (1 - dy) * v10 +
             (1 - dx) * dy * v01 + dx * dy * v11;
    }

    // Handle boundary condition fallback
    auto getSafeValue = [&](int x, int y) -> double {
      int tx = x, ty = y;
      if (!applyBoundaryCondition(tx, ty, maxX, maxY, boundaryConds))
        return 0.0;
      return finalGrid[ty][tx];
    };

    double v00 = getSafeValue(x0, y0);
    double v10 = getSafeValue(x1, y0);
    double v01 = getSafeValue(x0, y1);
    double v11 = getSafeValue(x1, y1);

    return (1 - dx) * (1 - dy) * v00 + dx * (1 - dy) * v10 +
           (1 - dx) * dy * v01 + dx * dy * v11;
  }

private:
  std::vector<NumericType> sigmas, weights;
  int deltaRatio;

  DomainType2D inputLevelSet;
  Grid2D finalGrid;
  Grid2D exposureMap;
  Grid2D m_tempScratch;


  // CHANGE: Iterate over active intervals only
  std::vector<std::vector<Interval>> coarseRowIntervals;
  std::vector<std::vector<Interval>> fineRowIntervals;
  std::vector<int> activeCoarseRows;

  std::vector<Grid2D> blurredGrids;
  int gridSizeX = 0, gridSizeY = 0;

  NumericType fixedNormValue = -1.0;
  NumericType lastComputedMaxValue = 1.0;
  NumericType invFineDelta = 0.0;
  int m_activeNyMin = 0;
  int m_activeNyMax = 0;

  void initializeGrid() {
    invFineDelta = deltaRatio / inputLevelSet->getGrid().getGridDelta();
    auto minIdx = inputLevelSet->getGrid().getMinIndex();
    auto maxIdx = inputLevelSet->getGrid().getMaxIndex();
    gridSizeX = maxIdx[0] - minIdx[0] + 1;
    gridSizeY = maxIdx[1] - minIdx[1] + 1;

    if (exposureMap.size() != static_cast<size_t>(gridSizeY) ||
        exposureMap[0].size() != static_cast<size_t>(gridSizeX)) {
        exposureMap.assign(gridSizeY, std::vector<NumericType>(gridSizeX, 0.0));
    }
    else {
        for (int y = 0; y < gridSizeY; ++y) {
            std::fill(exposureMap[y].begin(), exposureMap[y].end(), static_cast<NumericType>(0.0));
        }
    }

    viennahrle::DenseIterator<typename ls::Domain<NumericType, 2>::DomainType>
        it(inputLevelSet->getDomain());
    for (; !it.isFinished(); ++it) {
      auto idx = it.getIndices();
      NumericType val = it.getValue();
      int x = idx[0] - minIdx[0];
      int y = idx[1] - minIdx[1];
      exposureMap[y][x] = (val < 0.) ? 1.0 : 0.0; // Binary mask
    }

	// CHANGE: Precompute coarse row intervals for active rows
    coarseRowIntervals.assign(gridSizeY, std::vector<Interval>());
    for (int y = 0; y < gridSizeY; ++y) {
      for (int x = 0; x < gridSizeX; ++x) {
        if (exposureMap[y][x] <= 0.0) continue;

        int start = x;
        while (x < gridSizeX && exposureMap[y][x] > 0.0) {
          x++;
        }
        int end = x - 1;
        coarseRowIntervals[y].push_back({ start, end });
      }
    }

    activeCoarseRows.clear();
    for (int y = 0; y < gridSizeY; ++y) {
      if (!coarseRowIntervals[y].empty()) {
        activeCoarseRows.push_back(y);
      }
    }

    fineRowIntervals.assign(gridSizeY, std::vector<Interval>());
  }

  void accumulateGaussianBlur(NumericType sigma, NumericType weight) {
    if (exposureMap.empty() || exposureMap[0].empty()) {
      std::cerr << "Error: input grid is empty!" << std::endl;
      return;
    }

    if (activeCoarseRows.empty()) return;

    // Coarse grid (used for Gaussian convolution)
    const int coarseSizeY = exposureMap.size();
    const int coarseSizeX = exposureMap[0].size();
    const NumericType coarseDelta = inputLevelSet->getGrid().getGridDelta();

    // Fine grid (used for kernel and output)
    const int fineSizeY = coarseSizeY * deltaRatio;
    const int fineSizeX = coarseSizeX * deltaRatio;
    const NumericType fineDelta = coarseDelta / deltaRatio;

    // Kernel size based on fine grid resolution
	// CHANGE: Divide sigma by fineDelta, use bigger kernel size to ensure proper coverage
    int kernelSize = std::max(3, static_cast<int>(std::ceil(6 * sigma / fineDelta)));
    kernelSize = std::min(kernelSize, 2*fineSizeX);
    if (kernelSize % 2 == 0)
      kernelSize += 1;
    int halfSize = kernelSize / 2;

    // CHANGE: Use 1D kernel only
    // Create Gaussian kernel (on fine grid spacing)
    std::vector<NumericType> kernel(kernelSize, 0.0);

    NumericType sum = 0.0;
    for (int i = 0; i < kernelSize; ++i) {
        NumericType x = (i - halfSize) * fineDelta;
        kernel[i] = std::exp(-0.5 * (x * x) / (sigma * sigma));
        sum += kernel[i];
    }
    for (int i = 0; i < kernelSize; ++i) {
        kernel[i] /= sum;
    }

    // Use kernel size to calculate fineRowIntervals
    #pragma omp parallel for
    for (size_t i = 0; i < activeCoarseRows.size(); ++i) {
        int y = activeCoarseRows[i];
        auto& merged = fineRowIntervals[y];
        merged.clear();

        for (const auto& civ : coarseRowIntervals[y]) {
            int civ_start = std::max(0, civ.start * deltaRatio - halfSize);
            int civ_end = std::min(fineSizeX - 1, civ.end * deltaRatio + halfSize);

            if (merged.empty()) {
                merged.push_back({ civ_start, civ_end });
            }
            else if (civ_start <= merged.back().end) {
                merged.back().end = std::max(merged.back().end, civ_end);
            }
            else {
                merged.push_back({ civ_start, civ_end });
            }
        }
    }

	// CHANGE: Use separable convolution (first in x, then in y)
    // Apply Gaussian convolution centered at every beam location (coarse grid
    // spacing)

    // PASS 1: Horizontal Blur (Scatter coarse X onto fine X)
    if (m_tempScratch.size() != static_cast<size_t>(coarseSizeY) ||
        m_tempScratch[0].size() != static_cast<size_t>(fineSizeX)) {
      m_tempScratch.assign(coarseSizeY, std::vector<NumericType>(fineSizeX, 0.0));
    } else {
      #pragma omp parallel for
      for (int y = 0; y < coarseSizeY; ++y) {
        std::fill(m_tempScratch[y].begin(), m_tempScratch[y].end(), static_cast<NumericType>(0.0));
      }
    }

    #pragma omp parallel for
    for (size_t i = 0; i < activeCoarseRows.size(); ++i) {
        int y = activeCoarseRows[i];
        NumericType* scratchRow = &m_tempScratch[y][0];
        const NumericType* exposureRow = &exposureMap[y][0];

        for (const auto& civ : coarseRowIntervals[y]) {
            bool isInterior = (civ.start * deltaRatio >= halfSize) &&
                (civ.end * deltaRatio < fineSizeX - 1 - halfSize);

            if (isInterior) {
                for (int x = civ.start; x <= civ.end; ++x) {
                    NumericType val = exposureRow[x];
                    int startX = x * deltaRatio - halfSize;
                    NumericType* sPtr = &scratchRow[startX];

                    for (int kx = 0; kx < kernelSize; ++kx) {
                        sPtr[kx] += val * kernel[kx];
                    }
                }
            }
            else {
                for (int x = civ.start; x <= civ.end; ++x) {

                    NumericType val = exposureRow[x];
                    int centerX = x * deltaRatio;

                    int kx_min = std::max(-halfSize, -centerX);
                    int kx_max = std::min(halfSize, fineSizeX - 1 - centerX);
                    int loopLen = kx_max - kx_min + 1;

                    NumericType* sPtr = &scratchRow[centerX + kx_min];
                    const NumericType* kPtr = &kernel[kx_min + halfSize];

                    for (int kx = 0; kx < loopLen; ++kx) {
                        sPtr[kx] += val * kPtr[kx];
                    }
                }
            }
        }
    }

    // PASS 2: Vertical Blur (Gather coarse Y -> fine Y)
    int ny_min = std::max(0, activeCoarseRows.front() * deltaRatio - halfSize);
    int ny_max = std::min(fineSizeY - 1, activeCoarseRows.back() * deltaRatio + halfSize + deltaRatio - 1);

    m_activeNyMin = std::min(m_activeNyMin, ny_min);
    m_activeNyMax = std::max(m_activeNyMax, ny_max);

    #pragma omp parallel for
    for (int ny = ny_min; ny <= ny_max; ++ny) {
        int yMin = std::max(0, (ny - halfSize + deltaRatio - 1) / deltaRatio);
        int yMax = std::min(coarseSizeY - 1, (ny + halfSize) / deltaRatio);

        NumericType* outputRow = &finalGrid[ny][0];

        for (int y = yMin; y <= yMax; ++y) {
            const auto& fineIntervals = fineRowIntervals[y];
            if (fineIntervals.empty()) continue;

            int ky = ny - y * deltaRatio;
            if (ky < -halfSize || ky > halfSize)
                continue;

            NumericType kVal = kernel[ky + halfSize] * weight;

            const NumericType* tempRow = &m_tempScratch[y][0];

            for (const auto& fiv : fineIntervals) {
                for (int nx = fiv.start; nx <= fiv.end; ++nx) {
                    outputRow[nx] += tempRow[nx] * kVal;
                }
            }
        }
    }
  }

  void normalize() {
    auto fineGridSizeY = gridSizeY * deltaRatio;
    auto fineGridSizeX = gridSizeX * deltaRatio;

    if (activeCoarseRows.empty() || m_activeNyMin > m_activeNyMax) return;

    // CHANGE: adding fixed normalization value
    NumericType normFactor = 0.0;
    if (fixedNormValue > 0.0) {
        normFactor = static_cast<NumericType>(1.0) / fixedNormValue;
        lastComputedMaxValue = fixedNormValue;
    }
    else {
        NumericType maxValue = 0.0;
        #pragma omp parallel for reduction(max: maxValue)
        for (int y = m_activeNyMin; y <= m_activeNyMax; ++y) {
          const NumericType* row = &finalGrid[y][0];
          for (int x = 0; x < fineGridSizeX; ++x) {
            maxValue = std::max(maxValue, row[x]);
          }
        }

        lastComputedMaxValue = maxValue;
        if (maxValue > 0.0) {
            normFactor = static_cast<NumericType>(1.0) / maxValue;
        }
    }

    // Step 2: Normalize to max of 1 (if maxValue > 0)
    if (normFactor > 0.0) {
      #pragma omp parallel for
      for (int y = m_activeNyMin; y <= m_activeNyMax; ++y) {
        NumericType* row = &finalGrid[y][0];
        for (int x = 0; x < fineGridSizeX; ++x) {
          row[x] *= normFactor;
        }
      }
    }
  }

  static bool applyBoundaryCondition(
      int &x, int &y, int maxX, int maxY,
      const std::array<BoundaryType, 2> &boundaryConditions) {
    // X
    if (x < 0) {
      if (boundaryConditions[0] == BoundaryType::REFLECTIVE_BOUNDARY)
        x = -x;
      else if (boundaryConditions[0] == BoundaryType::PERIODIC_BOUNDARY)
        x = maxX - 1;
      else
        return false;
    } else if (x > maxX) {
      if (boundaryConditions[0] == BoundaryType::REFLECTIVE_BOUNDARY)
        x = 2 * maxX - x - 1;
      else if (boundaryConditions[0] == BoundaryType::PERIODIC_BOUNDARY)
        x = 0;
      else
        return false;
    }

    // Y
    if (y < 0) {
      if (boundaryConditions[1] == BoundaryType::REFLECTIVE_BOUNDARY)
        y = -y;
      else if (boundaryConditions[1] == BoundaryType::PERIODIC_BOUNDARY)
        y = maxY - 1;
      else
        return false;
    } else if (y > maxY) {
      if (boundaryConditions[1] == BoundaryType::REFLECTIVE_BOUNDARY)
        y = 2 * maxY - y - 1;
      else if (boundaryConditions[1] == BoundaryType::PERIODIC_BOUNDARY)
        y = 0;
      else
        return false;
    }

    return true;
  }
};

} // namespace viennaps
