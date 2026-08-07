#pragma once

#include <vcLogger.hpp>
#include <lsVelocityField.hpp>
#include <vcVectorType.hpp>
#include <lsDomain.hpp>
#include <lsMesh.hpp>
#include <vcKDTree.hpp>
#include <hrleSparseIterator.hpp>
#include <vcSmartPointer.hpp>
#include <hrleTypes.hpp>

#include <limits>
#include <algorithm>
#include <vector>
#include <memory>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace viennaps {

    using namespace viennacore;

    template <class T>
    class DirectLookupVelocityField : public viennals::VelocityField<T> {
        using DomainType = typename viennals::Domain<T, 2>::DomainType;

        std::vector<std::unique_ptr<viennahrle::ConstSparseIterator<DomainType>>> m_TargetIts;
        std::vector<std::unique_ptr<viennahrle::ConstSparseIterator<DomainType>>> m_ExposureIts;
        std::vector<std::unique_ptr<viennahrle::ConstSparseIterator<DomainType>>> m_PrevExposureIts;

        T m_TargetGridDelta;
        T m_ExposureGridDelta;
        T m_Gain = 1.0;
        T m_Beta = 0.0;
        T m_MinVelocity = 0.0;
        T m_MaxVelocity = std::numeric_limits<T>::max();
        bool m_UseMomentum = false;

        bool getValueBilinear(
            viennahrle::ConstSparseIterator<DomainType>& it,
            const Vec3D<T>& coordinate,
            T gridDelta,
            T& result) const
        {
            T xg = coordinate[0] / gridDelta;
            T yg = coordinate[1] / gridDelta;

            int i0 = static_cast<int>(std::floor(xg));
            int j0 = static_cast<int>(std::floor(yg));
            int i1 = i0 + 1;
            int j1 = j0 + 1;

            T fx = xg - static_cast<T>(i0);
            T fy = yg - static_cast<T>(j0);

            T weightSum = 0.0;
            T valueSum = 0.0;

            viennahrle::Index<2> idx;

            auto sampleCorner = [&](int i, int j, T weight) {
                idx[0] = i;
                idx[1] = j;
                it.goToIndices(idx);
                if (it.isDefined()) {
                    valueSum += weight * it.getValue();
                    weightSum += weight;
                }
                };

            sampleCorner(i0, j0, (1.0 - fx) * (1.0 - fy));
            sampleCorner(i1, j0, fx * (1.0 - fy));
            sampleCorner(i0, j1, (1.0 - fx) * fy);
            sampleCorner(i1, j1, fx * fy);

            if (weightSum == 0.0) {
                return false;
            }

            result = (valueSum / weightSum) * gridDelta;
            return true;
        }

    public:
        DirectLookupVelocityField(
            SmartPointer<viennals::Domain<T, 2>> targetLS,
            SmartPointer<viennals::Domain<T, 2>> exposureLS,
            SmartPointer<viennals::Domain<T, 2>> prevExposureLS = nullptr)
            : m_TargetGridDelta(targetLS->getGrid().getGridDelta()),
            m_ExposureGridDelta(exposureLS->getGrid().getGridDelta())
        {
            int numThreads = 1;
            #ifdef _OPENMP
                numThreads = omp_get_max_threads();
            #endif

            m_TargetIts.reserve(numThreads);
            m_ExposureIts.reserve(numThreads);

            for (int i = 0; i < numThreads; ++i) {
                m_TargetIts.push_back(std::make_unique<viennahrle::ConstSparseIterator<DomainType>>(targetLS->getDomain()));
                m_ExposureIts.push_back(std::make_unique<viennahrle::ConstSparseIterator<DomainType>>(exposureLS->getDomain()));
            }

            if (prevExposureLS != nullptr) {
                m_PrevExposureIts.reserve(numThreads);
                for (int i = 0; i < numThreads; ++i) {
                    m_PrevExposureIts.push_back(std::make_unique<viennahrle::ConstSparseIterator<DomainType>>(prevExposureLS->getDomain()));
                }
                m_UseMomentum = true;
            }
        }

        void setGain(T gain) { m_Gain = gain; }
        void setBeta(T beta) { m_Beta = beta; }
        void setMinVelocity(T minVelocity) { m_MinVelocity = minVelocity; }
        void setMaxVelocity(T maxVelocity) { m_MaxVelocity = maxVelocity; }

        virtual T getScalarVelocity(const Vec3D<T>& coordinate, int, const Vec3D<T>&, unsigned long) {
            int threadId = 0;
            #ifdef _OPENMP
                threadId = omp_get_thread_num();
            #endif
            if (static_cast<size_t>(threadId) >= m_TargetIts.size()) {
                threadId = 0;
            }

            auto& targetIt = *m_TargetIts[threadId];
            auto& exposureIt = *m_ExposureIts[threadId];

            T targetVal = 0.0;
            T exposureVal = 0.0;

            if (!getValueBilinear(targetIt, coordinate, m_TargetGridDelta, targetVal) ||
                !getValueBilinear(exposureIt, coordinate, m_ExposureGridDelta, exposureVal)) {
                return 0.0;
            }

            T rawValue = exposureVal - targetVal;

            if (m_UseMomentum && m_Beta > 0.0 && static_cast<size_t>(threadId) < m_PrevExposureIts.size()) {
                auto& prevExposureIt = *m_PrevExposureIts[threadId];
                T prevExposureVal = 0.0;
                if (getValueBilinear(prevExposureIt, coordinate, m_ExposureGridDelta, prevExposureVal)) {
                    T prevRawValue = prevExposureVal - targetVal;
                    rawValue = (1.0 - m_Beta) * rawValue + m_Beta * prevRawValue;
                }
            }

            if (std::abs(rawValue) < m_MinVelocity) {
                return 0.0;
            }

            T velocity = m_Gain * rawValue;

            return std::clamp(velocity, -m_MaxVelocity, m_MaxVelocity);
        }
    };


    template <class T>
    class DistanceVelocityFieldKDTree : public viennals::VelocityField<T> {
        KDTree<T, Vec3D<T>> m_KdTreeCurrent;
        std::vector<T>* m_ScalarDataCurrent = nullptr;

        bool m_UseMomentum = false;
        KDTree<T, Vec3D<T>> m_KdTreePrev;
        std::vector<T>* m_ScalarDataPrev = nullptr;

        T m_Gain = 1.0;
        T m_Beta = 0.0;
        T m_MinVelocity = 0.0;
        T m_MaxVelocity = std::numeric_limits<T>::max();
        int m_Direction = -1.0;

    public:
        DistanceVelocityFieldKDTree(
            SmartPointer<viennals::Mesh<T>> currentMesh,
            SmartPointer<viennals::Mesh<T>> prevMesh = nullptr)
            : m_KdTreeCurrent(currentMesh->getNodes()),
            m_KdTreePrev(prevMesh ? prevMesh->getNodes() : currentMesh->getNodes())
        {
            m_KdTreeCurrent.build();
            std::string scalarDataName = "Signed differences";
            m_ScalarDataCurrent = currentMesh->getPointData().getScalarData(scalarDataName);
            if (!m_ScalarDataCurrent) {
                VIENNACORE_LOG_ERROR("Scalar data " + scalarDataName + " not found in current mesh.");
            }

            if (prevMesh != nullptr) {
                m_KdTreePrev.build();
                m_ScalarDataPrev = prevMesh->getPointData().getScalarData(scalarDataName);
                if (!m_ScalarDataPrev) {
                    VIENNACORE_LOG_ERROR("Scalar data " + scalarDataName + " not found in previous mesh.");
                }
                else {
                    m_UseMomentum = true;
                }
            }
        }

        void setGain(T gain) { m_Gain = gain; }
        void setBeta(T beta) { m_Beta = beta; }
        void setMinVelocity(T minVelocity) { m_MinVelocity = minVelocity; }
        void setMaxVelocity(T maxVelocity) { m_MaxVelocity = maxVelocity; }
        void setDirectionPositive() { m_Direction = 1.0; }
        void setDirectionNegative() { m_Direction = -1.0; }

        virtual T getScalarVelocity(const Vec3D<T>& coordinate, int /*material*/,
            const Vec3D<T>& /*normalVector*/,
            unsigned long /*pointId*/)
        {
            auto nearest = m_KdTreeCurrent.findNearest(coordinate);
            if (!nearest) return 0.0;
            T currentDiff = (*m_ScalarDataCurrent)[nearest->first];

            T rawValue = currentDiff;

            if (m_UseMomentum && m_Beta > 0.0) {
                auto nearestPrev = m_KdTreePrev.findNearest(coordinate);
                if (nearestPrev) {
                    T prevDiff = (*m_ScalarDataPrev)[nearestPrev->first];
                    rawValue = (1.0 - m_Beta) * currentDiff + m_Beta * prevDiff;
                }
            }

            if (std::abs(rawValue) < m_MinVelocity) {
                return 0.0;
            }

            T velocity = m_Direction * m_Gain * rawValue;


            return std::clamp(velocity, -m_MaxVelocity, m_MaxVelocity);
        }
    };

} // namespace viennaps