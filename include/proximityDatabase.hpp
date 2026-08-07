#pragma once
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <numeric>
#include <vcLogger.hpp>

template<typename NumericType=double>
struct PSFParameters {
    NumericType forwardSigma = 0.0;   // alpha (um) / sqrt(2)
    NumericType backwardSigma = 0.0;  // beta (um) / sqrt(2)
    NumericType forwardWeight = 0.0;  // 1 / (1 + eta)
    NumericType backwardWeight = 0.0; // eta / (1 + eta)
};

enum class Substrate {
  Si,
  SiO2,
  Mica,
  Al2O3,
  ZrO2,
  InAs,
  GaAs,
  Ge,
  C,
  UNKNOWN
};

enum class Resist {
    PMMA, 
    UNKNOWN 
};

template<typename NumericType = double>
class ProximityDatabase {
public:
    ProximityDatabase(const std::string& filename) {
        loadData(filename); 
    }

    PSFParameters<NumericType> getPSFParameters(NumericType energy_kev,
                                   NumericType thickness_nm,
                                   Resist resist,
                                   Substrate substrate) 
    {
        NumericType alpha_nm = calculateAlpha(energy_kev, thickness_nm, resist);
        NumericType beta_nm = calculateBeta(energy_kev, substrate);
        NumericType eta = calculateEta(substrate);
        
        PSFParameters<NumericType> params;
        params.forwardSigma = (alpha_nm * 0.001) / std::sqrt(2.0);
        params.backwardSigma = (beta_nm * 0.001) / std::sqrt(2.0);
        params.forwardWeight = 1.0 / (1.0 + eta);
        params.backwardWeight = eta / (1.0 + eta);
        return params;
    }

    PSFParameters<NumericType> getPSFParameters(NumericType energy_kev,
        NumericType thickness_nm,
        const std::string& resist,
        const std::string& substrate)
    {
        Resist res = parseResist(resist);
        Substrate sub = parseSubstrate(substrate);
        return getPSFParameters(energy_kev, thickness_nm, res, sub);
    }

    void setInitialBeamWidth(NumericType width_nm) {
        m_InitialBeamWidth_nm = width_nm;
    }

    static Substrate parseSubstrate(const std::string& str) {
        if (str == "Si") return Substrate::Si;
        if (str == "SiO2") return Substrate::SiO2;
        if (str == "Mica") return Substrate::Mica;
        if (str == "Al2O3") return Substrate::Al2O3;
        if (str == "ZrO2") return Substrate::ZrO2;
        if (str == "InAs") return Substrate::InAs;
        if (str == "GaAs") return Substrate::GaAs;
        if (str == "Ge") return Substrate::Ge;
        if (str == "C") return Substrate::C;
        return Substrate::UNKNOWN;
    }

    static Resist parseResist(const std::string& str) {
        if (str == "PMMA") return Resist::PMMA;
        return Resist::UNKNOWN;
    }

private:

    void trim(std::string &s) {
      size_t start = s.find_first_not_of(" \t");
      size_t end = s.find_last_not_of(" \t");
      if (start == std::string::npos) {
        s = "";
      } else {
        s = s.substr(start, end - start + 1);
      }
    }

    void loadData(const std::string &filename) 
    { 
        std::ifstream file(filename);
        if (!file.is_open()) {
            VIENNACORE_LOG_ERROR("Failed to open file: " + filename);
            return;
        }

        std::string line;
        while (std::getline(file, line)) {
          trim(line);

          if (line.empty() || line[0] == '#') {
            continue;
          }

          std::istringstream lineStream(line);
          std::string token;
          Entry entry;

          try {
            // 1. Substrate
            if (!std::getline(lineStream, token, ',')) continue;
            trim(token);
            entry.substrate = parseSubstrate(token);

            // 2. Resist
            if (!std::getline(lineStream, token, ',')) continue;
            trim(token);
            entry.resist = parseResist(token);

            // 3. Energy (keV)
            if (!std::getline(lineStream, token, ',')) continue;
            entry.energy_keV = std::stod(token);

            // 4. Resist Constant A
            if (!std::getline(lineStream, token, ',')) continue;
            entry.constA = std::stod(token);

            // 5. Beta (nm)
            if (!std::getline(lineStream, token, ',')) continue;
            entry.beta_nm = std::stod(token);

            // 6. Eta
            if (!std::getline(lineStream, token, ',')) continue;
            entry.eta = std::stod(token);

            if (entry.substrate != Substrate::UNKNOWN && entry.resist != Resist::UNKNOWN) {
                m_Entries.push_back(entry);
            } else {
                VIENNACORE_LOG_WARNING("Unrecognized enum string on line: " + line);
            }

          } catch (const std::invalid_argument &e) {
              VIENNACORE_LOG_WARNING("Skipping malformed line: " + line);
          } catch (const std::out_of_range &e) {
              VIENNACORE_LOG_WARNING("Number out of range on line: " + line);
          }
        }
    }

    NumericType calculateAlpha(NumericType energy_kev, NumericType thickness_nm, Resist resist) {
      std::vector<NumericType> a_values;

      for (const auto &entry : m_Entries) {
        if (entry.resist == resist && entry.constA > 0.0) {
          a_values.push_back(entry.constA);
        }
      }

      NumericType A = 0.0;
      if (!a_values.empty()) {
        A = std::accumulate(a_values.begin(), a_values.end(), 0.0) /
            a_values.size();
      } else {
        VIENNACORE_LOG_WARNING("No valid experimental 'A' values found for this resist. Using default.");
        A = 7.55;
      }

      NumericType d = thickness_nm * 0.001;
      NumericType alpha_0 = m_InitialBeamWidth_nm * 0.001;
      NumericType E = energy_kev;
      NumericType alpha_nm = 1000 * std::sqrt(alpha_0 * alpha_0 + A * d * d * d / (E * E));

      return alpha_nm;
    }

    NumericType calculateBeta(NumericType energy_kev, Substrate substrate) 
    {

      bool substrateFound = std::any_of(m_Entries.begin(), m_Entries.end(), [&](const auto& entry) {
        return entry.substrate == substrate;
      });

      if (!substrateFound) {
        VIENNACORE_LOG_WARNING("Substrate not found in database. Using default beta value.");
        return 50.0;
      }

      return extrapolateBeta(energy_kev, substrate);
    }

    NumericType calculateEta(Substrate substrate) 
    {
      std::vector<NumericType> eta_values;
        for (const auto &entry : m_Entries) {
            if (entry.substrate == substrate) {
                eta_values.push_back(entry.eta);
            }
        }

      if (eta_values.empty()) {
        VIENNACORE_LOG_WARNING("Substrate not found in database. Using default eta value.");
        return 1.0;
      }

      return std::accumulate(eta_values.begin(), eta_values.end(), 0.0) /
             eta_values.size();
    }

    NumericType extrapolateBeta(NumericType energy_kev, Substrate substrate) 
    {
        std::vector<std::pair<NumericType, NumericType>> data_points;
      for (const auto& entry : m_Entries) {
        if (entry.substrate == substrate) {
          data_points.emplace_back(entry.energy_keV, entry.beta_nm);
        }
      }

      if (data_points.size() < 2) {
          VIENNACORE_LOG_INFO("Only one data point available. Using this instead of extrapolation.");
          return data_points.front().second;
      }

      NumericType x_avg = std::accumulate(data_points.begin(), data_points.end(), 0.0,
                          [](NumericType sum, const std::pair<NumericType, NumericType>& p) { return sum + std::log(p.first); }) /
          data_points.size();

      NumericType y_avg = std::accumulate(data_points.begin(), data_points.end(), 0.0,
                          [](NumericType sum, const std::pair<NumericType, NumericType> &p) { return sum + std::log(p.second); }) /
          data_points.size();

      NumericType numerator = std::accumulate(data_points.begin(), data_points.end(), 0.0,
                          [x_avg, y_avg](NumericType sum, const std::pair<NumericType, NumericType>& p) {
                              return sum + (std::log(p.first) - x_avg) * (std::log(p.second) - y_avg);
          });

      NumericType denominator = std::accumulate(data_points.begin(), data_points.end(), 0.0,
                          [x_avg](NumericType sum, const std::pair<NumericType, NumericType>& p) {
                              return sum + (std::log(p.first) - x_avg) * (std::log(p.first) - x_avg);
          });

      NumericType p = numerator / denominator;
      NumericType K_log = y_avg - p * x_avg;
      NumericType K = std::exp(K_log);

      return K * std::pow(energy_kev, p);
    }

  struct Entry {
    Substrate substrate;
    Resist resist;
    NumericType energy_keV;
    NumericType constA;
    NumericType beta_nm;
    NumericType eta;
  };

private:
  NumericType m_InitialBeamWidth_nm = 0.0;
  std::vector<Entry> m_Entries;
};