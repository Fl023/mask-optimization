#include <vcUtil.hpp>
#include <vcLogger.hpp>
#include <string>

#include "proximityEffectCorrection.hpp"


namespace ps = viennaps;
namespace ls = viennals;
namespace vc = viennacore;

using NumericType = double;


int main(int argc, char** argv) {
    
    constexpr int D = 2;
    vc::Logger::setLogLevel(ps::LogLevel::INFO);

    if (argc <= 2) {
        VIENNACORE_LOG_WARNING("Incorrect number of arguments provided.");
        VIENNACORE_LOG_INFO("Usage: " + std::string(argv[0]) + " <GDS file> <config file> <output directory (optional)>");
        return 1;
    }

    const std::string gdsFile = argv[1];
    const std::string configFile = argv[2];

    try {
        ps::MaskOptimizer<NumericType> optimizer(gdsFile, configFile);

        if (argc >= 4) {
            const std::string outputDir = argv[3];
            optimizer.setOutputDirectory(outputDir);
        }

        auto optimizedMask = optimizer.optimizeMask();

        optimizer.saveLSasSurface(optimizedMask, "optimizedMask");
    }
    catch (const std::exception& e) {
        vc::Logger::getInstance().addError(std::string(e.what()), false).print();
        return -1;
    }

    return 0;
}