#include "EulerRun.hpp"
#include "FiniteVolumeRun.hpp"

#include <iomanip>
#include <cmath>
#include <iostream>
#include <string>

namespace {
/*
 * Показывает допустимые аргументы и различие между точным и сеточным режимами.
 */
void help() {
  std::cout << "Usage: solver-cli CONFIG.toml [--output-dir DIRECTORY] [--history] [--slope-scale NUMBER]\n"
            << "       [--reconstruction primitive|conservative|characteristic]\n"
            << "Euler 1D: exact Riemann profile (TOML v3) or finite volume (v4).\n"
            << "Config paths are relative to the TOML file; --output-dir is relative to the current directory.\n"
            << "The output directory must be empty or new. Without [output], no files are written.\n";
}
}
/* Читает конфигурацию, выбирает режим расчёта и печатает его итог.
 * Возвращает 0 при успехе, 2 при ошибке аргументов и 1 при исключении.
 */
int main(int argc, char** argv) {
  try {
    if (argc==2 && (std::string(argv[1])=="--help" || std::string(argv[1])=="-h")) {
      help(); return 0;
    }
    if (argc < 2) { help(); return 2; }
    // Чтение и проверка TOML выполняются в EulerConfig.cpp.
    auto config=readEulerConfig(argv[1]);
    FiniteVolumeRunOptions options;
    for (int i = 2; i < argc; ++i) {
      const std::string argument = argv[i];
      if (argument == "--history") {
        options.history = true;
      } else if (argument == "--output-dir" && i + 1 < argc) {
        const std::string directory = argv[++i];
        if (directory.empty()) throw std::invalid_argument("Empty output directory");
        if (!config.output) config.output=EulerOutputConfig{};
        config.output->directory=std::filesystem::absolute(directory).lexically_normal();
      } else if (argument == "--slope-scale" && i + 1 < argc) {
        const std::string value = argv[++i];
        std::size_t end = 0;
        options.slopeScale = std::stod(value, &end);
        if (end != value.size() || !std::isfinite(options.slopeScale) ||
            options.slopeScale < 0 || options.slopeScale > 1)
          throw std::invalid_argument("Slope scale must lie in [0,1]");
      } else if (argument == "--reconstruction" && i + 1 < argc) {
        const std::string value = argv[++i];
        if (value == "primitive") options.reconstruction = EulerReconstruction::Primitive;
        else if (value == "conservative") options.reconstruction = EulerReconstruction::Conservative;
        else if (value == "characteristic") options.reconstruction = EulerReconstruction::Characteristic;
        else throw std::invalid_argument("Reconstruction must be primitive, conservative or characteristic");
      } else {
        throw std::invalid_argument("Unknown or incomplete option: " + argument);
      }
    }
    if (!config.grid && (options.history || options.slopeScale != 1 || options.reconstruction))
      throw std::invalid_argument("History, slope scale and reconstruction require a finite-volume calculation");
    // В v4 есть [grid]: считаем средние по ячейкам шаг за шагом. В v3 сетки
    // расчёта нет: точное решение один раз выбирается в точках профиля.
    if (config.grid) {
      const auto result = runFiniteVolume(config, options);
      std::cout << std::setprecision(17) << "Completed: t=" << result.finalTime
                << ", scheme=" << config.grid->scheme << ", flux=" << config.grid->flux << ", cells=" << config.grid->cells
                << ", replacements=" << result.replacements << '\n';
      std::cout << "integration_seconds=" << result.integrationSeconds << '\n';
      std::cout << "accepted_steps=" << result.acceptedSteps
                << ", riemann_solves=" << result.riemannSolves
                << ", physical_flux_evaluations=" << result.physicalFluxEvaluations << '\n';
      const auto expectedFluxes = result.expectedPhysicalFluxEvaluations;
      std::cout << "expected_riemann_solves=" << result.expectedRiemannSolves
                << ", expected_physical_flux_evaluations="
                << (expectedFluxes ? std::to_string(*expectedFluxes) : "variable")
                << ", operation_counts_match="
                << (result.riemannSolves == result.expectedRiemannSolves &&
                    (!expectedFluxes || result.physicalFluxEvaluations == *expectedFluxes)) << '\n';
      if (result.densityMetrics) {
        const auto& m = *result.densityMetrics;
        std::cout << "epsilon_n=" << m.epsilonN << ", tv_numerical=" << m.tvNumerical
                  << ", tv_exact=" << m.tvExact << ", tv_plus=" << m.tvPlus() << '\n';
      }
    } else {
      const auto result=runEuler(config);
      std::cout << std::setprecision(17) << "Completed: t=" << result.finalTime
                << ", p*=" << result.pStar << ", u*=" << result.uStar
                << ", points=" << config.points << '\n';
    }
    if (config.output) std::cout << "Results: " << config.output->directory.string() << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << '\n'; return 1;
  }
}
