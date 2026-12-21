#include "WaveRun.hpp"

#include <iostream>
#include <stdexcept>
#include <string>

/*
 * Читает волновой TOML, запускает runWave() и сообщает итог или ошибку.
 */
int main(int argc, char** argv) {
  if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
    std::cout << "Usage: wave-cli CONFIG.toml [--output-dir DIRECTORY]\n"
              << "Solves u_tt = c^2 u_xx with fixed (Dirichlet) ends.\n";
    return 0;
  }
  if ((argc != 2 && argc != 4) ||
      (argc == 4 && std::string(argv[2]) != "--output-dir")) {
    std::cerr << "Usage: wave-cli CONFIG.toml [--output-dir DIRECTORY]\n";
    return 2;
  }
  try {
    const auto config = tomlprocessor::ConfigProcessor::parse_file(argv[1]);
    if (argc == 4 && std::string(argv[3]).empty())
      throw std::invalid_argument("Empty output directory");
    const auto result = runWave(config, argc == 4 ? std::filesystem::path(argv[3])
                                                  : std::filesystem::path{});
    std::cout << "Completed: t=" << result.finalTime << ", steps=" << result.steps
              << ", snapshots=" << result.snapshots << '\n';
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
  }
}
