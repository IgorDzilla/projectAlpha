#include "CrossRun.hpp"

#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
  const char* usage = "Usage: cross-cli CONFIG.toml [--output-dir DIRECTORY]\n";
  if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
    std::cout << usage;
    return 0;
  }
  if ((argc != 2 && argc != 4) || (argc == 4 && std::string(argv[2]) != "--output-dir")) {
    std::cerr << usage;
    return 2;
  }
  try {
    auto config = readCrossConfig(argv[1]);
    if (argc == 4)
      config.output = argv[3];
    if (config.output.empty())
      throw std::invalid_argument("Empty output directory");
    runCross(config);
    std::cout << "Completed: t=" << config.endTime << ", output=" << config.output << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << '\n';
    return 1;
  }
}
