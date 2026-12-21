#include <iostream>
#include <stdexcept>

#include "TransportRun.hpp"

int main(int argc, char** argv) {
  try {
    if (argc != 2 &&
        !(argc == 4 && std::string(argv[2]) == "--output-dir" && *argv[3]))
      throw std::invalid_argument(
          "Usage: transport-cli CONFIG [--output-dir DIR]");
    auto config = readTransportConfig(argv[1]);
    if (argc == 4) config.output = argv[3];
    runTransport(config);
  } catch (const std::exception& e) {
    std::cerr << "transport-cli: " << e.what() << '\n';
    return 1;
  }
}
