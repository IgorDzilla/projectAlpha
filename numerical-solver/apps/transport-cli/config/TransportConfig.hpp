#pragma once
#include <filesystem>
#include <string>

#include "numerics/methods/TransportOperator.hpp"

struct TransportConfig {
  std::size_t cells;
  double start, end, speed, cfl;
  std::string profile, schemeName;
  TransportScheme scheme;
  TVDLimiter limiter = TVDLimiter::Minmod;
  std::filesystem::path output;
};

TransportConfig readTransportConfig(const std::filesystem::path& path);
