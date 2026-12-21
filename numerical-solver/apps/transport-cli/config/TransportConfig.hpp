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
  TransportSlopes slopes;
  // hopf_1d: u_t + (u²/2)_x = 0 в узлах; иначе линейный перенос средних.
  bool hopf = false;
  bool alternate = false;
  std::filesystem::path output;
};

TransportConfig readTransportConfig(const std::filesystem::path& path);
