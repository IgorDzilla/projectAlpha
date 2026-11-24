#pragma once

#include "ResultWriter.hpp"

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

class WaveCsvResultWriter final : public ResultWriter<1> {
public:
  WaveCsvResultWriter(const std::filesystem::path& directory,
                      std::vector<std::string> fields);
  void write(const State<1>& state) override;
  std::size_t snapshots() const noexcept { return snapshots_; }

private:
  std::vector<std::string> fields_;
  std::ofstream csv_;
  std::size_t snapshots_ = 0;
};
