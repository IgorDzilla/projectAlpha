#pragma once

#include "ResultWriter.hpp"
#include "../models/EulerState.hpp"
#include <filesystem>
#include <fstream>

// Один solution.csv: строка на среднее по ячейке или точечную выборку.
class CsvResultWriter final : public ResultWriter<1> {
 public:
  enum class Representation { CellAverages, PointSamples };

  CsvResultWriter(const std::filesystem::path& directory, double gamma,
                  std::vector<std::string> fields,
                  Representation representation = Representation::CellAverages);
  void write(const State<1>& state) override;
  std::size_t snapshots() const noexcept { return snapshots_; }
 private:
  EulerEquations gas_;
  std::vector<std::string> fields_;
  Representation representation_;
  std::ofstream stream_;
  std::size_t snapshots_ = 0;
};
