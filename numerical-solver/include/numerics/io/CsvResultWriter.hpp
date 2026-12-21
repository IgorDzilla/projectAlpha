#pragma once

#include "ResultWriter.hpp"
#include "../models/EulerState.hpp"
#include <filesystem>
#include <fstream>

/*
 * Записывает solution.csv с одной строкой на ячейку или точку профиля.
 */
class CsvResultWriter final : public ResultWriter<1> {
 public:
  enum class Representation { CellAverages, PointSamples };

  /*
   * Создаёт файл в пустом каталоге и выбирает представление строк.
   */
  CsvResultWriter(const std::filesystem::path& directory, double gamma,
                  std::vector<std::string> fields,
                  Representation representation = Representation::CellAverages);
  /*
   * Проверяет физику и сохраняет один временной слой.
   */
  void write(const State<1>& state) override;
  /*
   * Возвращает число полностью записанных временных слоёв.
   */
  std::size_t snapshots() const noexcept { return snapshots_; }
 private:
  EulerEquations gas_;
  std::vector<std::string> fields_;
  Representation representation_;
  std::ofstream stream_;
  std::size_t snapshots_ = 0;
};
