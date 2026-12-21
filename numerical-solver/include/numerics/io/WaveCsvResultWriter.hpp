#pragma once

#include "ResultWriter.hpp"

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

/*
 * Записывает узловые смещения и скорости волновой задачи в CSV.
 */
class WaveCsvResultWriter final : public ResultWriter<1> {
public:
  /*
   * Создаёт файл в пустом каталоге с выбранными волновыми полями.
   */
  WaveCsvResultWriter(const std::filesystem::path& directory,
                      std::vector<std::string> fields);
  /*
   * Проверяет узловую структуру State и записывает один слой.
   */
  void write(const State<1>& state) override;
  /*
   * Возвращает число записанных волновых слоёв.
   */
  std::size_t snapshots() const noexcept { return snapshots_; }

private:
  std::vector<std::string> fields_;
  std::ofstream csv_;
  std::size_t snapshots_ = 0;
};
