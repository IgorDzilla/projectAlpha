#include "numerics/io/WaveCsvResultWriter.hpp"

#include <iomanip>
#include <locale>
#include <stdexcept>

/*
 * Создаёт CSV для узловой волновой задачи и проверяет выбранные поля.
 */
WaveCsvResultWriter::WaveCsvResultWriter(const std::filesystem::path& directory,
                                         std::vector<std::string> fields)
    : fields_(std::move(fields)) {
  if (fields_.empty())
    throw std::invalid_argument("Wave CSV needs at least one field");
  for (const auto& field : fields_)
    if (field != "position" && field != "velocity")
      throw std::invalid_argument("Unsupported wave output field: " + field);
  if (std::filesystem::exists(directory) && !std::filesystem::is_empty(directory))
    throw std::runtime_error("Output directory is not empty: " + directory.string());
  std::filesystem::create_directories(directory);
  csv_.open(directory / "solution.csv");
  csv_.exceptions(std::ios::failbit | std::ios::badbit);
  csv_.imbue(std::locale::classic());
  csv_ << std::setprecision(17) << "t,x";
  for (const auto& field : fields_)
    csv_ << ',' << field;
  csv_ << '\n';
}

/*
 * Записывает один принятый слой узловых положений и скоростей.
 */
void WaveCsvResultWriter::write(const State<1>& state) {
  if (state.location() != FieldLocation::Node ||
      state.names() != std::vector<std::string>{"position", "velocity", "previous_position"})
    throw std::invalid_argument("Wave CSV requires a nodal wave state");
  state.validate();
  for (std::size_t i = 0; i < state.component(0).size(); ++i) {
    csv_ << state.time() << ',' << state.mesh().nodePosition(i)[0];
    for (const auto& field : fields_)
      csv_ << ',' << state.component(field == "position" ? 0 : 1)[i];
    csv_ << '\n';
  }
  csv_.flush();
  ++snapshots_;
}
