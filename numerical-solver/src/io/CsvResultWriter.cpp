#include "numerics/io/CsvResultWriter.hpp"

#include <iomanip>
#include <locale>
#include <set>

/* Открывает новый solution.csv с заголовком для точек или средних по ячейкам.
 * Отклоняет уже заполненный каталог, чтобы не перезаписать прежний расчёт.
 */
CsvResultWriter::CsvResultWriter(const std::filesystem::path& directory,
                                 double gamma, std::vector<std::string> fields,
                                 Representation representation)
    : gas_(gamma), fields_(std::move(fields)), representation_(representation) {
  const std::set<std::string> allowed{"density","momentum","energy","velocity","pressure"};
  std::set<std::string> seen;
  if (fields_.empty()) throw std::invalid_argument("CSV requires at least one field");
  for (const auto& name : fields_)
    if (!allowed.count(name) || !seen.insert(name).second)
      throw std::invalid_argument("Unknown or duplicate CSV field: " + name);
  if (directory.empty()) throw std::invalid_argument("CSV directory is empty");
  // Не затираем результаты предыдущего запуска.
  if (std::filesystem::exists(directory) && !std::filesystem::is_empty(directory))
    throw std::runtime_error("Output directory is not empty: " + directory.string());
  std::filesystem::create_directories(directory);
  stream_.exceptions(std::ios::failbit | std::ios::badbit);
  stream_.open(directory / "solution.csv");
  stream_.imbue(std::locale::classic());
  stream_ << std::setprecision(17)
          << (representation_ == Representation::PointSamples ? "time,point,x" : "time,cell,x");
  for (const auto& name : fields_) stream_ << ',' << name;
  stream_ << '\n';
}

/* Проверяет и записывает один полный временной слой в solution.csv.
 * При ошибке физики ни одна строка этого слоя не попадает в файл.
 */
void CsvResultWriter::write(const State<1>& state) {
  // Точная ветка передаёт значения в центрах точек, сеточная — средние по
  // ячейкам. Один writer обслуживает оба формата, сохраняя различие в заголовке.
  if (representation_ == Representation::CellAverages) {
    validateEulerLayout(state);
  } else {
    state.validate();
    if (state.location() != FieldLocation::CellCenter ||
        state.names() != std::vector<std::string>{"density", "momentum", "energy"})
      throw std::invalid_argument("Euler point samples require cell centers: density, momentum, energy");
  }
  // Вначале проверяем весь слой, чтобы ошибка физики не записала его половину.
  std::vector<EulerPrimitiveState> primitive;
  primitive.reserve(state.mesh().cellCount());
  for (std::size_t i=0; i<state.mesh().cellCount(); ++i)
    primitive.push_back(gas_.toPrimitive(eulerCell(state,i)));
  // На каждую ячейку/точку одна строка текущего слоя; время повторяется в
  // строках слоя, чтобы CSV можно было читать без знания внутреннего State.
  for (std::size_t i=0; i<state.mesh().cellCount(); ++i) {
    const auto u=eulerCell(state,i);
    const auto& w=primitive[i];
    stream_ << state.time() << ',' << i << ',' << state.mesh().cellCenter(i)[0];
    for (const auto& name : fields_) {
      double value=0;
      if (name=="density") value=u.density;
      else if (name=="momentum") value=u.momentum;
      else if (name=="energy") value=u.energy;
      else if (name=="velocity") value=w.velocity;
      else if (name=="pressure") value=w.pressure;
      stream_ << ',' << value;
    }
    stream_ << '\n';
  }
  stream_.flush();
  ++snapshots_;
}
