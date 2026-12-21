#pragma once

#include "Field.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/* Объединяет компоненты состояния на одной сетке и время принятого слоя.
 * При копировании значения полей независимы, сетка остаётся общей.
 */
template <std::size_t Dim> class State {
public:
  using Fields = std::vector<Field<double, Dim>>;

private:
  const Mesh<Dim> *mesh_;
  std::vector<std::string> names_;
  FieldLocation location_;
  Fields fields_;
  double time_;

public:
  /*
   * Создаёт именованные поля одного размещения и проверяет время.
   */
  State(const Mesh<Dim> &mesh, std::vector<std::string> names,
        double time = 0.0, FieldLocation location = FieldLocation::CellAverage)
      : mesh_(&mesh), names_(std::move(names)), location_(location), time_(time) {
    if (names_.empty())
      throw std::invalid_argument("State must have at least one component");
    for (std::size_t i = 0; i < names_.size(); ++i) {
      if (names_[i].empty())
        throw std::invalid_argument("State component name must not be empty");
      for (std::size_t j = 0; j < i; ++j)
        if (names_[i] == names_[j])
          throw std::invalid_argument("State component names must be unique");
    }
    setTime(time);
    fields_ = makeFields();
    validate();
  }

  State(const Mesh<Dim> &&, std::vector<std::string>, double = 0.0,
        FieldLocation = FieldLocation::CellAverage) = delete;

  /*
   * Возвращает сетку всех компонент состояния.
   */
  const Mesh<Dim> &mesh() const noexcept { return *mesh_; }
  /*
   * Возвращает число именованных компонент.
   */
  std::size_t componentCount() const noexcept { return names_.size(); }
  /*
   * Возвращает имена компонент в порядке их полей.
   */
  const std::vector<std::string> &names() const noexcept { return names_; }
  /*
   * Возвращает общее размещение компонент на сетке.
   */
  FieldLocation location() const noexcept { return location_; }
  /*
   * Возвращает время принятого слоя.
   */
  double time() const noexcept { return time_; }

  /*
   * Задаёт конечное время слоя, отклоняя NaN и бесконечность.
   */
  void setTime(double time) {
    if (!std::isfinite(time))
      throw std::invalid_argument("State time must be finite");
    time_ = time;
  }

  /*
   * Возвращает изменяемую компоненту по её порядковому номеру.
   */
  Field<double, Dim> &component(std::size_t id) { return fields_.at(id); }
  /*
   * Возвращает неизменяемую компоненту по её порядковому номеру.
   */
  const Field<double, Dim> &component(std::size_t id) const { return fields_.at(id); }
  /*
   * Возвращает все компоненты без копирования.
   */
  const Fields &fields() const noexcept { return fields_; }

  /*
   * Создаёт поля той же структуры для правой части или рабочих буферов.
   */
  Fields makeFields(double value = 0.0) const {
    if (!std::isfinite(value))
      throw std::invalid_argument("Initial field value must be finite");
    Fields result;
    result.reserve(componentCount());
    for (std::size_t i = 0; i < componentCount(); ++i)
      result.emplace_back(*mesh_, value, location_);
    return result;
  }

  /*
   * Проверяет число компонент, сетку, размещение и конечность всех значений.
   */
  void validateFields(const Fields &fields) const {
    if (fields.size() != componentCount())
      throw std::invalid_argument("State component count mismatch");
    // Все компоненты состояния имеют одно размещение: узлы либо ячейки.
    const std::size_t expectedSize = fieldSize(*mesh_, location_);
    for (const auto &field : fields) {
      if (&field.mesh() != mesh_ || field.location() != location_ ||
          field.size() != expectedSize)
        throw std::invalid_argument("State field mesh, size or location mismatch");
      for (std::size_t i = 0; i < field.size(); ++i)
        if (!std::isfinite(field[i]))
          throw std::runtime_error("Non-finite field value at index " + std::to_string(i));
    }
  }

  /*
   * Проверяет согласованность времени, сетки и собственных полей.
   */
  void validate() const {
    if (!std::isfinite(time_) || mesh_->cellCount() == 0 || names_.empty())
      throw std::invalid_argument("Invalid state time, empty mesh or missing components");
    validateFields(fields_);
  }

  /*
   * Принимает полный новый набор полей только после его проверки.
   */
  void replaceFields(Fields fields) {
    validateFields(fields);
    fields_ = std::move(fields);
  }
};
