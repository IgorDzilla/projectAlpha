#pragma once

#include "Mesh.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <vector>

// Что означает каждое число в поле. Смена типа хранения сама по себе
// не выполняет интерполяцию или усреднение: это задача численного метода.
enum class FieldLocation {
  CellCenter,  // Значение функции в центре ячейки; одно число на ячейку.
  CellAverage, // Среднее функции по объёму ячейки; одно число на ячейку.
  Node         // Значение функции в узле (вершине), включая узлы на границе.
};

/* Возвращает число элементов поля для средних, центров или узлов сетки.
 * В 1D средние/центры имеют N значений, узловое поле — N+1.
 */
template <std::size_t Dim>
std::size_t fieldSize(const Mesh<Dim> &mesh, FieldLocation location) {
  switch (location) {
  case FieldLocation::CellCenter:
  case FieldLocation::CellAverage:
    return mesh.cellCount();
  case FieldLocation::Node:
    return mesh.nodeCount();
  }
  throw std::invalid_argument("Unknown field location");
}

/*
 * Хранит значения одной компоненты с явным размещением на сетке.
 */
template <typename T, std::size_t Dim> class Field {
public:
  using Container = std::vector<T>;
  using Reference = typename Container::reference;
  using ConstReference = typename Container::const_reference;

private:
  // Сетка должна жить дольше поля; её нельзя менять или перемещать при живом поле.
  const Mesh<Dim> *mesh_;
  FieldLocation location_;
  Container values_;

public:
  /*
   * Создаёт поле нужного размера и заполняет его начальным значением.
   */
  explicit Field(const Mesh<Dim> &mesh, const T &initialValue = T{},
                 FieldLocation location = FieldLocation::CellAverage)
      : mesh_(&mesh), location_(location), values_(fieldSize(mesh, location), initialValue) {}

  // Не позволяем привязать поле к временной сетке.
  Field(const Mesh<Dim> &&, const T & = T{},
        FieldLocation = FieldLocation::CellAverage) = delete;

  /*
   * Возвращает число значений в поле.
   */
  std::size_t size() const noexcept { return values_.size(); }

  /*
   * Возвращает сетку, к которой привязано поле.
   */
  const Mesh<Dim> &mesh() const noexcept { return *mesh_; }

  /*
   * Возвращает смысл размещения значений поля.
   */
  FieldLocation location() const noexcept { return location_; }

  /*
   * Возвращает элемент с проверкой номера узла или ячейки.
   */
  Reference at(std::size_t id) { return values_.at(id); }
  /*
   * Возвращает элемент неизменяемого поля с проверкой номера.
   */
  ConstReference at(std::size_t id) const { return values_.at(id); }

  /*
   * Обращается к изменяемому значению с проверкой индекса.
   */
  Reference operator[](std::size_t id) { return at(id); }
  /*
   * Обращается к неизменяемому значению с проверкой индекса.
   */
  ConstReference operator[](std::size_t id) const { return at(id); }

  /*
   * Заполняет все элементы поля одним значением.
   */
  void fill(const T &value) { std::fill(values_.begin(), values_.end(), value); }

  /*
   * Проверяет общую сетку, размещение и размер двух полей.
   */
  bool isCompatibleWith(const Field &other) const noexcept {
    return mesh_ == other.mesh_ && location_ == other.location_ &&
           size() == other.size();
  }
};
