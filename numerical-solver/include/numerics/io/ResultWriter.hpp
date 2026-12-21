#pragma once

#include "../core/State.hpp"

/*
 * Принимает принятый слой State; формат файла задаёт конкретный наследник.
 */
template <std::size_t Dim> class ResultWriter {
public:
  virtual ~ResultWriter() = default;
  /*
   * Записывает один завершённый слой без изменения входного State.
   */
  virtual void write(const State<Dim> &state) = 0;
};
