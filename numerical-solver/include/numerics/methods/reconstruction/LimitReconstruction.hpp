#pragma once

#include <cstddef>
#include <vector>

/* Предельная кусочно-линейная реконструкция (§15б).
 * Приращение s_i — изменение линейной функции от левой грани ячейки до правой.
 */
namespace reconstruction {
enum class SlopeStart { Zero, Minmod, VanLeer, ThirdOrder };
enum class SlopeLimit { None, Sequential, Simultaneous };

const char* slopeStartName(SlopeStart start);
const char* slopeLimitName(SlopeLimit limit);

/* Начальные приращения по средним u.
 * Без периодичности за краями данные продолжаются постоянными.
 */
std::vector<double> startSlopes(const std::vector<double>& u, SlopeStart start, bool periodic);

/* Доводит приращения s до предела и возвращает число проходов с изменениями.
 * Без периодичности крайние ячейки считаются экстремумами: s = 0.
 */
std::size_t limitSlopes(const std::vector<double>& u, std::vector<double>& s,
                        SlopeLimit limit, bool periodic);

struct Slopes {
  std::vector<double> values;
  std::size_t passes = 0;
};

Slopes cellSlopes(const std::vector<double>& u, SlopeStart start, SlopeLimit limit, bool periodic);
}  // namespace reconstruction
