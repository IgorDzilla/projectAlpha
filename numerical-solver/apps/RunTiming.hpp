#pragma once
#include <fstream>
#include <limits>
#include <string>

namespace timing {
// Читаем число потоков процесса только за пределами измеряемого интервала.
inline int processThreads() {
#ifdef __linux__
  std::ifstream status("/proc/self/status");
  std::string key;
  while (status >> key) {
    if (key == "Threads:") {
      int count = 0;
      if (status >> count) return count;
      break;
    }
    status.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
  }
  return 0; // Linux, но чтение /proc не удалось.
#else
  return -1; // На других ОС применяются ограничения окружения.
#endif
}

inline void report(std::ostream& out, int before, int after) {
  out << "build_type=" << SOLVER_BUILD_TYPE << '\n'
      << "compiler=" << SOLVER_COMPILER << '\n'
      << "threads_before=" << before << '\n'
      << "threads_after=" << after << '\n';
}
}
