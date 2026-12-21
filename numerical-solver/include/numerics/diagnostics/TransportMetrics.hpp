#pragma once
#include <vector>

#include "../core/State.hpp"

namespace transport {
struct Error {
  double l1 = 0, linf = 0;
};
Error error(const Field<double, 1>& field, const Field<double, 1>& exact,
            double dx);

struct Sample {
  double time, tv, growth, mass;
};

class History {
 public:
  explicit History(double dx);
  void observe(const State<1>& state);
  const std::vector<Sample>& samples() const { return samples_; }
  std::size_t maxStep() const { return maxStep_; }
  double maxGrowth() const { return maxStep_ ? samples_[maxStep_].growth : 0; }

 private:
  double dx_;
  std::vector<Sample> samples_;
  std::size_t maxStep_ = 0;
};
}  // namespace transport
