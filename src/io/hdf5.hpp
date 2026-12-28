#pragma once
#include "core/types.hpp"
#include <H5Cpp.h>

namespace hyperflow {
using namespace H5;
inline Mat readData(H5File &h, string key, int cols) {
  auto d = h.openDataSet(key);
  auto s = d.getSpace();
  hsize_t n[2] = {0, 1};
  check(s.getSimpleExtentNdims() <= 2, key);
  s.getSimpleExtentDims(n);
  check(s.getSimpleExtentNdims() > 0 && n[0] && n[1] == unsigned(cols), key);
  Mat x(n[0], cols);
  d.read(x.data(), PredType::NATIVE_DOUBLE);
  check(x.allFinite(), key);
  return x;
}
inline void save(H5File &h, string key, const Mat &x) {
  hsize_t dims[] = {size_t(x.rows()), size_t(x.cols())};
  h.createDataSet(key, PredType::IEEE_F64LE, DataSpace(2, dims))
      .write(x.data(), PredType::NATIVE_DOUBLE);
}
} // namespace hyperflow
