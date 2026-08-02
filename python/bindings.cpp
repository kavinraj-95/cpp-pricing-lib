#include <pybind11/pybind11.h>

PYBIND11_MODULE(pricecore, m) { m.doc() = "pricecore: C++17 pricing library"; }
