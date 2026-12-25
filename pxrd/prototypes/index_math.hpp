#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

namespace py = pybind11;
using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;
using Axis = std::array<double, 3>;
using Trial = std::array<double, 5>;
constexpr double rad = 3.14159265358979323846 / 180.0;
constexpr int bins = 8501;

static double dot(const Axis &a, const Axis &b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
static Axis cross(const Axis &a, const Axis &b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
