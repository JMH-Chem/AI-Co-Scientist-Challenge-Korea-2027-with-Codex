// Evaluate finite pseudo-Voigt profiles and a diagonal approximation to the
// per-candidate weight for matched filtering. Arrays in Python order.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <stdexcept>

namespace py = pybind11;
template <typename T> using CArray = py::array_t<T, py::array::c_style>;
constexpr double pi = 3.14159265358979323846;
constexpr double nominal = 1.54184;
constexpr double waves[] = {1.54060, 1.54440};

// Use one response table per width, with fractional shifts sampled at 1/32
// of a measurement point. Linear interpolation is continuous in peak position.
static py::array_t<double> render(CArray<double> peaks, CArray<double> table, bool split,
                                 double step, double start, int size) {
    if (peaks.ndim() != 2 || peaks.shape(1) != 2 || table.ndim() != 2 ||
        table.shape(0) < 2 || table.shape(1) % 2 != 1 || !(step > 0) ||
        !std::isfinite(start) || size < 1)
        throw std::invalid_argument("shape or grid");
    int width = int(table.shape(1)), m = width / 2, q = int(table.shape(0)) - 1;
    py::array_t<double> dst(size);
    double *y = dst.mutable_data();
    std::fill(y, y + size, 0.);
    for (py::ssize_t j = 0; j < peaks.shape(0); ++j) {
        double angle = peaks.data()[2*j], intensity = peaks.data()[2*j+1];
        if (!(angle > 0 && angle < 170) || !(intensity >= 0 && std::isfinite(intensity)))
            throw std::invalid_argument("invalid Bragg line");
        if (intensity < 1.e-9)
            continue;
        for (int i = 0; i < (split ? 2 : 1); ++i) {
            double a = angle, v = intensity;
            if (split) {
                a = (360 / pi) * std::asin(std::sin(angle * (pi / 360)) * (waves[i] / nominal));
                v *= i ? 1./3 : 2./3;
            }
            double pos = (a - start) / step;
            if (!(pos >= -m && pos < size + double(m)))
                continue;
            int bin = int(std::floor(pos));
            double sub = (pos - bin) * q;
            int k = std::min(int(sub), q-1);
            double w = v * (sub-k), u = v-w;
            const double *l = table.data() + k * width, *r = l + width;
            int first = std::max(0, m-bin), last = std::min(width, m-bin+size);
            for (int t = first; t < last; ++t)
                y[bin-m+t] += u*l[t] + w*r[t];
        }
    }
    return dst;
}

#pragma pack(push, 1)
struct Stick {
    uint16_t bin;
    float value;
};
#pragma pack(pop)

// Fraction of line power near high-variance observations. This is only
// used to propose, never to assign the final likelihood or phase count.
static py::array_t<float> reliability(CArray<uint8_t> data, CArray<int64_t> spans,
                                      CArray<float> weight) {
    if (spans.ndim() != 2 || spans.shape(1) != 2 || weight.size() != 4251)
        throw std::invalid_argument("shape");
    py::array_t<float> dst(spans.shape(0));
    for (py::ssize_t i = 0; i < spans.shape(0); ++i) {
        auto p = spans.data() + 2*i;
        if (p[0] < 0 || p[1] < 0 || p[0] > data.size() || p[1] > (data.size()-p[0])/6)
            throw std::invalid_argument("sparse offset");
        auto row = reinterpret_cast<const Stick *>(data.data() + p[0]);
        double num = 0., den = 0.;
        for (int64_t j = 0; j < p[1]; ++j) {
            if (row[j].bin >= 4251)
                throw std::invalid_argument("angle");
            double v = row[j].value * row[j].value;
            num += v * weight.data()[row[j].bin];
            den += v;
        }
        dst.mutable_data()[i] = den > 0 ? std::sqrt(std::max(0., num/den)) : 0.;
    }
    return dst;
}

PYBIND11_MODULE(pxrd_response, m) {
    m.def("render", render);
    m.def("reliability", reliability);
}
