// Sparse version of pxrd.library.pattern. Lattice vectors are rows.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <stdexcept>
#include <vector>

namespace py = pybind11;
using namespace std;
using Vec = array<double, 3>;
using Site = array<int, 4>;
constexpr int N = 4251, NS = 8192, NC = 32768;
constexpr double PI = 3.14159265358979323846;
constexpr double wave = 1.54184;
static double factors[119][NS + 1], cosine[NC + 1], kernel[41];
static bool initialized = false;

static double dot(Vec a, Vec b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static Vec cross(Vec a, Vec b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
static void init(py::array_t<double, py::array::c_style> params) {
    if (params.size() != 119 * 8)
        throw invalid_argument("bad form factors");
    for (int z = 0; z < 119; z++)
        for (int i = 0; i <= NS; i++) {
            double s2 = .25 * i / NS, v = 0;
            const double *ab = params.data() + 8 * z;
            for (int j = 0; j < 8; j += 2)
                v += ab[j] * exp(-ab[j + 1] * s2);
            factors[z][i] = z - 41.78214 * s2 * v;
        }
    for (int i = 0; i <= NC; i++)
        cosine[i] = cos(2 * PI * i / NC);
    double norm = 0;
    for (int j = -20; j <= 20; j++)
        norm += (kernel[j + 20] = exp(-.02 * j * j));
    for (auto &v : kernel)
        v /= norm;
    initialized = true;
}

// Compare cell metrics in all signed axis permutations. Among ties, compare the
// decorated basis modulo translations from a least frequent element site.
static py::bytes canonical(py::bytes zbuf, py::bytes fbuf, py::bytes lbuf) {
    string z = zbuf, f = fbuf, l = lbuf;
    if (z.empty() || f.size() != 24 * z.size() || l.size() != 72)
        throw invalid_argument("shape");
    int n = z.size(), counts[256] = {};
    vector<Vec> a(n);
    Vec lat[3];
    memcpy(a.data(), f.data(), f.size());
    memcpy(lat, l.data(), 72);
    for (unsigned char t : z)
        counts[t]++;
    auto rare = *min_element(z.begin(), z.end(), [&](unsigned char u, unsigned char v) {
        return counts[u] != counts[v] ? counts[u] < counts[v] : u < v;
    });
    array<int, 3> p = {0, 1, 2};
    array<int64_t, 6> best{};
    best.fill(INT64_MAX);
    vector<Site> trial(n), sites;
    double len[3];
    for (int i = 0; i < 3; i++)
        len[i] = sqrt(dot(lat[i], lat[i]));
    do {
        for (int s = 0; s < 8; s++) {
            int sign[3];
            array<int64_t, 6> metric;
            for (int k = 0; k < 3; k++) {
                sign[k] = 1 - 2 * ((s >> k) & 1);
                metric[k] = llround(len[p[k]] * 10000);
            }
            for (int k = 0; k < 3; k++) {
                int j = (k + 1) % 3;
                metric[3 + k] = llround(1e5 * sign[k] * sign[j] * dot(lat[p[k]], lat[p[j]]) /
                                        (len[p[k]] * len[p[j]]));
            }
            if (metric > best)
                continue;
            for (int i = 0; i < n; i++)
                if (z[i] == rare) {
                    for (int j = 0; j < n; j++) {
                        trial[j][0] = z[j];
                        for (int k = 0; k < 3; k++) {
                            auto d = sign[k] * (a[j][p[k]] - a[i][p[k]]);
                            trial[j][k + 1] = (int(llround(1e5 * d)) % 100000 + 100000) % 100000;
                        }
                    }
                    sort(trial.begin(), trial.end());
                    if (metric < best || trial < sites) {
                        best = metric;
                        sites = trial;
                    }
                }
        }
    } while (next_permutation(p.begin(), p.end()));
    string key(reinterpret_cast<char *>(best.data()), sizeof(best));
    key.append(reinterpret_cast<char *>(sites.data()), sites.size() * sizeof(Site));
    return py::bytes(key);
}

#pragma pack(push, 1)
struct Stick {
    uint16_t bin;
    float value;
};
#pragma pack(pop)

// Shared structure-factor loop. The full-precision path also keeps lines just
// outside the measurement range whose tails can extend into the scan.
template <typename Emit>
static void reflect(py::bytes zbuf, py::bytes fbuf, py::bytes lbuf, double edge, Emit emit) {
    string z = zbuf, f = fbuf, l = lbuf;
    if (!initialized || z.empty() || f.size() != 24 * z.size() || l.size() != 72)
        throw invalid_argument("shape or init");
    int n = z.size();
    vector<Vec> a(n);
    Vec lat[3], g[3];
    memcpy(a.data(), f.data(), f.size());
    memcpy(lat, l.data(), 72);
    const double vol = dot(lat[0], cross(lat[1], lat[2]));
    int m[3];
    double rmax = sqrt(2.) / wave, rmin = 2 * sin(PI / 72) / wave;
    if (edge > 0) {
        rmin = 2 * sin((5 - edge) * PI / 360) / wave;
        rmax = 2 * sin((90 + edge) * PI / 360) / wave;
    }
    for (int i = 0; i < 3; i++) {
        g[i] = cross(lat[(i + 1) % 3], lat[(i + 2) % 3]);
        for (double &v : g[i])
            v /= vol;
        m[i] = int(sqrt(dot(lat[i], lat[i])) * rmax + 1e-8);
    }
    for (unsigned char id : z)
        if (!id || id > 118)
            throw invalid_argument("species");
    // Only one of +hkl and -hkl contributes to the normalized spectrum.
    for (int h = 0; h <= m[0]; h++)
        for (int k = h ? -m[1] : 0; k <= m[1]; k++)
            for (int t = (h || k) ? -m[2] : 1; t <= m[2]; t++) {
                double r = 0;
                for (int j = 0; j < 3; j++) {
                    double v = h * g[0][j] + k * g[1][j] + t * g[2][j];
                    r += v * v;
                }
                if (r < rmin * rmin || r > rmax * rmax)
                    continue;
                int si = int(r * NS);
                double q = r * NS - si, re = 0, im = 0;
                for (int j = 0; j < n; j++) {
                    const auto &x = a[j];
                    double phi = NC * (h * x[0] + k * x[1] + t * x[2]);
                    int v = (int)floor(phi);
                    double d = phi - v;
                    int c = v & (NC - 1), s = (v - NC / 4) & (NC - 1);
                    const double *ff = &factors[(unsigned char)z[j]][si];
                    double amp = ff[0] + q * (ff[1] - ff[0]);
                    re += amp * (cosine[c] + d * (cosine[c + 1] - cosine[c]));
                    im += amp * (cosine[s] + d * (cosine[s + 1] - cosine[s]));
                }
                double sin2 = r * wave * wave / 4, ct = 1 - 2 * sin2;
                emit(360 / PI * asin(sqrt(sin2)),
                     (re * re + im * im) * (1 + ct * ct) / (r * sqrt(1 - sin2)),
                     h, k, t, g);
            }
}

// Sum the unnormalised sticks for relative intensity comparisons between
// phases. The common prefactor and reciprocal-vector multiplicity cancel.
// This is kept separate so existing, peak-normalised exports are unchanged.
static double integrated(py::bytes zbuf, py::bytes fbuf, py::bytes lbuf) {
    double total = 0.;
    reflect(zbuf, fbuf, lbuf, 0., [&](double, double i, int, int, int, const Vec *) {
        total += i;
    });
    return total;
}

static py::array_t<double> bragg(py::bytes zbuf, py::bytes fbuf, py::bytes lbuf, double edge) {
    if (!(edge >= 0 && edge <= 1))
        throw invalid_argument("invalid angular margin");
    vector<array<double, 2>> peaks;
    reflect(zbuf, fbuf, lbuf, edge, [&](double a, double i, int, int, int, const Vec *) {
        peaks.push_back({a, i});
    });
    sort(peaks.begin(), peaks.end());
    size_t n = 0;
    double high = 0;
    // Retain sub-millidegree splittings, combine numerical degeneracies.
    for (auto p : peaks) {
        if (n && p[0] - peaks[n-1][0] < 1.e-6)
            peaks[n-1][1] += p[1];
        else
            peaks[n++] = p;
        high = max(high, peaks[n-1][1]);
    }
    size_t k = 0;
    for (size_t i = 0; i < n; i++)
        if (peaks[i][1] > high * 1.e-10)
            peaks[k++] = {peaks[i][0], peaks[i][1] / high};
    py::array_t<double> out({(int)k, 2});
    if (k)
        memcpy(out.mutable_data(), peaks.data(), k * sizeof(peaks[0]));
    return out;
}

// Keep the unmerged reciprocal vectors to distinguish directional shifts
// of lines which accidentally coincide at the unperturbed lattice metric.
static py::array_t<double> reciprocal(py::bytes zbuf, py::bytes fbuf, py::bytes lbuf) {
    vector<array<double, 5>> lines;
    double high = 0.;
    reflect(zbuf, fbuf, lbuf, 0., [&](double a, double i, int h, int k, int t, const Vec *g) {
        Vec v;
        for (int j = 0; j < 3; ++j)
            v[j] = h * g[0][j] + k * g[1][j] + t * g[2][j];
        const double scale = 1. / sqrt(dot(v, v));
        lines.push_back({a, i, v[0] * scale, v[1] * scale, v[2] * scale});
        high = max(high, i);
    });
    size_t n = 0;
    for (auto row : lines)
        if (row[1] > high * 1.e-10) {
            row[1] /= high;
            lines[n++] = row;
        }
    py::array_t<double> out({(int)n, 5});
    if (n)
        memcpy(out.mutable_data(), lines.data(), n * sizeof(lines[0]));
    return out;
}

static py::bytes pattern(py::bytes zbuf, py::bytes fbuf, py::bytes lbuf) {
    double line[N] = {};
    reflect(zbuf, fbuf, lbuf, 0, [&](double a, double i, int, int, int, const Vec *) {
        int bin = (int)nearbyint((a - 5) * 50);
        if (bin >= 0 && bin < N)
            line[bin] += i;
    });
    double maxval = *max_element(line, line + N), y[N] = {};
    vector<Stick> out;
    for (int i = 0; i < N; i++)
        if (line[i] > maxval * 1.e-12) {
            for (int j = max(0, i - 20); j <= min(N - 1, i + 20); j++)
                y[j] += line[i] * kernel[j - i + 20];
        }
    double norm2 = 0;
    for (double v : y)
        norm2 += v * v;
    double norm = sqrt(norm2);
    for (int i = 0; i < N; i++)
        if (line[i] > maxval * 1.e-12)
            out.push_back({(uint16_t)i, float(line[i] / norm)});
    return py::bytes((const char *)out.data(), out.size() * sizeof(Stick));
}

// Use symmetry of the Gaussian convolution operator to move convolution to the
// query side. All candidates are compared, without a peak-count truncation.
static py::array_t<float> dots(py::array_t<uint8_t, py::array::c_style> buffer,
                               py::array_t<int64_t, py::array::c_style> spans,
                               py::array_t<float, py::array::c_style> query) {
    if (query.size() != N || spans.size() % 2 != 0)
        throw invalid_argument("shape");
    const float *y = query.data();
    py::array_t<float> dst(spans.size() / 2);
    for (int i = 0; i < dst.size(); i++) {
        auto p = spans.data() + 2 * i;
        if (p[0] < 0 || p[1] < 0 || p[0] > buffer.size() || p[1] > (buffer.size() - p[0]) / 6)
            throw invalid_argument("invalid sparse offset");
        auto row = (const Stick *)(buffer.data() + p[0]);
        double score = 0;
        for (int j = 0; j < p[1]; j++) {
            if (row[j].bin >= N)
                throw invalid_argument("invalid angle");
            score += row[j].value * y[row[j].bin];
        }
        dst.mutable_data()[i] = (float)score;
    }
    return dst;
}
// Compute all beam projections in one sequential pass over the sparse bank.
// Put beam index on the contiguous axis to vectorize the inner accumulation.
static py::array_t<float> project(py::array_t<uint8_t, py::array::c_style> buffer,
                                  py::array_t<int64_t, py::array::c_style> spans,
                                  py::array_t<float, py::array::c_style> probes) {
    if (spans.ndim() != 2 || spans.shape(1) != 2 || probes.ndim() != 2 || probes.shape(0) != N ||
        probes.shape(1) < 1 || probes.shape(1) > 16)
        throw invalid_argument("invalid projection shape");
    const int width = probes.shape(1);
    py::array_t<float> dst({spans.shape(0), probes.shape(1)});
    const float *src = probes.data();
    for (py::ssize_t i = 0; i < spans.shape(0); ++i) {
        auto p = spans.data() + 2 * i;
        if (p[0] < 0 || p[1] < 0 || p[0] > buffer.size() || p[1] > (buffer.size() - p[0]) / 6)
            throw invalid_argument("invalid sparse offset");
        auto row = reinterpret_cast<const Stick *>(buffer.data() + p[0]);
        alignas(64) float scores[16] = {};
        for (int64_t k = 0; k < p[1]; ++k) {
            if (row[k].bin >= N)
                throw invalid_argument("invalid angle");
            const float *q = src + row[k].bin * width;
            float v = row[k].value;
            if (width == 16) {
                for (int j = 0; j < 16; ++j)
                    scores[j] += v * q[j];
            } else {
                for (int j = 0; j < width; ++j)
                    scores[j] += v * q[j];
            }
        }
        copy_n(scores, width, dst.mutable_data() + width * i);
    }
    return dst;
}

PYBIND11_MODULE(pxrd_cpu, m) {
    m.def("init", init);
    m.def("canonical", canonical);
    m.def("pattern", pattern);
    m.def("bragg", bragg);
    m.def("integrated", integrated);
    m.def("reciprocal", reciprocal);
    m.def("dots", dots);
    m.def("project", project);
}
