// Coordinates and intensities are not required to enumerate *possible*
// Bragg positions. Cell vectors are rows, in angstrom. Ignore Friedel mates.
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
template <typename T> using CArray = py::array_t<T, py::array::c_style>;
using Vec = std::array<double, 3>;
constexpr double wave = 1.54184;
constexpr double pi = 3.14159265358979323846;
constexpr int nbins = 42501;

static double dot(Vec a, Vec b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
static Vec cross(Vec a, Vec b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

#pragma pack(push,1)
struct Line { uint16_t bin; uint8_t count; };
#pragma pack(pop)

static py::tuple grid(CArray<double> cells) {
    if (cells.ndim() != 3 || cells.shape(1)!=3 || cells.shape(2)!=3)
        throw std::invalid_argument("expect 3x3 cells");
    std::vector<Line> result;
    std::vector<uint16_t> temp;
    py::array_t<int32_t> lengths(cells.shape(0));
    double lower = std::pow(2*std::sin(pi/72)/wave, 2);
    double upper = 2./(wave*wave);
    for (py::ssize_t n = 0; n<cells.shape(0); ++n) {
        Vec cell[3], g[3];
        std::memcpy(cell, cells.data()+9*n, sizeof(cell));
        const double volume = dot(cell[0],cross(cell[1],cell[2]));
        lengths.mutable_data()[n]=0;
        if (!std::isfinite(volume) || std::abs(volume)<1.e-5)
            continue;
        int m[3];
        double budget=1;
        for (int i=0; i<3; ++i) {
            g[i]=cross(cell[(i+1)%3],cell[(i+2)%3]);
            for (auto &v : g[i]) v/=volume;
            double limit=std::sqrt(dot(cell[i],cell[i])*upper);
            if (!std::isfinite(limit) || limit>1000) { budget=1.e12;break; }
            m[i]=int(limit+1.e-8);
            budget*=2*m[i]+1;
        }
        if (budget>5.e6)
            continue;
        temp.clear();
        for (int h=0;h<=m[0];++h)
            for (int k=h?-m[1]:0;k<=m[1];++k)
                for (int l=(h || k)?-m[2]:1;l<=m[2];++l) {
                    double norm=0;
                    for (int j=0;j<3;++j) {
                        double q=h*g[0][j]+k*g[1][j]+l*g[2][j];
                        norm+=q*q;
                    }
                    if (norm<lower || norm>upper) continue;
                    double angle=(360/pi)*std::asin(std::sqrt(norm)*wave*0.5);
                    int bin=int(std::nearbyint(500*(angle-5)));
                    if (bin>=0 && bin<nbins) temp.push_back(uint16_t(bin));
                }
        std::sort(temp.begin(),temp.end());
        size_t prev=result.size();
        for (auto bin:temp) {
            if (prev==result.size() || result.back().bin!=bin)
                result.push_back({bin,1});
            else if (result.back().count<255)
                ++result.back().count;
        }
        lengths.mutable_data()[n]=int32_t(result.size()-prev);
    }
    auto data=py::bytes(reinterpret_cast<char*>(result.data()),result.size()*sizeof(Line));
    return py::make_tuple(lengths,data);
}

constexpr int nf=32;
static py::array_t<float> signals(CArray<uint8_t> raw, CArray<int64_t> spans,
                                  CArray<float> obs) {
    if (spans.ndim()!=2 || spans.shape(1)!=2 || obs.ndim()!=2 ||
        obs.shape(0)!=nbins || obs.shape(1)!=4)
        throw std::invalid_argument("invalid lattice input shape");
    py::array_t<float> out({spans.shape(0),py::ssize_t(nf)});
    for (py::ssize_t i=0; i<spans.shape(0); ++i) {
        auto p=spans.data()+2*i;
        if (p[0]<0 || p[1]<0 || p[0]>raw.size() || p[1]>(raw.size()-p[0])/3)
            throw std::invalid_argument("lattice offsets");
        const auto *r=reinterpret_cast<const Line*>(raw.data()+p[0]);
        float *d=out.mutable_data()+i*nf;
        std::fill_n(d,nf,0.f);
        float last=-1.e3f, prev=-1.e3f, high=-1.e3f;
        float amax=0, bmax=0, cmax=0, zmax=0;
        for (int j=0; j<p[1]; ++j) {
            if (r[j].bin>=nbins) throw std::invalid_argument("invalid reciprocal spacing");
            const float *v=obs.data()+4*r[j].bin;
            float angle=5+.002f*r[j].bin;
            float mult=r[j].count;
            float z=v[0], q=v[1], a=v[2], sharp=v[3];
            float weight=mult/(1.f+.0016f*angle*angle);
            d[0]+=1; d[1]+=mult; d[2]+=weight*weight;
            d[3]+=z; d[4]+=z*z; d[5]+=a; d[6]+=a*a;
            d[7]+=q; d[8]+=q*q; d[9]+=sharp;
            d[10]+=z*weight; d[11]+=q*weight; d[12]+=a*weight;
            d[13]+=sharp*weight;
            if (z>3) {
                d[14]+=1;
                if (angle-last>0.18f) { last=angle;d[15]+=1; }
            }
            if (z>7) d[16]+=1;
            if (q>3) {
                d[17]+=1;
                if (angle-prev>0.18f) { prev=angle;d[18]+=1; }
                if (angle>45) d[19]+=1;
            }
            if (q>7) {
                d[20]+=1;
                if (angle-high>0.18f) { high=angle;d[21]+=1; }
            }
            if (sharp>2) d[22]+=1;
            if (a>0.05f) d[23]+=1;
            if (a>0.1f) d[24]+=1;
            if (q>amax) {cmax=bmax;bmax=amax;amax=q;}
            else if (q>bmax) {cmax=bmax;bmax=q;}
            else if (q>cmax) cmax=q;
            zmax=std::max(zmax,z);
        }
        d[25]=amax; d[26]=bmax; d[27]=cmax; d[28]=zmax;
        d[29]=d[11]/std::sqrt(1.e-6f+d[2]);
        d[30]=(d[7]-amax)/std::sqrt(4.f+d[0]);
        d[31]=d[18]/(2.f+d[0]);
    }
    return out;
}

PYBIND11_MODULE(pxrd_lattice,m) {
    m.def("grid", grid);
    m.def("signals", signals);
}
