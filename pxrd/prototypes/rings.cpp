// Index one to three independent inverse squared lengths from unassigned peaks.
// Every cell axis is relative to an explicitly supplied public prototype.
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

// s is sin(theta)^2. Each table entry rounds the corresponding 2theta to
// 0.01 degree. This coarse stage is followed by continuous reciprocal fits.
constexpr int resolution = 1 << 19;
static const std::vector<int> &grid() {
    static const std::vector<int> table = [] {
        std::vector<int> out(resolution/2+1);
        for (int i=0; i<=resolution/2; ++i)
            out[i] = int(std::round(200.0/rad*std::asin(std::sqrt(double(i)/resolution))))-500;
        return out;
    }();
    return table;
}

struct Candidate {
    double score;
    Axis x;
    int column;
};

static py::array_t<double> search(Array rings, Array observed, Array signal, Array noise,
                                 int dim, double volume, int n_first, double max_ratio) {
    if (rings.ndim()!=2 || rings.shape(1)!=4 || rings.shape(0)>128 ||
        observed.ndim()!=1 || observed.shape(0)>24 ||
        signal.ndim()!=2 || signal.shape(0)!=2 || signal.shape(1)!=bins ||
        noise.ndim()!=1 || noise.shape(0)!=bins ||
        dim<1 || dim>3 || n_first<dim || n_first>14 ||
        !(volume>0 && max_ratio>=1))
        throw std::invalid_argument("invalid powder-ring indexing arrays");
    const int n=rings.shape(0), m=observed.size();
    std::vector<Axis> family(n);
    std::vector<double> weights(n);
    for (int j=0;j<n;++j) {
        const double *f=rings.data()+4*j;
        family[j]={f[0], f[1], f[2]};
        if (!(f[0]>=0 && f[1]>=0 && f[2]>=0 && f[3]>=0) ||
            !std::isfinite(f[0]+f[1]+f[2]+f[3]))
            throw std::invalid_argument("invalid line family");
        weights[j]=f[3];
    }
    const double *q=observed.data(), *s=signal.data(), *w=noise.data();
    for(int j=0;j<m;++j) if (!(q[j]>0 && q[j]<=0.500001))
        throw std::invalid_argument("out of range peak");
    std::array<std::array<Candidate, 3>, 2> best{};
    const auto &index=grid();
    auto consider = [&](Axis x) {
        if (dim==1) x[1]=x[2]=x[0];
        if (dim==2) { x[2]=x[1]; x[1]=x[0]; }
        const double lo=std::min({x[0],x[1],x[2]}), hi=std::max({x[0],x[1],x[2]});
        if (!(lo>0.15 && hi<11 && hi<=lo*max_ratio*max_ratio)) return;
        const double v=volume/std::sqrt(x[0]*x[1]*x[2]);
        if (!(v>=3.8 && v<=76)) return;
        Axis scale=x;
        if (dim==2) scale[1]=x[2];
        double norm[2]{}, gain[2]{};
        int active=0;
        for(int j=0;j<n;++j) {
            const double z=dot(family[j],scale);
            if (!(z>=0.00189 && z<=0.5)) continue;
            const int ix=index[int(z*resolution+0.5)];
            if(ix<0 || ix>=bins) continue;
            // Correct the leading low-angle term of Lorentz-polarization.
            const double a=weights[j]/z;
            gain[0]+=a*s[ix]; gain[1]+=a*s[ix+bins];
            norm[0]+=a*a*w[ix]; norm[1]+=a*a;
            ++active;
        }
        if(active<dim) return;
        for (int c=0;c<2;++c) {
            if (gain[c]<=0 || norm[c]<=1e-30) continue;
            const double merit=gain[c]/std::sqrt(norm[c]);
            if (merit<=best[c][2].score) continue;
            int slot=2;
            // Suppress repeated derivations of one and the same metric.
            for(int h=0;h<3;++h){
                const auto &b=best[c][h].x;
                if (std::abs(x[0]-b[0])<0.001*x[0] && std::abs(x[1]-b[1])<0.001*x[1] &&
                    std::abs(x[2]-b[2])<0.001*x[2]) {slot=h;break;}
            }
            if(merit<=best[c][slot].score) continue;
            while(slot>0 && best[c][slot-1].score<merit) {
                best[c][slot]=best[c][slot-1]; --slot;
            }
            best[c][slot]={merit,x,c};
        }
    };
    int stop=std::min(n,n_first);
    for (int a=0;a<stop;++a) {
        const Axis &u=family[a];
        if (dim==1) {
            for(int i=0;i<m;++i) if(u[0]>0) consider({q[i]/u[0],0,0});
            continue;
        }
        for (int b=a+1;b<stop;++b) {
            const Axis &v=family[b];
            if(dim==2){
                double det=u[0]*v[1]-u[1]*v[0];
                if(std::abs(det)<=0.075*std::sqrt(dot(u,u)*dot(v,v))) continue;
                for(int i=0;i<m;++i) for(int j=0;j<m;++j) if(i!=j) {
                    consider({(q[i]*v[1]-q[j]*u[1])/det,(u[0]*q[j]-v[0]*q[i])/det,0});
                }
                continue;
            }
            for (int c=b+1;c<stop;++c) {
                const Axis &t=family[c];
                Axis r=cross(v,t), p=cross(t,u), f=cross(u,v);
                double det=dot(u,r);
                if(std::abs(det)<=0.08*std::sqrt(dot(u,u)*dot(v,v)*dot(t,t))) continue;
                for(int h=0;h<3;++h) {r[h]/=det;p[h]/=det;f[h]/=det;}
                for(int i=0;i<m;++i) for(int j=0;j<m;++j) if(i!=j) {
                    Axis ab{};
                    for(int h=0;h<3;++h) ab[h]=q[i]*r[h]+q[j]*p[h];
                    for(int k=0;k<m;++k) if(k!=j && k!=i) {
                        consider({ab[0]+q[k]*f[0],ab[1]+q[k]*f[1],ab[2]+q[k]*f[2]});
                    }
                }
            }
        }
    }
    int count=0;
    for(const auto &arm:best) for(const auto &cand:arm) count+=cand.score>0;
    py::array_t<double> out({count,5});
    int j=0;
    for(const auto &arm:best) for(const auto &cand:arm) if(cand.score>0) {
        auto *row=out.mutable_data()+5*j++;
        row[0]=cand.column;
        row[1]=cand.score;
        std::copy(cand.x.begin(),cand.x.end(),row+2);
    }
    return out;
}

#include "screen.hpp"
#include "cells.hpp"
#include "ortho.hpp"
#include "mono.hpp"

PYBIND11_MODULE(pxrd_rings,m) {
    m.def("search",&search);
    m.def("screen",&screen);
    m.def("index_cells",&powder_cells::index);
    m.def("rank_cells",&powder_cells::rank<false>);
    m.def("index_ortho",&ortho_cells::index);
    m.def("rank_ortho",&powder_cells::rank<true>);
    m.def("rank_cells_root",&powder_cells::rank<false,false,true>);
    m.def("rank_ortho_root",&powder_cells::rank<true,false,true>);
    m.def("index_mono",&mono_cells::index);
    m.def("rank_mono",&powder_cells::rank<true,true>);
}
