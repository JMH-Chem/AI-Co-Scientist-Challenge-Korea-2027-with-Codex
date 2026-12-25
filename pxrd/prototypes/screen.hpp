// Cheaply rank anonymous site decorations prior to exact reciprocal fits.
// A row is three q coefficients followed by the upper triangle of the
// Friedel-pair summed partial intensities. Off-diagonals include factor two.
using IntArray = py::array_t<int, py::array::c_style | py::array::forcecast>;

static Array screen(Array basis, IntArray offsets, IntArray orders, Array form,
                    Array observed, Array signal, Array noise, int dim, double volume) {
    if (form.ndim()!=2 || form.shape(1)!=8193 || form.shape(0)<1 || form.shape(0)>4)
        throw std::invalid_argument("invalid form factor table");
    const int arity = form.shape(0);
    const int width = 3 + arity * (arity+1) / 2;
    if (basis.ndim()!=2 || basis.shape(1)!=width || basis.shape(0)>10000000 ||
        offsets.ndim()!=1 || offsets.size()<2 || offsets.size()>100001 ||
        offsets.data()[0]!=0 || offsets.data()[offsets.size()-1]!=basis.shape(0) ||
        orders.ndim()!=2 || orders.shape(0)<1 || orders.shape(0)>24 || orders.shape(1)!=arity ||
        dim<1 || dim>3 || !(volume>0) || !std::isfinite(volume))
        throw std::invalid_argument("invalid screening arrays");
    for(int i=0; i<orders.shape(0); ++i) {
        int seen = 0;
        for(int j=0; j<arity; ++j) {
            const int p = orders.data()[i*arity+j];
            if (p<0 || p>=arity || ((1<<p)&seen))
                throw std::invalid_argument("invalid site assignment");
            seen |= 1<<p;
        }
    }
    const int n = offsets.size()-1, p = orders.shape(0);
    Array results({n,p,2});
    std::fill_n(results.mutable_data(),results.size(),0.);
    // The same elemental factors are used by every permutation at a fixed q.
    std::vector<std::array<double,4>> values;
    using Line = std::pair<double,int>;
    std::vector<Line> lines;
    constexpr double wave = 1.54184;
    for(int i=0; i<n; ++i) {
        const int begin=offsets.data()[i], end=offsets.data()[i+1];
        if (end<begin || end>basis.shape(0))
            throw std::invalid_argument("invalid basis offsets");
        values.resize(end-begin);
        for(int j=begin; j<end; ++j) {
            const auto *row = basis.data()+j*width;
            double q=row[0]+row[1]+row[2];
            if (!(q>0. && q<=0.500001))
                throw std::invalid_argument("invalid reference line");
            const double h = (4*8192/(wave*wave))*q;
            const int a = int(h);
            for(int t=0; t<arity; ++t) {
                const auto *f = form.data()+8193*t+a;
                values[j-begin][t]=f[0]+(h-a)*(f[1]-f[0]);
            }
        }
        for(int it=0; it<p; ++it) {
            lines.clear();
            const int *order=orders.data()+it*arity;
            double high=0.;
            for(int j=begin; j<end; ++j) {
                const auto *row=basis.data()+j*width;
                const auto &ff=values[j-begin];
                int index=3;
                double strength=0.;
                for(int u=0; u<arity; ++u) {
                    double part=0.;
                    for(int v=u; v<arity; ++v)
                        part+=ff[order[v]]*row[index++];
                    strength+=part*ff[order[u]];
                }
                if (!std::isfinite(strength))
                    throw std::invalid_argument("invalid partial intensity");
                if (strength>0.) {
                    high=std::max(high,strength);
                    lines.emplace_back(-strength,j);
                }
            }
            auto stop=std::remove_if(lines.begin(),lines.end(),
                                     [&](Line v){return -v.first<=1.e-10*high;});
            const int used=std::min<int>(32,stop-lines.begin());
            if(used<dim) continue;
            std::partial_sort(lines.begin(),lines.begin()+used,stop);
            Array rings({used,4});
            for(int h=0; h<used; ++h) {
                auto *dest=rings.mutable_data()+4*h;
                const auto *row=basis.data()+lines[h].second*width;
                std::copy_n(row,3,dest);
                dest[3]=-lines[h].first*(row[0]+row[1]+row[2])/high;
            }
            auto top=search(rings,observed,signal,noise,dim,volume,dim==3?5:7,1.55);
            double *out=results.mutable_data()+(i*p+it)*2;
            for(int j=0; j<top.shape(0); ++j) {
                const auto *t=top.data()+5*j;
                out[int(t[0])]=std::max(out[int(t[0])],t[1]);
            }
        }
    }
    return results;
}
