// Index an axial lattice before assuming either the basis atoms or the composition.
// q = sin^2(theta) = A H + C l^2. H=h^2+k^2 (square) or h^2+hk+k^2 (hexagonal).
// The powder metric itself cannot distinguish enantiomorphs or recover extinctions.
namespace powder_cells {
constexpr double wavelength = 1.54184;
constexpr double unit = 0.25 * wavelength * wavelength;
constexpr int max_h = 256;
constexpr int max_l = 32;

struct Line {
    int h, z;
};
struct Plane {
    bool allowed[max_h + 1]{};
    int lower[max_h + 1]{}, upper[max_h + 1]{};
    std::vector<Line> first;

    explicit Plane(bool hex) {
        for (int h=0; h<=16; ++h) for (int k=0; k<=16; ++k) {
            int r = h*h + k*k + (hex ? h*k : 0);
            if (r<=max_h) allowed[r]=true;
        }
        int prev=0;
        for (int h=0; h<=max_h; ++h) {
            if (allowed[h]) {
                prev=h;
                if (h<=9) for (int l=0; l<=4; ++l)
                    if (h+l>0) first.push_back({h,l*l});
            }
            lower[h]=prev;
        }
        prev=max_h;
        for (int h=max_h; h>=0; --h) {
            if (allowed[h]) prev=h;
            upper[h]=prev;
        }
    }
    // Closest admissible basal reflection at a fixed axial index.
    int nearest(double x, int l) const {
        if (x<=0.) return (l==0);
        if (x>=max_h) return max_h;
        const int k=static_cast<int>(x);
        int a=lower[k], b=upper[k+1];
        if (!l && !a) return b;
        return (x-a <= b-x ? a : b);
    }
};

struct Solution {
    double score, a, c;
    int matched, allowed;
};

static Array index(Array obs, bool hex, int limit) {
    if (obs.ndim()!=2 || obs.shape(1)!=3 || obs.shape(0)>32 || limit<1 || limit>128)
        throw std::invalid_argument("expected up to 32 (q, sigma, weight) observations");
    int n=obs.shape(0);
    const double *data=obs.data();
    for (int j=0; j<n; ++j) {
        const double *p=data+3*j;
        if (!(p[0]>=0.00189 && p[0]<=0.500001 && p[1]>=1.e-7 && p[1]<=0.01 &&
              p[2]>0. && p[2]<=1.00001))
            throw std::invalid_argument("invalid powder observation");
    }
    Plane plane(hex);
    const double factor=hex ? unit*4/3 : unit;
    std::vector<Solution> results;
    auto valid = [&](double A, double C) {
        return A>=factor/256 && A<=factor/4 && C>=unit/900 && C<=unit/4 &&
               A*std::sqrt(C) >= factor*std::sqrt(unit)*(hex ? std::sqrt(0.75) : 1.)/2500;
    };
    auto trial = [&](double A, double C) {
        if (!valid(A,C)) return;
        // Associate observed peaks independently. Do not count a doublet twice.
        double final_score=0.;
        int matched=0;
        for (int pass=0; pass<2; ++pass) {
            const double inv=1./A;
            double aa=0.,ac=0.,cc=0.,ba=0.,bc=0.,score=0.;
            int used[32]{};
            matched=0;
            for (int j=0; j<n; ++j) {
                const double q=data[j*3], sigma=data[j*3+1], w=data[j*3+2];
                double error=(pass ? 2.8 : 4.)*sigma;
                int H=0,L=0;
                for (int l=0; l<=max_l && C*l*l<=q+error; ++l) {
                    const double remain=q-C*l*l;
                    const int h=plane.nearest(remain*inv,l);
                    double delta=std::abs(remain-A*h);
                    if (delta<error) { error=delta; H=h; L=l*l; }
                }
                if (!H && !L) continue;
                const int code=H*2048 + L;
                if (std::find(used,used+matched,code)!=used+matched) continue;
                used[matched++]=code;
                const double scaled=error/sigma;
                const double gain=w/(1.+0.5*scaled*scaled);
                score+=gain;
                const double mult=gain/(sigma*sigma);
                aa+=mult*H*H; ac+=mult*H*L; cc+=mult*L*L;
                ba+=mult*q*H; bc+=mult*q*L;
            }
            const double det=aa*cc-ac*ac;
            if (matched<4 || !(det>0.0001*aa*cc)) return;
            if (pass==0) {
                A=(cc*ba-ac*bc)/det;
                C=(aa*bc-ac*ba)/det;
                if (!valid(A,C)) return;
            }
            final_score=score;
        }
        // Larger cells index random lines more readily. Penalize the number of
        // powder families within the scan window, without assuming their heights.
        int count=0;
        for (int h=0; h<=max_h && h*A<=0.5; ++h)
            if (plane.allowed[h]) {
                const double low=std::max(0.,0.00189-h*A);
                count+=int(std::sqrt((0.5-h*A)/C))+1-int(std::ceil(std::sqrt(low/C)));
            }
        double merit=final_score/std::pow(count+12.,0.18);
        results.push_back({merit,std::sqrt(factor/A),std::sqrt(unit/C),matched,count});
    };
    for (int i=0; i<std::min(n,8); ++i) for (int j=0; j<i; ++j) {
        const double a=data[3*i], b=data[3*j];
        for (const Line &r:plane.first) for (const Line &s:plane.first) {
            const int det=r.h*s.z-r.z*s.h;
            if (det) trial((a*s.z-b*r.z)/det,(b*r.h-a*s.h)/det);
        }
    }
    std::sort(results.begin(),results.end(),[](const Solution &x,const Solution &y) {
        if (x.score!=y.score) return x.score>y.score;
        if (x.a!=y.a) return x.a<y.a;
        return x.c<y.c;
    });
    std::vector<Solution> unique;
    for (auto &r:results) {
        bool seen=false;
        for (auto &s:unique) {
            if (std::abs(r.a-s.a)<0.003*s.a && std::abs(r.c-s.c)<0.003*s.c) {
                seen=true; break;
            }
        }
        if (seen) continue;
        unique.push_back(r);
        if (int(unique.size())==limit) break;
    }
    Array out({int(unique.size()),5});
    double *p=out.mutable_data();
    for (auto &r:unique) {
        *p++=r.a; *p++=r.c; *p++=r.score; *p++=r.matched; *p++=r.allowed;
    }
    return out;
}
} // namespace powder_cells

namespace powder_cells {
constexpr int side=20; // orthorhombic indices 0..19
struct Reflected {
    double products[10], signal[2], noise;
    bool valid=false;
};

// Evaluate every decoration of a given anonymous basis at the SAME lattice.
// Cache the form factors and angle response once per lattice and (H,l).
template<bool ortho=false, bool mono=false, bool root=false>
static Array rank(Array lengths, bool hex, Array meta, IntArray offsets, Array basis,
                  IntArray orders, Array form, Array signal, Array noise) {
    static_assert(!mono || ortho, "unique-b cells require independent lengths");
    constexpr int keys=ortho ? (mono ? 2 : 1)*side*side*side : (max_h+1)*(max_l+1);
    constexpr int dim=ortho ? (mono ? 4 : 3) : 2;
    if ((ortho && hex) || lengths.ndim()!=2 || lengths.shape(0)>128 || lengths.shape(1)!=dim ||
        meta.ndim()!=2 || meta.shape(1)!=dim || meta.shape(0)>100000 ||
        form.ndim()!=2 || form.shape(1)!=8193 || form.shape(0)<1 || form.shape(0)>4 ||
        signal.ndim()!=2 || signal.shape(0)!=2 || signal.shape(1)!=bins ||
        noise.ndim()!=1 || noise.size()!=bins)
        throw std::invalid_argument("invalid powder cell data");
    if constexpr (root) {
        for (int i=0; i<bins; ++i)
            if (!(noise.data()[i]>=0 && std::isfinite(noise.data()[i]) &&
                  std::isfinite(signal.data()[i]) && std::isfinite(signal.data()[i+bins])))
                throw std::invalid_argument("invalid root filter or weights");
    }
    const int n=meta.shape(0), arity=form.shape(0), d=arity*(arity+1)/2;
    if (basis.ndim()!=2 || basis.shape(1)!=1+d || basis.shape(0)>10000000 ||
        offsets.ndim()!=1 || offsets.size()!=n+1 ||
        offsets.data()[0]!=0 || offsets.data()[n]!=basis.shape(0) ||
        orders.ndim()!=2 || orders.shape(1)!=arity || orders.shape(0)<1 || orders.shape(0)>24)
        throw std::invalid_argument("invalid partial factor arrays");
    int permutation[24][10]{};
    for (int r=0; r<orders.shape(0); ++r) {
        const int *order=orders.data()+arity*r;
        int seen=0;
        for (int i=0; i<arity; ++i) {
            int v=order[i];
            if (v<0 || v>=arity || (seen & (1<<v)))
                throw std::invalid_argument("invalid decoration");
            seen|=1<<v;
        }
        int pos=0;
        for (int i=0; i<arity; ++i) for (int j=i; j<arity; ++j) {
            int u=std::min(order[i],order[j]), v=std::max(order[i],order[j]);
            permutation[r][pos++]=u*arity-u*(u+1)/2+v;
        }
    }
    std::vector<Reflected> cache(keys);
    std::vector<int> active;
    for (int j=0; j<basis.shape(0); ++j) {
        const double *b=basis.data()+j*(1+d);
        if (!(b[0]>=1. && b[0]<keys && std::floor(b[0])==b[0]))
            throw std::invalid_argument("ring index out of range");
        for (int k=1; k<=d; ++k)
            if (!std::isfinite(b[k])) throw std::invalid_argument("nonfinite ring intensity");
        int code=int(b[0]);
        if (!cache[code].valid) active.push_back(code);
        cache[code].valid=true;
    }
    for (int i=0; i<n; ++i) {
        const double *m=meta.data()+dim*i;
        if (offsets.data()[i]>offsets.data()[i+1] ||
            !(m[0]>0 && std::isfinite(m[0]) && m[dim-1]>=1 && m[dim-1]<=48) ||
            (ortho && !(m[1]>0 && std::isfinite(m[1]))) ||
            (mono && !(m[2]>=-0.82 && m[2]<1.e-6)))
            throw std::invalid_argument("invalid cell or ring offsets");
    }
    const auto &angle=grid();
    const int p=orders.shape(0);
    Array out({n,p,2,2}); // best score and index of best metric in each channel
    std::fill_n(out.mutable_data(),out.size(),0.);
    for (int u=0; u<lengths.shape(0); ++u) {
        const double *edges=lengths.data()+dim*u;
        double a=edges[0], b=ortho ? edges[1] : a, c=edges[ortho ? 2 : 1];
        const double cosine=mono ? edges[3] : 0.;
        if (mono && !(cosine>=-0.82 && cosine<=0.))
            throw std::invalid_argument("invalid monoclinic cosine");
        if (!(ortho ? (a>=2 && a<=20 && b>=2 && b<=20 && c>=2 && c<=20)
                    : (a>=2 && a<=16 && c>=2 && c<=30)))
            throw std::invalid_argument("cell lengths out of range");
        const double A=unit*(hex ? 4./3 : 1.)/(a*a), C=unit/(c*c);
        const double B=unit/(b*b);
        for (int code:active) {
            Reflected &line=cache[code];
            double q;
            if constexpr (mono) {
                const int key=code/2;
                int h=key/(side*side), k=(key/side)%side, l=key%side;
                if (code%2) l=-l;
                q=B*k*k+(A*h*h+C*l*l-2.*std::sqrt(A*C)*cosine*h*l)/(1.-cosine*cosine);
            } else if constexpr (ortho) {
                int h=code/(side*side), k=(code/side)%side, l=code%side;
                q=A*h*h+B*k*k+C*l*l;
            } else {
                int h=code/(max_l+1), l=code%(max_l+1);
                q=A*h+C*l*l;
            }
            line.valid=false;
            if (q<0.00189 || q>0.5) continue;
            int ix=angle[int(q*resolution+0.5)];
            if (ix<0 || ix>=bins) continue;
            line.valid=true;
            double lp=(1+(1-2*q)*(1-2*q))/(q*std::sqrt(1-q));
            double x=(8192/unit)*q, factors[4]{};
            int b=int(x);
            for (int i=0; i<arity; ++i) {
                const double *t=form.data()+8193*i+b;
                factors[i]=t[0]+(x-b)*(t[1]-t[0]);
            }
            int r=0;
            for (int i=0; i<arity; ++i) for (int j=i; j<arity; ++j)
                line.products[r++]=lp*factors[i]*factors[j];
            line.signal[0]=signal.data()[ix];
            line.signal[1]=signal.data()[ix+bins];
            line.noise=noise.data()[ix];
            if constexpr (root) {
                for (double &s : line.signal) s=std::copysign(std::sqrt(std::abs(s)),s);
                line.noise=std::sqrt(line.noise);
            }
        }
        const double volume=a*b*c*(hex ? std::sqrt(0.75) : (mono ? std::sqrt(1.-cosine*cosine) : 1.));
        for (int i=0; i<n; ++i) {
            const double *m=meta.data()+dim*i;
            double ratio=c/(a*m[0]), v=volume/m[dim-1];
            if (!(v>=3.8 && v<=70 && ratio>=1./1.65 && ratio<=1.65)) continue;
            if constexpr (mono) {
                if (std::abs(cosine-m[2])>0.25) continue;
            }
            if constexpr (ortho) {
                double axis=b/(a*m[1]);
                if (axis<1./1.65 || axis>1.65 || ratio/axis<1./1.65 || ratio/axis>1.65) continue;
            }
            const int begin=offsets.data()[i], end=offsets.data()[i+1];
            double gain[24][2]{}, norm[24][2]{};
            for (int j=begin; j<end; ++j) {
                const double *row=basis.data()+j*(d+1);
                const Reflected &line=cache[int(row[0])];
                if (!line.valid) continue;
                for (int r=0; r<p; ++r) {
                    double intensity=0.;
                    for (int k=0; k<d; ++k)
                        intensity+=row[k+1]*line.products[permutation[r][k]];
                    if (intensity<=0.) continue;
                    // Take the square root only AFTER all interference terms.
                    if constexpr (root) intensity=std::sqrt(intensity);
                    gain[r][0]+=intensity*line.signal[0];
                    gain[r][1]+=intensity*line.signal[1];
                    norm[r][0]+=intensity*intensity*line.noise;
                    norm[r][1]+=intensity*intensity;
                }
            }
            for (int r=0; r<p; ++r) for (int k=0; k<2; ++k) {
                if (norm[r][k]<1.e-24) continue;
                double score=gain[r][k]/std::sqrt(norm[r][k]);
                double *dest=out.mutable_data()+((i*p+r)*2+k)*2;
                if (score>dest[0]) { dest[0]=score; dest[1]=u; }
            }
        }
    }
    return out;
}
} // namespace powder_cells
