// Monoclinic powder metric, unique b. q = sin^2(theta) = Ah^2+Bk^2+Cl^2+Dhl.
// A and C include 1/sin^2(beta), D=-2*cos(beta)*sqrt(A*C). Reversing l
// matters for the cross term even though a Friedel pair is unresolved.
namespace mono_cells {
using powder_cells::unit;
using Row=std::array<double,4>;
using Matrix=std::array<Row,4>;
constexpr int minimum=8;
constexpr double lower=unit/400., upper=unit/4.;

static double product(const Row &a, const Row &b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}

static bool inverse(Matrix a, Matrix &b, double threshold) {
    double scale=1., determinant=1.;
    for (int i=0;i<4;++i) {
        b[i]={};
        b[i][i]=1.;
        scale*=product(a[i],a[i]);
    }
    for (int i=0;i<4;++i) {
        int pivot=i;
        for (int j=i+1;j<4;++j)
            if (std::abs(a[j][i])>std::abs(a[pivot][i])) pivot=j;
        if (std::abs(a[pivot][i])<1.e-10) return false;
        std::swap(a[i],a[pivot]);
        std::swap(b[i],b[pivot]);
        double v=a[i][i];
        determinant*=v;
        for (int k=0;k<4;++k) { a[i][k]/=v; b[i][k]/=v; }
        for (int j=0;j<4;++j) if (i!=j) {
            double factor=a[j][i];
            for (int k=0;k<4;++k) {
                a[j][k]-=factor*a[i][k];
                b[j][k]-=factor*b[i][k];
            }
        }
    }
    return determinant*determinant>threshold*threshold*scale;
}

static Row line(int h, int k, int l) {
    return {double(h*h),double(k*k),double(l*l),double(h*l)};
}

// The four observed q values are sorted. Rule out assignments that are
// impossible for every ordered metric A>=C>0, B>0 and D>=0.
static bool possible(const Row &a, const Row &b) {
    return a[0]<b[0] || a[1]<b[1] || a[0]+a[2]<b[0]+b[2] || a[3]<b[3];
}

static const std::vector<Matrix> &seeds() {
    static const std::vector<Matrix> list=[] {
        std::vector<Matrix> result;
        // The extra higher-index rows are for C centering in either a,c
        // orientation. They are hypotheses only, never mandatory extinctions.
        for (int kind=0;kind<3;++kind) {
            std::vector<Row> rows;
            for (int h=0;h<=2;++h) for (int k=0;k<=3;++k)
                for (int l=(h ? -3 : 0);l<=3;++l) {
                    int power=h*h+k*k+l*l;
                    if (!power || power>(kind ? 10 : 6)) continue;
                    if (kind==1 && (h+k)%2) continue;
                    if (kind==2 && (k+l)%2) continue;
                    rows.push_back(line(h,k,l));
                }
            for (const auto &a:rows) for (const auto &b:rows) if (possible(a,b))
                for (const auto &c:rows) if (possible(a,c) && possible(b,c))
                    for (const auto &d:rows) if (possible(a,d) && possible(b,d) && possible(c,d)) {
                        Matrix raw{a,b,c,d}, inv;
                        if (kind) {
                            bool low=true, centered=true;
                            for (const Row &r:raw) {
                                low &= r[0]+r[1]+r[2]<=6.;
                                centered &= int(r[0]+r[1])%2==0;
                            }
                            if (low || (kind==2 && centered)) continue;
                        }
                        if (inverse(raw,inv,0.04)) result.push_back(inv);
                    }
        }
        return result;
    }();
    return list;
}

static bool valid(const Row &x) {
    double a=x[0], b=x[1], c=x[2], d=x[3];
    if (!(b>=lower && b<=upper && a>=c && c>=lower && d>=0. &&
          a*(1.-.82*.82)<=upper && d*d<=4.*.82*.82*a*c)) return false;
    double ac=a*c-0.25*d*d;
    return ac<=upper*c && ac>=lower*a && ac*b>=unit*unit*unit/(1800.*1800.);
}

// Choose the shorter representative of c modulo a in the oblique plane.
static bool reduce(Row &x) {
    if (x[3]>2.01*x[2]) return false;
    if (x[3]>x[2]) {
        x[0]+=x[2]-x[3];
        x[3]=std::abs(2.*x[2]-x[3]);
        if (x[0]<x[2]) std::swap(x[0],x[2]);
        if (x[3]>x[2]+1.e-10 || !valid(x)) return false;
    }
    return true;
}

// Rank low-order reflections cheaply before nearest-line association and
// least squares. Each observed peak can contribute at most once. This
// approximation is used only to bound the number of exact refinements.
struct Filter {
    static constexpr int scale=1<<18;
    static constexpr int capacity=8192;
    struct Match { float gain=0.; int index=0; };
    struct Proposal {
        double score;
        Row x;
        bool operator<(const Proposal &p) const {
            return score!=p.score ? score>p.score : x<p.x;
        }
    };
    std::vector<Match> table;
    std::vector<Proposal> heap;
    int last=0;

    Filter(const double *data,int n) : table(scale/2+1) {
        heap.reserve(capacity);
        for (int i=0;i<n;++i) {
            const double *p=data+i*3;
            int lo=std::max(0,int((p[0]-4.*p[1])*scale));
            int hi=std::min(scale/2,int((p[0]+4.*p[1])*scale)+1);
            for (int j=lo;j<=hi;++j) {
                double e=(double(j)/scale-p[0])/p[1];
                double gain=p[2]/(1.+.5*e*e);
                if (gain>table[j].gain) table[j]={float(gain),i};
            }
            last=std::max(last,hi);
        }
    }

    void consider(const Row &x) {
        float best[32]{};
        double sum=0.;
        int count=0;
        for (int h=0;h<=3;++h) for (int l=h ? -4 : 0;l<=4;++l) {
            double r=(x[0]*h*h+x[2]*l*l+x[3]*h*l)*scale+.5;
            if (r>last+1.) continue;
            for (int k=0;k<=4;++k) {
                int j=int(r+scale*x[1]*k*k);
                if (j>last) break;
                auto m=table[j];
                if (m.gain>best[m.index]) {
                    count+=best[m.index]==0.;
                    sum+=m.gain-best[m.index];
                    best[m.index]=m.gain;
                }
            }
        }
        if (count<6) return;
        double volume=std::sqrt(unit*unit*unit/(x[1]*(x[0]*x[2]-.25*x[3]*x[3])));
        Proposal p{sum/std::pow(24.+volume,.28),x};
        if (heap.size()==capacity) {
            if (!(p<heap.front())) return;
            std::pop_heap(heap.begin(),heap.end());
            heap.pop_back();
        }
        heap.push_back(p);
        std::push_heap(heap.begin(),heap.end());
    }
};

struct Solution {
    Row metric; // a, b, c and cos(beta)
    double score;
    int matched;
    double volume;
};

static bool similar(const Row &a, const Row &b) {
    for (int i=0;i<3;++i) if (std::abs(a[i]-b[i])>=.003*b[i]) return false;
    return std::abs(a[3]-b[3])<.003;
}

static void compact(std::vector<Solution> &found, int limit) {
    std::sort(found.begin(),found.end(),[](const auto &a, const auto &b){
        return a.score!=b.score ? a.score>b.score : a.metric<b.metric;
    });
    int count=0;
    for (const auto &s:found) {
        bool duplicate=false;
        for (int i=0;i<count;++i)
            if (similar(s.metric,found[i].metric)) {duplicate=true;break;}
        if (!duplicate) found[count++]=s;
        if (count==limit) break;
    }
    found.resize(count);
}

// Enumerate h and signed l by completing the square. For each pair only
// the nearest k^2 is needed. The minimal allowed k may be one for (0,k,0).
static int nearest(const Row &x, double q, double &err, Row &indices) {
    double h2=x[0]-.25*x[3]*x[3]/x[2], slope=-.5*x[3]/x[2];
    int code=0;
    for (int h=0;h2*h*h<=q+err;++h) {
        double base=h2*h*h, shift=h*slope, span=std::sqrt((q+err-base)/x[2]);
        int lo=h ? int(std::ceil(shift-span)) : 0;
        int hi=int(std::floor(shift+span));
        for (int l=lo;l<=hi;++l) {
            double r=q-base-x[2]*(l-shift)*(l-shift);
            int k2=ortho_cells::nearest_square(r/x[1]);
            if (!h && !l && !k2) k2=1;
            double delta=std::abs(r-x[1]*k2);
            if (delta<err) {
                err=delta;
                indices={double(h*h),double(k2),double(l*l),double(h*l)};
                code=1+((h*128+l+64)*1024+k2);
            }
        }
    }
    return code;
}

static void evaluate(Row x, const double *data, int n, std::vector<Solution> &found) {
    int matched=0;
    double score=0.;
    for (int pass=0;pass<2;++pass) {
        Matrix system{};
        Row rhs{};
        int used[32]{};
        matched=0;
        score=0.;
        for (int i=0;i<n;++i) {
            if (matched+n-i<minimum) return;
            const double *p=data+3*i;
            double err=p[1]*(pass ? 2.8 : 4.);
            Row ijk{};
            int id=nearest(x,p[0],err,ijk);
            if (!id || std::find(used,used+matched,id)!=used+matched) continue;
            used[matched++]=id;
            double delta=err/p[1];
            double gain=p[2]/(1.+.5*delta*delta);
            score+=gain;
            if (!pass) for (int j=0;j<4;++j) {
                double w=ijk[j]*gain/(p[1]*p[1]);
                rhs[j]+=w*p[0];
                for (int k=0;k<4;++k) system[j][k]+=w*ijk[k];
            }
        }
        if (matched<minimum) return;
        if (!pass) {
            Matrix inv;
            if (!inverse(system,inv,1.e-7)) return;
            for (int j=0;j<4;++j) x[j]=product(inv[j],rhs);
            if (x[0]<x[2]) std::swap(x[0],x[2]);
            x[3]=std::abs(x[3]);
            if (!valid(x) || !reduce(x)) return;
        }
    }
    double cosine=-.5*x[3]/std::sqrt(x[0]*x[2]);
    double s=1.-cosine*cosine;
    Row metric{std::sqrt(unit/(x[0]*s)),std::sqrt(unit/x[1]),std::sqrt(unit/(x[2]*s)),cosine};
    double volume=metric[0]*metric[1]*metric[2]*std::sqrt(s);
    // The number of powder lines in a fixed angular interval grows with
    // volume. Penalise large cells that can match unrelated peaks by chance.
    found.push_back({metric,score/std::pow(24.+volume,.28),matched,volume});
}

static Array index(Array observations, int limit) {
    if (observations.ndim()!=2 || observations.shape(1)!=3 || observations.shape(0)>32 ||
        limit<1 || limit>64)
        throw std::invalid_argument("expected up to 32 (q, sigma, weight) observations");
    int n=observations.shape(0);
    const double *data=observations.data();
    for (int j=0;j<n;++j) {
        const double *p=data+3*j;
        if (!(p[0]>=0.00189 && p[0]<=0.500001 && p[1]>=1.e-7 && p[1]<=0.01 &&
              p[2]>0. && p[2]<=1.00001))
            throw std::invalid_argument("invalid monoclinic observation");
    }
    if (n<minimum) return Array(py::array::ShapeContainer{0,7});
    Filter filter(data,n);
    for (int i=3;i<std::min(7,n);++i) for (int j=2;j<i;++j)
        for (int k=1;k<j;++k) for (int l=0;l<k;++l) {
            Row obs{data[i*3],data[j*3],data[k*3],data[l*3]};
            std::sort(obs.begin(),obs.end());
            for (const auto &inv:seeds()) {
                Row x{};
                for (int u=0;u<4;++u) x[u]=product(inv[u],obs);
                if (valid(x) && reduce(x)) filter.consider(x);
            }
        }
    std::vector<Solution> found;
    for (const auto &p:filter.heap) evaluate(p.x,data,n,found);
    compact(found,limit);
    Array result({int(found.size()),7});
    double *out=result.mutable_data();
    for (const auto &s:found) {
        for (double v:s.metric) *out++=v;
        *out++=s.score;
        *out++=s.matched;
        *out++=s.volume;
    }
    return result;
}
} // namespace mono_cells
