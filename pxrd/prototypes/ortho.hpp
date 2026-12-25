// Ring positions for orthorhombic settings. Try low-index triplets before
// assuming a space group, then refine against independent powder positions.
namespace ortho_cells {
using powder_cells::unit;
constexpr int minimum=6;
constexpr double lower=unit/(20.*20.), upper=unit/(2.*2.);

struct Inverse {
    Axis a,b,c;
};

// Conventional axes are unknown. Solve once for ordered (short, medium, long)
// lengths and test axis permutations only at the later basis-dependent step.
static const std::vector<Inverse> &triplets() {
    static const std::vector<Inverse> inverse=[]{
        std::vector<Axis> indices;
        for (int i=0; i<=2; ++i) for (int j=0; j<=2; ++j) for (int k=0; k<=3; ++k) {
            int s=i*i+j*j+k*k;
            if (s && (s<=6 || s==8 || (k==3 && s<=11)))
                indices.push_back({double(i*i),double(j*j),double(k*k)});
        }
        std::vector<Inverse> result;
        for (auto &x:indices) for (auto &y:indices) for (auto &z:indices) {
            Axis a=cross(y,z), b=cross(z,x), c=cross(x,y);
            double det=dot(x,a);
            if (std::abs(det)<=0.06*std::sqrt(dot(x,x)*dot(y,y)*dot(z,z))) continue;
            for (int k=0;k<3;++k) { a[k]/=det; b[k]/=det; c[k]/=det; }
            result.push_back({a,b,c});
        }
        return result;
    }();
    return inverse;
}

static bool valid(const Axis &x) {
    return x[0]<=upper && x[0]>=x[1] && x[1]>=x[2] && x[2]>=lower &&
           x[0]<=36*x[2] && x[0]*x[1]*x[2]>=unit*unit*unit/(1800.*1800.);
}

// Pick the nearest line in q, not the nearest integer in sqrt(q). At a
// specified h,k the decision boundaries are halfway between adjacent squares.
static int nearest_square(double x) {
    int k=(x>0) ? int(std::sqrt(x)) : 0;
    if (x>k*k+k+0.5) ++k;
    return k*k;
}

struct Solution {
    Axis lengths;
    double score;
    int matched, allowed;
};

static void evaluate(Axis x, const double *data, int n, std::vector<Solution> &solutions) {
    double score=0.;
    int matched=0;
    for (int pass=0; pass<2; ++pass) {
        const double inv=1./x[2];
        Axis m[3]{}, rhs{};
        int used[32]{};
        score=0.;
        matched=0;
        for (int i=0; i<n; ++i) {
            if (matched+n-i<minimum) return;
            double q=data[3*i], sigma=data[3*i+1], weight=data[3*i+2];
            double error=(pass ? 2.8 : 4.)*sigma;
            Axis line{};
            int code=0;
            for (int h=0; x[0]*h*h<=q+error; ++h) {
                double rest=q-x[0]*h*h;
                for (int k=0; x[1]*k*k<=rest+error; ++k) {
                    double v=rest-x[1]*k*k;
                    int l2=nearest_square(v*inv);
                    if (!h && !k && !l2) l2=1;
                    double diff=std::abs(v-x[2]*l2);
                    if (diff<error) {
                        error=diff;
                        line={double(h*h),double(k*k),double(l2)};
                        code=(h*32+k)*512+l2;
                    }
                }
            }
            if (!code || std::find(used,used+matched,code)!=used+matched) continue;
            used[matched++]=code;
            double d=error/sigma, gain=weight/(1.+0.5*d*d);
            score+=gain;
            for (int j=0; j<3; ++j) {
                double w=line[j]*gain/(sigma*sigma);
                rhs[j]+=w*q;
                for (int k=0;k<3;++k) m[j][k]+=w*line[k];
            }
        }
        if (matched<minimum) return;
        auto first=cross(m[1],m[2]);
        double det=dot(m[0],first);
        if (!(det>0.0001*m[0][0]*m[1][1]*m[2][2])) return;
        if (!pass) {
            x={dot(first,rhs)/det,dot(cross(m[2],m[0]),rhs)/det,
               dot(cross(m[0],m[1]),rhs)/det};
            std::sort(x.begin(),x.end(),[](double a,double b){return a>b;});
            if (!valid(x)) return;
        }
    }
    // Large cells explain unrelated peaks by chance. Count the distinct
    // candidate index triples within the measured window before extinctions.
    int allowed=0;
    for (int h=0; x[0]*h*h<=0.5; ++h)
        for (int k=0; x[0]*h*h+x[1]*k*k<=0.5; ++k) {
            double b=x[0]*h*h+x[1]*k*k;
            int lo=int(std::ceil(std::sqrt(std::max(0.,0.00189-b)/x[2])));
            allowed+=1+int(std::sqrt((0.5-b)/x[2]))-lo;
        }
    Axis axes{};
    for (int k=0;k<3;++k) axes[k]=std::sqrt(unit/x[k]);
    solutions.push_back({axes,score/std::pow(allowed+12.,0.24),matched,allowed});
}

static Array index(Array observations, int limit) {
    if (observations.ndim()!=2 || observations.shape(1)!=3 || observations.shape(0)>32 ||
        limit<1 || limit>128)
        throw std::invalid_argument("expected up to 32 (q, sigma, weight) observations");
    int n=observations.shape(0);
    const double *data=observations.data();
    for (int j=0;j<n;++j) {
        const double *p=data+3*j;
        if (!(p[0]>=0.00189 && p[0]<=0.500001 && p[1]>=1.e-7 && p[1]<=0.01 &&
              p[2]>0. && p[2]<=1.00001))
            throw std::invalid_argument("invalid powder observation");
    }
    if (n<minimum) return Array(py::array::ShapeContainer{0,6});
    std::vector<Solution> results;
    for (int i=0;i<std::min(n,6);++i) for (int j=0;j<i;++j) {
        for (int k=0;k<j;++k) {
            double u=data[i*3], v=data[j*3], w=data[k*3];
            for (const auto &inv:triplets()) {
                Axis cell{};
                for (int t=0;t<3;++t)
                    cell[t]=u*inv.a[t]+v*inv.b[t]+w*inv.c[t];
                if (valid(cell)) evaluate(cell,data,n,results);
            }
        }
    }
    std::sort(results.begin(),results.end(),[](const Solution &a,const Solution &b){
        return a.score!=b.score ? a.score>b.score : a.lengths<b.lengths;
    });
    std::vector<Solution> selected;
    for (auto &r:results) {
        bool duplicate=false;
        for (auto &s:selected) {
            bool close=true;
            for (int k=0;k<3;++k)
                if (std::abs(r.lengths[k]-s.lengths[k])>=0.003*s.lengths[k]) close=false;
            if (close) { duplicate=true; break; }
        }
        if (!duplicate) selected.push_back(r);
        if (int(selected.size())==limit) break;
    }
    Array output({int(selected.size()),6});
    double *p=output.mutable_data();
    for (auto &r:selected) {
        for (double value:r.lengths) *p++=value;
        *p++=r.score; *p++=r.matched; *p++=r.allowed;
    }
    return output;
}
} // namespace ortho_cells
