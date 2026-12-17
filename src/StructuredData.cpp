#include<string>
#include<vector>
#include<cmath>
#include<set>
#include<algorithm>
#include "StructuredData.h"
#include "Dataprocessing.h"
#include "FileIO.h"

static double Det3(const double m[3][3]) {
    return m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1])
         - m[0][1]*(m[1][0]*m[2][2] - m[1][2]*m[2][0])
         + m[0][2]*(m[1][0]*m[2][1] - m[1][1]*m[2][0]);
}

CoordSystem::CoordSystem() {
    m_o = {0.,0.,0.};
    m_e.push_back({1., 0., 0.});
    m_e.push_back({0., 1., 0.});
    m_e.push_back({0., 0., 1.});
}

CoordSystem::CoordSystem(const std::vector<double> &o)
    : CoordSystem() {
    for(int i=0; i<(int)o.size() && i<3; ++i) {
        m_o[i] = o[i];
    }
}

CoordSystem::CoordSystem(const std::vector<double> &o,
    const std::vector<std::vector<double> > & axis)
    : CoordSystem() {
    for(int i=0; i<(int)o.size() && i<3; ++i) {
        m_o[i] = o[i];
    }
    for(int i=0; i<(int)axis.size() && i<3; ++i) {
        for(int j=0; j<(int)axis[i].size() && j<3; ++j) {
            m_e[i][j] = axis[i][j];
        }
        NormalizeVect(m_e[i]);
    }
}

CoordSystem& CoordSystem::operator=(const CoordSystem & coord) {
    m_o = coord.m_o;
    m_e = coord.m_e;
    return *this;
}

CoordSystem::CoordSystem(const CoordSystem & coord) {
    *this = coord;
}

void CoordSystem::ToPhysCoord(std::vector<double> &x) const {
    std::vector<double> tmp = x;
    for(int i=tmp.size(); i<3; ++i) {
        tmp.push_back(0.);
    }
    for(int i=0; i<(int)x.size(); ++i) {
        x[i] = m_o[i] + tmp[0] * m_e[0][i] + tmp[1] * m_e[1][i] + tmp[2] * m_e[2][i];
    }
}

void CoordSystem::ToCompCoord(std::vector<double> &x) const {
    std::vector<double> tmp(3, 0.);
    int N = std::min(3, (int)x.size());
    for(int i=0; i<N; ++i) {
        tmp[i] = x[i] - m_o[i];
    }
    // Solve X - o = sum_i c_i e_i.  The basis vectors m_e[i] need not be
    // mutually orthogonal.
    double M[3][3];
    for(int row=0; row<3; ++row) {
        for(int col=0; col<3; ++col) {
            M[row][col] = m_e[col][row];
        }
    }
    double det = Det3(M);
    if(std::fabs(det) < 1e-14) {
        printf("error: singular coordinate system in ToCompCoord\n");
        for(int i=0; i<(int)x.size() && i<3; ++i) {
            x[i] = DotVect(m_e[i], tmp);
        }
        return;
    }
    double c[3] = {0., 0., 0.};
    for(int k=0; k<3; ++k) {
        double C[3][3];
        for(int row=0; row<3; ++row) {
            for(int col=0; col<3; ++col) {
                C[row][col] = M[row][col];
            }
        }
        for(int row=0; row<3; ++row) {
            C[row][k] = tmp[row];
        }
        c[k] = Det3(C) / det;
    }
    for(int i=0; i<(int)x.size() && i<3; ++i) {
        x[i] = c[i];
    }
}

StructuredData::StructuredData(const std::vector<int> &N, const std::vector<double> &range)
    : StructuredData(N, range, std::vector<std::vector<double> >()) {
}

StructuredData::StructuredData(const std::vector<int> &N, const std::vector<double> &range,
                   const std::vector<std::vector<double> > & axis) {
    // This library always works on a three-dimensional topology.  A 2-D/1-D
    // problem is represented by setting the corresponding N entries to 1.
    std::vector<int> N3 = N;
    while(N3.size() < 3) {
        N3.push_back(1);
    }
    if(N3.size() > 3) {
        N3.resize(3);
    }
    std::vector<double> range3 = range;
    while(range3.size() < 6) {
        range3.push_back(0.);
        range3.push_back(0.);
    }
    std::vector<double> tmp;
    for(int i=0; i<3; ++i) {
        tmp.push_back(range3[2*i]);
    }
    m_axis = CoordSystem(tmp, axis);
    m_N = N3;
    ReSetNp();
    GenPoints(range3);
    m_velocityDim = -1;
}

StructuredData::StructuredData()
    : m_axis() {
    m_Np = 0;
    m_velocityDim = -1;
}

StructuredData& StructuredData::operator=(const StructuredData & data) {
    m_x = data.m_x;
    m_phys = data.m_phys;
    m_N = data.m_N;
    m_vars = data.m_vars;
    m_Np = data.m_Np;
    m_axis = data.m_axis;
    m_dx = data.m_dx;
    m_velocityDim = data.m_velocityDim;
    return *this;
}

StructuredData::StructuredData(const StructuredData & data) {
    *this = data;
}

int StructuredData::GenPoints(const std::vector<double> &range) {
    m_x.resize(m_N.size());
    for(int i=0; i<(int)m_N.size(); ++i) {
        m_x[i].resize(m_Np);
    }
    if(m_Np==0) {
        return 0;
    }
    // The copied points are sampled every skip[i] cells of the original grid.
    m_dx.resize(m_N.size());
    for(int i=0; i<(int)m_N.size(); ++i) {
        if(m_N[i]>1) {
            m_dx[i] = range[2*i+1] /(m_N[i]-1);
        } else if(m_N[i]==1) {
            m_dx[i] = 1.;
        } else {
            m_dx[i] = std::nan("1");
        }
    }
    std::vector<int> N = m_N;
    std::vector<double> x(3, 0.);
    N.push_back(1);
    N.push_back(1);
    N.push_back(1);
    for(int k=0; k<N[2]; ++k) {
        int tmp2 = k * N[0] * N[1];
        for(int j=0; j<N[1]; ++j) {
            int tmp1 = j * N[0];
            for(int i=0; i<N[0]; ++i) {
                int index = i + tmp1 + tmp2;
                std::vector<int> tmpi = {i,j,k};
                for(int d=0; d<(int)m_N.size(); ++d) {
                    if(m_N[d]>1) {
                        x[d] = tmpi[d]*m_dx[d];
                    } else {
                        x[d] = 0.;
                    }
                }
                m_axis.ToPhysCoord(x);
                for(int d=0; d<(int)m_N.size(); ++d) {
                    m_x[d][index] = x[d];
                }
            }
        }
    }
    if(m_N.size()>0) {
        m_vars.push_back("x");
    }
    if(m_N.size()>1) {
        m_vars.push_back("y");
    }
    if(m_N.size()>2) {
        m_vars.push_back("z");
    }
    return m_Np;
}

int StructuredData::RemovePhysics(int i) {
    if(i < 0 || i >= (int)m_phys.size()) {
        return -1;
    }
    m_phys.erase(m_phys.begin() + i);
    m_vars.erase(m_vars.begin() + (int)m_x.size() + i);
    UpdateVelocityDimension();
    return -1;
}

int StructuredData::ReSetNp() {
    if(m_N.size()==0) {
        m_Np = 0;
    } else {
        m_Np = 1.;
        for(int i=0; i<(int)m_N.size(); ++i) {
            m_Np *= m_N[i];
        }
    }
    return m_Np;
}

int StructuredData::AddPhysics(std::string var, double (*physfun)(std::vector<double>)) {
    int nphys = m_phys.size();
    m_vars.push_back(var);
    m_phys.resize(nphys + 1);
    m_phys[nphys].resize(m_Np);
    for(int i=0; i<m_Np; ++i) {
        std::vector<double> p;
        for(int k=0; k<(int)m_x.size(); ++k) {
            p.push_back(m_x[k][i]);
        }
        for(int k=0; k<nphys; ++k) {
            p.push_back(m_phys[k][i]);
        }
        m_phys[nphys][i] = physfun(p);
    }
    return m_Np;
}

int StructuredData::AddPhysics(std::string var, const std::vector<double> &data) {
    m_vars.push_back(var);
    m_phys.push_back(data);
    if((int)data.size() != m_Np) {
        m_phys[(int)m_phys.size()-1].resize(m_Np);
    }
    return (int)data.size();
}

int StructuredData::HasField(std::string var) {
    for(size_t i=0; i<m_vars.size(); ++i) {
        if (var==m_vars[i]) {
            return 1;
        }
    }
    return 0;
}

double StructuredData::GetPhysNorm(int f, int p) {
    double sum = NormVect(m_phys[f], p);
    return sum/m_Np;
}

int StructuredData::GetPhysID(std::string v) {
    for(size_t i=0; i<m_vars.size(); ++i) {
        if(v==m_vars[i]) {
            return (int)i - (int)m_x.size();
        }
    }
    printf("Field %s not found.\n", v.c_str());
    return -1;
}

int StructuredData::GetCoordID(std::string v) {
    for(size_t i=0; i<m_x.size(); ++i) {
        if(v==m_vars[i]) {
            return (int)i;
        }
    }
    printf("Field %s not found.\n", v.c_str());
    return -1;
}

int StructuredData::OutputData(std::string filename, const bool info) {
    std::clock_t c_start = std::clock();
    int isdouble = TEC360USEDOUBLE;
    std::vector<std::vector<double> > data;
    for(size_t i=0; i<m_x.size(); ++i) {
        data.push_back(m_x[i]);
    }
    for(size_t i=0; i<m_phys.size(); ++i) {
        data.push_back(m_phys[i]);
    }
    std::string ext;
    size_t pos = filename.find_last_of('.');
    if(pos != std::string::npos) {
        ext = filename.substr(pos);
    }
    if(0 == ext.compare(".dat")) {
        if(OutputTec360_ascii(filename, m_vars, m_N, data, isdouble) < 0) return -1;
    } else if(0 == ext.compare(".plt")) {
        if(OutputTec360_binary(filename, m_vars, m_N, data, isdouble) < 0) return -1;
    } else if(0 == ext.compare(".csv")) {
        if(OutputCSV(filename, m_vars, m_N, data) < 0) return -1;
    } else {
        printf("error: unsupported tecplot file type %s\n", filename.c_str());
        return -1;
    }
    if(info) {
        std::clock_t c_end = std::clock();
        double time_elapsed_ms = (c_end-c_start) * 1. / CLOCKS_PER_SEC;
        printf("output file %s, cpu time %fs\n", filename.c_str(), time_elapsed_ms);
    }
    return m_x.size() + m_phys.size();
}

int StructuredData::ResetAxis() {
    if(m_N.size() < 3) {
        printf("error: ResetAxis requires a 3-D topology\n");
        return -1;
    }
    const double tiny = 1e-14;
    auto coordAt = [&](int d, int idx) -> double {
        if(d >= (int)m_x.size() || idx < 0 || idx >= (int)m_x[d].size()) {
            return 0.;
        }
        return m_x[d][idx];
    };
    std::vector<double> x0(3, 0.);
    for(int d=0; d<3; ++d) {
        x0[d] = coordAt(d, 0);
    }
    std::vector<std::vector<double> > e(3, std::vector<double>(3, 0.));
    std::vector<double> length(3, 0.);
    std::vector<bool> valid(3, false);
    for(int d=0; d<3; ++d) {
        if(m_N[d] <= 1) {
            continue;
        }
        std::vector<int> idx(3, 0);
        idx[d] = m_N[d] - 1;
        int last = Index(m_N, idx);
        std::vector<double> v(3, 0.);
        for(int k=0; k<3; ++k) {
            v[k] = coordAt(k, last) - x0[k];
        }
        length[d] = std::sqrt(DotVect(v, v));
        if(length[d] > tiny) {
            for(int k=0; k<3; ++k) {
                e[d][k] = v[k] / length[d];
            }
            valid[d] = true;
        }
    }
    // Construct a complete basis.  Active directions come from the data; the
    // remaining (constant) directions are completed with unit vectors that are
    // orthogonal to the already known directions.
    for(int d=0; d<3; ++d) {
        if(valid[d]) {
            continue;
        }
        int na = -1, nb = -1;
        for(int k=0; k<3; ++k) {
            if(!valid[k]) continue;
            if(na < 0) na = k;
            else if(nb < 0) nb = k;
        }
        std::vector<double> cand(3, 0.);
        if(na >= 0 && nb >= 0) {
            cand = CrossVect(e[na], e[nb]);
            std::vector<double> ref(3, 0.);
            ref[d] = 1.;
            if(DotVect(cand, ref) < 0.) {
                for(int k=0; k<3; ++k) cand[k] = -cand[k];
            }
        } else if(na >= 0) {
            std::vector<double> ref(3, 0.);
            ref[d] = 1.;
            if(std::fabs(DotVect(ref, e[na])) > 0.9) {
                ref.assign(3, 0.);
                ref[(d + 1) % 3] = 1.;
            }
            double proj = DotVect(ref, e[na]);
            for(int k=0; k<3; ++k) {
                cand[k] = ref[k] - proj * e[na][k];
            }
        } else {
            cand[d] = 1.;
        }
        if(DotVect(cand, cand) > tiny * tiny) {
            NormalizeVect(cand);
            e[d] = cand;
        } else {
            // Degenerate case (e.g. two identical axes): fall back to the
            // coordinate unit vector for this direction.
            e[d].assign(3, 0.);
            e[d][d] = 1.;
        }
        valid[d] = true;
    }
    m_axis = CoordSystem(x0, e);
    m_dx.resize(3);
    for(int i=0; i<3; ++i) {
        if(m_N[i] > 1 && length[i] > tiny) {
            m_dx[i] = length[i] / (m_N[i] - 1);
        } else {
            m_dx[i] = 1.;
        }
    }
    return 0;
}

int StructuredData::ShuffleIndex(std::map<int, int> ReIndex, std::vector<int> dir,
        std::map<int, int> pm) {
    //only shuffle index, not change variable order
    //place ReIndex[i] to i
    int dim = m_x.size();
    std::map<int, int> RI;
    std::set<int> sec, fir;
    bool needshuff = false;
    int count = 0;
    for(auto it=ReIndex.begin(); it!=ReIndex.end(); ++it) {
        if(it->second<0 || it->second>=dim || sec.find(it->second)!=sec.end()) {
            continue;
        }
        if(count!=it->second) {
            needshuff = true;
        }
        fir.insert(count);
        sec.insert(it->second);
        RI[count++] = it->second;
    }
    if(!needshuff || fir!=sec || (int)fir.size()!=dim) {
        return 0;
    }
    std::vector<std::vector<double> > x = m_x;
    std::vector<std::vector<double> > phys = m_phys;
    std::vector<int> N = m_N;
    std::vector<std::string> vars = m_vars;
    N.push_back(1); N.push_back(1); N.push_back(1);
    std::vector<int> targ(3, 0);
    for(int d=0; d<dim; ++d) {
        m_N[RI[d]] = N[d];
    }
    for(int k=0; k<N[2]; ++k) {
        int tmp2 = k * N[0] * N[1];
        for(int j=0; j<N[1]; ++j) {
            int tmp1 = j * N[0] + tmp2;
            for(int i=0; i<N[0]; ++i) {
                int index = i + tmp1;
                std::vector<int> orig = {i, j, k};
                for(int d=0; d<dim; ++d) {
                    if(dir[d]<0) {
                        targ[RI[d]] = N[d]-1 - orig[d];
                    } else {
                        targ[RI[d]] = orig[d];
                    }
                }
                int newind = Index(m_N, targ);
                for(size_t d=0; d<m_x.size(); ++d) {
                    m_x[RI[d]][newind] = x[d][index];
                }
                for(size_t d=0; d<m_phys.size(); ++d) {
                    int target = (int)d;
                    auto pit = pm.find((int)d);
                    if(pit != pm.end()) {
                        target = pit->second;
                    }
                    if(target >= 0 && target < (int)m_phys.size()) {
                        m_phys[target][newind] = phys[d][index];
                    }
                }
            }
        }
    }
    ResetAxis();
    return (m_x.size() + m_phys.size() ) * m_Np;
}

void StructuredData::UpdateVelocityDimension() {
    m_velocityDim = 0;
    std::set<std::string> velocity;
    velocity.insert("u");
    velocity.insert("v");
    velocity.insert("w");
    for(size_t i=0; i<m_phys.size(); ++i) {
        if(velocity.find(m_vars[i+m_x.size()])!=velocity.end()) {
            ++m_velocityDim;
        }
    }
}

int StructuredData::InputData(std::string filename, const bool info) {
    std::clock_t c_start = std::clock();
    std::vector<std::vector<double> > data;
    int isdouble;
    std::string ext;
    size_t pos = filename.find_last_of('.');
    if(pos != std::string::npos) {
        ext = filename.substr(pos);
    }
    int ncoor = -1;
    std::map<int, int> vm;
    std::vector<std::string> vars;
    if(0 == ext.compare(".plt")) {
        ncoor = InputTec360_binary(filename, vars, m_N, data, isdouble, vm);
    } else if(0 == ext.compare(".csv")) {
        ncoor = InputCSV(filename, vars, m_N, data, isdouble, vm);
    } else {
        printf("error: unsupported tecplot file type %s\n", filename.c_str());
        return -1;
    }
    if(ncoor < 0) {
        printf("error: failed to read file %s\n", filename.c_str());
        return -1;
    }
    ReSetNp();
    //copy data
    m_x.clear();
    m_phys.resize((int)vars.size()-ncoor);
    m_vars.resize(vars.size());
    for(int i=0; i<(int)vars.size(); ++i) {
        m_vars[vm[i]] = vars[i];
        if(vm[i]<ncoor) {
            m_x.push_back(data[i]);
        } else {
            m_phys[vm[i]-ncoor] = data[i];
        }
    }
    //reset axis
    ResetAxis();
    std::vector<int> dir(m_N.size(), 1);
    std::map<int, int> pm;
    for(int i=0; i<(int)m_phys.size(); ++i) {
        pm[i] = i;
    }
    ShuffleIndex(vm, dir, pm);
    if(info) {
        std::clock_t c_end = std::clock();
        double time_elapsed_ms = (c_end-c_start) * 1. / CLOCKS_PER_SEC;
        printf("Read file %s, cpu time %fs\n", filename.c_str(), time_elapsed_ms);
    }
    UpdateVelocityDimension();
    return m_x.size() + m_phys.size();
}

int StructuredData::Smoothing(double sigma, std::vector<std::vector<double> > &odata) {
    KernelSmooth kernel;
    std::vector<double> sigma_dx(m_dx.size());
    for(int i=0; i<(int)m_dx.size(); ++i) {
        sigma_dx[i] = sigma / m_dx[i];
    }
    return kernel.DoSmooth(sigma_dx, m_N, odata);
}

int StructuredData::ExtractPlane(const std::vector<double> &data, std::pair<int, int> plane,
                                 const std::vector<int> &Range, std::vector<int> & N,
                                 std::vector<double> &odata) {
    //range = {imin, imax, jmin, jmax, kmin, kmax}
    std::vector<int> range = Range;
    for(int i=0; i<3; ++i) {
        if(plane.first==i) {
            continue;
        }
        if(range[2*i] < 0) {
            range[2*i] = 0;
        }
        if(range[2*i+1]>=m_N[i]) {
            range[2*i+1] = m_N[i] - 1;
        }
        if(range[2*i]>range[2*i+1]) {
            odata.clear();
            return 0;
        }
    }
    N.resize(2);
    int dir = plane.first;
    int N01 = m_N[0] * m_N[1];
    if(dir%3==0) {
        N[0] = range[3] - range[2] + 1;
        N[1] = range[5] - range[4] + 1;
        odata.resize(N[0]*N[1]);
        int count = 0;
        int kstart = range[4] * N01 + plane.second;
        int kend = range[5] * N01 + plane.second;
        int tmp2 = m_N[0] * range[2];
        int tmp3 = m_N[0] * range[3];
        for(int k=kstart; k<=kend; k+=N01) {
            int jmax = tmp3 + k;
            for(int j= tmp2 + k; j<=jmax; j+=m_N[0]) {
                odata[count++] = data[j];
            }
        }
    }
    if(dir%3==1) {
        N[0] = range[5] - range[4] + 1;
        N[1] = range[1] - range[0] + 1;
        odata.resize(N[0]*N[1]);
        int count = 0;
        int tmp4 = plane.second * m_N[0] + N01 * range[4];
        int tmp5 = plane.second * m_N[0] + N01 * range[5];
        for(int i=range[0]; i<=range[1]; ++i) {
            int kmax = i + tmp5;
            for(int k= i + tmp4; k<=kmax; k+=N01) {
                odata[count++] = data[k];
            }
        }
    }
    if(dir%3==2) {
        N[0] = range[1] - range[0] + 1;
        N[1] = range[3] - range[2] + 1;
        odata.resize(N[0]*N[1]);
        int count = 0;
        int tmp2 = plane.second * N01;
        int jstart = range[2] * m_N[0] + tmp2;
        int jend = range[3] * m_N[0] + tmp2;
        for(int j=jstart; j<=jend; j+=m_N[0]) {
            int imax = range[1] + j;
            for(int i=range[0] + j; i<=imax; ++i) {
                odata[count++] = data[i];
            }
        }
    }
    return N[0] * N[1];
}

int StructuredData::Diff(std::vector<std::vector<double> > &u, std::vector<std::vector<double> > &du, int dir, int order) {
    Derivative der;
    std::vector<int> N = m_N;
    if(dir) {
        ShiftIndex(N, u, -dir);
    }
    int res = der.Diff(N, u, du, m_dx[dir], order);
    if(dir) {
        std::vector<int> tN = N;
        ShiftIndex<double>(N, u, dir);
        ShiftIndex<double>(tN, du, dir);
    }
    return res;
}

int StructuredData::GetInterpDimension() const {
    int dim = m_N.size();
    if(dim == 3 && m_N[2]==1) {
        dim = 2;
    }
    if(dim==2 && m_N[1]==1) {
        dim = 1;
    }
    return dim;
 }

//Evaluate values of field[physics index, default value] at one point x
int StructuredData::InterpolatePoint(const std::vector<double> & x, std::map<int, double> field,
                                    std::map<int, double> &value) const {
    value = field;
    if(x.size() < m_N.size()) {
        printf("error incorrect input for interpolation\n");
        return 0;
    }
    std::vector<double> xi(m_N.size(), 0.);
    for(size_t i=0; i<m_N.size(); ++i) {
        xi[i] = x[i];
    }
    m_axis.ToCompCoord(xi);
    const double geomtol = 1E-12;
    std::vector<int> base(m_N.size(), 0);
    std::vector<double> frac(m_N.size(), 0.);
    std::vector<int> active;
    for(size_t i=0; i<m_N.size(); ++i) {
        if(m_N[i] <= 1) {
            continue;
        }
        active.push_back((int)i);
        double c = xi[i] / m_dx[i];
        if(c >= m_N[i] - 1. + geomtol || c < -geomtol) {
            return 0;
        }
        if(c < 0.) {
            c = 0.;
        }
        if(c > m_N[i] - 1.) {
            c = m_N[i] - 1.;
        }
        int idx = (int)c;
        double f = c - idx;
        if(idx >= m_N[i] - 1) {
            idx = m_N[i] - 2;
            f = 1.;
        }
        base[i] = idx;
        frac[i] = f;
    }
    if(active.empty()) {
        for(auto it=field.begin(); it!=field.end(); ++it) {
            int f = it->first;
            if(f >= 0 && f < (int)m_phys.size()) {
                value[f] = m_phys[f][0];
            }
        }
        return value.size();
    }
    std::vector<int> ind;
    std::vector<double> w;
    int nactive = (int)active.size();
    int nstencil = 1 << nactive;
    ind.reserve(nstencil);
    w.reserve(nstencil);
    for(int mask=0; mask<nstencil; ++mask) {
        std::vector<int> idx(m_N.size(), 0);
        double weight = 1.;
        for(int j=0; j<nactive; ++j) {
            int d = active[j];
            int bit = (mask >> j) & 1;
            idx[d] = base[d] + bit;
            weight *= bit ? frac[d] : (1. - frac[d]);
        }
        ind.push_back(Index(m_N, idx));
        w.push_back(weight);
    }
    std::vector<double> stencil(w.size());
    for(auto it=field.begin(); it!=field.end(); ++it) {
        int f = it->first;
        if(f < 0 || f >= (int)m_phys.size()) {
            continue;
        }
        for(int i=0; i<(int)w.size(); ++i) {
            stencil[i] = m_phys[f][ind[i]];
        }
        value[f] = DotVect(stencil, w);
    }
    return value.size();
}

int StructuredData::CopyToSubDomain(const std::vector<int> &Ns, const std::vector<int> &Ne,
                        const std::vector<int> &skip, std::map<int, double> &field,
                        StructuredData & small) {
    return small.CopyAsSubDomain(Ns, Ne, skip, field, *this);
}

std::vector<double> StructuredData::GetRange() {
    std::vector<double> res(6);
    for(size_t i=0; i<m_N.size(); ++i) {
        res[2*i] = m_axis.m_o[i];
        res[2*i+1] = m_dx[i] * (m_N[i] - 1);
    }
    return res;
}

int StructuredData::InterpolateFrom(const StructuredData & origin, std::map<int,double> rawfield) {
    if(m_N.size() != origin.m_N.size()) {
        printf("error dimension mismatch in interpolation\n");
        return 0;
    }
    int origin_ncoor = origin.m_x.size();
    int ncoor = m_x.size();
    m_vars.resize(ncoor);
    for(int i=0; i<ncoor && i<origin_ncoor; ++i) {
        m_vars[i] = origin.m_vars[i];
    }
    std::map<int,double> field;
    for(auto it=rawfield.begin(); it!=rawfield.end(); ++it) {
        if(it->first >= 0 && it->first < (int)origin.m_phys.size()) {
            field[it->first] = it->second;
            m_vars.push_back(origin.m_vars[origin_ncoor + it->first]);
        }
    }
    m_phys.resize(field.size());
    for(size_t i=0; i<field.size(); ++i) {
        m_phys[i].resize(m_Np);
    }
    std::map<int, double> value;
    int count = 0;
    for(int i=0; i<m_Np; ++i) {
        std::vector<double> x;
        for(int d=0; d<(int)m_N.size(); ++d) {
            x.push_back(m_x[d][i]);
        }
        count += origin.InterpolatePoint(x, field, value);
        int v = 0;
        for(auto it=value.begin(); it!=value.end(); ++it) {
            m_phys[v++][i] = it->second;
        }
    }
    UpdateVelocityDimension();
    return count;
}

int StructuredData::CopyAsSubDomain(const std::vector<int> &Ns, const std::vector<int> &rawNe,
                                    const std::vector<int> &skip, std::map<int, double> &rawfield,
                                    const StructuredData & big) {
    if(Ns.size() != big.m_N.size() || rawNe.size() != big.m_N.size() ||
       skip.size() != big.m_N.size()) {
        printf("error: subdomain has a different dimension\n");
        return -1;
    }
    if(big.m_Np==0) {
        printf("error: origial domain has no element\n");
        clear();
        return -1;
    }
    std::vector<int> Ne = rawNe;
    m_N.resize(big.m_N.size());
    for(int i=0; i<(int)big.m_N.size(); ++i) {
        if(Ns[i] < 0 || Ne[i] <= Ns[i] || Ne[i] > big.m_N[i] || skip[i] <= 0) {
            printf("error: illegal subdomain in direction %d\n", i);
            return -1;
        }
        // rawNe is an exclusive upper bound: points are Ns, Ns+skip, ... < Ne.
        m_N[i] = (Ne[i] - Ns[i])/skip[i];
        if((Ne[i] - Ns[i])%skip[i]) {
            m_N[i] += 1;
        }
        Ne[i] = Ns[i] + skip[i] * (m_N[i] - 1);
    }
    m_dx.resize(m_N.size());
    for(size_t i=0; i<m_N.size(); ++i) {
        m_dx[i] = m_N[i] > 1 ? big.m_dx[i] * skip[i] : 1.;
    }
    m_axis.m_e = big.m_axis.m_e;
    m_axis.m_o.assign(3, 0.);
    for(int k=0; k<3; ++k) {
        double offset = 0.;
        for(int i=0; i<(int)big.m_N.size(); ++i) {
            offset += big.m_axis.m_e[i][k] * (big.m_dx[i] * Ns[i]);
        }
        m_axis.m_o[k] = big.m_axis.m_o[k] + offset;
    }
    ReSetNp();
    m_vars.clear();
    int ncoor = big.m_x.size();
    for(int i=0; i<ncoor; ++i) {
        m_vars.push_back(big.m_vars[i]);
    }
    std::map<int, double> field;
    for(auto it=rawfield.begin(); it!=rawfield.end(); ++it) {
        if(it->first >= 0 && it->first < (int)big.m_phys.size()) {
            field[it->first] = it->second;
            m_vars.push_back(big.m_vars[ncoor + it->first]);
        }
    }
    //copy data
    std::map<int, int> fm;
    int countf = 0;
    for(auto it=field.begin(); it!=field.end(); ++it) {
        fm[countf++] = it->first;
    }
    m_x.resize(big.m_x.size());
    m_phys.resize(fm.size());
    for(size_t i=0; i<m_x.size(); ++i) {
        m_x[i].resize(m_Np);
    }
    for(size_t i=0; i<m_phys.size(); ++i) {
        m_phys[i].resize(m_Np);
    }
    //copy data
    if(Ns.size()==1) {
        int count = 0;
        for(int i=Ns[0]; i<=Ne[0]; i+=skip[0]) {
            for(int p=0; p<(int)big.m_x.size(); ++p) {
                m_x[p][count] = big.m_x[p][i];
            }
            for(int p=0; p<(int)m_phys.size(); ++p) {
                m_phys[p][count] = big.m_phys[fm[p]][i];
            }
            ++count;
        }
    } else if(Ns.size()==2) {
        int count = 0;
        int jstart = Ns[1] * big.m_N[0];
        int jmax = Ne[1] * big.m_N[0];
        int jskip = skip[1] * big.m_N[0];
        for(int j=jstart; j<=jmax; j+=jskip) {
            int imax = j + Ne[0];
            for(int i=Ns[0]+j; i<=imax; i+=skip[0]) {
                for(int p=0; p<(int)big.m_x.size(); ++p) {
                    m_x[p][count] = big.m_x[p][i];
                }
                for(int p=0; p<(int)m_phys.size(); ++p) {
                    m_phys[p][count] = big.m_phys[fm[p]][i];
                }
                ++count;
            }
        }
    } else if(Ns.size()==3) {
        int count = 0;
        int N01 = big.m_N[0] * big.m_N[1];
        int kstart = Ns[2] * N01;
        int kmax = Ne[2] * N01;
        int kskip = skip[2] * N01;
        for(int k=kstart; k<=kmax; k+=kskip) {
            int jstart = Ns[1] * big.m_N[0];
            int jmax = Ne[1] * big.m_N[0];
            int jskip = skip[1] * big.m_N[0];
            for(int j=jstart; j<=jmax; j+=jskip) {
                int imax = k + j + Ne[0];
                for(int i=Ns[0]+j + k; i<=imax; i+=skip[0]) {
                    for(int p=0; p<(int)big.m_x.size(); ++p) {
                        m_x[p][count] = big.m_x[p][i];
                    }
                    for(int p=0; p<(int)m_phys.size(); ++p) {
                        m_phys[p][count] = big.m_phys[fm[p]][i];
                    }
                    ++count;
                }
            }
        }
    } else {
        printf("error unsupported dimension %d\n", (int)Ns.size());
        return 0;
    }
    UpdateVelocityDimension();
    return m_Np;
}

void StructuredData::clear() {
    m_x.clear();
    m_phys.clear();
    m_vars.clear();
    m_N.clear();
    m_dx.clear();
    m_Np = 0;
    m_axis = CoordSystem();
    m_velocityDim = -1;
}

int StructuredData::Smoothing(double sigma, std::vector<int> &field, bool inplace) {
    std::vector<std::vector<double> > data;
    for(int i=0; i<(int)field.size(); ++i) {
        if(field[i] < 0 || field[i] >= (int)m_phys.size()) {
            printf("error: illegal field index %d in Smoothing\n", field[i]);
            return -1;
        }
        data.push_back(m_phys[field[i]]);
    }
    Smoothing(sigma, data);
    if(!inplace) {
        for(int i=0; i<(int)field.size(); ++i) {
            std::string var("S(");
            var += m_vars[(int)m_x.size() + field[i]] + ")";
            m_vars.push_back(var);
            m_phys.push_back(data[i]);
        }
    } else {
        for(int i=0; i<(int)field.size(); ++i) {
            m_phys[field[i]] = data[i];
        }
    }
    return field.size() * m_Np;
}

int StructuredData::Diff(std::vector<int > &field, int dir, int order) {
    std::vector<std::vector<double> > u;
    std::vector<std::vector<double> > du;
    for(int i=0; i<(int)field.size(); ++i) {
        if(field[i] < 0 || field[i] >= (int)m_phys.size()) {
            printf("error: illegal field index %d in Diff\n", field[i]);
            return -1;
        }
        u.push_back(m_phys[field[i]]);
        du.push_back(m_phys[field[i]]);
    }
    Diff(u, du, dir, order);
    for(int i=0; i<(int)field.size(); ++i) {
        std::string var = m_vars[(int)m_x.size() + field[i]] + "_";
        var += 'x' + dir;
        m_vars.push_back(var);
        m_phys.push_back(du[i]);
    }
    return field.size() * m_Np;
}

int StructuredData::MaskBoundary(double sigma, std::vector<int> &field, std::map<int, double> def) {
    std::vector<int> numbers(3, -1);
    std::vector<int> index(3);
    for(int i=0; i<3; ++i) {
        if(m_N[i]>1) {
            numbers[i] = myRound<double>(sigma/m_dx[i]);
        }
    }
    for(int i=0; i<m_Np; ++i) {
        invIndex(m_N, i, index);
        for(int k=0; k<3; ++k) {
            if(m_N[k]==1) continue;
            if(index[k]<numbers[k] || m_N[k]-1-index[k]<numbers[k]) {
                for(auto f=field.begin(); f!=field.end(); ++f) {
                    m_phys[*f][i] = def[*f];
                }
                break;
            }
        }
    }
    return field.size() * m_Np;
}

/***
 * volume integral of data over the whole domain, using rectangle rule
***/
double StructuredData::Integrate(const std::vector<double> &data) {
    double sum = 0.;
    for(size_t j=0; j<data.size();++j) {
        sum += data[j];
    }
    for(size_t j=0; j<m_dx.size(); ++j) {
        if(m_N[j]==1) continue;
        sum *= m_dx[j];
    }
    return sum;
}
