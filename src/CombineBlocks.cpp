#include "CombineBlocks.h"
#include "FileIO.h"
#include <algorithm>
#include <cctype>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace {
const double tol = 1.e-9;
void require(bool valid, const std::string &message) {
    if (!valid) throw std::runtime_error("CombineBlocks: " + message);
}
size_t count(const std::array<int,3> &n) {
    size_t total = 1;
    for (int v : n) {
        require(v > 0 && total <= static_cast<size_t>(INT_MAX) / v,
                "grid dimensions must be positive and total points <= INT_MAX");
        total *= v;
    }
    return total;
}
size_t index(const std::array<int,3> &n, int i, int j, int k) {
    return i + static_cast<size_t>(n[0]) * (j + static_cast<size_t>(n[1]) * k);
}
double wrap(double x, double lo, double length) {
    double v = std::fmod(x - lo, length);
    if (v < 0.) v += length;
    return lo + v;
}
std::string next(std::istream &in) {
    std::string line;
    while (std::getline(in, line)) {
        const size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first]=='#' || line[first]=='!' || line[first]=='=') continue;
        for (char &c : line) {
            if (c==',') c=' ';
            if (c=='D' || c=='d') c='e'; // Fortran double exponents in numeric rows
        }
        return line;
    }
    throw std::runtime_error("CombineBlocks: unexpected end of FluidBlocks section");
}
template<typename T, size_t S> void row(std::istream &in, std::array<T,S> &values) {
    std::istringstream line(next(in));
    for (T &v : values) require(static_cast<bool>(line >> v), "invalid FluidBlocks row");
}
template<typename T> void read(std::istream &in, T *p, size_t n) {
    require(static_cast<bool>(in.read(reinterpret_cast<char*>(p), n*sizeof(T))), "truncated block file");
}
}

CombineBlocks::CombineBlocks(const std::string &parameters, const std::string &prefix) {
    ReadParameters(parameters);
    BuildTopology();
    ReadFields(prefix);
    Synchronize();
}

void CombineBlocks::ReadParameters(const std::string &filename) {
    std::ifstream in(filename);
    require(in.is_open(), "cannot open parameter file " + filename);
    std::string line, word;
    bool found = false;
    while (std::getline(in,line)) {
        std::istringstream words(line);
        words >> word;
        std::transform(word.begin(), word.end(), word.begin(), [](unsigned char c){return std::tolower(c);});
        if (word=="fluidblocks") { found=true; break; }
    }
    require(found, "missing FluidBlocks section");
    std::array<int,1> number;
    row(in,number);
    require(number[0]>0 && number[0]<=999, "expected 1..999 blocks");
    for (int b=0; b<number[0]; ++b) {
        Block block;
        std::array<int,4> meta;
        std::array<double,4> geom;
        std::array<double,10> params;
        row(in,meta); row(in,block.n); row(in,geom); row(in,block.bc); row(in,params);
        block.id=meta[0]; block.offset=meta[2]; block.output=meta[3]; block.h=geom[0];
        require(block.id>0 && block.id<=999, "block ID must be 1..999");
        for (const Block &old : blocks_) require(old.id!=block.id, "duplicate block ID");
        count(block.n);
        require(std::isfinite(block.h) && block.h>0., "invalid block spacing");
        // Cropped output omits interface/boundary nodes. Falling back to covered
        // coarse values would silently use invalid data; require complete blocks.
        require(block.offset==0, "offsetOutput must be 0: cropped blocks omit required interface/boundary data");
        require(block.output>0 && block.output!=2, "each block must output instantaneous Flow data (outputtype 1 or >=3)");
        for (int d=0; d<3; ++d) {
            block.lo[d]=geom[d+1];
            require(std::isfinite(block.lo[d]), "non-finite block origin");
            bool left=block.bc[2*d]==301, right=block.bc[2*d+1]==301;
            require(left==right, "periodic boundaries must occur in pairs");
            block.periodic[d]=left;
            block.hi[d]=block.lo[d]+block.h*(block.n[d]-1+(left?1:0));
            require(std::isfinite(block.hi[d]), "non-finite block extent");
        }
        blocks_.push_back(block);
    }
}

void CombineBlocks::BuildTopology() {
    // Same geometric rules as FSILBM3D CompareBlocks/build_block_tree:
    // nested boxes, plus BCfluid(0)/BCfluid_father(1) overlapping extensions.
    // Implemented in C++ without solver communication/distribution arrays.
    auto containsBox = [](const Block &parent, const Block &child) {
        auto low=child.lo, high=child.hi;
        if (std::count(child.bc.begin(),child.bc.end(),0)==1) {
            for (int d=0; d<3; ++d) {
                if (child.bc[2*d]==0 && parent.bc[2*d+1]==1 &&
                    std::abs(parent.hi[d]-child.lo[d]-parent.h)<tol*parent.h)
                    high[d]=low[d];
                if (child.bc[2*d+1]==0 && parent.bc[2*d]==1 &&
                    std::abs(child.hi[d]-parent.lo[d]-parent.h)<tol*parent.h)
                    low[d]=high[d];
            }
        }
        for (int d=0; d<3; ++d)
            if (low[d]<parent.lo[d]-tol*parent.h || high[d]>parent.hi[d]+tol*parent.h) return false;
        return true;
    };
    int root=-1;
    for (size_t s=0; s<blocks_.size(); ++s) {
        Block &child=blocks_[s];
        for (size_t f=0; f<blocks_.size(); ++f) {
            const Block &parent=blocks_[f];
            if (parent.h>child.h*(1.+tol) && containsBox(parent,child) &&
                (child.parent<0 || parent.h<blocks_[child.parent].h)) child.parent=f;
        }
        if (child.parent<0) {
            require(root<0, "topology must have one root; blocks are disconnected or partially overlap without matching 0/1 boundaries");
            root=s;
        } else {
            const Block &parent=blocks_[child.parent];
            require(std::abs(parent.h/child.h-2.)<tol, "parent/child spacing ratio must be 2");
            for (int d=0; d<3; ++d) {
                double a=(child.lo[d]-parent.lo[d])/parent.h;
                double z=(child.hi[d]-parent.lo[d])/parent.h;
                require(std::abs(a-std::round(a))<tol && std::abs(z-std::round(z))<tol,
                        "fine block endpoints must align with coarse nodes");
            }
        }
    }
    require(root>=0,"missing root block");
    lo_=blocks_[root].lo; hi_=blocks_[root].hi; periodic_=blocks_[root].periodic;
    for (const Block &b : blocks_) {
        for (int d=0; d<3; ++d) {
            if (periodic_[d]) {
                require(b.lo[d]>=lo_[d]-tol*b.h && b.hi[d]<=hi_[d]+tol*b.h,
                        "block extends beyond root periodic interval");
            } else {
                require(!b.periodic[d], "child periodic axis requires a periodic root axis");
                lo_[d]=std::min(lo_[d],b.lo[d]); hi_[d]=std::max(hi_[d],b.hi[d]);
            }
            if (b.periodic[d]) require(std::abs(b.lo[d]-lo_[d])<tol*b.h &&
                std::abs(b.hi[d]-hi_[d])<tol*b.h,"periodic blocks must span the full root period");
        }
    }
    // Reject ambiguous same-resolution volume overlaps (shared faces are OK).
    for (size_t i=0;i<blocks_.size();++i) for (size_t j=i+1;j<blocks_.size();++j) {
        if (std::abs(blocks_[i].h-blocks_[j].h)>tol*blocks_[i].h) continue;
        bool overlap=true;
        for (int d=0;d<3;++d) if (std::min(blocks_[i].hi[d],blocks_[j].hi[d])-
            std::max(blocks_[i].lo[d],blocks_[j].lo[d])<=tol*blocks_[i].h) overlap=false;
        require(!overlap,"ambiguous overlapping blocks at the same resolution");
    }
    fineFirst_.resize(blocks_.size());
    std::iota(fineFirst_.begin(),fineFirst_.end(),0);
    std::stable_sort(fineFirst_.begin(),fineFirst_.end(),[this](int a,int b){
        if (blocks_[a].h!=blocks_[b].h) return blocks_[a].h<blocks_[b].h;
        return blocks_[a].id<blocks_[b].id;
    });
}

void CombineBlocks::ReadFields(const std::string &prefix) {
    static_assert(sizeof(float)==4 && sizeof(double)==8,"requires IEEE-sized floating point");
    for (Block &b : blocks_) {
        std::ostringstream name;
        name << prefix << "_b" << std::setw(3) << std::setfill('0') << b.id;
        std::ifstream in(name.str(),std::ios::binary);
        require(in.is_open(),"cannot open " + name.str());
        const size_t np=count(b.n);
        in.seekg(0,std::ios::end);
        require(in.tellg()==static_cast<std::streamoff>(48+16*np), "unexpected file size (expected 4 float32 fields): " + name.str());
        in.seekg(0);
        std::int32_t meta[4]; double geom[4];
        read(in,meta,4); read(in,geom,4);
        require(meta[3]==b.id,"block ID mismatch: " + name.str());
        for (int d=0; d<3; ++d) require(meta[d]==b.n[d] && std::isfinite(geom[d]) &&
            std::abs(geom[d]-b.lo[d])<tol*b.h,"block dimensions/origin disagree with parameters: " + name.str());
        require(std::isfinite(geom[3]) && std::abs(geom[3]-b.h)<tol*b.h,"block spacing mismatch");
        b.data.resize(4,std::vector<double>(np));
        std::vector<float> raw(np);
        for (int f=0; f<4; ++f) {
            read(in,raw.data(),np);
            for (int i=0;i<b.n[0];++i) for (int j=0;j<b.n[1];++j) for (int k=0;k<b.n[2];++k) {
                float v=raw[k+static_cast<size_t>(b.n[2])*(j+static_cast<size_t>(b.n[1])*i)];
                b.data[f][index(b.n,i,j,k)]=v;
            }
        }
    }
}

bool CombineBlocks::Contains(const Block &b, const std::array<double,3> &p) {
    for (int d=0;d<3;++d) if (p[d]<b.lo[d]-tol*b.h || p[d]>b.hi[d]+tol*b.h) return false;
    return true;
}

std::array<double,4> CombineBlocks::SampleBlock(const Block &b, std::array<double,3> p) {
    std::array<int,3> a,c;
    std::array<double,3> t;
    for (int d=0;d<3;++d) {
        if (b.periodic[d]) p[d]=wrap(p[d],b.lo[d],b.hi[d]-b.lo[d]);
        double q=(p[d]-b.lo[d])/b.h;
        if (b.n[d]==1) { a[d]=c[d]=0; t[d]=0.; continue; }
        q=std::max(0.,q);
        if (!b.periodic[d]) q=std::min(q,double(b.n[d]-1));
        a[d]=std::min(int(std::floor(q)),b.n[d]-1);
        c[d]=a[d]+1;
        t[d]=q-a[d];
        if (c[d]==b.n[d]) {
            if (b.periodic[d]) c[d]=0;
            else { c[d]=a[d]; t[d]=0.; }
        }
    }
    std::array<double,4> value{{0.,0.,0.,0.}};
    for (int k=0;k<2;++k) for (int j=0;j<2;++j) for (int i=0;i<2;++i) {
        double w=(i?t[0]:1.-t[0])*(j?t[1]:1.-t[1])*(k?t[2]:1.-t[2]);
        if (w==0.) continue;
        size_t id=index(b.n,i?c[0]:a[0],j?c[1]:a[1],k?c[2]:a[2]);
        for (int f=0;f<4;++f) value[f]+=w*b.data[f][id];
    }
    return value;
}

void CombineBlocks::Synchronize() {
    // Restrict coincident samples from fine to coarse, bottom-up. Besides the
    // interface faces this repairs covered interior nodes, so every coarse
    // interpolation stencil touching a fine region has consistent corner data.
    for (int fi : fineFirst_) {
        const Block &fine=blocks_[fi];
        for (Block &coarse : blocks_) {
            if (coarse.h<=fine.h*(1.+tol)) continue;
            for (int k=0;k<coarse.n[2];++k) for (int j=0;j<coarse.n[1];++j) for (int i=0;i<coarse.n[0];++i) {
                std::array<double,3> p{{coarse.lo[0]+i*coarse.h,coarse.lo[1]+j*coarse.h,coarse.lo[2]+k*coarse.h}};
                if (!Contains(fine,p)) continue;
                auto v=SampleBlock(fine,p);
                const size_t id=index(coarse.n,i,j,k);
                for (int f=0;f<4;++f) coarse.data[f][id]=v[f];
            }
        }
    }
}

std::array<double,4> CombineBlocks::Sample(std::array<double,3> p) const {
    for (int d=0;d<3;++d) {
        require(std::isfinite(p[d]),"non-finite interpolation coordinate");
        if (periodic_[d]) p[d]=wrap(p[d],lo_[d],hi_[d]-lo_[d]);
        else require(p[d]>=lo_[d]-tol && p[d]<=hi_[d]+tol,"target point outside non-periodic domain");
    }
    for (int b : fineFirst_) if (Contains(blocks_[b],p)) {
        auto value=SampleBlock(blocks_[b],p);
        for (double v : value) require(std::isfinite(v),"non-finite value in selected interpolation stencil");
        return value;
    }
    throw std::runtime_error("CombineBlocks: target point lies in a gap between blocks");
}

std::vector<double> CombineBlocks::GetRange() const {
    return {lo_[0],hi_[0]-lo_[0],lo_[1],hi_[1]-lo_[1],lo_[2],hi_[2]-lo_[2]};
}

void CombineBlocks::PrintTopology() const {
    for (const Block &b : blocks_) std::cout << "Block " << b.id << ": parent="
        << (b.parent<0?0:blocks_[b.parent].id) << ", dh=" << b.h << ", N="
        << b.n[0] << ',' << b.n[1] << ',' << b.n[2] << '\n';
}

void CombineBlocks::Interpolate(IncFlow &result, const Options &options) const {
    require(std::isfinite(options.sigma) && options.sigma>=0.,"sigma must be finite and nonnegative");
    require(options.order==2 || options.order==4 || options.order==6 || options.order==8,"order must be 2,4,6,8");
    const auto range=options.range.empty()?GetRange():options.range;
    require(range.size()==6,"range must contain x0,Lx,y0,Ly,z0,Lz");
    require(options.N.empty() || options.N.size()==3,"N must contain three point counts");
    std::array<int,3> n, padded, halo;
    std::vector<double> prange=range;
    for (int d=0;d<3;++d) {
        double start=range[2*d], length=range[2*d+1];
        require(std::isfinite(start) && std::isfinite(length) && length>=0. && std::isfinite(start+length),"invalid target range");
        if (!periodic_[d]) require(start>=lo_[d]-tol && start+length<=hi_[d]+tol,"range exceeds non-periodic domain boundary");
        double intervals=length/blocks_[fineFirst_[0]].h;
        require(!options.N.empty() || intervals<INT_MAX-1.,"default target grid too large; supply --N");
        n[d]=options.N.empty() ? (length==0.?1:static_cast<int>(std::ceil(intervals-tol))+1) : options.N[d];
        require(n[d]>0 && (length==0. ? n[d]==1 : n[d]>1),"use N=1 exactly for zero-length target axes");
        double dx=n[d]>1?length/(n[d]-1):1.;
        // Periodic halos are sampled from the source, not wrapped over the
        // requested output window (which need not be one whole period).
        double width=std::floor(options.sigma/dx+0.5)*5.+options.order/2;
        require(std::isfinite(width) && width<(INT_MAX-n[d])/2.,"filter halo too large");
        halo[d]=periodic_[d] && n[d]>1 ? static_cast<int>(width) : 0;
        padded[d]=n[d]+2*halo[d];
        prange[2*d]-=halo[d]*dx;
        prange[2*d+1]+=2*halo[d]*dx;
    }
    count(n); count(padded);
    IncFlow work(std::vector<int>(padded.begin(),padded.end()),prange);
    std::vector<std::vector<double>> fields(4,std::vector<double>(work.GetTotPoints()));
    for (int p=0;p<work.GetTotPoints();++p) {
        auto v=Sample({{work.GetCoordValue(0,p),work.GetCoordValue(1,p),work.GetCoordValue(2,p)}});
        for (int f=0;f<4;++f) fields[f][p]=v[f];
    }
    const std::vector<std::string> names{"p","u","v","w"};
    for (int f=0;f<4;++f) work.AddPhysics(names[f],fields[f]);
    fields.clear();
    if (options.sigma>0.) {
        std::vector<int> selected{0,1,2,3};
        work.Smoothing(options.sigma,selected,true);
    }
    work.CalculateVorticity3D(options.order);
    // Rebuild the grid explicitly to preserve spacing after halo removal;
    // emit exactly p,u,v,w,W_x,W_y,W_z,Q (no Delta).
    result.clear();
    IncFlow target(std::vector<int>(n.begin(),n.end()),range);
    result=target;
    for (int f=0;f<8;++f) {
        std::vector<double> data(count(n));
        for (int k=0;k<n[2];++k) for (int j=0;j<n[1];++j) for (int i=0;i<n[0];++i)
            data[index(n,i,j,k)]=work.GetPhysValue(f,index(padded,i+halo[0],j+halo[1],k+halo[2]));
        result.AddPhysics(work.GetPhysVarName(f),data);
    }
}

void CombineBlocks::Write(const std::string &filename, const Options &options) const {
    require(filename.size()>=4 && filename.substr(filename.size()-4)==".plt","output must end with .plt");
    IncFlow result;
    Interpolate(result,options);
    std::vector<std::string> names{"x","y","z"};
    std::vector<std::vector<double>> data;
    for (int d=0;d<3;++d) data.push_back(result.GetCoord(d));
    for (int f=0;f<result.GetNumPhys();++f) {
        names.push_back(result.GetPhysVarName(f)); data.push_back(result.GetPhys(f));
    }
    require(OutputTec360_binary(filename,names,result.GetN(),data,1)==0,"cannot write " + filename);
    std::cout << "Wrote " << filename << " (one zone, float64, " << result.GetTotPoints() << " points)\n";
}
