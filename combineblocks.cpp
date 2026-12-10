#include "CombineBlocks.h"
#include <iostream>
#include <sstream>
#include <stdexcept>

template<typename T> std::vector<T> list(std::string text, size_t n) {
    for (char &c:text) if (c==',') c=' ';
    std::istringstream in(text);
    std::vector<T> values(n);
    for (T &v:values) if (!(in>>v)) throw std::runtime_error("invalid numeric list: " + text);
    std::string rest;
    if (in>>rest) throw std::runtime_error("too many values: " + text);
    return values;
}
void help() {
    std::cout << "Usage: CombineBlocks PARAMETER_FILE FLOW_PREFIX [options]\n"
        << "  --output FILE.plt          default: FLOW_PREFIX_combined.plt\n"
        << "  --N Nx,Ny,Nz              target point counts (default: finest spacing)\n"
        << "  --range x0,Lx,y0,Ly,z0,Lz default: full computational domain\n"
        << "  --sigma LENGTH            one Gaussian pass on p,u,v,w (default: 0)\n"
        << "  --order 2|4|6|8           derivative accuracy (default: 2)\n"
        << "Periodic axes may extend arbitrarily; other axes must remain in domain.\n"
        << "Output: float64 x,y,z,p,u,v,w,W_x,W_y,W_z,Q in one ordered zone.\n";
}
int main(int argc,char **argv) {
    try {
        if (argc==2 && std::string(argv[1])=="--help") {help(); return 0;}
        if (argc<3) {help(); return 1;}
        CombineBlocks::Options options;
        std::string output=std::string(argv[2])+"_combined.plt";
        for (int i=3;i<argc;++i) {
            std::string key=argv[i];
            std::string value;
            const size_t equals=key.find('=');
            if (equals!=std::string::npos) {
                value=key.substr(equals+1);
                key.resize(equals);
            } else {
                if (i+1>=argc) throw std::runtime_error("missing value for " + key);
                value=argv[++i];
            }
            if (key=="--output") output=value;
            else if (key=="--N") options.N=list<int>(value,3);
            else if (key=="--range") options.range=list<double>(value,6);
            else if (key=="--sigma") options.sigma=list<double>(value,1)[0];
            else if (key=="--order") options.order=list<int>(value,1)[0];
            else throw std::runtime_error("unknown option " + key);
        }
        CombineBlocks blocks(argv[1],argv[2]);
        blocks.PrintTopology();
        blocks.Write(output,options);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
