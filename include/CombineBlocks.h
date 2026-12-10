#ifndef COMBINEBLOCKS_H
#define COMBINEBLOCKS_H

#include "IncFlow.h"
#include <array>
#include <string>
#include <vector>

// FSILBM3D Flow*_bNNN -> one uniform, double precision Tecplot zone.
// All coordinates/fields retain the units stored by FSILBM3D.
class CombineBlocks {
public:
    struct Options {
        std::vector<int> N;             // empty: finest spacing over range
        std::vector<double> range;      // empty: full domain; x0,Lx,y0,Ly,z0,Lz
        double sigma = 0.;              // physical Gaussian standard deviation
        int order = 2;                  // first derivative accuracy: 2,4,6,8
    };
    CombineBlocks(const std::string &parameters, const std::string &prefix);
    void Interpolate(IncFlow &result, const Options &options) const;
    void Write(const std::string &filename, const Options &options) const;
    std::vector<double> GetRange() const;
    void PrintTopology() const;

private:
    struct Block {
        int id = 0, parent = -1, offset = 0, output = 0;
        double h = 0.;
        std::array<int,3> n;
        std::array<int,6> bc;
        std::array<double,3> lo, hi;
        std::array<bool,3> periodic;
        std::vector<std::vector<double>> data; // p,u,v,w; x fastest
    };
    std::vector<Block> blocks_;
    std::vector<int> fineFirst_;
    std::array<double,3> lo_, hi_;
    std::array<bool,3> periodic_;
    void ReadParameters(const std::string &filename);
    void BuildTopology();
    void ReadFields(const std::string &prefix);
    void Synchronize();
    std::array<double,4> Sample(std::array<double,3> point) const;
    static bool Contains(const Block &b, const std::array<double,3> &point);
    static std::array<double,4> SampleBlock(const Block &b, std::array<double,3> point);
};
#endif
