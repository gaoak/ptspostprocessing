#include<iostream>
#include<iomanip>
#include<fstream>
#include<string>
#include<vector>
#include<map>
#include<cmath>
#include<cstdio>
#include<algorithm>
#include "Dataprocessing.h"
#include "Util.h"
#include "StructuredData.h"
#include "IncFlow.h"
#include "LineData.h"
#include "UtilGraph.h"

using namespace std;

static int g_failures = 0;

static void Check(bool ok, const char * name, double value = 0.) {
    printf("%-48s %s (value=%g)\n", name, ok ? "pass" : "FAIL", value);
    if(!ok) {
        ++g_failures;
    }
}

static void CheckClose(double a, double b, double tol, const char * name) {
    Check(fabs(a-b) <= tol, name, a);
}

static void test_index();
static void test_weights();
static void test_fft();
static void test_coordsystem();
static void test_structuredData();
static void test_singletons();
static void test_subdomain();
static void test_interpolation();
static void test_fileio();
static void test_line();
static void test_vorticity();
static void test_utilgraph();

static double func_linear(std::vector<double> p) {
    return p[0] * p[1] * p[2];
}
static double func_one(std::vector<double> p) {
    (void)p;
    return 1.;
}
static double func_wave(std::vector<double> p) {
    return sin(8. * M_PI * p[0]);
}
static double func_xy(std::vector<double> p) {
    return p[0] + p[1];
}
static double func_xz(std::vector<double> p) {
    return p[0] + p[2];
}
static double func_yz(std::vector<double> p) {
    return p[1] + p[2];
}
static double func_uminusy(std::vector<double> p) {
    return -p[1];
}
static double func_x(std::vector<double> p) {
    return p[0];
}
static double func_y(std::vector<double> p) {
    return p[1];
}
static double func_z(std::vector<double> p) {
    return p[2];
}
static double func_zero(std::vector<double> p) {
    (void)p;
    return 0.;
}
static double func_uminusz(std::vector<double> p) {
    return -p[2];
}

static void test_index() {
    std::vector<std::vector<int> > grids = {
        {4,2,3}, {2,1,3}, {1,2,3}, {1,2,1}, {4,2,1}, {1,1,1}
    };
    int bad = 0;
    for(size_t g=0; g<grids.size(); ++g) {
        const std::vector<int> &N = grids[g];
        int Np = 1;
        for(size_t i=0; i<N.size(); ++i) {
            Np *= N[i];
        }
        std::vector<int> ind(N.size(), 0);
        for(int i=0; i<Np; ++i) {
            invIndex(N, i, ind);
            int check = Index(N, ind);
            if(check != i) {
                ++bad;
            }
        }
    }
    Check(bad == 0, "index/invIndex round trip", bad);
}

static void test_weights() {
    KernelSmooth ker;
    double sum = 0.;
    int outside = ker.GetIMax() + 1;
    CheckClose(ker.GW(outside, outside), 0., 0., "kernel clamps padding before lookup");
    const int padding = 6;
    for(int i=-padding; i<=padding; ++i) {
        sum += ker.GW(i, padding);
    }
    CheckClose(sum, 1., 1e-14, "kernel weights sum to 1");
    CheckClose(ker.GW(100, padding), 0., 0., "kernel out of range returns 0");
}

static void test_fft() {
    const int N = 8;
    const double Tlen = 2. * M_PI;
    std::vector<double> data(N), spectral(N), beta(N);
    for(int i=0; i<N; ++i) {
        double t = i * 2. * M_PI / N;
        data[i] = 2. + sin(t) + 0.5*cos(3.*t) + sin(3.*t);
    }
    Check(doRealFFT(data.data(), spectral.data(), beta.data(), Tlen, N) == 0,
          "doRealFFT returns success");
    CheckClose(spectral[0], 2., 1e-12, "doRealFFT DC coefficient");
    CheckClose(spectral[3], 1., 1e-12, "doRealFFT sin(1) coefficient");
    CheckClose(spectral[6], 0.5, 1e-12, "doRealFFT cos(3) coefficient");
    CheckClose(spectral[7], 1., 1e-12, "doRealFFT sin(3) coefficient");
    CheckClose(beta[1], 4., 1e-12, "doRealFFT Nyquist frequency");
    CheckClose(beta[6], 3., 1e-12, "doRealFFT cos(3) frequency");
    Check(doRealFFT(data.data(), spectral.data(), beta.data(), Tlen, N+1) < 0,
          "doRealFFT rejects odd Nfft");

    // One-sided power spectral: constant signal.
    std::vector<double> constData(N, 1.);
    std::vector<double> psd(N/2+1), freq(N/2+1);
    Check(getRealPowerSpectral(constData.data(), psd.data(), freq.data(),
                               Tlen, N) == 0, "getRealPowerSpectral returns success");
    CheckClose(psd[0], Tlen, 1e-12, "PSD DC of constant signal");
    CheckClose(psd[1], 0., 1e-12, "PSD non-DC of constant signal");
    CheckClose(freq[1], 1., 1e-12, "PSD frequency bin 1");

    // Nyquist term of a (-1)^n signal should not be halved.
    std::vector<double> nyq(N), psdNyq(N/2+1), freqNyq(N/2+1);
    for(int i=0; i<N; ++i) {
        nyq[i] = (i % 2 == 0) ? 1. : -1.;
    }
    getRealPowerSpectral(nyq.data(), psdNyq.data(), freqNyq.data(), Tlen, N);
    CheckClose(psdNyq[N/2], Tlen, 1e-12, "PSD Nyquist term");
}

static void test_coordsystem() {
    // Orthogonal rotated basis.
    std::vector<double> origin = {0.1, -0.2, 0.3};
    std::vector<std::vector<double> > axis = {
        {1., 1., 0.}, {-1., 1., 0.}, {0., 0., 1.}
    };
    CoordSystem cs(origin, axis);
    std::vector<double> comp = {0.7, -0.4, 1.3};
    std::vector<double> phys = comp;
    cs.ToPhysCoord(phys);
    cs.ToCompCoord(phys);
    bool ok = true;
    for(int i=0; i<3; ++i) {
        ok = ok && fabs(phys[i] - comp[i]) < 1e-12;
    }
    Check(ok, "CoordSystem orthogonal round trip");

    // Non-orthogonal basis: ToCompCoord must invert the basis matrix.
    std::vector<std::vector<double> > axis2 = {
        {1., 1., 0.}, {-1., 1., 1.}, {1., 0., 1.}
    };
    CoordSystem cs2(origin, axis2);
    std::vector<double> comp2 = {0.3, -0.2, 0.5};
    std::vector<double> phys2 = comp2;
    cs2.ToPhysCoord(phys2);
    cs2.ToCompCoord(phys2);
    ok = true;
    for(int i=0; i<3; ++i) {
        ok = ok && fabs(phys2[i] - comp2[i]) < 1e-12;
    }
    Check(ok, "CoordSystem non-orthogonal round trip");
}

static void test_structuredData() {
    std::vector<int> N = {17, 17, 17};
    std::vector<double> range = {-0.5, 2., -0.5, 2., 0., 5.5};
    StructuredData sdata(N, range);
    int idx0 = Index(N, {0, 0, 0});
    int idx1 = Index(N, {16, 16, 16});
    int center = Index(N, {8, 8, 8});
    CheckClose(sdata.GetCoordValue(0, idx0), -0.5, 1e-12, "grid origin x");
    CheckClose(sdata.GetCoordValue(1, idx0), -0.5, 1e-12, "grid origin y");
    CheckClose(sdata.GetCoordValue(2, idx0), 0., 1e-12, "grid origin z");
    CheckClose(sdata.GetCoordValue(0, idx1), 1.5, 1e-12, "grid end x");
    CheckClose(sdata.GetCoordValue(1, idx1), 1.5, 1e-12, "grid end y");
    CheckClose(sdata.GetCoordValue(2, idx1), 5.5, 1e-12, "grid end z");

    sdata.AddPhysics("linear", func_linear);
    sdata.AddPhysics("one", func_one);
    double xc = sdata.GetCoordValue(0, center);
    double yc = sdata.GetCoordValue(1, center);
    double zc = sdata.GetCoordValue(2, center);
    CheckClose(sdata.GetPhysValue(0, center), xc*yc*zc, 1e-12,
               "AddPhysics function value");

    StructuredData copy = sdata;
    copy.RemovePhysics(0);
    Check(copy.GetNumPhys() == 1, "RemovePhysics count");
    Check(copy.GetPhysVarName(0) == "one", "RemovePhysics keeps correct name");
    Check(copy.GetCoordID("x") == 0, "RemovePhysics keeps coordinate names");

    std::vector<int> field = {1};
    double before = sdata.GetPhysNorm(1, 2);
    sdata.Smoothing(0.2, field, true);
    double after = sdata.GetPhysNorm(1, 2);
    CheckClose(after, before, 1e-12, "Smoothing preserves constant field");

    std::vector<int> oneField = {1};
    sdata.Smoothing(0., oneField, false);
    Check(sdata.GetPhysID("S(one)") >= 0, "Smoothing non-inplace variable name");

    // Smoothing on a 1-D (singleton y/z) grid should reduce variance.
    StructuredData line({65, 1, 1}, {-0.5, 2., 0., 0., 0., 0.});
    line.AddPhysics("wave", func_wave);
    double waveBefore = line.GetPhysNorm(0, 2);
    std::vector<int> waveField = {0};
    line.Smoothing(0.05, waveField, true);
    double waveAfter = line.GetPhysNorm(0, 2);
    Check(waveAfter < waveBefore, "Smoothing reduces wave variance");

    field = {0};
    sdata.Diff(field, 0, 4);
    int did = sdata.GetPhysID("linear_x");
    Check(did >= 0, "Diff variable name");
    if(did >= 0) {
        CheckClose(sdata.GetPhysValue(did, center), yc*zc, 1e-10,
                   "Diff of x*y*z with respect to x");
    }
    std::map<int, double> def = {{0, 0.}};
    field = {0};
    double centerLinear = sdata.GetPhysValue(0, center);
    sdata.MaskBoundary(0.1, field, def);
    CheckClose(sdata.GetPhysValue(0, Index(N, {0, 8, 8})), 0., 1e-14,
               "MaskBoundary masks boundary");
    CheckClose(sdata.GetPhysValue(0, center), centerLinear, 1e-12,
               "MaskBoundary keeps interior");
}

static void test_singletons() {
    // 2-D XY plane: N = {nx, ny, 1}
    StructuredData xy({9, 9, 1}, {-0.5, 1., -0.5, 1., 0., 0.});
    xy.AddPhysics("xy", func_xy);
    xy.ResetAxis();
    double x = -0.5 + 0.125 * 2.5;
    double y = -0.5 + 0.125 * 3.5;
    std::map<int, double> field = {{0, 0.}};
    std::map<int, double> value;
    Check(xy.InterpolatePoint({x, y, 0.}, field, value) > 0,
          "XY interpolation succeeds");
    CheckClose(value[0], x + y, 1e-12, "XY interpolation value");

    // 2-D XZ plane: N = {nx, 1, nz}
    StructuredData xz({9, 1, 9}, {-0.5, 1., 0., 0., 0., 1.});
    xz.AddPhysics("xz", func_xz);
    xz.ResetAxis();
    double z = 0.125 * 4.5;
    x = -0.5 + 0.125 * 2.5;
    Check(xz.InterpolatePoint({x, 0., z}, field, value) > 0,
          "XZ interpolation succeeds");
    CheckClose(value[0], x + z, 1e-12, "XZ interpolation value");

    // 2-D YZ plane: N = {1, ny, nz}
    StructuredData yz({1, 9, 9}, {0., 0., -0.5, 1., 0., 1.});
    yz.AddPhysics("yz", func_yz);
    yz.ResetAxis();
    y = -0.5 + 0.125 * 3.5;
    z = 0.125 * 4.5;
    Check(yz.InterpolatePoint({0., y, z}, field, value) > 0,
          "YZ interpolation succeeds");
    CheckClose(value[0], y + z, 1e-12, "YZ interpolation value");
}

static void test_subdomain() {
    std::vector<int> N = {9, 9, 9};
    std::vector<double> range = {-0.5, 2., -0.5, 2., 0., 5.5};
    StructuredData big(N, range);
    big.AddPhysics("linear", func_linear);
    std::map<int, double> field = {{0, 0.}};

    StructuredData sub;
    int r = sub.CopyAsSubDomain({2, 2, 2}, {8, 8, 8}, {2, 2, 2}, field, big);
    Check(r >= 0, "CopyAsSubDomain succeeds");
    std::vector<int> sN = sub.GetN();
    Check(sN.size() == 3 && sN[0] == 3 && sN[1] == 3 && sN[2] == 3,
          "CopyAsSubDomain divisible count");
    Check(sub.GetDetx() == std::vector<double>({0.5, 0.5, 1.375}),
          "CopyAsSubDomain scales grid spacing by stride");
    int b0 = Index(N, {2, 2, 2});
    CheckClose(sub.GetCoordValue(0, 0), big.GetCoordValue(0, b0), 1e-12,
               "CopyAsSubDomain origin x");
    CheckClose(sub.GetCoordValue(1, 0), big.GetCoordValue(1, b0), 1e-12,
               "CopyAsSubDomain origin y");
    CheckClose(sub.GetCoordValue(2, 0), big.GetCoordValue(2, b0), 1e-12,
               "CopyAsSubDomain origin z");
    CheckClose(sub.GetPhysValue(0, 0), big.GetPhysValue(0, b0), 1e-12,
               "CopyAsSubDomain first value");
    int subLast = Index(sN, {2, 2, 2});
    int b6 = Index(N, {6, 6, 6});
    CheckClose(sub.GetCoordValue(0, subLast), big.GetCoordValue(0, b6), 1e-12,
               "CopyAsSubDomain last coordinate");

    StructuredData single;
    r = single.CopyAsSubDomain({4, 4, 4}, {5, 5, 5}, {1, 1, 1}, field, big);
    Check(r >= 0 && single.GetTotPoints() == 1,
          "CopyAsSubDomain single point");
    int b4 = Index(N, {4, 4, 4});
    CheckClose(single.GetPhysValue(0, 0), big.GetPhysValue(0, b4), 1e-12,
               "CopyAsSubDomain single value");

    StructuredData nondiv;
    r = nondiv.CopyAsSubDomain({0, 0, 0}, {5, 5, 5}, {2, 2, 2}, field, big);
    sN = nondiv.GetN();
    Check(r >= 0 && sN[0] == 3 && sN[1] == 3 && sN[2] == 3,
          "CopyAsSubDomain non-divisible count");
    int last = Index(sN, {2, 2, 2});
    int bLast = Index(N, {4, 4, 4});
    CheckClose(nondiv.GetCoordValue(0, last), big.GetCoordValue(0, bLast), 1e-12,
               "CopyAsSubDomain last coordinate");

    StructuredData full;
    r = full.CopyAsSubDomain({0, 0, 0}, N, {1, 1, 1}, field, big);
    Check(r >= 0 && full.GetN() == N, "CopyAsSubDomain full grid");

    StructuredData bad;
    r = bad.CopyAsSubDomain({5, 5, 5}, {4, 4, 4}, {1, 1, 1}, field, big);
    Check(r < 0, "CopyAsSubDomain rejects invalid range");
    r = bad.CopyAsSubDomain({4, 4, 4}, {4, 4, 4}, {1, 1, 1}, field, big);
    Check(r < 0, "CopyAsSubDomain rejects empty range");
}

static void test_interpolation() {
    std::vector<int> N = {17, 17, 17};
    std::vector<double> range = {-0.5, 2., -0.5, 2., 0., 5.5};
    StructuredData origin(N, range);
    origin.AddPhysics("linear", func_linear);
    double dx = 2. / 16.;
    double dy = 2. / 16.;
    double dz = 5.5 / 16.;
    double x = -0.5 + dx * 3.3;
    double y = -0.5 + dy * 4.7;
    double z = dz * 5.2;
    std::map<int, double> field = {{0, 0.}};
    std::map<int, double> value;
    Check(origin.InterpolatePoint({x, y, z}, field, value) > 0,
          "InterpolatePoint succeeds");
    CheckClose(value[0], x*y*z, 1e-10, "InterpolatePoint linear field");

    Check(origin.InterpolatePoint({10., y, z}, field, value) == 0,
          "InterpolatePoint rejects outside point");
    CheckClose(value[0], 0., 0., "InterpolatePoint keeps default outside");

    StructuredData target(N, range);
    target.InterpolateFrom(origin, field);
    double maxDiff = 0.;
    for(int i=0; i<origin.GetTotPoints(); ++i) {
        maxDiff = std::max(maxDiff,
            fabs(target.GetPhysValue(0, i) - origin.GetPhysValue(0, i)));
    }
    Check(maxDiff < 1e-10, "InterpolateFrom reproduces grid values", maxDiff);
}

static void test_fileio() {
    std::vector<int> N = {9, 9, 9};
    std::vector<double> range = {-0.5, 2., -0.5, 2., 0., 5.5};
    StructuredData sdata(N, range);
    sdata.AddPhysics("linear", func_linear);
    sdata.AddPhysics("one", func_one);
    double n0 = sdata.GetPhysNorm(0, 2);
    double n1 = sdata.GetPhysNorm(1, 2);
    Check(sdata.OutputData("ptstest_out.plt", false) > 0, "write .plt");
    Check(sdata.OutputData("ptstest_out.csv", false) > 0, "write .csv");
    Check(sdata.OutputData("ptstest_out.dat", false) > 0, "write .dat");

    StructuredData in;
    int r = in.InputData("ptstest_out.plt", false);
    Check(r >= 0, "read .plt");
    Check(in.GetNumPhys() == 2, "read .plt physics count");
    Check(in.GetN() == N, "read .plt grid size");
    CheckClose(in.GetPhysNorm(0, 2), n0, 1e-4, "read .plt field 0 norm");
    CheckClose(in.GetPhysNorm(1, 2), n1, 1e-4, "read .plt field 1 norm");

    StructuredData inCsv(sdata.GetN(), sdata.GetRange());
    r = inCsv.InputData("ptstest_out.csv", false);
    Check(r >= 0, "read .csv");
    Check(inCsv.GetNumPhys() == 2, "read .csv physics count");
    CheckClose(inCsv.GetPhysNorm(0, 2), n0, 1e-12, "read .csv field 0 norm");
    CheckClose(inCsv.GetPhysNorm(1, 2), n1, 1e-12, "read .csv field 1 norm");

    StructuredData missing;
    Check(missing.InputData("ptstest_missing.plt", false) < 0,
          "missing file is rejected");

    std::ifstream plt("ptstest_out.plt", std::ios::binary);
    std::string bytes((std::istreambuf_iterator<char>(plt)), {});
    if(!bytes.empty()) {
        std::ofstream("ptstest_short.plt", std::ios::binary).write(bytes.data(), bytes.size()-1);
        Check(missing.InputData("ptstest_short.plt", false) < 0, "reject truncated field data");
        std::remove("ptstest_short.plt");
    }
    std::remove("ptstest_out.plt");
    std::remove("ptstest_out.csv");
    std::remove("ptstest_out.dat");
}

static void test_line() {
    {
        std::ofstream file("ptstest_line.txt");
        file << "variables = x,y,u\n";
        file << "0 0 1\n1 0 2\n2 0 3\n";
    }
    std::vector<std::string> vars = {"x", "y", "u"};
    LineData line;
    Check(line.InputData("ptstest_line.txt", vars, true) == 1,
          "LineData InputData");
    Check(line.GetTotPoints() == 3, "LineData point count");
    Check(line.GetPhysID("u") == 0, "LineData physics id");
    CheckClose(line.Integrate(line.GetPhys(0)), 8., 1e-12,
               "LineData closed integral");

    // Reloading must not duplicate variable names.
    Check(line.InputData("ptstest_line.txt", vars, true) == 1,
          "LineData reload");
    Check(line.GetNumPhys() == 1, "LineData reload physics count");
    Check(line.GetPhysVarName(0) == "u", "LineData reload variable name");
    line.RemovePhysics(0);
    Check(line.GetNumPhys() == 0, "LineData RemovePhysics count");
    Check(line.GetNumCoords() == 2, "LineData RemovePhysics coords");

    // A single point line should not access invalid weight indices.
    {
        std::ofstream file("ptstest_line_single.txt");
        file << "variables = x,y,u\n";
        file << "5 6 7";
    }
    LineData single;
    Check(single.InputData("ptstest_line_single.txt", vars, true) == 1,
          "LineData single point input");
    Check(single.GetTotPoints() == 1, "LineData single point count");
    CheckClose(single.Integrate(single.GetPhys(0)), 0., 0.,
               "LineData single point integral");

    // Interpolate a linear 2-D field onto a line.
    StructuredData origin({9, 9, 1}, {-0.5, 1., -0.5, 1., 0., 0.});
    origin.AddPhysics("xy", func_xy);
    {
        std::ofstream file("ptstest_line_interp.txt");
        file << "variables = x,y,u\n";
        file << "0 0 0\n0.5 0.5 0\n";
    }
    LineData interp;
    Check(interp.InputData("ptstest_line_interp.txt", vars, false) == 1,
          "LineData interpolation input");
    std::map<int, double> field = {{0, 0.}};
    Check(interp.InterpolateFrom(origin, field) == 1,
          "LineData interpolate field count");
    int id = interp.GetPhysID("xy");
    Check(id >= 0, "LineData interpolated variable name");
    if(id >= 0) {
        const std::vector<double> &v = interp.GetPhys(id);
        CheckClose(v[0], 0., 1e-12, "LineData interpolation point 0");
        CheckClose(v[1], 1., 1e-12, "LineData interpolation point 1");
    }

    std::remove("ptstest_line.txt");
    std::remove("ptstest_line_single.txt");
    std::remove("ptstest_line_interp.txt");
}

static void test_vorticity() {
    std::vector<int> N = {9, 9, 9};
    std::vector<double> range = {-0.5, 2., -0.5, 2., 0., 5.5};
    IncFlow flow(N, range);
    flow.AddPhysics("u", func_uminusy);
    flow.AddPhysics("v", func_x);
    flow.AddPhysics("w", func_zero);
    Check(flow.CalculateVorticity() > 0, "CalculateVorticity 3-D returns");
    int wx = flow.GetPhysID("W_x");
    int wy = flow.GetPhysID("W_y");
    int wz = flow.GetPhysID("W_z");
    int qid = flow.GetPhysID("Q");
    int did = flow.GetPhysID("Delta");
    Check(wx >= 0 && wy >= 0 && wz >= 0 && qid >= 0 && did >= 0,
          "vorticity fields exist");
    if(wx >= 0 && wy >= 0 && wz >= 0 && qid >= 0 && did >= 0) {
        double maxErr = 0.;
        for(int i=0; i<flow.GetTotPoints(); ++i) {
            maxErr = std::max(maxErr, fabs(flow.GetPhysValue(wx, i)));
            maxErr = std::max(maxErr, fabs(flow.GetPhysValue(wy, i)));
            maxErr = std::max(maxErr, fabs(flow.GetPhysValue(wz, i) - 2.));
            maxErr = std::max(maxErr, fabs(flow.GetPhysValue(qid, i) - 1.));
            maxErr = std::max(maxErr, fabs(flow.GetPhysValue(did, i) - 1.));
        }
        Check(maxErr < 1e-10, "solid rotation vorticity/Q/Delta", maxErr);
    }

    // Isotropic expansion: P != 0, Delta must be zero.
    IncFlow flow2(N, range);
    flow2.AddPhysics("u", func_x);
    flow2.AddPhysics("v", func_y);
    flow2.AddPhysics("w", func_z);
    flow2.CalculateVorticity();
    int q2 = flow2.GetPhysID("Q");
    int d2 = flow2.GetPhysID("Delta");
    if(q2 >= 0 && d2 >= 0) {
        double maxErr = std::max(fabs(flow2.GetPhysValue(q2, 0) + 1.5),
                                 fabs(flow2.GetPhysValue(d2, 0)));
        Check(maxErr < 1e-10, "compressible Q/Delta", maxErr);
    } else {
        Check(false, "compressible vorticity fields exist");
    }

    // 2-D flow in the XZ plane, N = {nx, 1, nz}.
    std::vector<int> Nxz = {9, 1, 9};
    std::vector<double> rxz = {-0.5, 2., 0., 0., 0., 5.5};
    IncFlow flow3(Nxz, rxz);
    flow3.AddPhysics("u", func_uminusz);

    flow3.AddPhysics("v", func_zero);
    flow3.AddPhysics("w", func_x);
    Check(flow3.CalculateVorticity() > 0, "CalculateVorticity XZ returns");
    int wy3 = flow3.GetPhysID("W_y");
    int q3 = flow3.GetPhysID("Q");
    if(wy3 >= 0 && q3 >= 0) {
        double maxErr = std::max(fabs(flow3.GetPhysValue(wy3, 0) + 2.),
                                 fabs(flow3.GetPhysValue(q3, 0) - 1.));
        Check(maxErr < 1e-10, "XZ vorticity/Q", maxErr);
    } else {
        Check(false, "XZ vorticity fields exist");
    }

    IncFlow xz(Nxz, rxz);
    xz.AddPhysics("u", func_uminusz);
    xz.AddPhysics("w", func_x);
    Check(xz.CalculateVorticity() > 0 && xz.GetPhysID("W_y") == 2 &&
          std::fabs(xz.GetPhysValue(2, 0) + 2.) < 1e-10, "XZ with only u and w");

    // 2-D flow in the XY plane, N = {nx, ny, 1}, only u and v present.
    std::vector<int> Nxy = {9, 9, 1};
    std::vector<double> rxy = {-0.5, 2., -0.5, 2., 0., 0.};
    IncFlow flow4(Nxy, rxy);
    flow4.AddPhysics("u", func_uminusy);
    flow4.AddPhysics("v", func_x);
    Check(flow4.CalculateVorticity() > 0, "CalculateVorticity XY returns");
    std::vector<std::vector<int>> centers;
    std::vector<std::vector<double>> coords, info;
    Check(flow4.Extract2DVortex(centers, coords, info, {0,1,2,3}, {2,0}, 2.) == 0,
          "airfoil accepts zero-based derived fields");
    Check(flow4.Extract2DVortex(centers, coords, info, {0,1,2,4}, {2,0}, 2.) < 0,
          "airfoil rejects index equal to field count");
    int wz4 = flow4.GetPhysID("W_z");
    int q4 = flow4.GetPhysID("Q");
    if(wz4 >= 0 && q4 >= 0) {
        double maxErr = std::max(fabs(flow4.GetPhysValue(wz4, 0) - 2.),
                                 fabs(flow4.GetPhysValue(q4, 0) - 1.));
        Check(maxErr < 1e-10, "XY vorticity/Q", maxErr);
    } else {
        Check(false, "XY vorticity fields exist");
    }
}

static void test_utilgraph() {
    std::vector<int> N = {7, 7};
    std::vector<double> data(N[0]*N[1], 0.);
    data[Index(N, {2, 2})] = -1.;
    data[Index(N, {4, 4})] = -5.;
    std::vector<std::vector<int> > cores;
    int n = FindAllLocMaxIn2DGraph(N, data, cores, -2., false);
    Check(n == 1, "FindAllLocMax negative threshold count");
    if(n == 1) {
        Check(cores[0][0] == 4 && cores[0][1] == 4,
              "FindAllLocMax negative threshold position");
    }
}

// ==== test definitions ====

int main() {
    test_index();
    test_weights();
    test_fft();
    test_coordsystem();
    test_structuredData();
    test_singletons();
    test_subdomain();
    test_interpolation();
    test_fileio();
    test_line();
    test_vorticity();
    test_utilgraph();
    if(g_failures == 0) {
        printf("\nAll tests passed.\n");
        return 0;
    }
    printf("\n%d test(s) FAILED.\n", g_failures);
    return 1;
}
