# ptspostprocessing 程序解读、使用说明与注意事项

本文供开发者及 AI 编程助手按任务查阅。依据 2026-09-14 工作区源码（基准提交 `1066053`），对照全部 `include/*.h`、`src/*.cpp` 和 CMake 的 14 个程序入口整理。描述的是当前实现；“限制/问题”不表示已经修复。源码变化后应重新核对对应函数。

后续新增第 15 个程序 `CombineBlocks`：将 FSILBM3D 多块瞬时场合并成一个 double 精度 Tecplot zone，支持粗细界面修正、周期延拓、可选滤波和涡量/Q。[完整用法与验证记录](CombineBlocks.zh-CN.md)。该目标配有 CTest/Python 回归测试；FFTW 头文件路径也已接入 CMake。

## 1. AI 快速入口

这是一个 C++11 的均匀结构网格后处理共享库，配有若干命令行分析程序。通用数据容器是 `StructuredData`，流体派生功能在 `IncFlow`，折线采样与线积分在 `LineData`。一般新增任务只需编写一个短 `main`，组合已有接口并链接 `LIBPROCESSING`。

**设计目标是轻量、容易使用，使用便利优先于运行速度。** 基本功能的包装应让调用者用少量直观代码完成读取、选字段、插值、滤波、微分和积分。后续 AI 开发应优先复用这些包装、保持清楚的参数语义与可组合的调用方式；为简化使用而采用数组副本和中间对象是可以接受的，不应仅为速度引入复杂的内存管理、并行框架或新的外部依赖。本文的内存提示用于判断可处理的数据规模，不是性能重构要求；已知问题则主要关系到调用正确性和接口可靠性。

按需阅读：[模块地图](#2-模块与源码导航) · [API 与数值语义](#3-数据模型与数值语义) · [构建和文件格式](#4-构建与文件格式) · [组合示例](#5-最小组合用法) · [流体与涡核](#6-incflow几何与涡核功能) · [14 个程序入口](#7-从-main-理解各可执行程序) · [已知问题](#8-当前实现的已知问题与使用边界)。

优先遵守以下约定：

1. 网格建议统一使用三元素 `N={Nx,Ny,Nz}`，二维用 `{Nx,Ny,1}`；坐标列按 `x,y,z` 排在物理量之前。
2. `range={x0,Lx,y0,Ly,z0,Lz}` 中是起点和长度，不是最小/最大值；`N` 是点数，不是单元数。
3. 扁平索引 `i + Nx*j + Nx*Ny*k`，即 i 最快、k 最慢；每个变量有一个长度为总点数的数组。
4. 普通物理量 ID 从 0 开始，不包括坐标；先 `GetPhysID` 并检查非负，再访问数组。
5. 插值 `map<int,double>` 表示“源物理量 ID → 域外默认值”，不是源/目标字段映射或乘数。输出字段按 map 键升序紧凑排列。
6. `Smoothing(sigma,...)` 的 sigma 是物理长度；`Diff(...,dir,order)` 求一阶导数，order 是精度阶数。
7. `InterpolateFrom` 替换目标对象的物理字段；`Diff`、涡量计算追加字段；`LineData::InterpolateFrom` 追加字段。
8. 二维/一维的接口内部仍有固定访问三个分量的代码，不能由构造器接受二维 `N` 推断所有接口均安全。
9. `.dat` 仅在通用接口中支持输出；CSV 读取前必须给定 `N`；`.plt` 仅支持源码所实现的 Tecplot 格式子集。
10. 通用积分是全点等权矩形求和；不自动去掉物体、不自动给端点半权、不自动实施周期边界。
11. 三维涡核追踪使用从 1 开始的字段号；二维 `Extract2DVortex` 使用从 0 开始的字段号。不能直接共用配置。
12. 调用前阅读本文第 8 节已知问题；尤其不要直接依赖 `RemovePhysics`、追加导数字段的名称和子域复制后的间距。

## 2. 模块与源码导航

| 模块 | 头文件 / 实现 | 职责、主要入口 |
| --- | --- | --- |
| 网格与字段 | [StructuredData.h](../include/StructuredData.h) / [StructuredData.cpp](../src/StructuredData.cpp) | `CoordSystem`，构造网格，字段增删、文件读写、插值、平滑、差分、子域/截面、积分 |
| 数值算子 | [Dataprocessing.h](../include/Dataprocessing.h) / [Dataprocessing.cpp](../src/Dataprocessing.cpp) | `KernelSmooth` 可分离高斯卷积；`Derivative` 中心差分；`Interpolation` 线性权重；`Interpolation1DNonuniform` 有序非均匀轴插值权重 |
| 文件层 | [FileIO.h](../include/FileIO.h) / [FileIO.cpp](../src/FileIO.cpp) | Tecplot ASCII/binary、CSV、ASCII 点列、FSILBM 专用多 zone 读取 |
| 不可压缩流体 | [IncFlow.h](../include/IncFlow.h) / [IncFlow.cpp](../src/IncFlow.cpp) | 继承 `StructuredData`；涡量、Q/Delta、应变率、速度 Laplace、物体内速度覆盖、涡核追踪 |
| 折线数据 | [LineData.h](../include/LineData.h) / [LineData.cpp](../src/LineData.cpp) | 点列读取、网格场向曲线插值、开/闭合折线梯形积分 |
| LBM 适配 | [LBMData.h](../include/LBMData.h) / [LBMData.cpp](../src/LBMData.cpp) | `DataPack{N,data}`；按外部给定 zone 尺寸读取 FSILBM；从首个 zone 提取非均匀轴并插值 |
| FSILBM3D 多块合并 | [CombineBlocks.h](../include/CombineBlocks.h) / [CombineBlocks.cpp](../src/CombineBlocks.cpp) | 参数/二进制头核对、拓扑、细到粗节点修正、最细块优先插值、周期 halo、double 输出；与旧 LBMData 格式不同 |
| 升沉流程 | [PlungingMotion.h](../include/PlungingMotion.h) / [PlungingMotion.cpp](../src/PlungingMotion.cpp) | 配置解析、文件序列、运动/实验坐标变换、平滑、重采样、多轮涡核提取 |
| 物体判定 | [Body.h](../include/Body.h) / [Body.cpp](../src/Body.cpp) | NACA 翼型、攻角、展向区间及 roundtip 判定；供 `IncFlow` 使用 |
| 翼型几何 | [airfoil.h](../include/airfoil.h) / [airfoil.cpp](../src/airfoil.cpp) | `NACAmpxx` 四位数翼型上/下表面，弧长与 x 互查、对称翼型尾缘圆整 |
| 通用工具 | [Util.h](../include/Util.h) / [Util.cpp](../src/Util.cpp) | 解析、索引变换、数组循环换轴、向量操作、掩膜、FFT/谱 |
| 二维图搜索 | [UtilGraph.h](../include/UtilGraph.h) / [UtilGraph.cpp](../src/UtilGraph.cpp) | 四邻域极值、连通填充、涡量斑块矩统计 |

调用关系：应用 `main` → `StructuredData/IncFlow/LineData/PlungingMotion` → 数值算子与 FileIO/Util。FFTW 仅用于 `Util.cpp` 的谱函数，但整个共享库仍链接它。没有现成 Python 接口、通用任务配置引擎或安装/导出 CMake package。

## 3. 数据模型与数值语义

### 3.1 存储和坐标系

`m_x[coordinate][point]`、`m_phys[field][point]` 分别存坐标和物理量，`m_vars` 则把坐标名与物理量名连在一起。内部使用 double；常规 `.plt` 输出默认转 float。

`m_dx[d]=L[d]/(N[d]-1)`；单点方向取 1，积分跳过该方向。构造器包含区间两端点。`GetRange()` 返回起点和各轴长度，`GetOrigion()`（源码如此拼写）返回坐标原点，`GetDetx()` 返回间距。

`CoordSystem` 构造函数的第一参数实际上是原点向量，虽然头文件参数名写成 range；`StructuredData` 构造器才接收交错的起点/长度。

给定轴 `axis={e0,e1,e2}` 时，代码各自归一化，但不做正交化。正变换为 `X=origin+sum(xi[d]*e[d])`，逆变换用点积，因而要求正交单位基。不要把它当作一般曲线网格或非正交网格映射。

`ResetAxis()` 从角点反算原点、轴和间距，不检验整个网格均匀性。修改 `GetCoord()` 的内容或用 `SetCoordValue()` 后，需自行维持几何一致性。即使轴支持旋转，差分仍沿网格轴；流体公式不会自动把速度/梯度转换到新的物理基底。

### 3.2 字段和操作的副作用

| 操作 | 当前行为 |
| --- | --- |
| `AddPhysics(name,vector)` | 总是追加，允许重名；长度不符会截断或补零，不报错；返回传入向量原长度 |
| `GetPhysID(name)` | 精确、区分大小写匹配，返回第一个同名字段；未找到返回 -1。不要传坐标名来找物理量 |
| `HasField(name)` | 同时搜索坐标和物理量名称 |
| `GetPhys(id)` / `GetCoord(id)` | 返回可写引用，无边界检查；追加外层数组可能使此前取得的引用失效 |
| `GetPhysValue/SetPhysValue` | 只检查字段号，不检查点索引；无效字段读取返回 0，写入被忽略 |
| `InputData` | 替换已有字段和网格信息；CSV 的 N 则依赖调用前对象状态 |
| `InterpolateFrom` | 保留目标网格，替换目标物理量；不要让源与目标是同一个对象 |
| `CopyAsSubDomain` | 替换目标网格/字段；当前需要随后 `ResetAxis()` 恢复间距 |
| `Diff` / `CalculateVorticity` / `CalculateForcePartition*` | 追加结果，重复调用产生同名字段 |
| `Smoothing(...,true)` | 覆盖所选字段；false 则追加结果 |

返回值没有统一的“0 成功”规范，有的返回点数、字段数、累计字段插值数或负值；文件包装层也未总是传播底层失败。不要凭返回值非负就断言数据正确。

### 3.3 插值

`InterpolatePoint(x,field,value)` 用 2/4/8 个角点进行一维线性、双线性、三线性插值。先把 `value` 初始化为默认值；域外返回 0，保留默认值，域内返回字段数。边界容差在归一化网格索引中是 `1e-12`，末端节点会改用最后一个单元。

`InterpolateFrom(origin,field)` 对每个目标点调用上述方法，返回成功插值的“点数 × 字段数”累计值；需要自行统计域外点时应逐点调用。源目标 `m_N.size()` 必须相同，二维目标可用 `{Nx,Ny,1}` 从三维源场采样。

有效维度仅通过尾部单点方向缩减：先 Nz=1，再 Ny=1。对二维源场，退化方向的坐标不进行域内判断，不能据此验证目标点真的在源平面上。

`Interpolation1DNonuniform` 要求源轴递增且无重复点，使用 `lower_bound` 定位两端点；不是散点插值。`LBMData` 的输出 `u1` 包含首 zone 的所有列（包括原坐标列），不会自动 `AddPhysics`；其 `StructuredData` 重载按 origin/dx 生成轴，未使用旋转基。

### 3.4 高斯滤波

`StructuredData::Smoothing(sigma,fields)` 把物理长度换算成各方向的 sigma/dx。底层又执行 `int(0.5+sigma/dx)`，即标准差量化到整数网格点；小于半格的宽度变成 0，该方向不平滑。

核为 `exp(-0.5*(offset/sigma_grid)^2)`，默认截断于 5 倍标准差。沿非退化轴顺次一维卷积；每个点用 `min(到两侧边界距离,截断半径)` 的对称模板并重新归一化。端点在该方向保持原值，但仍可能被其他方向滤波改变。没有周期、镜像或零填充边界选择。

直接调用 `KernelSmooth::DoSmooth` 时传入的是网格单位的宽度向量，传入数据会被修改。负 sigma 不应传给底层；`PlungingMotion` 则用 `sigma<=0` 跳过滤波。

### 3.5 差分、积分和范数

`Diff(fields,dir,order=2)`：dir 为 0/1/2；始终求一阶导数，建议 order 仅取 2/4/6/8。内点中心模板支持到 8 阶，靠近边界按可用点数降低阶数，两个端点是一阶单边差分，单点方向导数为零。二阶导数需再次差分，不要将 order=2 解释为二阶导数。

`Derivative::Diff(N,data,ddata,dx,order)` 是第一维连续方向的底层版本，调用者必须预分配 `ddata` 为相同形状。高层通过 `ShiftIndex` 换轴处理其他方向。

`StructuredData::Integrate(f)` 实际计算 `sum(f)*product(dx[d], N[d]>1)`。对两端点均包含的常量场 1，二维结果是 `Nx*Ny*dx*dy`，并非恰好 `Lx*Ly`。必须按期望的积分定义自行处理端点权重、周期重复端点和物体掩膜；传入数组应与网格总点数一致。

`LineData::Integrate(f)` 是 `∫f ds`：折线每段长度的一半分配给两端点，默认闭合，`closed=false` 去掉末点到首点的段。不自动乘法向、求通量或判断点序方向。至少需要两个有序点。

`NormVect(f,p)` 返回 `sum(abs(f)^p)`，不取 p 次方根；p<=0 返回元素数。`GetPhysNorm(id,p)` 再除总点数：p=2 是均方，不是 RMS/L2 范数，p<=0 通常为 1。

### 3.6 子域、截面和换轴

`CopyAsSubDomain(Ns,Ne,skip,field,big)` 的 Ne 是排他上界：抽取 `Ns, Ns+skip, ... < Ne`。点数为 `ceil((Ne-Ns)/skip)`。要求每维 `0<=Ns<Ne<=big.N`、skip>0，各索引向量与网格同维。map 的值在这里不用作缩放；它只是选字段。随后对有效的三坐标网格调用 `small.ResetAxis()`，再做插值/差分/积分。

`ExtractPlane(data,{dir,index},range,planeN,out)` 的 range 是整数索引且上界包含：`{imin,imax,jmin,jmax,kmin,kmax}`。固定 dir 后，输出最快/次快轴分别为 dir=0 时 `(j,k)`、dir=1 时 `(k,i)`、dir=2 时 `(i,j)`。返回裸数组和二维尺寸，不自动返回物理坐标。

`ShiftArray(a,1)` 是循环右移，`ShiftIndex(N,data,dir)` 同步换网格维度和点序。`ShuffleIndex` 更复杂，涉及坐标与物理量重排；实现和注释有偏差，部分 pm 映射缺项会默认指向 0，且恒等重排会直接返回（不能仅靠它做反向）。新任务优先使用明确网格和插值，必须换轴时核对所有映射及输出变量名。

## 4. 构建与文件格式

### 4.1 CMake

[CMakeLists.txt](../CMakeLists.txt) 用 `src/*.cpp` 创建共享库 `LIBPROCESSING`（Linux 通常为 `libLIBPROCESSING.so`），全部可执行文件链接此库。启用 C++11 和 `-Wall -Wextra -pedantic -Werror`；新增 CombineBlocks 后提供其 CTest 注册（需 Python3）。依赖双精度 FFTW3 的头文件和 `libfftw3`。

系统标准路径已安装依赖时：

```sh
cmake -S . -B build-local -DCMAKE_BUILD_TYPE=Release
cmake --build build-local -j 4
```

当前环境的 FFTW 位于 `/apps/fftw/3.2.2`，可用：

```sh
cmake -S . -B /tmp/ptspostprocessing-doc-build \
  -DCMAKE_BUILD_TYPE=Release \
  -DFFTW_LIBRARY=/apps/fftw/3.2.2/lib/libfftw3.so \
  -DFFTW_INCLUDE_DIR=/apps/fftw/3.2.2/include \
  -DCMAKE_CXX_FLAGS=-I/apps/fftw/3.2.2/include
cmake --build /tmp/ptspostprocessing-doc-build -j 4
```

原先 CMake 查找 `FFTW_INCLUDE_DIR` 却未加入 include 路径；新增 CombineBlocks 时已经接入，所以现在可省略上例的 `CMAKE_CXX_FLAGS`。`FIND_LIBRARY` 也列出 fftw3f，但源码调用 `fftw_*`，不能以单精度库代替。`link_directories(${FFTW_LIBRARY})` 把文件名当目录也不规范，实际依靠 `target_link_libraries` 的完整库路径。

旧 README 的 `make release` 使用自定义目标重新配置当前构建目录；新流程推荐显式设置 build type，避免切换已有构建缓存。新可执行程序在 CMake 增加：

```cmake
add_executable(my_post my_post.cpp)
target_link_libraries(my_post LIBPROCESSING)
```

### 4.2 输入输出约束

| 路径 | 实际支持与约束 |
| --- | --- |
| `StructuredData::InputData("*.plt")` | 读取单个 ordered zone 的固定布局；尺寸由文件得到。按首变量类型把所有变量解释为 float 或 double。未实现通用 Tecplot 多 zone、混合数据类型、共享变量、有限元 zone、字节序转换等 |
| `InputData("*.csv")` | 先有 N，CSV 不含网格尺寸；第一行为变量名，后续行数必须等于总点数。建议 `# x,y,z,u,v,p`，逗号后无空格、无引号，末行保留换行 |
| `OutputData("*.plt")` | 写 `#!TDV112`、一个 ordered zone、按变量分块，默认 float；定义 `TEC360USEDOUBLE` 可改 double，需要重编库。该宏用“是否定义”判断，定义为 0 也会被重定义为 1 |
| `OutputData("*.dat")` | Tecplot ASCII，variables/zone 后逐点逐变量输出；默认流精度通常约 6 位有效数字，isdouble 参数被忽略 |
| `OutputData("*.csv")` | `# ` 开头变量行，逐点输出，科学计数法 16 位小数；不记录 N |
| `InputPoints_ascii` | 跳过非数字开头的行，按列收集数值；无网格拓扑，无通用 CSV 引号处理 |
| `LineData::InputData` | 使用上述点读取器，列名由调用者提供；只把小写 x/y/z 识别为坐标；应按 x,y,z 顺序提供坐标列 |
| `LineData::OutputData` | 无论扩展名为何，均输出 Tecplot ASCII 点列 |
| `InputTec360_FSILBM2D` | 专用旧格式读取器，zone 尺寸由调用者提供；不能假定与通用 `.plt` 读取器可互换 |

文件扩展名按最后四字符、区分大小写判断；短文件名可能触发 `substr` 异常。文件层缺少完整失败处理、行数/列数检查及 EOF 检查：损坏二进制可能卡在 marker 搜索，CSV 过长可能越界、过短可能留下零值。处理前检查文件存在、布局和尺寸；`info=false` 只是减少计时打印。

## 5. 最小组合用法

以下示例使用三坐标二维网格，避免历史二维数组边界问题。这里故意让待微分字段位于物理量 0，以符合当前追加命名逻辑。输出文件写入运行目录。

```cpp
#include "StructuredData.h"
#include <cmath>
#include <iostream>
#include <map>
#include <vector>

int main() {
    StructuredData src({17, 13, 1}, {0., 2., -1., 2., 0., 0.});
    std::vector<double> f(src.GetTotPoints());
    for (int p = 0; p < src.GetTotPoints(); ++p) {
        f[p] = src.GetCoordValue(0, p) + 2.*src.GetCoordValue(1, p);
    }
    src.AddPhysics("f", f);

    std::vector<int> fields{0};
    src.Smoothing(0.15, fields, true);
    const int derivativeId = src.GetNumPhys();
    src.Diff(fields, 0, 4); // 追加 df/dx；用追加前数量定位结果
    std::cout << "df/dx=" << src.GetPhysValue(derivativeId, 0) << '\n';

    std::map<int, double> selected{{0, -999.}}, value;
    src.InterpolatePoint({0.5, 0.25, 0.}, selected, value);
    std::cout << "f(0.5,0.25)=" << value.at(0) << '\n';

    StructuredData dst({9, 7, 1}, {0., 2., -1., 2., 0., 0.});
    dst.InterpolateFrom(src, selected);
    dst.OutputData("resampled.csv");
    dst.OutputData("resampled.plt");

    StructuredData loaded;
    loaded.InputData("resampled.plt");
    StructuredData csv({9, 7, 1}, {0., 2., -1., 2., 0., 0.});
    csv.InputData("resampled.csv");

    StructuredData sub;
    sub.CopyAsSubDomain({2, 2, 0}, {15, 11, 1}, {2, 2, 1}, selected, src);
    sub.ResetAxis();
    std::vector<double> ones(sub.GetTotPoints(), 1.);
    std::cout << "rectangle integral=" << sub.Integrate(ones) << '\n';
}
```

读取已有流场并计算涡量的典型顺序：

```cpp
#include "IncFlow.h"

// 假设文件已检查为受支持的均匀 ordered zone，含小写 u、v（3D 还需 w）。
IncFlow flow;
flow.InputData("flow.plt");
int iu = flow.GetPhysID("u"), iv = flow.GetPhysID("v");
// 调用者必须在 iu/iv<0 时停止；3D 也检查 w。
std::vector<int> velocity{iu, iv};
if (flow.GetN()[2] > 1) velocity.push_back(flow.GetPhysID("w"));
flow.Smoothing(0.02, velocity, true);
flow.CalculateVorticity(4); // 只调用一次；重复会追加同名 W_z/Q 等字段
flow.OutputData("filtered.plt");
```

若输入本身已有涡量/Q，而需要滤波后重算，应在干净目标网格上仅插值/复制需要的原始字段，再计算派生量，避免同名旧字段被 `GetPhysID` 优先找到。不要用当前有缺陷的 `RemovePhysics` 作为通用清理方案。

沿曲线采样并积分：

```cpp
#include "LineData.h"

LineData line;
std::vector<std::string> columns{"x", "y", "z"};
line.InputData("line_points.dat", columns, false); // 至少两个点，开折线
const int pressure = flow.GetPhysID("p"); // 先确认 >=0
line.InterpolateFrom(flow, {{pressure, 0.}});
const int linePressure = line.GetPhysID("p");
double integral = line.Integrate(line.GetPhys(linePressure)); // ∫p ds
line.OutputData("line_pressure.dat");
```

## 6. IncFlow、几何与涡核功能

`CalculateVorticity()` 会重新统计小写 `u,v,w` 并判定维度。网格有效维数为 2 **或** 速度名计数为 2 时走二维路径；三维网格有三个速度分量时走三维路径。二维三分量场也走二维，仅计算面内 u/v 对应的 W_z/Q。

| API | 追加字段及定义 |
| --- | --- |
| `CalculateVorticity2D(order)` | `W_z=v_x-u_y`，`Q=-0.5*(u_x²+2*v_x*u_y+v_y²)` |
| `CalculateVorticity3D(order)` | `W_x,W_y,W_z,Q,Delta`；Q 为 `-0.5*tr(grad(u)^2)`；Delta 是源码判别式的有符号立方根，不能当作未经变换的判别式 |
| `CalculateForcePartition2D(order)` | `Dxx,Dxy,Dyy,uLaplace,vLaplace`；D 是对称速度梯度，Laplace 通过重复一阶差分得到 |
| `CalculateForcePartition3D(order)` | `Dxx,Dxy,Dxz,Dyy,Dyz,Dzz,uLaplace,vLaplace,wLaplace` |
| `TransformCoord(x0)` | 坐标和原点加 x0；不改变速度，不旋转物体模型 |
| `OverWriteBodyPoint(u0,pivot,omega)` | 物体内速度覆盖为 `omega × (x-pivot)+u0`；直接覆盖最前面的字段，要求它们确实是速度分量 |

ForcePartition 方法只生成导数相关场；实际力积分、黏性系数和辅助势函数由应用程序决定。它不会自动生成 Q。

三维 `ExtractCoreByPoint` 从种子沿正反方向追踪，`XYZPlane` 在坐标切片搜索，`VorticityLine` 使用垂直涡量方向的重采样切片；`RefineCore` 在既有核点附近重新定位。三维 `vf[0:3]` 是三个向量分量的 **1-based 物理量编号**；独立 `field` 参数用正号找极大、负号找极小。底层转为 `abs(field)-1`。对原始字段 `u,v,w,p` 后追加涡量的布局，`vf={5,6,7,8}`、`field=8` 表示按 Q 找核。

核点通常按 `x,y,z,r1,r2,abs(Gamma),vector_x,vector_y,vector_z,criterion` 排列；见 `CoreInfo` 枚举。r1/r2 是涡量斑块二阶中心矩矩阵特征值的平方根，不是速度峰值半径。斑块采用 5% 峰值阈值及单调四邻域连通填充，统计会修改传入的涡量切片。

停止原因按 `VortexExtractionStopReason` 枚举依次为：0 重复点、1 阈值、2 物体壁面、3 域外、4 参数、5 垂直切片错误、6 最大尝试、7 成功、8 细化错误。`ExtractCoreByPoint` 本身返回核点数，原因主要打印在日志中；`VorticityLine` 路径的重复点停止被注释掉，不能保证遇到重复点立即停止。

二维 `Extract2DVortex(...,v,{2,0},threshold)` 直接用 **0-based** `v`：前三项为向量字段，第四项为判据字段，第四项负号表示找极小。二维输出 info 与三维核点格式不同，包含初始位置/信号后又拼接详细核参数，应阅读 `ProcessAirfoilData` 的写出逻辑，不能套 `CoreInfo`。

几何用 `Body("0012",{AoA_radians,zmin,zmax,roundtip})`；直接 C++ 调用的 AoA 是弧度，配置文件的 AoA 是角度。至少提供 AoA；建议明确指定展向区间。`NACAmpxx` 可以生成弯度翼型，但 `Body::IsInBody` 按对称厚度判定，明确不支持非对称翼型。默认 `Body` 不能直接用于壁面判定，详见问题表。

## 7. 从 main 理解各可执行程序

命令中的 `[...]` 表示可选项，不要输入方括号。参数使用裸关键字或位置参数，没有统一 `--help`/`--input` 选项。路径相对当前运行目录；很多输出固定命名并覆盖已有文件。

| CMake 目标 / 源码入口 | 命令及真实工作流程 |
| --- | --- |
| `CombineBlocks` / [combineblocks.cpp](../combineblocks.cpp) | `CombineBlocks PARAMETER_FILE FLOW_PREFIX [--N Nx,Ny,Nz] [--range x0,Lx,y0,Ly,z0,Lz] [--sigma LENGTH] [--order 2或4或6或8] [--output FILE.plt]`；FSILBM3D 多块场合并，详见专用文档 |
| `process` / [main.cpp](../main.cpp) | `process [data CONFIG] [exp或airfoil] [processinverse]`；默认配置名为 `dataconfigue`；默认 CFD 有限翼，exp 为特定实验转换，airfoil 为二维极值提取。processinverse 仅逆转文件处理顺序 |
| `dumppts` / [dumppts.cpp](../dumppts.cpp) | `dumppts [data CONFIG]`；按 N/range 生成坐标并按文件序列输出；不是从已有数据抽点，各帧坐标相同 |
| `checkcode` / [test.cpp](../test.cpp) | 无参数；依次调用 `TestSummary → test_structuredData → test_fileio → test_subdomain → test_interpolation`。产生大量文件、打印 pass/fail；`testfftw` 未由 main 调用，main 无条件返回 0 |
| `combinefield` / [combinefield.cpp](../combinefield.cpp) | `combinefield base.plt append.plt [addall或其他文本]`；第二场插值到第一场网格，再追加字段。默认连重名也追加，第三参数不等于 addall 时仅补缺失名。输出 `comb_`+整个第一参数 |
| `stabilitymode` / [stabilitymode.cpp](../stabilitymode.cpp) | `stabilitymode base.plt amplitude mode.plt`；直接逐点按位置组合、不插值；先更新 base 的前 `GetNumPhys()-1` 个量，再把 mode 的最后物理量乘 amplitude，算涡量并写 `summaryflow.plt`。字段数/顺序不同会改变含义，不能概括为对所有字段统一 base+A*mode |
| `hispts` / [historypoints.cpp](../historypoints.cpp) | `hispts history_file start_time end_time`；读特定 Nektar 历史点布局，生成 z-t 场 `history.plt`、w 的展向谱 `historyspectral.plt`、逐时刻 RMS `energy.dat`。遇到早于 start_time 的数据存在死循环，见第 8 节 |
| `processwake` / [VortexWake.cpp](../VortexWake.cpp) | `processwake [file.plt] [message]`，默认 `0.plt`；FSILBM 三 zone，尺寸固定 `{985,1,4497}`、`{101,1,1}`、`{101,1,1}`。按第一物体首点平移矩形窗口 `[-5,25]×[-5,5]`，输出面积平均 enstrophy、动能、正/负环量幅值及解析后的 message |
| `processLBM` / [processLBM.cpp](../processLBM.cpp) | `processLBM phi.plt lbm.plt boundary_motion.dat boundary_phi.dat`；LBM 固定两个 zone `{2001,1,4001}`、`{201,1,1}`，u/v 插值到 phi 网格，计算 W_z/Q/应变率/Laplace；输出体积力、摩擦力、加速度力、黏性压力力 |
| `processLag` / [processLag.cpp](../processLag.cpp) | `processLag [prefix]`，默认 Points；读取 `prefix_R%05d_T%010.6lf.plt`，R=0，n=0..2048，dt=0.001953125。首次在 k=1 切面选绝对涡量最大点，后续保持该索引，输出坐标、涡量、-Bω、黏性项、B 和变形梯度，组间 -9999 分隔 |
| `processChannel` / [ChannelFlow.cpp](../ChannelFlow.cpp) | `processChannel [start end]`，默认 0..0，含 end；读取 `interp%d.plt`，对 x/z 与文件序列平均，计算壁面摩擦尺度，写 `mean.dat` 的 yplus,uplus,y,u,v,w,p；黏性系数固定 1/2857 |
| `processNektar` / [processNektar.cpp](../processNektar.cpp) | `processNektar flow.plt phi.plt boundary0 boundary1`；虽然要求四文件参数，后两项未读取。phi 字段直接按点追加，无插值；必要时计算涡量并写 `combinedfile.plt`；实际只输出一个体积积分，屏幕四项力标题是遗留文字 |
| `processKinetic` / [processNekKinetic.cpp](../processNekKinetic.cpp) | `processKinetic flow.plt [m]`，m 默认 1；main 调用 `processField2`，不是 `processField`；生成半径 0.5 圆对应的解析势，构造加权项，在 k=0 对 y 求和乘 dy，输出 x 剖面 `surface.dat`；黏性系数固定 1/100 |
| `processWeight` / [processWeightForce.cpp](../processWeightForce.cpp) | `processWeight weight.plt 'flow%d.plt' start end skip nx ny eps`；含 end；对细网格权函数按粗单元梯形积分，采样流场粗单元中心和边界，加入标准差 eps 的随机噪声，输出 `SUMFORCE n total volume boundary`；边界应力黏性系数固定 1/100 |
| `processVortexMoment` / [processVortexMoment.cpp](../processVortexMoment.cpp) | `processVortexMoment flow.plt`；要求已有 W_z，先把 y<0 的涡量置零，再输出文件名、Gamma、涡量加权 centerx/centery、二阶矩尺度 sigma；屏幕力分解标题不对应实际数据 |

### 7.1 专用程序的字段约定

| 程序 | 必需字段/数据及进一步限制 |
| --- | --- |
| `processLBM` | phi 网格含 `phi0`；LBM 首 zone 按 `x,y,p,u,v,W_z` 列；边界运动列为 `x,y,nx,ny,ax,ay`，势边界列为 `x,y,z,phi0,phi1,phi2`。两个边界文件点序必须一致，不会互相插值。nu=1/200；体积项为 `2∫Q*phi0 dV` |
| `processNektar` | flow 含 u/v，合并后含 `phi1_x,phi1_y`；无 W_z 则计算。积分为 `∫W_z*(-v*phi1_x+u*phi1_y)dV`。phi 与 flow 必须完全同点序/尺寸 |
| `processLag` | `u_x,u_y,u_z,v_x,v_y,v_z,w_x,w_y,w_z,Lu,Lv,Lw`；nu=1/800。所选点及 ±1 邻点必须有效；需要至少 k=1 及相邻平面 |
| `processKinetic` | `u,v,p,u_x,u_y,v_x,v_y,muLu,muLv,ax,ay`。m=0 用 log 势，其他 m 用角向谐波势；原点处存在奇异性，应检查计算域和物体内部数据。未调用的 processField 则要求 Txx/Txy/Tyy |
| `processWeight` | 权场含 `u,v,muLu,muLv,u_x,u_y,v_x,v_y`；每帧流场含 `ax,ay,u,v`。两场粗分块需对应同一物理域，x/y 区间数应能整除 nx/ny，且每块至少一个区间；skip>0、eps>0，随机种子不固定 |
| `hispts` | 首行标题，随后以 # 开头的点坐标行（取解析出的第 4 个数字作 z），再按点序逐时刻重复 `t,u,v,w,p`。谱和 RMS 排除最后一个展向点，假定它是周期重复端点 |
| `processVortexMoment` | Gamma 不能为零，混合正负涡量可能使二阶矩比值为负而产生 NaN；输出 sigma 不是必然等于所选高斯模型的标准差参数 |

`Util.cpp` 的 `doRealFFT` 采用 `[mean,cos(N/2),cos1,sin1,...]` 排列，beta 的负号标记 sin 槽；按实现应使用偶数 Nfft。`getRealPowerSpectral` 只填一侧谱，Nyquist 项有特别归一化，不能不核对就替换为其他软件的 PSD。两函数均未释放 FFTW plan 和数组，长序列使用会累计内存。

### 7.2 process / dumppts 配置格式

配置解析器按普通空格拆分，每行只取前两个 token 为 key/value；使用 `key 1,2,3`，不要写成 `key 1, 2, 3`，也不要用制表符替代分隔空格。未知键被忽略，重复键取最后值。注释行可写成 `#说明`，不把它当作正式的通用配置语言。

| key | 含义及默认值 |
| --- | --- |
| `N`、`range` | 网格点数和起点/长度；dumppts 必需，有限翼流程用于重采样。两者缺省均空；仅一个给定时另一个从源场取 |
| `input`、`output` | printf 整数文件模板（如 `interp%d.plt`）；input 默认无有效扩展名模板；output 默认空，有限翼此时不写场；dumppts/二维仍可回落为 `%d.plt` |
| `filesnumber` | `start,step,end`，不含 end，可负步长，默认步长 0 导致空序列 |
| `phase` | `phase0,phase_increment`；没有安全默认。文件 n 的周期相位是 `phase0+increment*(n-start)/step` |
| `k,A,phi` | 均默认 0；位置 `0.5*A*cos(2*pi*phase+phi)`，速度 `-k*A*sin(2*pi*phase+phi)`；phi 是弧度 |
| `body,AoA,span` | body 默认 0000，AoA 默认 0（度），span 建议显式 zmin,zmax；默认下界是最小正 double，不是负无穷 |
| `translation` | 非零时给坐标 y 加升沉位移；默认 0 |
| `sigma` | 标准差列表，默认 -1。有限翼每一轮都从原始场副本开始滤波；后续轮细化前一轮的核，不是叠加滤波 |
| `calculateVorticityQ` | 有限翼是否计算涡量/Q，默认 0；二维 airfoil 流程无条件计算 |
| `vortexcorevar` | 至少四个整数；有限翼为 1-based 的向量分量与判据。默认 0,0,0,0 无效。二维用 0-based，见第 6 节 |
| `threshold`、`initcenter` | 判据阈值默认 0，种子无默认；三维追踪需三个坐标 |
| `stoponwall` | >0 时用物体判定停止；默认 0 |
| `vortexplanemethod` | 1 为 VorticityLine，其他为 XYZPlane |
| `vortexcorefile` | 默认 `vcore%d.dat`；注意不是 `vortexcenterfile`，example/airfoil 中后者不会被识别 |

有限翼调用链为：读场 → 可选物体内速度覆盖（CFD）/实验转换（EXP）及平移 → 每轮 `ProcessVortexCore`（原场副本 → 全物理量滤波 → 可选涡量/Q → 可选重采样 → 找核/细化 → 输出）。输出带 `R0_`、`R1_` 等轮次前缀；场只在首轮和最后一轮请求输出，核文件在找到核时写出。核在同一帧各轮间传递；下一帧核列表重新开始，但追踪可能更新成员种子 `m_initcenter`。

二维 airfoil 调用链为：读场 → 可选物体速度/平移 → 算涡量 → `Extract2DVortex` → 过滤体内结果 → `vortex_n.dat` 和配置场输出。它没有使用有限翼的 sigma 多轮滤波和 Resampling 路径。

EXP 路径的 `TransformBathCoord` 内置 `Uref=1/0.1734`、坐标翻转/换轴、常量 5 和位移偏置 0.075588159998172；仅适合匹配的实验数据布局。

生成网格的最小配置：

```text
N 17,13,1
range 0,2,-1,2,0,0
filesnumber 0,1,1
output grid%d.csv
```

运行 `dumppts data CONFIG` 得到 `grid0.csv`。有限翼可参考 [example/dataconfigue](../example/dataconfigue)，实验参考 [example/expconfigue](../example/expconfigue)，二维参考 [example/airfoil](../example/airfoil)；这些是特定数据的历史配置，尤其涡核字段号必须根据实际输入重新核对，不能直接视作通用默认值。

## 8. 当前实现的已知问题与使用边界

下表由源码静态检查得到，除第 9 节明确说明外，不宣称已逐项运行复现。新增功能时应先判断是否走到这些路径；本文未修改实现。

| 位置（搜索函数名即可定位） | 问题与影响 / 当前使用建议 |
| --- | --- |
| `StructuredData::RemovePhysics`、`LineData::RemovePhysics` | 删除 m_vars 时未加坐标列偏移，会删错变量名，破坏后续字段对应；修复前避免调用 |
| `StructuredData::Diff` 和 `Smoothing(...,false)` | 用 `m_vars[i+3]` 而非 `m_vars[field[i]+ncoords]` 命名，选非前几个字段或坐标非三列时错误/越界；按追加前 GetNumPhys 定位数据，可靠名称需另建对象显式添加 |
| `StructuredData::Smoothing`、`InterpolatePoint` | 前者固定读取三个 dx，后者即使低维也访问 index[2]；推荐 N 和坐标始终为三分量，尾部方向退化 |
| `StructuredData::ResetAxis` | 固定需要 x/y，Nx=1 时第一基向量为零、归一化产生 NaN；不要把任意单点维组合当作支持的网格 |
| `StructuredData::CopyAsSubDomain` | 没有设置 m_dx；旋转网格的原点更新也未按基向量求和。复制后从实际坐标 ResetAxis，再使用依赖几何的算子 |
| `StructuredData` 拷贝/赋值 | 未复制 m_velocityDim；拷贝后的维数缓存不可靠。CalculateVorticity 会重新统计，但不能直接信任 GetVelocityDimension |
| `AddPhysics(name,void func())` | 以不匹配签名存函数指针，再转回 `double(vector<double>)` 调用；样例使用强转，但不推荐新代码照搬。优先构造 vector 后 AddPhysics |
| `Body` 默认构造/拷贝 | 默认 m_span 为空且 m_roundtip 未初始化；拷贝/赋值未复制 m_roundtip。涉及 IsInBody/停止于壁面/复制后物体判定需先修复；普通涡量计算不调用该判定 |
| `NACAmpxx::calculateArcTable` | 赋值时重新生成弧长表但未清空旧表，重复赋值会追加过时表项；依赖弧长互查时需修复或使用新对象 |
| `Interpolation1DNonuniform::CalcWeight1D` | 超出源轴最大值时用目标 x.size()-1 而不是源 xi.size()-1 选端点，可能越界；LBM 目标轴应严格限制在源轴范围内 |
| `InputData/FileIO` | 失败后的容器操作不安全，CSV 不检查行列数，二进制 marker 循环不检查流失败；读入前做好格式检查，勿尝试把任意同后缀文件交给它探测 |
| `LineData::InputData` | 重读时清空 x/phys 却不清空 m_vars；复用对象可能累积旧名称；每份输入新建 LineData |
| `hispts::InputHistoryPointsLine` | `value[0]<stime` 时 continue 前未读下一行，会永久卡在同一行；argc 不足也只打印不退出。修复前 start_time 不得高于首条数据时间，且必须提供完整参数 |
| `PlungingMotion::ProcessVortexCore` | 底层允许负判据查极小，但包装层把前四个 <=0 都判无效，故配置 p(-4) 实际被拒；长度<4 后仍继续访问前四项，还存在越界风险 |
| `IncFlow::RefineCore` | 对 SearchOneCorePerpendicular 返回值直接作布尔判断，负错误码也为 true；失败处理不能仅信任其 StopSuccess |
| `stabilitymode` | 对 mode 最后字段再乘 amplitude，可能与之前更新的字段重叠；同网格/同点序及物理意义都需人工确认 |
| 输出命名 | `comb_`/`R0_` 直接拼到整个路径之前；传 `/path/a.plt` 或目录模板可能得到无效路径。不创建输出目录，部分写失败不传播；在独立工作目录用短相对文件名最直接 |
| 边界、单位、内存 | 没有统一单位/物性管理、周期 BC 或缺失值机制；场操作常拷贝全部数组，单场主体内存约 `8*Np*(坐标数+物理量数)` 字节，临时数组会再增加；总点数和索引为 int，避免大规模溢出 |

## 9. 验证记录与后续维护

本次在 `/tmp/ptspostprocessing-doc-build` 用 GCC 11.4、Release 和第 4 节显式 FFTW 路径完成共享库及全部 14 个可执行程序的构建。未显式提供依赖路径时，本环境的初次配置因找不到 FFTW_LIBRARY 而失败，因此保留了非标准安装的构建说明。

第 5 节完整示例从本文提取后，以 C++11 和 `-Wall -Wextra -Werror` 编译并运行；得到 `df/dx=1`、`f(0.5,0.25)=1`、子域等权积分 `2.91667`，并完成 CSV/PLT 写出及重读。第 7 节最小配置也运行了 `dumppts`，生成 17×13×1 坐标文件。运行文件位于 `/tmp/ptspostprocessing-doc-run`。这些验证覆盖文档示例可执行性，不代表全部格式和边界情形已经测试。

专用科研分析程序缺少对应真实输入数据，未批量运行；第 8 节问题主要来自静态阅读，未在本次修改或逐项复现。

历史 `checkcode` 不是可靠的自动测试通过标志：main 无条件返回 0，测试依赖前一步生成文件，还会走前述二维数组边界问题。若要运行，应放独立目录并检查输出中的 fail；不能仅据退出码报告全部数值功能通过。

AI 接手新任务的建议顺序：先明确 N/range/字段顺序/输入格式 → 查对应 API 及本页问题表 → 用小网格验证常量保持、线性插值或解析导数 → 确认边界/积分口径 → 再处理真实数据。涉及专用力学量时，以 main 实际调用的函数和公式为准，不以旧注释或控制台标题推断。
