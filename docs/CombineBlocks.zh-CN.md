# CombineBlocks：FSILBM3D 多块流场合并

`CombineBlocks` 将 FSILBM3D 的瞬时流场块插值到一个均匀结构网格，输出一个 Tecplot ordered zone。以调用便利为优先：必需参数只有原始参数文件和流场共用名，其他选项均有默认值。

## 快速使用

```sh
./build/CombineBlocks inFlow.dat DatFlow/Flow0006000000
```

程序自动根据 `FluidBlocks` 中的块号读取 `Flow0006000000_b001`、`Flow0006000000_b002` 等文件，默认输出 `DatFlow/Flow0006000000_combined.plt`。

默认目标范围为整个计算域，间距取最细块间距；长度不是该间距整数倍时增加点数，以稍小的均匀间距精确覆盖指定端点。默认不滤波，用二阶精度的一阶差分计算涡量/Q。

自定义范围、分辨率和滤波：

```sh
./build/CombineBlocks inFlow.dat DatFlow/Flow0006000000 \
  --N 97,81,9 \
  --range=-1.25,4.5,-1.75,3.5,-0.0625,0.125 \
  --sigma 0.02 --order 4 \
  --output combined_filtered.plt
```

| 参数 | 含义 |
| --- | --- |
| 第一个位置参数 | FSILBM3D 输入参数文件，读取其中的 `FluidBlocks` 段及边界类型 |
| 第二个位置参数 | 流场文件共用名，可含目录，但不包含 `_b001` 后缀 |
| `--N Nx,Ny,Nz` | 目标点数，不是单元数。默认按最细间距生成 |
| `--range x0,Lx,y0,Ly,z0,Lz` | 起点与长度，不是上下界；默认整个计算域 |
| `--sigma value` | 物理长度单位的高斯标准差，默认 0 跳过滤波 |
| `--order 2或4或6或8` | 一阶差分的精度阶数，默认 2 |
| `--output file.plt` | 输出路径，默认共用名加 `_combined.plt`；目录须已存在 |
| `--help` | 显示用法 |

选项支持 `--key value` 和 `--key=value`。列表用逗号分隔，或者把空格分隔的整组数值放在引号内。N=1 的方向要求长度为 0；此时派生量沿该目标退化方向的导数为零。若要得到完整三维涡量，应在相关方向保留多层目标点。

## 输入信息与单位

二进制格式对应 `../FSILBM3D/src/FluidDomain.f90::write_flow_`：

1. 四个 int32：Nx、Ny、Nz、块 ID。
2. 四个 float64：xmin、ymin、zmin、dh。
3. 四个完整 float32 数组：p、u、v、w。数组按 Fortran `field(z,y,x)` 排列，z 最快，无记录长度标记。

读入后转换为本库的 x 最快布局，并在 double 数组上进行全部计算。每个文件应正好为 `48 + 16*Nx*Ny*Nz` 字节。尺寸、ID、原点、间距会与参数文件逐项核对，文件缺失/不匹配时明确报错，不静默跳过块。

参数文件仍为必需：二进制头没有边界条件，无法仅凭它区分周期长度与非周期端点，也无法识别特殊 `BCfluid/BCfluid_father` 连接。配置支持 Fortran D 指数、空白、# / ! 注释行、块间等号分隔线，以及数值后的说明文字。

坐标和场值保持 FSILBM3D 文件内的单位，不额外除以参考尺度。当前生产端 u/v/w 已除 Uref，p 按 `Cs2*(den-denIn)` 写出；后处理的涡量单位就是“文件速度单位 / 文件坐标单位”，Q 是其平方。

当前处理瞬时 `Flow` 文件，不把 `MeanFlow` 或重启动文件当作相同格式。要求每个块 `offsetOutput=0` 且 `outputtype=1` 或 >=3：裁剪输出缺少物理边界/交界节点，无法保证完整域合并和正确粗细界面，因此会拒绝。文件使用运行机器的原生字节序，与生产端须一致。

## 粗细网格处理

拓扑依据 FSILBM3D 的 `CompareBlocks`、`build_block_tree` 的几何与边界规则重新实现，后处理不依赖 Fortran 求解器或其通信数组：

- 根据块范围和间距确定最近的粗一级父块，直接父子间距比必须为 2；细块端点必须与粗节点对齐。
- 普通嵌套支持多层细化和多个子块，输入块号/排列不要求按层级排序。
- 支持细块仅有一个 `BCfluid=0` 面、父块相对面为 `BCfluid_father=1`、交叠宽度等于粗间距的延伸连接。
- 要求一个拓扑根；同分辨率块的体积重叠不明确时拒绝，公共面允许。指定目标网格落入块间空洞时会报错。

加载完成后按最细到最粗依次限制到重合粗节点，包含交界面和被覆盖的粗节点。这样粗网格在界面外插值时，模板中的界面角点来自细网格，不会混入被覆盖区域的旧粗数据；多层细化的修正会向上传递。

随后对每个目标点选包含它的最细块进行三线性插值。即使已修正粗节点，细区域内仍必须选细块，因为粗节点不能表达细网格的中间节点信息。公共面上同分辨率块按较小 ID 确定取值；源数据应在公共面一致。

## 周期边界、滤波与派生量

边界码 301 必须成对。周期长度为 `N*dh`，最后一个存储节点与第一个节点之间还存在一个网格区间。非周期范围为 `[origin, origin+(N-1)*dh]`。

目标点沿周期方向可指定任意长度或负向延拓，用全域周期映射到源区域；周期最后一格插值时连接末节点和首节点。局部目标窗口不必恰好等于一个周期。周期子块要求覆盖与根块相同的完整周期；非周期方向不能超出计算域，也不会用默认值补齐域外点。

操作顺序为：

```text
解析参数/拓扑 → 读 float32 块并转 double → 细到粗修正重合节点
→ 最细块优先插值 → 可选一次高斯滤波(p,u,v,w) → 计算涡量/Q → 写 float64 单 zone
```

滤波复用 `StructuredData::Smoothing`：各方向 sigma/dx 四舍五入为整数格数，截断半径为该值的 5 倍。周期方向额外从源场采样 halo，覆盖滤波和差分模板所需范围，计算完成后裁掉；不会错误地把指定的局部输出窗口当成周期长度。

非周期方向采用本库现有边界规则：滤波缩小对称模板并归一化，差分端点用一阶单边、内部按可用点数降低精度。非周期裁剪窗口的边界也采用这一规则。输出只有一个均匀网格，包含：

```text
x,y,z,p,u,v,w,W_x,W_y,W_z,Q
```

涡量为 curl(u)，Q 为 `-0.5*tr(grad(u)^2)`。对三坐标输入显式调用 `CalculateVorticity3D`，因此二维退化情况也输出全部三个涡量分量；不写额外 Delta。所有 11 列均写 Tecplot float64，不改变其他旧程序的默认输出精度。单精度源值转 double 不会恢复已丢失的源精度。

## C++ 接口与构建

接口在 [CombineBlocks.h](../include/CombineBlocks.h)，实现在 [CombineBlocks.cpp](../src/CombineBlocks.cpp)，命令行入口在 [combineblocks.cpp](../combineblocks.cpp)。

```cpp
#include "CombineBlocks.h"

CombineBlocks blocks("inFlow.dat", "DatFlow/Flow0006000000");
CombineBlocks::Options options;
options.N = {97,81,9};
options.range = {-1.25,4.5,-1.75,3.5,-0.0625,0.125};
options.sigma = 0.02;
options.order = 4;
blocks.Write("combined.plt", options);
// 或 blocks.Interpolate(result, options)，result 是 IncFlow，可继续组合其他处理。
```

构造器完成读取和交界修正，同一对象可用于多个目标网格。异常通过 `std::runtime_error` 报告；命令行捕获异常、打印原因并返回非零。

```sh
cmake -S . -B build-local -DCMAKE_BUILD_TYPE=Release \
  -DFFTW_LIBRARY=/apps/fftw/3.2.2/lib/libfftw3.so \
  -DFFTW_INCLUDE_DIR=/apps/fftw/3.2.2/include
cmake --build build-local --target CombineBlocks -j 4
python3 tests/test_combineblocks.py build-local/CombineBlocks
```

FFTW 位于系统标准路径时可省略两个显式路径。此功能不增加库依赖；测试仅用 Python 标准库。CMake 已补充使用查找到的 FFTW include 路径。

## 验证记录

自动测试使用独立生成的 FSILBM3D 二进制文件，并独立解码 Tecplot 输出检查所有数据类型为 double。覆盖三层乱序嵌套、被覆盖粗数据 NaN、粗细界面两侧、细网格独有信号、周期末格插值、跨多个周期、滤波后的解析差分、刚体旋转涡量/Q、单层周期粗块/双层细块、0/1 延伸连接，以及参数/文件错误。

6 组回归测试在 Release 和 AddressSanitizer/UndefinedBehaviorSanitizer 构建中均通过（含泄漏检查）；CTest 可通过 `ctest --test-dir build-local --output-on-failure` 运行。内存检查使用临时独立构建，沙箱 ptrace 环境不兼容 LeakSanitizer，因此该次检查在沙箱外运行。

真实算例：`/storage/debian3home2/OscillateCyl/f0/inFlow.dat` 和 `DatFlow/Flow0006000000`。

- 全域默认输出为 `1089×897×3`，范围 x=[-7,10]、y=[-7,7]、z=[0,0.03125]；共 2,930,499 点，所有列 double。
- 另用 `97×81×9`、z=[-0.0625,0.0625]（四个周期）、sigma=0.02、order=4 验证延拓与滤波。
- 全域所有变量均为有限值；用独立脚本在 2,036 个点重算源块插值（含界面两侧），最大误差为 0；滤波结果所有物理量及涡量/Q 的跨周期重复值最大差异为 0。
- 测试产物位于 `/tmp/combineblocks-f0`；没有修改源 case。
