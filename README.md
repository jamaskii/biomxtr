# biomxtr

R package for reading and saving BioMXt (`.bmxt`) block-compressed matrix files.

`biomxtr` 提供两个接口：

- `save_bmxt()`：将 R 中常见的数据形式直接打包为 BioMXt（`.bmxt`）矩阵文件，供 [biomxt-cli](https://github.com/jamaskii/biomxt-cli) 或 [libbiomxt](https://github.com/jamaskii/libbiomxt) 读取。
- `read_bmxt()`：将 `.bmxt` 文件（无论由 `save_bmxt()`、`biomxt-cli` 还是 `libbiomxt` 生成）读回 R 矩阵，支持按行/列选择，只解压与选择相交的块。

读写器均使用 C++（Rcpp）实现；写入按块流式压缩，读取按块解压，不会一次性展开或压缩整个矩阵。

## 支持的数据形式

`save_bmxt()` 支持：

- 稠密矩阵（`matrix`，`double` / `integer` / `logical`）
- 数据框（`data.frame`，数值、整数、逻辑列；其他类型会报错）
- 稀疏矩阵（`Matrix` 包：`dgCMatrix`、`dgTMatrix`、`dgRMatrix`、对称/三角/模式矩阵等，内部统一转换为 `dgCMatrix`；稠密 `Matrix` 子类走稠密路径）
- `Seurat` 对象（通过 `assay` / `layer` 选择要导出的 layer，默认 `data`，没有 `data` 时回退 `counts`）

`read_bmxt()` 返回稠密矩阵，类型由文件中存储的 dtype 决定：

- `int16` / `int32` -> `integer` 矩阵
- `int64` / `float32` / `float64` -> `double` 矩阵

`int64` 中超出 `+/- 2^53` 且无法用 `double` 精确表示的值会被舍入并给出警告；浮点类型中的 `NA`/`NaN`/`Inf` 按原值保留。R 用最小 32 位整数表示 `NA_integer_`，因此 `int32` 中的 `-2147483648` 读入后会表现为 `NA_integer_`。读取结果总是带有从文件读出的行列名（若保存时没有行列名，文件里会存储生成的 `"1"`, `"2"`, ... 名称）。

## 安装

### 从 GitHub 安装（推荐）

```r
remotes::install_github("jamaskii/biomxtr")
```

仓库目前为私有，需要本机已有可用的 GitHub 凭据（例如运行过 `gh auth login`，或设置环境变量 `GITHUB_PAT` / `GITHUB_TOKEN`）。

依赖系统提供 `zstd`、`lz4`、`zlib` 的开发库（头文件 + 动态库）。`configure` 会优先使用当前激活的 conda/mamba 环境中的 `pkg-config`/前缀，找不到时再通过系统 `pkg-config` 查找，并自动写入 `rpath`。如果 R 运行在 conda/mamba 环境中，请先激活该环境再执行安装，例如：

```bash
micromamba activate seurat
Rscript -e 'remotes::install_github("jamaskii/biomxtr")'
```

### 从本地源码安装（开发时）

```bash
micromamba activate seurat
R CMD INSTALL /path/to/biomxtr
```

或在已激活环境的 R 会话中：

```r
remotes::install_local("/path/to/biomxtr")
```

## 写入：`save_bmxt()`

```r
library(biomxtr)

# 稠密矩阵
m <- matrix(1:6, nrow = 2,
            dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
info <- save_bmxt(m, "m.bmxt")
info
#> <bmxt file> m.bmxt
#>   2 x 3, int32, zstd, block 512 x 512 (1 blocks), 203 B

# 数据框
df <- data.frame(a = c(1.5, 2.5), b = c(3L, 4L), c = c(TRUE, FALSE))
save_bmxt(df, "df.bmxt", algorithm = "gzip")

# 稀疏矩阵
library(Matrix)
sp <- Matrix(c(0, 1, 0, 0, 2, 0), nrow = 3, sparse = TRUE,
             dimnames = list(paste0("g", 1:3), c("cell1", "cell2")))
save_bmxt(sp, "sp.bmxt", dtype = "float32", block_width = 512, block_height = 512)

# Seurat 对象（默认使用 assay 的 data layer，没有则回退 counts）
library(Seurat)
obj <- readRDS("endo.rds")
save_bmxt(obj, "endo_counts.bmxt", assay = "RNA", layer = "counts",
          dtype = "float32", algorithm = "zstd")
save_bmxt(obj, "endo_counts_i32.bmxt", assay = "RNA", layer = "counts",
          dtype = "int32")
```

### 参数

```r
save_bmxt(x, file, ...)

# matrix / data.frame / Matrix 方法
save_bmxt(x, file,
          dtype = NULL,
          algorithm = "zstd",
          block_width = 512L,
          block_height = 512L,
          verbose = FALSE,
          ...)

# Seurat 方法
save_bmxt(x, file, assay = NULL, layer = NULL,
          dtype = NULL, algorithm = "zstd",
          block_width = 512L, block_height = 512L,
          verbose = FALSE, ...)
```

- `file`：输出 `.bmxt` 路径。先写入同目录的临时文件，成功后再原子重命名，失败不会留下半成品或破坏已有文件。
- `dtype`：`NULL`（默认，按输入存储类型保留：`integer`/`logical` -> `int32`，`double` -> `float64`）；也可显式指定 `int16`、`int32`、`int64`、`float32`、`float64`（别名 `float`、`double`、`integer`、`numeric`）。
  - 整数类型会校验所有值必须为范围内有限整数，`NA` 不被允许（否则报错并删除临时文件）。
  - 浮点类型中的 `NA`/`NaN`/`Inf` 按 IEEE-754 存储并给出警告；`NA_integer_` 转浮点时写成 `NaN` 并计入警告。
- `algorithm`：`zstd`（默认）、`gzip`、`lz4`。
- `block_width` / `block_height`：块宽高（单元格数），默认 `512 x 512`。
- `verbose`：`TRUE` 时按块行输出进度。
- `assay` / `layer`：仅在 `Seurat` 方法中使用。`assay = NULL` 使用 `DefaultAssay()`；`layer = NULL` 优先 `"data"`，否则 `"counts"`；指定的 assay/layer 不存在时会报错并列出可用项。

行名/列名缺失时会自动生成 `"1"`, `"2"`, ...；重名会被保留并发出警告（按名称查找返回首次出现的位置，与 `libbiomxt` 约定一致）。

> 注意：`.bmxt` 的块是稠密存储的。稀疏矩阵中的结构零会变成显式零，因此超大的稀疏矩阵建议显式指定 `dtype = "float32"` 或 `"int32"` 以减小文件体积。

## 读取：`read_bmxt()`

```r
# 读取整个矩阵
m2 <- read_bmxt("m.bmxt")

# 选择行/列：支持正整数下标（从 1 开始）或字符名称
sub <- read_bmxt("m.bmxt", rows = c("r2", "r1"), cols = c(3, 1))

# 单行/单列仍返回矩阵（不丢维度）
one <- read_bmxt("m.bmxt", rows = 2, cols = 1)

# 查看读取进度
read_bmxt("m.bmxt", verbose = TRUE)
```

```r
read_bmxt(file, rows = NULL, cols = NULL, verbose = FALSE)
```

- `file`：输入 `.bmxt` 路径。
- `rows` / `cols`：`NULL` 表示全部；也可以是正整数下标向量或字符名称向量。允许重复选择（结果中重复出现），顺序按给定顺序；文件中的重名按“首次出现”解析。暂不支持负下标、逻辑下标。空选择会返回维度为 0 的矩阵。
- `verbose`：`TRUE` 时按块行输出读取进度。

实现上只解压与所选行/列相交的块；整矩阵读取走连续拷贝快路径。

## 与 CLI 配合

`save_bmxt()` 生成的文件可直接用 `biomxt-cli` 检查与读取；`biomxt-cli pack` 生成的文件也可以用 `read_bmxt()` 读入 R：

```bash
biomxt header m.bmxt
biomxt read m.bmxt -r 1,2 -c 1,2 -m csv
biomxt dump m.bmxt -o m.csv
biomxt pack m.csv -o m2.bmxt -a zstd -t float64 -w 512 -h 512
```

```r
m3 <- read_bmxt("m2.bmxt")
```

## 测试

```r
testthat::test_local(".")
# 或
R CMD check --no-manual .
```

`tests/testthat/` 覆盖：

- `save_bmxt()`：直接解析 `.bmxt` 二进制布局并逐块解压比对数值，覆盖稠密矩阵/数据框/稀疏矩阵/Seurat 对象、五种 dtype、三种压缩算法、非整除多块、名称生成与重名告警、Unicode 名称、整数类型校验与失败时保留原文件、非有限值告警、参数校验和 Seurat layer 选择。
- `read_bmxt()`：五种 dtype × 三种算法的往返读取、行列选择（下标/名称/乱序/重复/空选择）、特殊浮点值、异常名称、重名按首次出现解析、`int64` 精度告警、损坏文件校验（截断、非法头字段、块表/名称表越界、损坏块数据等）以及参数校验；另与 `biomxt-cli` 做交叉验证。

## 实现说明

- 格式与 `libbiomxt` v1 保持兼容：文件头（64 字节）、压缩块、行名与列名连续字符串池、块索引表、名称索引表。多字节字段按本机字节序（常见平台为小端）存储。
- C++ 写入器位于 `src/bmxt_format.hpp` 与 `src/biomxtr.cpp`；读取器位于 `src/bmxt_reader.hpp` 与 `src/biomxtr.cpp`。压缩参数与 `libbiomxt` 一致（zstd level 3、gzip 标准流、LZ4 原始块）。
- 稀疏矩阵直接从 CSC 的 `p`/`i`/`x` 槽按块做二分定位后写入，不构造完整稠密矩阵。
- 读取时在构造阶段完整校验文件头、块表、名称表及每块压缩/原始大小；解压后校验输出字节数，避免越界与解压炸弹。
