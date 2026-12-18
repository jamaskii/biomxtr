# biomxtr

R package for saving R data as BioMXt (`.bmxt`) block-compressed matrix files.

`biomxtr` 提供 `save_bmxt()`，将 R 中常见的数据形式直接打包为 BioMXt（`.bmxt`）矩阵文件，供 [biomxt-cli](https://github.com/jamaskii/biomxt-cli) 或 [libbiomxt](https://github.com/jamaskii/libbiomxt) 读取。写入器使用 C++（Rcpp）实现，按块流式压缩写出，不会把大矩阵整体展开到内存中。

## 支持的数据形式

- 稠密矩阵（`matrix`，`double` / `integer` / `logical`）
- 数据框（`data.frame`，数值、整数、逻辑列；其他类型会报错）
- 稀疏矩阵（`Matrix` 包：`dgCMatrix`、`dgTMatrix`、`dgRMatrix`、对称/三角/模式矩阵等，内部统一转换为 `dgCMatrix`；稠密 `Matrix` 子类走稠密路径）
- `Seurat` 对象（通过 `assay` / `layer` 选择要导出的 layer，默认 `data`，没有 `data` 时回退 `counts`）

## 安装

依赖系统提供 `zstd`、`lz4`、`zlib` 的开发库（头文件 + 动态库）。`configure` 会优先使用当前激活的 conda/mamba 环境中的 `pkg-config`/前缀，找不到时再通过系统 `pkg-config` 查找，并自动写入 `rpath`。

```bash
micromamba activate seurat
R CMD INSTALL /path/to/biomxtr
```

也可以在 R 中安装：

```r
# 在已激活 seurat 环境的 R 会话中
install.packages(".", repos = NULL, type = "source")
# 或
devtools::install(".")
```

## 使用

```r
library(biomxtr)

# 稠密矩阵
m <- matrix(1:6, nrow = 2,
            dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
info <- save_bmxt(m, "m.bmxt")
info
># <bmxt file> m.bmxt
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

## 与 CLI 配合

生成的文件可直接用 `biomxt-cli` 检查与读取：

```bash
biomxt header m.bmxt
biomxt read m.bmxt -r 1,2 -c 1,2 -m csv
biomxt dump m.bmxt -o m.csv
```

## 测试

```r
testthat::test_local(".")
# 或
R CMD check --no-manual .
```

`tests/testthat/` 中的测试直接解析 `.bmxt` 二进制布局并（对 gzip 块）解压后逐块比对数值，覆盖：稠密矩阵/数据框/稀疏矩阵/Seurat 对象、五种 dtype、三种压缩算法、非整除多块、名称生成与重名告警、Unicode 名称、整数类型校验与失败时保留原文件、非有限值告警、参数校验和 Seurat layer 选择。

## 实现说明

- 格式与 `libbiomxt` v1 保持兼容：文件头（64 字节）、压缩块、行名与列名连续字符串池、块索引表、名称索引表。
- C++ 写入器位于 `src/bmxt_format.hpp` 与 `src/biomxtr.cpp`；压缩参数与 `libbiomxt` 一致（zstd level 3、gzip 标准流、LZ4 原始块）。
- 稀疏矩阵直接从 CSC 的 `p`/`i`/`x` 槽按块做二分定位后写入，不构造完整稠密矩阵。
- 目前包只提供写入接口 `save_bmxt()`。
