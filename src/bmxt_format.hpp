#pragma once

// Writer for the BioMXt (.bmxt) v1 file format.
//
// The on-disk layout mirrors libbiomxt:
//   FileHeader | compressed blocks | row names | column names
//              | block index table | name index table
//
// Values are stored in row-major order inside each block. All multi-byte
// fields use the native (little-endian) byte order, same as libbiomxt v1.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <lz4.h>
#include <zlib.h>
#include <zstd.h>

namespace biomxtr {

enum DataTypeCode : uint8_t {
    DT_INT16 = 1,
    DT_INT32 = 2,
    DT_INT64 = 3,
    DT_FLOAT32 = 4,
    DT_FLOAT64 = 5
};

enum AlgoCode : uint8_t {
    ALGO_ZSTD = 0,
    ALGO_GZIP = 1,
    ALGO_LZ4 = 2
};

inline uint32_t size_of_dtype(int dtype) {
    switch (dtype) {
        case DT_INT16: return sizeof(int16_t);
        case DT_INT32: return sizeof(int32_t);
        case DT_INT64: return sizeof(int64_t);
        case DT_FLOAT32: return sizeof(float);
        case DT_FLOAT64: return sizeof(double);
        default: return 0;
    }
}

inline const char* dtype_name(int dtype) {
    switch (dtype) {
        case DT_INT16: return "int16";
        case DT_INT32: return "int32";
        case DT_INT64: return "int64";
        case DT_FLOAT32: return "float32";
        case DT_FLOAT64: return "float64";
        default: return "unknown";
    }
}

template <typename T>
constexpr const char* cpp_dtype_name() {
    if constexpr (std::is_same_v<T, int16_t>) return "int16";
    else if constexpr (std::is_same_v<T, int32_t>) return "int32";
    else if constexpr (std::is_same_v<T, int64_t>) return "int64";
    else if constexpr (std::is_same_v<T, float>) return "float32";
    else return "float64";
}

#pragma pack(push, 1)
struct FileHeader {
    char magic[4] = {'B', 'M', 'X', 't'};
    uint16_t version = 1;
    uint8_t dtype = 0;
    uint8_t algo = 0;
    uint32_t nrow = 0;
    uint32_t ncol = 0;
    uint32_t block_width = 0;
    uint32_t block_height = 0;
    uint32_t block_count = 0;
    uint32_t padding1 = 0;
    uint64_t block_table_offset = 0;
    uint64_t name_table_offset = 0;
    uint8_t uuid[16] = {0};
};

struct IndexEntry {
    uint64_t offset;
    uint32_t size;
    uint32_t raw_size;
};
#pragma pack(pop)

static_assert(sizeof(FileHeader) == 64, "Unexpected FileHeader size");
static_assert(sizeof(IndexEntry) == 16, "Unexpected IndexEntry size");

inline void generate_uuid(uint8_t out[16]) {
    std::random_device rd;
    std::mt19937_64 gen((static_cast<uint64_t>(rd()) << 32) ^ static_cast<uint64_t>(rd()));
    const uint64_t words[2] = {gen(), gen()};
    std::memcpy(out, words, sizeof(words));
    out[6] = static_cast<uint8_t>((out[6] & 0x0f) | 0x40);
    out[8] = static_cast<uint8_t>((out[8] & 0x3f) | 0x80);
}

inline void compress_block(
    uint8_t algo,
    const void* src,
    size_t src_size,
    std::vector<char>& dst,
    size_t& out_size) {
    switch (algo) {
        case ALGO_ZSTD: {
            const size_t bound = ZSTD_compressBound(src_size);
            if (dst.size() < bound) dst.resize(bound);
            const size_t result = ZSTD_compress(dst.data(), bound, src, src_size, 3);
            if (ZSTD_isError(result)) {
                throw std::runtime_error(
                    std::string("ZSTD compression failed: ") + ZSTD_getErrorName(result));
            }
            out_size = result;
            return;
        }
        case ALGO_GZIP: {
            if (src_size > static_cast<size_t>(std::numeric_limits<uInt>::max())) {
                throw std::runtime_error("GZIP compression failed: input too large for zlib.");
            }
            z_stream zs{};
            int ret = deflateInit2(
                &zs, Z_DEFAULT_COMPRESSION, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY);
            if (ret != Z_OK) {
                throw std::runtime_error(
                    "GZIP compression failed: deflateInit2 returned " + std::to_string(ret) + ".");
            }
            const uLong bound = deflateBound(&zs, static_cast<uLong>(src_size));
            if (bound > static_cast<uLong>(std::numeric_limits<uInt>::max())) {
                deflateEnd(&zs);
                throw std::runtime_error("GZIP compression failed: output bound too large for zlib.");
            }
            try {
                if (dst.size() < static_cast<size_t>(bound)) dst.resize(static_cast<size_t>(bound));
            } catch (...) {
                deflateEnd(&zs);
                throw;
            }
            zs.next_in = static_cast<Bytef*>(const_cast<void*>(src));
            zs.avail_in = static_cast<uInt>(src_size);
            zs.next_out = reinterpret_cast<Bytef*>(dst.data());
            zs.avail_out = static_cast<uInt>(bound);
            ret = deflate(&zs, Z_FINISH);
            const size_t produced = static_cast<size_t>(zs.total_out);
            deflateEnd(&zs);
            if (ret != Z_STREAM_END) {
                throw std::runtime_error(
                    "GZIP compression failed: deflate returned " + std::to_string(ret) + ".");
            }
            out_size = produced;
            return;
        }
        case ALGO_LZ4: {
            if (src_size > static_cast<size_t>(std::numeric_limits<int>::max())) {
                throw std::runtime_error("LZ4 compression failed: input too large for LZ4.");
            }
            const int src_len = static_cast<int>(src_size);
            const int bound = LZ4_compressBound(src_len);
            if (bound <= 0) {
                throw std::runtime_error("LZ4 compression failed: input too large for LZ4.");
            }
            if (dst.size() < static_cast<size_t>(bound)) dst.resize(static_cast<size_t>(bound));
            const int result = LZ4_compress_default(
                static_cast<const char*>(src), dst.data(), src_len, bound);
            if (result <= 0) {
                throw std::runtime_error("LZ4 compression failed: LZ4_compress_default failed.");
            }
            out_size = static_cast<size_t>(result);
            return;
        }
        default:
            throw std::runtime_error(
                "Unsupported compression algorithm [" + std::to_string(static_cast<int>(algo)) + "].");
    }
}

class BlockWriter {
public:
    BlockWriter(
        const std::string& path,
        uint32_t nrow,
        uint32_t ncol,
        uint32_t block_width,
        uint32_t block_height,
        int dtype,
        int algo)
        : algo_(static_cast<uint8_t>(algo)) {
        if (nrow == 0 || ncol == 0) {
            throw std::runtime_error("Matrix must have at least one row and one column.");
        }
        if (block_width == 0 || block_height == 0) {
            throw std::runtime_error("`block_width` and `block_height` must be positive integers.");
        }
        const uint32_t elem_size = size_of_dtype(dtype);
        if (elem_size == 0) {
            throw std::runtime_error("Unsupported data type code [" + std::to_string(dtype) + "].");
        }
        const uint64_t block_bytes =
            static_cast<uint64_t>(block_width) * block_height * elem_size;
        if (block_bytes > std::numeric_limits<uint32_t>::max()) {
            throw std::runtime_error(
                "Block size (block_width * block_height * sizeof(dtype)) exceeds the .bmxt format limit.");
        }
        if (algo != ALGO_ZSTD && algo != ALGO_GZIP && algo != ALGO_LZ4) {
            throw std::runtime_error("Unsupported compression algorithm code [" + std::to_string(algo) + "].");
        }

        const uint64_t nby = (static_cast<uint64_t>(nrow) + block_height - 1) / block_height;
        const uint64_t nbx = (static_cast<uint64_t>(ncol) + block_width - 1) / block_width;
        if (nbx == 0 || nby > std::numeric_limits<uint32_t>::max() / nbx) {
            throw std::runtime_error("Block count exceeds the .bmxt format limit.");
        }
        const uint64_t nblocks = nby * nbx;
        if (nblocks > std::numeric_limits<uint32_t>::max()) {
            throw std::runtime_error("Block count exceeds the .bmxt format limit.");
        }

        header_.dtype = static_cast<uint8_t>(dtype);
        header_.algo = static_cast<uint8_t>(algo);
        header_.nrow = nrow;
        header_.ncol = ncol;
        header_.block_width = block_width;
        header_.block_height = block_height;
        header_.block_count = static_cast<uint32_t>(nblocks);
        generate_uuid(header_.uuid);

        out_.open(path, std::ios::binary | std::ios::trunc);
        if (!out_.is_open()) {
            throw std::runtime_error("Failed to open output file: " + path);
        }
        out_.seekp(static_cast<std::streamoff>(sizeof(FileHeader)));
        if (!out_) {
            throw std::runtime_error("Failed to reserve space for the file header.");
        }
        block_table_.reserve(static_cast<size_t>(nblocks));
    }

    BlockWriter(const BlockWriter&) = delete;
    BlockWriter& operator=(const BlockWriter&) = delete;

    uint32_t block_count() const noexcept {
        return header_.block_count;
    }

    void write_block(const void* data, uint32_t width, uint32_t height, uint32_t elem_size) {
        if (width == 0 || height == 0) {
            throw std::runtime_error("Block dimensions must be positive.");
        }
        const uint64_t raw_u64 = static_cast<uint64_t>(width) * height * elem_size;
        if (raw_u64 > std::numeric_limits<uint32_t>::max()) {
            throw std::runtime_error("Block size exceeds the .bmxt format limit.");
        }
        const uint32_t raw_size = static_cast<uint32_t>(raw_u64);

        size_t out_size = 0;
        compress_block(algo_, data, raw_size, compress_buffer_, out_size);
        if (out_size > std::numeric_limits<uint32_t>::max()) {
            throw std::runtime_error("Compressed block exceeds the .bmxt format limit.");
        }

        const std::streampos pos = out_.tellp();
        if (pos < 0) {
            throw std::runtime_error("Failed to determine output file position.");
        }
        IndexEntry entry;
        entry.offset = static_cast<uint64_t>(pos);
        entry.size = static_cast<uint32_t>(out_size);
        entry.raw_size = raw_size;
        out_.write(compress_buffer_.data(), static_cast<std::streamsize>(out_size));
        if (!out_) {
            throw std::runtime_error("Failed to write a compressed block.");
        }
        block_table_.push_back(entry);
    }

    void finish(
        const std::vector<std::string>& row_names,
        const std::vector<std::string>& col_names) {
        if (row_names.size() != header_.nrow || col_names.size() != header_.ncol) {
            throw std::runtime_error("Name counts do not match matrix dimensions.");
        }

        std::vector<IndexEntry> names_table;
        names_table.reserve(row_names.size() + col_names.size());
        const auto add_name = [&](const std::string& name) {
            if (name.size() > std::numeric_limits<uint32_t>::max()) {
                throw std::runtime_error("A row or column name is too long for the .bmxt format.");
            }
            const std::streampos pos = out_.tellp();
            if (pos < 0) {
                throw std::runtime_error("Failed to determine output file position.");
            }
            IndexEntry entry;
            entry.offset = static_cast<uint64_t>(pos);
            entry.size = static_cast<uint32_t>(name.size());
            entry.raw_size = static_cast<uint32_t>(name.size());
            if (!name.empty()) {
                out_.write(name.data(), static_cast<std::streamsize>(name.size()));
                if (!out_) {
                    throw std::runtime_error("Failed to write row/column name data.");
                }
            }
            names_table.push_back(entry);
        };
        for (const std::string& name : row_names) add_name(name);
        for (const std::string& name : col_names) add_name(name);

        header_.block_count = static_cast<uint32_t>(block_table_.size());
        const std::streampos block_table_pos = out_.tellp();
        if (block_table_pos < 0) {
            throw std::runtime_error("Failed to determine block table offset.");
        }
        header_.block_table_offset = static_cast<uint64_t>(block_table_pos);
        if (!block_table_.empty()) {
            out_.write(
                reinterpret_cast<const char*>(block_table_.data()),
                static_cast<std::streamsize>(block_table_.size() * sizeof(IndexEntry)));
            if (!out_) {
                throw std::runtime_error("Failed to write the block index table.");
            }
        }

        const std::streampos name_table_pos = out_.tellp();
        if (name_table_pos < 0) {
            throw std::runtime_error("Failed to determine name table offset.");
        }
        header_.name_table_offset = static_cast<uint64_t>(name_table_pos);
        if (!names_table.empty()) {
            out_.write(
                reinterpret_cast<const char*>(names_table.data()),
                static_cast<std::streamsize>(names_table.size() * sizeof(IndexEntry)));
            if (!out_) {
                throw std::runtime_error("Failed to write the name index table.");
            }
        }

        out_.seekp(0);
        if (!out_) {
            throw std::runtime_error("Failed to seek to the file header.");
        }
        out_.write(
            reinterpret_cast<const char*>(&header_),
            static_cast<std::streamsize>(sizeof(FileHeader)));
        if (!out_) {
            throw std::runtime_error("Failed to write the file header.");
        }
        out_.close();
        if (out_.fail()) {
            throw std::runtime_error("Failed to close the output file.");
        }
    }

private:
    uint8_t algo_;
    FileHeader header_;
    std::ofstream out_;
    std::vector<IndexEntry> block_table_;
    std::vector<char> compress_buffer_;
};

inline std::string cell_location(uint64_t row, uint64_t col) {
    return "Value at row " + std::to_string(row + 1) + ", column " + std::to_string(col + 1);
}

template <typename In>
inline std::string format_bad_value(In v) {
    if constexpr (std::is_same_v<In, int>) {
        return std::to_string(v);
    } else {
        std::ostringstream oss;
        oss << std::setprecision(17) << v;
        return oss.str();
    }
}

template <typename T, typename In>
inline T convert_cell(In v, uint64_t row, uint64_t col, uint64_t& nonfinite) {
    if constexpr (std::is_integral_v<T>) {
        if constexpr (std::is_same_v<In, int>) {
            if (v == std::numeric_limits<int>::min()) {
                throw std::runtime_error(
                    cell_location(row, col) + " is NA and cannot be stored as " + cpp_dtype_name<T>() + ".");
            }
            if constexpr (std::is_same_v<T, int16_t>) {
                if (v < std::numeric_limits<int16_t>::min() ||
                    v > std::numeric_limits<int16_t>::max()) {
                    throw std::runtime_error(
                        cell_location(row, col) + " (" + std::to_string(v) +
                        ") is out of range for int16.");
                }
            }
            return static_cast<T>(v);
        } else {
            if (!std::isfinite(v)) {
                throw std::runtime_error(
                    cell_location(row, col) + " is NA/NaN/Inf and cannot be stored as " +
                    cpp_dtype_name<T>() + ".");
            }
            if (std::floor(v) != v) {
                throw std::runtime_error(
                    cell_location(row, col) + " (" + format_bad_value(v) +
                    ") is not an integer and cannot be stored as " + cpp_dtype_name<T>() + ".");
            }
            bool out_of_range = false;
            if constexpr (std::is_same_v<T, int64_t>) {
                out_of_range = (v < -9223372036854775808.0) || (v >= 9223372036854775808.0);
            } else {
                out_of_range =
                    v < static_cast<double>(std::numeric_limits<T>::min()) ||
                    v > static_cast<double>(std::numeric_limits<T>::max());
            }
            if (out_of_range) {
                throw std::runtime_error(
                    cell_location(row, col) + " (" + format_bad_value(v) +
                    ") is out of range for " + cpp_dtype_name<T>() + ".");
            }
            return static_cast<T>(v);
        }
    } else {
        if constexpr (std::is_same_v<In, int>) {
            if (v == std::numeric_limits<int>::min()) {
                ++nonfinite;
                return std::numeric_limits<T>::quiet_NaN();
            }
            return static_cast<T>(v);
        } else {
            if (!std::isfinite(v)) ++nonfinite;
            return static_cast<T>(v);
        }
    }
}

template <typename T, typename In>
void write_dense_blocks(
    BlockWriter& writer,
    const In* data,
    uint32_t nrow,
    uint32_t ncol,
    uint32_t block_width,
    uint32_t block_height,
    uint64_t& nonfinite,
    const std::function<void(uint64_t, uint64_t)>& progress = {}) {
    const uint64_t nby = (static_cast<uint64_t>(nrow) + block_height - 1) / block_height;
    const uint64_t nbx = (static_cast<uint64_t>(ncol) + block_width - 1) / block_width;
    std::vector<T> block(static_cast<size_t>(block_width) * block_height);
    for (uint64_t by = 0; by < nby; ++by) {
        const uint32_t r0 = static_cast<uint32_t>(by * block_height);
        const uint32_t h = static_cast<uint32_t>(
            std::min<uint64_t>(block_height, static_cast<uint64_t>(nrow) - r0));
        for (uint64_t bx = 0; bx < nbx; ++bx) {
            const uint32_t c0 = static_cast<uint32_t>(bx * block_width);
            const uint32_t w = static_cast<uint32_t>(
                std::min<uint64_t>(block_width, static_cast<uint64_t>(ncol) - c0));
            // R matrices are column-major; iterate columns so reads are
            // contiguous and scatter into a row-major block that fits in cache.
            for (uint32_t c = 0; c < w; ++c) {
                const In* col = data + static_cast<uint64_t>(c0 + c) * nrow + r0;
                for (uint32_t r = 0; r < h; ++r) {
                    block[static_cast<size_t>(r) * w + c] =
                        convert_cell<T, In>(col[r], r0 + r, c0 + c, nonfinite);
                }
            }
            writer.write_block(block.data(), w, h, static_cast<uint32_t>(sizeof(T)));
        }
        if (progress) progress(by + 1, nby);
    }
}

template <typename T>
void write_sparse_blocks(
    BlockWriter& writer,
    const int* p,
    const int* index,
    const double* values,
    uint32_t nrow,
    uint32_t ncol,
    uint32_t block_width,
    uint32_t block_height,
    uint64_t& nonfinite,
    const std::function<void(uint64_t, uint64_t)>& progress = {}) {
    const uint64_t nby = (static_cast<uint64_t>(nrow) + block_height - 1) / block_height;
    const uint64_t nbx = (static_cast<uint64_t>(ncol) + block_width - 1) / block_width;
    std::vector<T> block(static_cast<size_t>(block_width) * block_height);
    for (uint64_t by = 0; by < nby; ++by) {
        const uint32_t r0 = static_cast<uint32_t>(by * block_height);
        const uint32_t h = static_cast<uint32_t>(
            std::min<uint64_t>(block_height, static_cast<uint64_t>(nrow) - r0));
        const int row_end = static_cast<int>(r0 + h);
        for (uint64_t bx = 0; bx < nbx; ++bx) {
            const uint32_t c0 = static_cast<uint32_t>(bx * block_width);
            const uint32_t w = static_cast<uint32_t>(
                std::min<uint64_t>(block_width, static_cast<uint64_t>(ncol) - c0));
            std::fill(block.begin(), block.begin() + static_cast<size_t>(w) * h, T(0));
            for (uint32_t c = 0; c < w; ++c) {
                const uint32_t col = c0 + c;
                const int start = p[col];
                const int end = p[col + 1];
                if (start == end) continue;
                const int* begin = index + start;
                const int* finish = index + end;
                const int* lo = std::lower_bound(begin, finish, static_cast<int>(r0));
                const int* hi = std::lower_bound(lo, finish, row_end);
                for (const int* it = lo; it != hi; ++it) {
                    const uint32_t row = static_cast<uint32_t>(*it);
                    const size_t value_index = static_cast<size_t>(it - index);
                    block[static_cast<size_t>(row - r0) * w + c] =
                        convert_cell<T, double>(values[value_index], row, col, nonfinite);
                }
            }
            writer.write_block(block.data(), w, h, static_cast<uint32_t>(sizeof(T)));
        }
        if (progress) progress(by + 1, nby);
    }
}

} // namespace biomxtr
