#pragma once

// Reader for the BioMXt (.bmxt) v1 file format.
//
// The on-disk layout mirrors libbiomxt and bmxt_format.hpp:
//   FileHeader | compressed blocks | row names | column names
//              | block index table | name index table
//
// Values are stored in row-major order inside each block. All multi-byte
// fields use the native byte order, same as libbiomxt v1.

#include "bmxt_format.hpp"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace biomxtr {

namespace detail {

inline void decompress_block(
    uint8_t algo,
    const void* src,
    size_t src_size,
    void* dst,
    size_t raw_size) {
    switch (algo) {
        case ALGO_ZSTD: {
            const size_t result = ZSTD_decompress(dst, raw_size, src, src_size);
            if (ZSTD_isError(result)) {
                throw std::runtime_error(
                    std::string("ZSTD decompression failed: ") + ZSTD_getErrorName(result));
            }
            if (result != raw_size) {
                throw std::runtime_error(
                    "ZSTD decompression produced " + std::to_string(result) +
                    " bytes, expected " + std::to_string(raw_size) + ".");
            }
            return;
        }
        case ALGO_GZIP: {
            if (src_size > static_cast<size_t>(std::numeric_limits<uInt>::max()) ||
                raw_size > static_cast<size_t>(std::numeric_limits<uInt>::max())) {
                throw std::runtime_error("GZIP decompression failed: buffer too large for zlib.");
            }
            z_stream zs{};
            int ret = inflateInit2(&zs, 15 + 16);
            if (ret != Z_OK) {
                throw std::runtime_error(
                    "GZIP decompression failed: inflateInit2 returned " +
                    std::to_string(ret) + ".");
            }
            zs.next_in = static_cast<Bytef*>(const_cast<void*>(src));
            zs.avail_in = static_cast<uInt>(src_size);
            zs.next_out = static_cast<Bytef*>(dst);
            zs.avail_out = static_cast<uInt>(raw_size);
            ret = inflate(&zs, Z_FINISH);
            const size_t produced = static_cast<size_t>(zs.total_out);
            const uInt remaining_in = zs.avail_in;
            inflateEnd(&zs);
            if (ret != Z_STREAM_END) {
                throw std::runtime_error(
                    "GZIP decompression failed: inflate returned " +
                    std::to_string(ret) + ".");
            }
            if (produced != raw_size) {
                throw std::runtime_error(
                    "GZIP decompression produced " + std::to_string(produced) +
                    " bytes, expected " + std::to_string(raw_size) + ".");
            }
            if (remaining_in != 0) {
                throw std::runtime_error(
                    "GZIP decompression failed: " + std::to_string(remaining_in) +
                    " trailing compressed byte(s).");
            }
            return;
        }
        case ALGO_LZ4: {
            if (src_size > static_cast<size_t>(std::numeric_limits<int>::max()) ||
                raw_size > static_cast<size_t>(std::numeric_limits<int>::max())) {
                throw std::runtime_error("LZ4 decompression failed: buffer too large for LZ4.");
            }
            const int result = LZ4_decompress_safe(
                static_cast<const char*>(src),
                static_cast<char*>(dst),
                static_cast<int>(src_size),
                static_cast<int>(raw_size));
            if (result < 0) {
                throw std::runtime_error("LZ4 decompression failed: malformed block.");
            }
            if (static_cast<size_t>(result) != raw_size) {
                throw std::runtime_error(
                    "LZ4 decompression produced " + std::to_string(result) +
                    " bytes, expected " + std::to_string(raw_size) + ".");
            }
            return;
        }
        default:
            throw std::runtime_error(
                "Unsupported compression algorithm [" +
                std::to_string(static_cast<int>(algo)) + "].");
    }
}

} // namespace detail

class BmxtReader {
public:
    explicit BmxtReader(const std::string& path) {
        in_.open(path, std::ios::binary | std::ios::in);
        if (!in_.is_open()) {
            throw std::runtime_error("Cannot open .bmxt file: " + path);
        }
        in_.seekg(0, std::ios::end);
        const std::streampos end_pos = in_.tellg();
        if (!in_ || end_pos < 0) {
            throw std::runtime_error("Failed to determine file size: " + path);
        }
        file_size_ = static_cast<uint64_t>(end_pos);
        if (file_size_ < sizeof(FileHeader)) {
            throw std::runtime_error(
                "Corrupted .bmxt file: file is smaller than the 64-byte header.");
        }

        read_exact(0, &header_, sizeof(FileHeader));
        if (std::memcmp(header_.magic, "BMXt", 4) != 0) {
            throw std::runtime_error("Corrupted .bmxt file: bad magic.");
        }
        if (header_.version != 1) {
            throw std::runtime_error(
                "Corrupted .bmxt file: unsupported version [" +
                std::to_string(header_.version) + "].");
        }
        if (size_of_dtype(header_.dtype) == 0) {
            throw std::runtime_error(
                "Corrupted .bmxt file: unsupported data type [" +
                std::to_string(static_cast<int>(header_.dtype)) + "].");
        }
        if (static_cast<int>(header_.algo) != ALGO_ZSTD &&
            static_cast<int>(header_.algo) != ALGO_GZIP &&
            static_cast<int>(header_.algo) != ALGO_LZ4) {
            throw std::runtime_error(
                "Corrupted .bmxt file: unsupported compression algorithm [" +
                std::to_string(static_cast<int>(header_.algo)) + "].");
        }
        if (header_.block_width == 0 || header_.block_height == 0) {
            throw std::runtime_error(
                "Corrupted .bmxt file: block width or height is zero.");
        }
        if (header_.nrow == 0 || header_.ncol == 0) {
            throw std::runtime_error(
                "Corrupted .bmxt file: row count or column count is zero.");
        }
        if (header_.nrow > static_cast<uint32_t>(std::numeric_limits<int>::max()) ||
            header_.ncol > static_cast<uint32_t>(std::numeric_limits<int>::max())) {
            throw std::runtime_error(
                "Matrix dimensions exceed the maximum supported by R.");
        }

        // Validate block geometry. Every stored block must fit in the
        // uint32_t raw_size field, which also bounds all per-block products.
        const uint64_t full_block_cells =
            static_cast<uint64_t>(header_.block_width) * header_.block_height;
        const uint32_t elem_size = size_of_dtype(header_.dtype);
        if (full_block_cells >
            static_cast<uint64_t>(std::numeric_limits<uint32_t>::max()) / elem_size) {
            throw std::runtime_error(
                "Corrupted .bmxt file: block size exceeds the format limit.");
        }
        const uint64_t blocks_x =
            (static_cast<uint64_t>(header_.ncol) + header_.block_width - 1) /
            header_.block_width;
        const uint64_t blocks_y =
            (static_cast<uint64_t>(header_.nrow) + header_.block_height - 1) /
            header_.block_height;
        if (blocks_x == 0 || blocks_y == 0 ||
            blocks_y > static_cast<uint64_t>(std::numeric_limits<uint32_t>::max()) / blocks_x) {
            throw std::runtime_error(
                "Corrupted .bmxt file: block count exceeds the format limit.");
        }
        const uint64_t expected_blocks = blocks_x * blocks_y;
        if (static_cast<uint64_t>(header_.block_count) != expected_blocks) {
            throw std::runtime_error(
                "Corrupted .bmxt file: block count [" +
                std::to_string(header_.block_count) + "] does not match expected [" +
                std::to_string(expected_blocks) + "].");
        }
        // Block index table.
        const uint64_t block_table_bytes =
            static_cast<uint64_t>(header_.block_count) * sizeof(IndexEntry);
        if (!range_in_file(header_.block_table_offset, block_table_bytes)) {
            throw std::runtime_error(
                "Corrupted .bmxt file: block table exceeds file size.");
        }
        block_table_.resize(header_.block_count);
        if (block_table_bytes > 0) {
            read_exact(
                header_.block_table_offset,
                block_table_.data(),
                static_cast<size_t>(block_table_bytes));
        }
        max_raw_size_ = 0;
        for (uint64_t i = 0; i < header_.block_count; ++i) {
            const IndexEntry& entry = block_table_[static_cast<size_t>(i)];
            const uint64_t bx = i % blocks_x;
            const uint64_t by = i / blocks_x;
            const uint64_t actual_width =
                std::min<uint64_t>(header_.block_width, header_.ncol - bx * header_.block_width);
            const uint64_t actual_height =
                std::min<uint64_t>(header_.block_height, header_.nrow - by * header_.block_height);
            const uint64_t expected_raw =
                actual_width * actual_height * static_cast<uint64_t>(elem_size);
            if (static_cast<uint64_t>(entry.raw_size) != expected_raw) {
                throw std::runtime_error(
                    "Corrupted .bmxt file: block [" + std::to_string(i) +
                    "] raw size [" + std::to_string(entry.raw_size) +
                    "] does not match expected [" + std::to_string(expected_raw) + "].");
            }
            if (entry.size == 0 || !range_in_file(entry.offset, entry.size)) {
                throw std::runtime_error(
                    "Corrupted .bmxt file: block [" + std::to_string(i) +
                    "] exceeds file size.");
            }
            max_raw_size_ = std::max<uint64_t>(max_raw_size_, entry.raw_size);
        }

        // Name index table.
        const uint64_t name_count =
            static_cast<uint64_t>(header_.nrow) + static_cast<uint64_t>(header_.ncol);
        const uint64_t name_table_bytes = name_count * sizeof(IndexEntry);
        if (!range_in_file(header_.name_table_offset, name_table_bytes)) {
            throw std::runtime_error(
                "Corrupted .bmxt file: name table exceeds file size.");
        }
        std::vector<IndexEntry> name_table(static_cast<size_t>(name_count));
        if (name_table_bytes > 0) {
            read_exact(
                header_.name_table_offset,
                name_table.data(),
                static_cast<size_t>(name_table_bytes));
        }
        for (uint64_t i = 0; i < name_count; ++i) {
            const IndexEntry& entry = name_table[static_cast<size_t>(i)];
            if (!range_in_file(entry.offset, entry.size)) {
                throw std::runtime_error(
                    "Corrupted .bmxt file: name [" + std::to_string(i) +
                    "] exceeds file size.");
            }
            if (entry.size > static_cast<uint32_t>(std::numeric_limits<int>::max())) {
                throw std::runtime_error(
                    "Corrupted .bmxt file: name [" + std::to_string(i) +
                    "] is too long for R.");
            }
        }

        // Names are normally stored back-to-back as one contiguous string
        // pool; read it with a single seek+read and fall back to per-name
        // reads for non-contiguous layouts.
        bool names_contiguous = name_count > 0;
        uint64_t names_base = 0;
        uint64_t names_total = 0;
        if (names_contiguous) {
            names_base = name_table[0].offset;
            uint64_t expected_offset = names_base;
            for (uint64_t i = 0; i < name_count; ++i) {
                const IndexEntry& entry = name_table[static_cast<size_t>(i)];
                if (entry.offset != expected_offset) {
                    names_contiguous = false;
                    break;
                }
                expected_offset += entry.size;
            }
            if (names_contiguous) {
                names_total = expected_offset - names_base;
            }
        }
        std::vector<char> names_pool;
        if (names_contiguous && names_total > 0) {
            names_pool.resize(static_cast<size_t>(names_total));
            read_exact(names_base, names_pool.data(), static_cast<size_t>(names_total));
        }

        const auto load_name = [&](uint64_t table_index, std::string& out) {
            const IndexEntry& entry = name_table[static_cast<size_t>(table_index)];
            if (entry.size == 0) {
                out.clear();
                return;
            }
            if (names_contiguous) {
                const uint64_t rel = entry.offset - names_base;
                out.assign(names_pool.data() + rel, entry.size);
                return;
            }
            out.resize(entry.size);
            read_exact(entry.offset, &out[0], entry.size);
        };

        row_names_.resize(header_.nrow);
        for (uint32_t i = 0; i < header_.nrow; ++i) {
            load_name(i, row_names_[i]);
        }
        col_names_.resize(header_.ncol);
        for (uint32_t i = 0; i < header_.ncol; ++i) {
            load_name(static_cast<uint64_t>(header_.nrow) + i, col_names_[i]);
        }
    }

    BmxtReader(const BmxtReader&) = delete;
    BmxtReader& operator=(const BmxtReader&) = delete;

    const FileHeader& header() const noexcept {
        return header_;
    }

    const std::vector<std::string>& row_names() const noexcept {
        return row_names_;
    }

    const std::vector<std::string>& col_names() const noexcept {
        return col_names_;
    }

    uint64_t max_raw_size() const noexcept {
        return max_raw_size_;
    }

    // Decompress block `index` into `dst`. `dst_size` must equal the block's
    // validated raw_size. `scratch` is reused for the compressed bytes.
    void read_block(
        uint32_t index,
        void* dst,
        size_t dst_size,
        std::vector<char>& scratch) const {
        if (index >= header_.block_count) {
            throw std::runtime_error(
                "Block index [" + std::to_string(index) + "] is out of range.");
        }
        const IndexEntry& entry = block_table_[index];
        if (dst_size != entry.raw_size) {
            throw std::runtime_error(
                "Internal error: block buffer size does not match block raw size.");
        }
        scratch.resize(entry.size);
        read_exact(entry.offset, scratch.data(), entry.size);
        detail::decompress_block(
            header_.algo, scratch.data(), entry.size, dst, entry.raw_size);
    }

private:
    bool range_in_file(uint64_t offset, uint64_t size) const noexcept {
        return offset <= file_size_ && size <= file_size_ - offset;
    }

    void read_exact(uint64_t offset, void* dst, size_t nbytes) const {
        if (nbytes == 0) return;
        if (!range_in_file(offset, nbytes)) {
            throw std::runtime_error("Corrupted .bmxt file: read exceeds file size.");
        }
        in_.clear();
        in_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
        if (!in_) {
            throw std::runtime_error("Failed to seek in .bmxt file.");
        }
        in_.read(static_cast<char*>(dst), static_cast<std::streamsize>(nbytes));
        if (!in_) {
            throw std::runtime_error("Failed to read from .bmxt file.");
        }
    }

    mutable std::ifstream in_;
    uint64_t file_size_ = 0;
    FileHeader header_{};
    uint64_t max_raw_size_ = 0;
    std::vector<IndexEntry> block_table_;
    std::vector<std::string> row_names_;
    std::vector<std::string> col_names_;
};

} // namespace biomxtr
