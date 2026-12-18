#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "bmxt_format.hpp"
#include "bmxt_reader.hpp"

namespace {

std::vector<std::string> extract_name_vector(SEXP names, const char* what) {
    if (TYPEOF(names) != STRSXP) {
        throw std::runtime_error(std::string("`") + what + "` must be a character vector.");
    }
    const R_xlen_t n = XLENGTH(names);
    std::vector<std::string> out;
    out.reserve(static_cast<size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
        const SEXP elt = STRING_ELT(names, i);
        if (elt == NA_STRING) {
            throw std::runtime_error(std::string("`") + what + "` contains NA.");
        }
        out.emplace_back(Rf_translateCharUTF8(elt));
    }
    return out;
}

template <typename In>
void dispatch_dense(
    biomxtr::BlockWriter& writer,
    const In* data,
    uint32_t nrow,
    uint32_t ncol,
    int dtype,
    uint32_t block_width,
    uint32_t block_height,
    uint64_t& nonfinite,
    const std::function<void(uint64_t, uint64_t)>& progress) {
    switch (dtype) {
        case biomxtr::DT_INT16:
            biomxtr::write_dense_blocks<int16_t, In>(
                writer, data, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_INT32:
            biomxtr::write_dense_blocks<int32_t, In>(
                writer, data, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_INT64:
            biomxtr::write_dense_blocks<int64_t, In>(
                writer, data, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_FLOAT32:
            biomxtr::write_dense_blocks<float, In>(
                writer, data, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_FLOAT64:
            biomxtr::write_dense_blocks<double, In>(
                writer, data, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        default:
            throw std::runtime_error(
                "Unsupported data type code [" + std::to_string(dtype) + "].");
    }
}

void dispatch_sparse(
    biomxtr::BlockWriter& writer,
    const int* p,
    const int* index,
    const double* values,
    uint32_t nrow,
    uint32_t ncol,
    int dtype,
    uint32_t block_width,
    uint32_t block_height,
    uint64_t& nonfinite,
    const std::function<void(uint64_t, uint64_t)>& progress) {
    switch (dtype) {
        case biomxtr::DT_INT16:
            biomxtr::write_sparse_blocks<int16_t>(
                writer, p, index, values, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_INT32:
            biomxtr::write_sparse_blocks<int32_t>(
                writer, p, index, values, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_INT64:
            biomxtr::write_sparse_blocks<int64_t>(
                writer, p, index, values, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_FLOAT32:
            biomxtr::write_sparse_blocks<float>(
                writer, p, index, values, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        case biomxtr::DT_FLOAT64:
            biomxtr::write_sparse_blocks<double>(
                writer, p, index, values, nrow, ncol, block_width, block_height, nonfinite, progress);
            break;
        default:
            throw std::runtime_error(
                "Unsupported data type code [" + std::to_string(dtype) + "].");
    }
}

// ---------------------------------------------------------------------------
// Reader helpers
// ---------------------------------------------------------------------------

std::string format_number(double value) {
    std::ostringstream oss;
    oss << std::setprecision(17) << value;
    return oss.str();
}

std::vector<uint32_t> resolve_selection(
    SEXP sel,
    const std::vector<std::string>& names,
    const char* what,
    const char* item) {
    const uint32_t n = static_cast<uint32_t>(names.size());
    const std::string kind(what);
    const std::string item_kind(item);
    std::vector<uint32_t> out;

    if (sel == R_NilValue) {
        out.resize(n);
        for (uint32_t i = 0; i < n; ++i) out[i] = i;
        return out;
    }

    const R_xlen_t len = XLENGTH(sel);
    if (len > static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
        throw std::runtime_error(
            "`" + kind + "` selection is too large for an R matrix.");
    }
    out.reserve(static_cast<size_t>(len));

    switch (TYPEOF(sel)) {
        case INTSXP: {
            const int* p = INTEGER(sel);
            for (R_xlen_t i = 0; i < len; ++i) {
                if (p[i] == NA_INTEGER) {
                    throw std::runtime_error(
                        "`" + kind + "` contains NA at position " +
                        std::to_string(i + 1) + ".");
                }
                if (p[i] < 1 || static_cast<uint32_t>(p[i]) > n) {
                    throw std::runtime_error(
                        "`" + kind + "` index " + std::to_string(p[i]) +
                        " at position " + std::to_string(i + 1) +
                        " is out of bounds [1, " + std::to_string(n) + "].");
                }
                out.push_back(static_cast<uint32_t>(p[i] - 1));
            }
            return out;
        }
        case REALSXP: {
            const double* p = REAL(sel);
            for (R_xlen_t i = 0; i < len; ++i) {
                const double v = p[i];
                if (ISNAN(v)) {
                    throw std::runtime_error(
                        "`" + kind + "` contains NA/NaN at position " +
                        std::to_string(i + 1) + ".");
                }
                if (!std::isfinite(v) || std::floor(v) != v) {
                    throw std::runtime_error(
                        "`" + kind + "` value " + format_number(v) +
                        " at position " + std::to_string(i + 1) +
                        " is not a whole number.");
                }
                if (v < 1.0 || v > static_cast<double>(n)) {
                    throw std::runtime_error(
                        "`" + kind + "` index " + format_number(v) +
                        " at position " + std::to_string(i + 1) +
                        " is out of bounds [1, " + std::to_string(n) + "].");
                }
                out.push_back(static_cast<uint32_t>(v - 1.0));
            }
            return out;
        }
        case STRSXP: {
            std::unordered_map<std::string, uint32_t> lookup;
            lookup.reserve(names.size() + 1);
            for (uint32_t i = 0; i < n; ++i) {
                // emplace keeps the first occurrence for duplicate names.
                lookup.emplace(names[i], i);
            }
            for (R_xlen_t i = 0; i < len; ++i) {
                const SEXP elt = STRING_ELT(sel, i);
                if (elt == NA_STRING) {
                    throw std::runtime_error(
                        "`" + kind + "` contains NA at position " +
                        std::to_string(i + 1) + ".");
                }
                const std::string key(Rf_translateCharUTF8(elt));
                const auto it = lookup.find(key);
                if (it == lookup.end()) {
                    throw std::runtime_error(
                        "Unknown " + item_kind + " name '" + key + "' at position " +
                        std::to_string(i + 1) + ".");
                }
                out.push_back(it->second);
            }
            return out;
        }
        default:
            throw std::runtime_error(
                "`" + kind + "` must be NULL, a positive integer vector, or a character vector of names.");
    }
}

Rcpp::CharacterVector make_char_vector(
    const std::vector<std::string>& names,
    const std::vector<uint32_t>& selection) {
    Rcpp::CharacterVector out(static_cast<int>(selection.size()));
    for (size_t i = 0; i < selection.size(); ++i) {
        const std::string& name = names[selection[i]];
        SET_STRING_ELT(
            out,
            static_cast<R_xlen_t>(i),
            Rf_mkCharLenCE(name.data(), static_cast<int>(name.size()), CE_UTF8));
    }
    return out;
}

struct ScatterMap {
    // CSR map from source index -> positions in the output selection.
    std::vector<uint32_t> offsets;
    std::vector<uint32_t> positions;
};

ScatterMap build_scatter_map(
    const std::vector<uint32_t>& selection,
    uint32_t nsrc) {
    ScatterMap map;
    map.offsets.assign(static_cast<size_t>(nsrc) + 1, 0);
    for (uint32_t src : selection) {
        ++map.offsets[src + 1];
    }
    for (uint32_t i = 0; i < nsrc; ++i) {
        map.offsets[i + 1] += map.offsets[i];
    }
    map.positions.resize(selection.size());
    std::vector<uint32_t> cursor(map.offsets.begin(), map.offsets.end() - 1);
    for (size_t out_pos = 0; out_pos < selection.size(); ++out_pos) {
        const uint32_t src = selection[out_pos];
        map.positions[cursor[src]++] = static_cast<uint32_t>(out_pos);
    }
    return map;
}

bool is_identity_selection(const std::vector<uint32_t>& selection, uint32_t n) {
    if (selection.size() != n) return false;
    for (uint32_t i = 0; i < n; ++i) {
        if (selection[i] != i) return false;
    }
    return true;
}

uint64_t int64_magnitude(int64_t v) {
    return v < 0 ? static_cast<uint64_t>(-(v + 1)) + 1ULL
                 : static_cast<uint64_t>(v);
}

template <typename SrcT, typename OutT>
struct ValueConverter {
    static inline OutT convert(SrcT v, uint64_t&) {
        return static_cast<OutT>(v);
    }
};

template <>
struct ValueConverter<int64_t, double> {
    static inline double convert(int64_t v, uint64_t& lossy) {
        uint64_t mag = int64_magnitude(v);
        uint64_t reduced = mag;
        while (reduced > (1ULL << 53) && (reduced & 1ULL) == 0ULL) {
            reduced >>= 1;
        }
        if (reduced > (1ULL << 53)) {
            ++lossy;
        }
        return static_cast<double>(v);
    }
};

template <typename SrcT, typename OutT>
void read_impl(
    const biomxtr::BmxtReader& reader,
    const std::vector<uint32_t>& sel_rows,
    const std::vector<uint32_t>& sel_cols,
    OutT* out,
    uint32_t out_nrow,
    bool verbose,
    uint64_t& lossy) {
    const biomxtr::FileHeader& header = reader.header();
    const uint32_t bw = header.block_width;
    const uint32_t bh = header.block_height;
    const uint64_t nbx =
        (static_cast<uint64_t>(header.ncol) + bw - 1) / bw;
    const uint64_t nby =
        (static_cast<uint64_t>(header.nrow) + bh - 1) / bh;

    std::vector<SrcT> block(
        static_cast<size_t>(reader.max_raw_size() / sizeof(SrcT)));
    std::vector<char> scratch;

    if (is_identity_selection(sel_rows, header.nrow) &&
        is_identity_selection(sel_cols, header.ncol)) {
        for (uint64_t by = 0; by < nby; ++by) {
            const uint32_t r0 = static_cast<uint32_t>(by * bh);
            const uint32_t hgt = static_cast<uint32_t>(
                std::min<uint64_t>(bh, static_cast<uint64_t>(header.nrow) - r0));
            for (uint64_t bx = 0; bx < nbx; ++bx) {
                const uint32_t c0 = static_cast<uint32_t>(bx * bw);
                const uint32_t wid = static_cast<uint32_t>(
                    std::min<uint64_t>(bw, static_cast<uint64_t>(header.ncol) - c0));
                const uint32_t block_index =
                    static_cast<uint32_t>(by * nbx + bx);
                reader.read_block(
                    block_index,
                    block.data(),
                    static_cast<size_t>(wid) * hgt * sizeof(SrcT),
                    scratch);
                for (uint32_t c = 0; c < wid; ++c) {
                    OutT* dest =
                        out + static_cast<size_t>(c0 + c) * out_nrow + r0;
                    for (uint32_t r = 0; r < hgt; ++r) {
                        dest[r] = ValueConverter<SrcT, OutT>::convert(
                            block[static_cast<size_t>(r) * wid + c], lossy);
                    }
                }
            }
            if (verbose) {
                Rcpp::Rcout << "  reading row block " << (by + 1) << "/"
                            << nby << std::endl;
            }
        }
        return;
    }

    const ScatterMap row_map = build_scatter_map(sel_rows, header.nrow);
    const ScatterMap col_map = build_scatter_map(sel_cols, header.ncol);
    std::vector<uint8_t> need_by(static_cast<size_t>(nby), 0);
    std::vector<uint8_t> need_bx(static_cast<size_t>(nbx), 0);
    for (uint32_t src : sel_rows) need_by[src / bh] = 1;
    for (uint32_t src : sel_cols) need_bx[src / bw] = 1;

    for (uint64_t by = 0; by < nby; ++by) {
        if (!need_by[static_cast<size_t>(by)]) continue;
        const uint32_t r0 = static_cast<uint32_t>(by * bh);
        const uint32_t hgt = static_cast<uint32_t>(
            std::min<uint64_t>(bh, static_cast<uint64_t>(header.nrow) - r0));
        for (uint64_t bx = 0; bx < nbx; ++bx) {
            if (!need_bx[static_cast<size_t>(bx)]) continue;
            const uint32_t c0 = static_cast<uint32_t>(bx * bw);
            const uint32_t wid = static_cast<uint32_t>(
                std::min<uint64_t>(bw, static_cast<uint64_t>(header.ncol) - c0));
            const uint32_t block_index =
                static_cast<uint32_t>(by * nbx + bx);
            reader.read_block(
                block_index,
                block.data(),
                static_cast<size_t>(wid) * hgt * sizeof(SrcT),
                scratch);

            for (uint32_t c = 0; c < wid; ++c) {
                const uint32_t src_col = c0 + c;
                const uint32_t col_begin = col_map.offsets[src_col];
                const uint32_t col_end = col_map.offsets[src_col + 1];
                if (col_begin == col_end) continue;
                for (uint32_t r = 0; r < hgt; ++r) {
                    const uint32_t src_row = r0 + r;
                    const uint32_t row_begin = row_map.offsets[src_row];
                    const uint32_t row_end = row_map.offsets[src_row + 1];
                    if (row_begin == row_end) continue;
                    const OutT value = ValueConverter<SrcT, OutT>::convert(
                        block[static_cast<size_t>(r) * wid + c], lossy);
                    for (uint32_t oc = col_begin; oc < col_end; ++oc) {
                        OutT* dest =
                            out + static_cast<size_t>(col_map.positions[oc]) * out_nrow;
                        for (uint32_t orow = row_begin; orow < row_end; ++orow) {
                            dest[row_map.positions[orow]] = value;
                        }
                    }
                }
            }
        }
        if (verbose) {
            Rcpp::Rcout << "  reading row block " << (by + 1) << "/"
                        << nby << std::endl;
        }
    }
}

} // namespace

// [[Rcpp::export]]
Rcpp::List cpp_write_bmxt(
    SEXP x,
    SEXP row_names_sexp,
    SEXP col_names_sexp,
    std::string path,
    int dtype,
    int algo,
    int block_width,
    int block_height,
    bool verbose) {
    try {
        if (block_width <= 0 || block_height <= 0) {
            throw std::runtime_error("`block_width` and `block_height` must be positive integers.");
        }
        const uint32_t bw = static_cast<uint32_t>(block_width);
        const uint32_t bh = static_cast<uint32_t>(block_height);

        std::vector<std::string> row_names = extract_name_vector(row_names_sexp, "row names");
        std::vector<std::string> col_names = extract_name_vector(col_names_sexp, "column names");

        std::function<void(uint64_t, uint64_t)> progress;
        if (verbose) {
            progress = [](uint64_t done, uint64_t total) {
                Rcpp::Rcout << "  writing row block " << done << "/" << total << std::endl;
            };
        }

        const bool is_sparse = Rf_isS4(x) && Rf_inherits(x, "dgCMatrix");
        const bool is_dense =
            !is_sparse && Rf_isMatrix(x) && (TYPEOF(x) == REALSXP || TYPEOF(x) == INTSXP);

        if (!is_sparse && !is_dense) {
            throw std::runtime_error(
                "`x` must be a dense numeric/integer matrix or a dgCMatrix sparse matrix.");
        }

        uint32_t nrow = 0;
        uint32_t ncol = 0;
        uint64_t nonfinite = 0;
        uint32_t block_count = 0;

        if (is_sparse) {
            const SEXP dim_s = R_do_slot(x, Rf_install("Dim"));
            if (TYPEOF(dim_s) != INTSXP || XLENGTH(dim_s) != 2) {
                throw std::runtime_error("Sparse matrix has an invalid Dim slot.");
            }
            const int nr = INTEGER(dim_s)[0];
            const int nc = INTEGER(dim_s)[1];
            if (nr <= 0 || nc <= 0) {
                throw std::runtime_error("Matrix must have at least one row and one column.");
            }
            nrow = static_cast<uint32_t>(nr);
            ncol = static_cast<uint32_t>(nc);
            if (row_names.size() != nrow || col_names.size() != ncol) {
                throw std::runtime_error("Name counts do not match matrix dimensions.");
            }

            const SEXP p_s = R_do_slot(x, Rf_install("p"));
            const SEXP i_s = R_do_slot(x, Rf_install("i"));
            const SEXP v_s = R_do_slot(x, Rf_install("x"));
            if (TYPEOF(p_s) != INTSXP || TYPEOF(i_s) != INTSXP || TYPEOF(v_s) != REALSXP) {
                throw std::runtime_error(
                    "Sparse matrix must be a dgCMatrix with integer p/i and double x slots.");
            }
            if (XLENGTH(p_s) != static_cast<R_xlen_t>(ncol) + 1) {
                throw std::runtime_error("Sparse matrix has an invalid p slot length.");
            }
            const int* p = INTEGER(p_s);
            const int* index = INTEGER(i_s);
            const double* values = REAL(v_s);
            if (p[0] != 0) {
                throw std::runtime_error("Sparse matrix p slot must start at 0.");
            }
            const int nnz = p[ncol];
            if (nnz < 0 || static_cast<R_xlen_t>(nnz) != XLENGTH(i_s) ||
                static_cast<R_xlen_t>(nnz) != XLENGTH(v_s)) {
                throw std::runtime_error("Sparse matrix has inconsistent p/i/x slot lengths.");
            }
            for (uint32_t c = 0; c < ncol; ++c) {
                const int start = p[c];
                const int end = p[c + 1];
                if (start < 0 || end < start || end > nnz) {
                    throw std::runtime_error("Sparse matrix has an invalid p slot.");
                }
                int prev = -1;
                for (int k = start; k < end; ++k) {
                    const int r = index[k];
                    if (r < 0 || r >= nr) {
                        throw std::runtime_error("Sparse matrix has a row index out of range.");
                    }
                    if (r <= prev) {
                        throw std::runtime_error(
                            "Sparse matrix row indices must be strictly increasing within each column; "
                            "convert with as(x, \"CsparseMatrix\") first.");
                    }
                    prev = r;
                }
            }

            biomxtr::BlockWriter writer(
                path, nrow, ncol, bw, bh, dtype, algo);
            dispatch_sparse(
                writer, p, index, values, nrow, ncol, dtype, bw, bh, nonfinite, progress);
            writer.finish(row_names, col_names);
            block_count = writer.block_count();
        } else {
            const SEXP dim_s = Rf_getAttrib(x, R_DimSymbol);
            if (TYPEOF(dim_s) != INTSXP || XLENGTH(dim_s) != 2) {
                throw std::runtime_error("`x` has invalid matrix dimensions.");
            }
            const int nr = INTEGER(dim_s)[0];
            const int nc = INTEGER(dim_s)[1];
            if (nr <= 0 || nc <= 0) {
                throw std::runtime_error("Matrix must have at least one row and one column.");
            }
            nrow = static_cast<uint32_t>(nr);
            ncol = static_cast<uint32_t>(nc);
            if (row_names.size() != nrow || col_names.size() != ncol) {
                throw std::runtime_error("Name counts do not match matrix dimensions.");
            }
            const R_xlen_t expected =
                static_cast<R_xlen_t>(nrow) * static_cast<R_xlen_t>(ncol);
            if (XLENGTH(x) != expected) {
                throw std::runtime_error("Matrix length does not match its dimensions.");
            }

            biomxtr::BlockWriter writer(
                path, nrow, ncol, bw, bh, dtype, algo);
            if (TYPEOF(x) == REALSXP) {
                dispatch_dense<double>(
                    writer, REAL(x), nrow, ncol, dtype, bw, bh, nonfinite, progress);
            } else {
                dispatch_dense<int>(
                    writer, INTEGER(x), nrow, ncol, dtype, bw, bh, nonfinite, progress);
            }
            writer.finish(row_names, col_names);
            block_count = writer.block_count();
        }

        return Rcpp::List::create(
            Rcpp::Named("block_count") = static_cast<double>(block_count),
            Rcpp::Named("nonfinite") = static_cast<double>(nonfinite));
    } catch (const std::exception& e) {
        Rcpp::stop(std::string(e.what()));
    } catch (...) {
        Rcpp::stop("Unknown error while writing .bmxt file.");
    }
    return Rcpp::List::create();
}

// [[Rcpp::export]]
Rcpp::List cpp_read_bmxt(
    std::string path,
    SEXP rows_sexp,
    SEXP cols_sexp,
    bool verbose) {
    try {
        const biomxtr::BmxtReader reader(path);
        const biomxtr::FileHeader& header = reader.header();

        const uint64_t total_cells =
            static_cast<uint64_t>(header.nrow) * header.ncol;
        if (total_cells > static_cast<uint64_t>(R_XLEN_T_MAX)) {
            throw std::runtime_error(
                "Matrix dimensions exceed the maximum supported by R.");
        }

        const std::vector<uint32_t> sel_rows =
            resolve_selection(rows_sexp, reader.row_names(), "rows", "row");
        const std::vector<uint32_t> sel_cols =
            resolve_selection(cols_sexp, reader.col_names(), "cols", "column");

        const int out_nrow = static_cast<int>(sel_rows.size());
        const int out_ncol = static_cast<int>(sel_cols.size());
        uint64_t lossy = 0;

        Rcpp::List result;
        if (header.dtype == biomxtr::DT_INT16 || header.dtype == biomxtr::DT_INT32) {
            Rcpp::IntegerMatrix mat(out_nrow, out_ncol);
            if (header.dtype == biomxtr::DT_INT16) {
                read_impl<int16_t, int>(
                    reader, sel_rows, sel_cols, INTEGER(mat),
                    static_cast<uint32_t>(out_nrow), verbose, lossy);
            } else {
                read_impl<int32_t, int>(
                    reader, sel_rows, sel_cols, INTEGER(mat),
                    static_cast<uint32_t>(out_nrow), verbose, lossy);
            }
            mat.attr("dimnames") = Rcpp::List::create(
                make_char_vector(reader.row_names(), sel_rows),
                make_char_vector(reader.col_names(), sel_cols));
            result = Rcpp::List::create(
                Rcpp::Named("matrix") = mat,
                Rcpp::Named("lossy_int64") = static_cast<double>(lossy));
        } else {
            Rcpp::NumericMatrix mat(out_nrow, out_ncol);
            switch (header.dtype) {
                case biomxtr::DT_INT64:
                    read_impl<int64_t, double>(
                        reader, sel_rows, sel_cols, REAL(mat),
                        static_cast<uint32_t>(out_nrow), verbose, lossy);
                    break;
                case biomxtr::DT_FLOAT32:
                    read_impl<float, double>(
                        reader, sel_rows, sel_cols, REAL(mat),
                        static_cast<uint32_t>(out_nrow), verbose, lossy);
                    break;
                case biomxtr::DT_FLOAT64:
                    read_impl<double, double>(
                        reader, sel_rows, sel_cols, REAL(mat),
                        static_cast<uint32_t>(out_nrow), verbose, lossy);
                    break;
                default:
                    throw std::runtime_error(
                        "Unsupported data type code [" +
                        std::to_string(static_cast<int>(header.dtype)) + "].");
            }
            mat.attr("dimnames") = Rcpp::List::create(
                make_char_vector(reader.row_names(), sel_rows),
                make_char_vector(reader.col_names(), sel_cols));
            result = Rcpp::List::create(
                Rcpp::Named("matrix") = mat,
                Rcpp::Named("lossy_int64") = static_cast<double>(lossy));
        }
        return result;
    } catch (const std::exception& e) {
        Rcpp::stop(std::string(e.what()));
    } catch (...) {
        Rcpp::stop("Unknown error while reading .bmxt file.");
    }
    return Rcpp::List::create();
}
