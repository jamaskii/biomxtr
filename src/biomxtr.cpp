#include <Rcpp.h>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "bmxt_format.hpp"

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
