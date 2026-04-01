#include <Rcpp.h>
#include <RcppAnnoy.h>
#include <bigmemory/BigMatrix.h>
#include <bigmemory/MatrixAccessor.hpp>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

using namespace Rcpp;

namespace {

enum MetricCode {
  METRIC_EUCLIDEAN = 1,
  METRIC_ANGULAR = 2,
  METRIC_MANHATTAN = 3,
  METRIC_DOT = 4
};

template <typename Distance>
using AnnoyIndexT = Annoy::AnnoyIndex<int, float, Distance, Kiss64Random, RcppAnnoyIndexThreadPolicy>;

inline bool is_double_matrix_type(int matrix_type) {
  return matrix_type == 8;
}

inline bool is_float_matrix_type(int matrix_type) {
  return matrix_type == 6;
}

inline bool is_integer_matrix_type(int matrix_type) {
  return matrix_type == 4;
}

inline void stop_if_null(BigMatrix* ptr, const char* name) {
  if (ptr == NULL) {
    stop("Null big.matrix pointer for `%s`", name);
  }
}

inline void stop_if_null_handle(void* ptr, const char* name) {
  if (ptr == NULL) {
    stop("Null Annoy handle pointer for `%s`", name);
  }
}

inline void validate_annoy_shape(std::size_t nrow, std::size_t ncol, const char* name) {
  if (nrow < 1 || ncol < 1) {
    stop("%s must contain at least one row and one column", name);
  }
  if (nrow > static_cast<std::size_t>(INT_MAX)) {
    stop("%s has too many rows for the Annoy backend", name);
  }
  if (ncol > static_cast<std::size_t>(INT_MAX)) {
    stop("%s has too many columns for the Annoy backend", name);
  }
}

inline void stop_annoy_error(const char* fallback, char* error) {
  std::string message = fallback;
  if (error != NULL) {
    message = error;
    std::free(error);
  }
  stop(message);
}

inline void clear_annoy_error(char* error) {
  if (error != NULL) {
    std::free(error);
  }
}

template <typename T>
class BigMatrixReader {
 public:
  explicit BigMatrixReader(BigMatrix* matrix)
    : nrow_(static_cast<std::size_t>(matrix->nrow())),
      ncol_(static_cast<std::size_t>(matrix->ncol())),
      separated_(matrix->separated_columns()) {
    if (separated_) {
      sep_accessor_.reset(new SepMatrixAccessor<T>(*matrix));
    } else {
      accessor_.reset(new MatrixAccessor<T>(*matrix));
    }
  }

  inline double value(std::size_t row, std::size_t col) const {
    if (separated_) {
      return static_cast<double>((*sep_accessor_)[col][row]);
    }
    return static_cast<double>((*accessor_)[col][row]);
  }

  inline std::size_t nrow() const {
    return nrow_;
  }

  inline std::size_t ncol() const {
    return ncol_;
  }

 private:
  std::size_t nrow_;
  std::size_t ncol_;
  bool separated_;
  std::unique_ptr<MatrixAccessor<T> > accessor_;
  std::unique_ptr<SepMatrixAccessor<T> > sep_accessor_;
};

template <typename T>
class BigMatrixWriter {
 public:
  explicit BigMatrixWriter(BigMatrix* matrix)
    : separated_(matrix->separated_columns()) {
    if (separated_) {
      sep_accessor_.reset(new SepMatrixAccessor<T>(*matrix));
    } else {
      accessor_.reset(new MatrixAccessor<T>(*matrix));
    }
  }

  inline void set(std::size_t row, std::size_t col, T value) {
    if (separated_) {
      (*sep_accessor_)[col][row] = value;
      return;
    }
    (*accessor_)[col][row] = value;
  }

 private:
  bool separated_;
  std::unique_ptr<MatrixAccessor<T> > accessor_;
  std::unique_ptr<SepMatrixAccessor<T> > sep_accessor_;
};

template <typename Reader>
void fill_row_buffer(const Reader& reader,
                     std::size_t row,
                     std::vector<float>& buffer,
                     const char* name) {
  buffer.resize(reader.ncol());
  for (std::size_t col = 0; col < reader.ncol(); ++col) {
    const double value = reader.value(row, col);
    if (!std::isfinite(value)) {
      stop("%s contains non-finite values", name);
    }
    buffer[col] = static_cast<float>(value);
  }
}

class QueryProvider {
 public:
  virtual ~QueryProvider() {}
  virtual std::size_t nrow() const = 0;
  virtual std::size_t ncol() const = 0;
  virtual void fill_row(std::size_t row, std::vector<float>& buffer) const = 0;
};

template <typename T>
class BigMatrixQueryProvider : public QueryProvider {
 public:
  explicit BigMatrixQueryProvider(BigMatrix* matrix)
    : reader_(matrix) {}

  std::size_t nrow() const {
    return reader_.nrow();
  }

  std::size_t ncol() const {
    return reader_.ncol();
  }

  void fill_row(std::size_t row, std::vector<float>& buffer) const {
    fill_row_buffer(reader_, row, buffer, "Query matrix");
  }

 private:
  BigMatrixReader<T> reader_;
};

class DenseQueryProvider : public QueryProvider {
 public:
  explicit DenseQueryProvider(const NumericMatrix& query)
    : query_(query) {}

  std::size_t nrow() const {
    return static_cast<std::size_t>(query_.nrow());
  }

  std::size_t ncol() const {
    return static_cast<std::size_t>(query_.ncol());
  }

  void fill_row(std::size_t row, std::vector<float>& buffer) const {
    buffer.resize(ncol());
    for (std::size_t col = 0; col < ncol(); ++col) {
      const double value = query_(static_cast<int>(row), static_cast<int>(col));
      if (!std::isfinite(value)) {
        stop("Query matrix contains non-finite values");
      }
      buffer[col] = static_cast<float>(value);
    }
  }

 private:
  NumericMatrix query_;
};

class SearchOutput {
 public:
  SearchOutput(std::size_t n_query,
               int k,
               BigMatrix* index_matrix,
               BigMatrix* distance_matrix)
    : k_(k),
      in_memory_(index_matrix == NULL) {
    if (in_memory_) {
      index_.reset(new IntegerMatrix(static_cast<int>(n_query), k_));
      distance_.reset(new NumericMatrix(static_cast<int>(n_query), k_));
    } else {
      if (!is_integer_matrix_type(index_matrix->matrix_type())) {
        stop("`xpIndex` big.matrix must store integers");
      }
      if (static_cast<std::size_t>(index_matrix->nrow()) != n_query ||
          static_cast<int>(index_matrix->ncol()) != k_) {
        stop("`xpIndex` must have shape `n_query x k`");
      }
      index_writer_.reset(new BigMatrixWriter<int>(index_matrix));
      if (distance_matrix != NULL) {
        if (!is_double_matrix_type(distance_matrix->matrix_type())) {
          stop("`xpDistance` big.matrix must store doubles");
        }
        if (static_cast<std::size_t>(distance_matrix->nrow()) != n_query ||
            static_cast<int>(distance_matrix->ncol()) != k_) {
          stop("`xpDistance` must have shape `n_query x k`");
        }
        distance_writer_.reset(new BigMatrixWriter<double>(distance_matrix));
      }
    }
  }

  inline void set(std::size_t row, int col, int index_value, double distance_value) {
    if (in_memory_) {
      (*index_)(static_cast<int>(row), col) = index_value;
      (*distance_)(static_cast<int>(row), col) = distance_value;
      return;
    }
    index_writer_->set(row, static_cast<std::size_t>(col), index_value);
    if (distance_writer_) {
      distance_writer_->set(row, static_cast<std::size_t>(col), distance_value);
    }
  }

  List to_list(std::size_t n_query) const {
    if (in_memory_) {
      return List::create(
        _["index"] = *index_,
        _["distance"] = *distance_,
        _["n_query"] = static_cast<int>(n_query)
      );
    }
    return List::create(_["n_query"] = static_cast<int>(n_query));
  }

 private:
  int k_;
  bool in_memory_;
  std::unique_ptr<IntegerMatrix> index_;
  std::unique_ptr<NumericMatrix> distance_;
  std::unique_ptr<BigMatrixWriter<int> > index_writer_;
  std::unique_ptr<BigMatrixWriter<double> > distance_writer_;
};

template <typename Distance, typename T>
List build_index_from_bigmatrix(BigMatrix* ref_matrix,
                                const std::string& path,
                                int n_trees,
                                bool use_seed,
                                int seed,
                                int build_threads,
                                int block_size,
                                bool progress) {
  BigMatrixReader<T> reader(ref_matrix);
  const std::size_t n_ref = reader.nrow();
  const std::size_t n_dim = reader.ncol();
  validate_annoy_shape(n_ref, n_dim, "Reference matrix");

  AnnoyIndexT<Distance> index(static_cast<int>(n_dim));
  if (use_seed) {
    index.set_seed(static_cast<uint64_t>(seed));
  }
  std::vector<float> buffer(n_dim);
  char* error = NULL;
  if (!index.on_disk_build(path.c_str(), &error)) {
    stop_annoy_error("Failed to initialize Annoy on-disk build", error);
  }

  const std::size_t total_blocks = (n_ref + static_cast<std::size_t>(block_size) - 1) /
    static_cast<std::size_t>(block_size);

  for (std::size_t block_id = 0; block_id < total_blocks; ++block_id) {
    const std::size_t start = block_id * static_cast<std::size_t>(block_size);
    const std::size_t stop = std::min(start + static_cast<std::size_t>(block_size), n_ref);

    for (std::size_t row = start; row < stop; ++row) {
      fill_row_buffer(reader, row, buffer, "Reference matrix");
      error = NULL;
      if (!index.add_item(static_cast<int>(row), buffer.data(), &error)) {
        stop_annoy_error("Failed to add an item to the Annoy index", error);
      }
      clear_annoy_error(error);
    }

    if (progress) {
      Rprintf("Building Annoy index: block %zu/%zu (%zu rows)\n",
              block_id + 1,
              total_blocks,
              stop - start);
    }
    checkUserInterrupt();
  }

  error = NULL;
  if (!index.build(n_trees, build_threads, &error)) {
    stop_annoy_error("Failed to build the Annoy index", error);
  }
  clear_annoy_error(error);
  index.unload();

  return List::create(
    _["n_ref"] = static_cast<int>(n_ref),
    _["n_dim"] = static_cast<int>(n_dim)
  );
}

template <typename T>
List dispatch_build_metric(int metric_code,
                           BigMatrix* ref_matrix,
                           const std::string& path,
                           int n_trees,
                           bool use_seed,
                           int seed,
                           int build_threads,
                           int block_size,
                           bool progress) {
  switch (metric_code) {
  case METRIC_EUCLIDEAN:
    return build_index_from_bigmatrix<Annoy::Euclidean, T>(
      ref_matrix, path, n_trees, use_seed, seed, build_threads, block_size, progress
    );
  case METRIC_ANGULAR:
    return build_index_from_bigmatrix<Annoy::Angular, T>(
      ref_matrix, path, n_trees, use_seed, seed, build_threads, block_size, progress
    );
  case METRIC_MANHATTAN:
    return build_index_from_bigmatrix<Annoy::Manhattan, T>(
      ref_matrix, path, n_trees, use_seed, seed, build_threads, block_size, progress
    );
  case METRIC_DOT:
    return build_index_from_bigmatrix<Annoy::DotProduct, T>(
      ref_matrix, path, n_trees, use_seed, seed, build_threads, block_size, progress
    );
  default:
    stop("Unsupported metric code");
  }
  return List::create();
}

inline std::unique_ptr<QueryProvider> make_query_provider(SEXP xp_query, SEXP query_dense) {
  if (!Rf_isNull(query_dense)) {
    NumericMatrix dense(query_dense);
    return std::unique_ptr<QueryProvider>(new DenseQueryProvider(dense));
  }

  XPtr<BigMatrix> query_ptr(xp_query);
  BigMatrix* query_matrix = query_ptr.get();
  stop_if_null(query_matrix, "query");
  validate_annoy_shape(static_cast<std::size_t>(query_matrix->nrow()),
                       static_cast<std::size_t>(query_matrix->ncol()),
                       "Query matrix");

  if (is_double_matrix_type(query_matrix->matrix_type())) {
    return std::unique_ptr<QueryProvider>(new BigMatrixQueryProvider<double>(query_matrix));
  }
  if (is_float_matrix_type(query_matrix->matrix_type())) {
    return std::unique_ptr<QueryProvider>(new BigMatrixQueryProvider<float>(query_matrix));
  }
  stop("`query` big.matrix must store doubles or floats");
  return std::unique_ptr<QueryProvider>();
}

template <typename Distance>
void validate_loaded_index(AnnoyIndexT<Distance>& index,
                           const std::string& path,
                           int expected_items,
                           bool prefault) {
  char* error = NULL;
  if (!index.load(path.c_str(), prefault, &error)) {
    stop_annoy_error("Failed to load Annoy index", error);
  }
  clear_annoy_error(error);
  if (index.get_n_items() != expected_items) {
    index.unload();
    stop("Loaded Annoy index item count does not match recorded metadata");
  }
}

inline void fill_self_search_row(const std::vector<int>& ids,
                                 const std::vector<float>& distances,
                                 std::size_t row,
                                 SearchOutput& output,
                                 int k) {
  int out_col = 0;
  for (std::size_t i = 0; i < ids.size() && out_col < k; ++i) {
    if (ids[i] == static_cast<int>(row)) {
      continue;
    }
    output.set(row, out_col, ids[i] + 1, static_cast<double>(distances[i]));
    ++out_col;
  }
  if (out_col < k) {
    stop("Annoy returned fewer than `k` neighbours");
  }
}

inline void fill_query_search_row(const std::vector<int>& ids,
                                  const std::vector<float>& distances,
                                  std::size_t row,
                                  SearchOutput& output,
                                  int k) {
  if (static_cast<int>(ids.size()) < k) {
    stop("Annoy returned fewer than `k` neighbours");
  }
  for (int col = 0; col < k; ++col) {
    output.set(
      row,
      col,
      ids[static_cast<std::size_t>(col)] + 1,
      static_cast<double>(distances[static_cast<std::size_t>(col)])
    );
  }
}

template <typename Distance>
List search_loaded_index(AnnoyIndexT<Distance>& index,
                         int n_ref,
                         int n_dim,
                         bool self_search,
                         SEXP xp_query,
                         SEXP query_dense,
                         int k,
                         int search_k,
                         SEXP xp_index,
                         SEXP xp_distance,
                         int block_size,
                         bool progress) {
  if (n_ref < 1 || n_dim < 1) {
    stop("Indexed reference metadata is invalid");
  }

  BigMatrix* index_matrix = NULL;
  BigMatrix* distance_matrix = NULL;
  if (!Rf_isNull(xp_index)) {
    XPtr<BigMatrix> index_ptr(xp_index);
    index_matrix = index_ptr.get();
    stop_if_null(index_matrix, "xpIndex");
  }
  if (!Rf_isNull(xp_distance)) {
    XPtr<BigMatrix> distance_ptr(xp_distance);
    distance_matrix = distance_ptr.get();
    stop_if_null(distance_matrix, "xpDistance");
  }

  std::unique_ptr<QueryProvider> query_provider;
  std::size_t n_query = static_cast<std::size_t>(n_ref);
  if (!self_search) {
    query_provider = make_query_provider(xp_query, query_dense);
    if (query_provider->ncol() != static_cast<std::size_t>(n_dim)) {
      stop("`query` must have the same number of columns as the indexed reference matrix");
    }
    n_query = query_provider->nrow();
  }

  SearchOutput output(n_query, k, index_matrix, distance_matrix);
  const std::size_t total_blocks = (n_query + static_cast<std::size_t>(block_size) - 1) /
    static_cast<std::size_t>(block_size);
  std::vector<float> query_buffer(static_cast<std::size_t>(n_dim));
  std::vector<int> ids;
  std::vector<float> distances;

  for (std::size_t block_id = 0; block_id < total_blocks; ++block_id) {
    const std::size_t start = block_id * static_cast<std::size_t>(block_size);
    const std::size_t stop = std::min(start + static_cast<std::size_t>(block_size), n_query);

    for (std::size_t row = start; row < stop; ++row) {
      ids.clear();
      distances.clear();
      if (self_search) {
        index.get_nns_by_item(
          static_cast<int>(row),
          static_cast<std::size_t>(k + 1),
          search_k,
          &ids,
          &distances
        );
        fill_self_search_row(ids, distances, row, output, k);
      } else {
        query_provider->fill_row(row, query_buffer);
        index.get_nns_by_vector(
          query_buffer.data(),
          static_cast<std::size_t>(k),
          search_k,
          &ids,
          &distances
        );
        fill_query_search_row(ids, distances, row, output, k);
      }
    }

    if (progress) {
      Rprintf("Searching Annoy index: block %zu/%zu (%zu queries)\n",
              block_id + 1,
              total_blocks,
              stop - start);
    }
    checkUserInterrupt();
  }

  return output.to_list(n_query);
}

class AnnoyHandleBase {
 public:
  virtual ~AnnoyHandleBase() {}
  virtual bool is_loaded() const = 0;
  virtual void close() = 0;
  virtual List search(bool self_search,
                      SEXP xp_query,
                      SEXP query_dense,
                      int k,
                      int search_k,
                      SEXP xp_index,
                      SEXP xp_distance,
                      int block_size,
                      bool progress) = 0;
};

template <typename Distance>
class LoadedAnnoyHandle : public AnnoyHandleBase {
 public:
  LoadedAnnoyHandle(const std::string& path,
                    int expected_items,
                    int n_dim,
                    bool prefault)
    : expected_items_(expected_items),
      n_dim_(n_dim),
      index_(n_dim),
      loaded_(false) {
    validate_loaded_index(index_, path, expected_items_, prefault);
    loaded_ = true;
  }

  ~LoadedAnnoyHandle() {
    close();
  }

  bool is_loaded() const {
    return loaded_;
  }

  void close() {
    if (loaded_) {
      index_.unload();
      loaded_ = false;
    }
  }

  List search(bool self_search,
              SEXP xp_query,
              SEXP query_dense,
              int k,
              int search_k,
              SEXP xp_index,
              SEXP xp_distance,
              int block_size,
              bool progress) {
    if (!loaded_) {
      stop("The Annoy index handle is not loaded");
    }
    return search_loaded_index<Distance>(
      index_,
      expected_items_,
      n_dim_,
      self_search,
      xp_query,
      query_dense,
      k,
      search_k,
      xp_index,
      xp_distance,
      block_size,
      progress
    );
  }

 private:
  int expected_items_;
  int n_dim_;
  AnnoyIndexT<Distance> index_;
  bool loaded_;
};

std::unique_ptr<AnnoyHandleBase> dispatch_open_metric(int metric_code,
                                                      const std::string& path,
                                                      int n_ref,
                                                      int n_dim,
                                                      bool prefault) {
  switch (metric_code) {
  case METRIC_EUCLIDEAN:
    return std::unique_ptr<AnnoyHandleBase>(
      new LoadedAnnoyHandle<Annoy::Euclidean>(path, n_ref, n_dim, prefault)
    );
  case METRIC_ANGULAR:
    return std::unique_ptr<AnnoyHandleBase>(
      new LoadedAnnoyHandle<Annoy::Angular>(path, n_ref, n_dim, prefault)
    );
  case METRIC_MANHATTAN:
    return std::unique_ptr<AnnoyHandleBase>(
      new LoadedAnnoyHandle<Annoy::Manhattan>(path, n_ref, n_dim, prefault)
    );
  case METRIC_DOT:
    return std::unique_ptr<AnnoyHandleBase>(
      new LoadedAnnoyHandle<Annoy::DotProduct>(path, n_ref, n_dim, prefault)
    );
  default:
    stop("Unsupported metric code");
  }
  return std::unique_ptr<AnnoyHandleBase>();
}

template <typename Distance>
List search_index(const std::string& path,
                  int n_ref,
                  int n_dim,
                  bool self_search,
                  SEXP xp_query,
                  SEXP query_dense,
                  int k,
                  int search_k,
                  SEXP xp_index,
                  SEXP xp_distance,
                  bool prefault,
                  int block_size,
                  bool progress) {
  AnnoyIndexT<Distance> index(n_dim);
  validate_loaded_index(index, path, n_ref, prefault);
  List result = search_loaded_index<Distance>(
    index, n_ref, n_dim, self_search, xp_query, query_dense, k, search_k,
    xp_index, xp_distance, block_size, progress
  );
  index.unload();
  return result;
}

List dispatch_search_metric(int metric_code,
                            const std::string& path,
                            int n_ref,
                            int n_dim,
                            bool self_search,
                            SEXP xp_query,
                            SEXP query_dense,
                            int k,
                            int search_k,
                            SEXP xp_index,
                            SEXP xp_distance,
                            bool prefault,
                            int block_size,
                            bool progress) {
  switch (metric_code) {
  case METRIC_EUCLIDEAN:
    return search_index<Annoy::Euclidean>(
      path, n_ref, n_dim, self_search, xp_query, query_dense, k, search_k,
      xp_index, xp_distance, prefault, block_size, progress
    );
  case METRIC_ANGULAR:
    return search_index<Annoy::Angular>(
      path, n_ref, n_dim, self_search, xp_query, query_dense, k, search_k,
      xp_index, xp_distance, prefault, block_size, progress
    );
  case METRIC_MANHATTAN:
    return search_index<Annoy::Manhattan>(
      path, n_ref, n_dim, self_search, xp_query, query_dense, k, search_k,
      xp_index, xp_distance, prefault, block_size, progress
    );
  case METRIC_DOT:
    return search_index<Annoy::DotProduct>(
      path, n_ref, n_dim, self_search, xp_query, query_dense, k, search_k,
      xp_index, xp_distance, prefault, block_size, progress
    );
  default:
    stop("Unsupported metric code");
  }
  return List::create();
}

}  // namespace

// [[Rcpp::export]]
List cpp_annoy_build_bigmatrix(SEXP xp_ref,
                               int metric_code,
                               std::string path,
                               int n_trees,
                               int seed,
                               bool use_seed,
                               int build_threads,
                               int block_size,
                               bool progress) {
  XPtr<BigMatrix> ref_ptr(xp_ref);
  BigMatrix* ref_matrix = ref_ptr.get();
  stop_if_null(ref_matrix, "x");

  if (is_double_matrix_type(ref_matrix->matrix_type())) {
    return dispatch_build_metric<double>(
      metric_code, ref_matrix, path, n_trees, use_seed, seed, build_threads, block_size, progress
    );
  }
  if (is_float_matrix_type(ref_matrix->matrix_type())) {
    return dispatch_build_metric<float>(
      metric_code, ref_matrix, path, n_trees, use_seed, seed, build_threads, block_size, progress
    );
  }
  stop("`x` big.matrix must store doubles or floats");
  return List::create();
}

// [[Rcpp::export]]
SEXP cpp_annoy_open_index(int metric_code,
                          std::string path,
                          int n_ref,
                          int n_dim,
                          bool prefault) {
  std::unique_ptr<AnnoyHandleBase> handle = dispatch_open_metric(
    metric_code, path, n_ref, n_dim, prefault
  );
  XPtr<AnnoyHandleBase> ptr(handle.release(), true);
  return ptr;
}

// [[Rcpp::export]]
bool cpp_annoy_is_loaded(SEXP xp_handle) {
  if (TYPEOF(xp_handle) != EXTPTRSXP) {
    return false;
  }
  XPtr<AnnoyHandleBase> handle(xp_handle);
  if (handle.get() == NULL) {
    return false;
  }
  return handle->is_loaded();
}

// [[Rcpp::export]]
bool cpp_annoy_close_index(SEXP xp_handle) {
  if (TYPEOF(xp_handle) != EXTPTRSXP) {
    return false;
  }
  XPtr<AnnoyHandleBase> handle(xp_handle);
  if (handle.get() == NULL) {
    return false;
  }
  const bool was_loaded = handle->is_loaded();
  handle->close();
  return was_loaded;
}

// [[Rcpp::export]]
List cpp_annoy_handle_search(SEXP xp_handle,
                             bool self_search,
                             SEXP xp_query,
                             SEXP query_dense,
                             int k,
                             int search_k,
                             SEXP xp_index,
                             SEXP xp_distance,
                             int block_size,
                             bool progress) {
  XPtr<AnnoyHandleBase> handle(xp_handle);
  stop_if_null_handle(handle.get(), "index");
  return handle->search(
    self_search,
    xp_query,
    query_dense,
    k,
    search_k,
    xp_index,
    xp_distance,
    block_size,
    progress
  );
}

// [[Rcpp::export]]
List cpp_annoy_search(int metric_code,
                      std::string path,
                      int n_ref,
                      int n_dim,
                      bool self_search,
                      SEXP xp_query,
                      SEXP query_dense,
                      int k,
                      int search_k,
                      SEXP xp_index,
                      SEXP xp_distance,
                      bool prefault,
                      int block_size,
                      bool progress) {
  return dispatch_search_metric(
    metric_code, path, n_ref, n_dim, self_search, xp_query, query_dense,
    k, search_k, xp_index, xp_distance, prefault, block_size, progress
  );
}
