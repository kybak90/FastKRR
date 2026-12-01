#' Predict responses for new data using fitted KRR model
#'
#' Generates predictions from a fitted Kernel Ridge Regression (KRR) model
#' for new data.
#'
#' @param object A S3 object of class \code{krr} created by \code{\link{fastkrr}}.
#' @param newdata A numeric design matrix containing new observations
#'                for which predictions are to be made. If \code{newdata} is missing, the function returns fitted values.
#' @param ... Additional arguments (currently ignored).
#'
#' @details
#' Predictions use the \code{n_threads} value stored in the fitted model, that is,
#' the number of threads chosen when the model was fitted (\code{1} by default).
#'
#' @return A numeric vector of predicted values corresponding to \code{newdata} or fitted values.
#'
#' @seealso \code{\link{fastkrr}}, \code{\link{make_kernel}}
#'
#' @examples
#' # Data setting
#' n = 30
#' d = 1
#'
#' X = matrix(runif(n*d, 0, 1), nrow = n, ncol = d)
#' y = sin(2 * pi * rowMeans(X)^3) + rnorm(n, mean = 0, sd = 0.1)
#'
#' data = data.frame(X, y = y)
#'
#' lambda = 1e-4
#' rho = 1
#'
#' # Fitting model: pivoted
#' model = fastkrr(data = data, response = "y",
#'                 kernel = "gaussian", rho = rho, lambda = lambda, opt = "pivoted")
#'
#' # Predict
#' new_n = 50
#' new_x = matrix(runif(new_n*d, 0, 1), nrow = new_n, ncol = d)
#' new_y = as.vector(sin(2*pi*rowMeans(new_x)^3) + rnorm(new_n, 0, 0.1))
#'
#' pred = predict(model, new_x)
#' crossprod(pred - new_y) / new_n
#'
#' @importFrom stats predict
#' @export
predict.krr = function(object, newdata, ...){
  if(missing(newdata)) return(object$fitted.values)
  n_threads = if (is.null(object$n_threads)) 1 else object$n_threads

  if(object$opt == "rff"){
    x_new = newdata
    W = object$W
    b = object$b
    coef = object$coefficients
    Z_new = make_Z(x_new, W = W, b = b, n_threads = n_threads)

    return(as.vector(Z_new %*% coef))
  }else{
    x_new = newdata
    x = object$x
    kernel = object$kernel
    rho = object$rho
    coef = object$coefficients

    K_new = make_kernel(x, x_new, kernel = kernel, rho = rho, n_threads = n_threads)

    return(as.vector(K_new %*% coef))
  }
}


#' Fit kernel ridge regression using exact or approximate methods
#'
#' This function performs kernel ridge regression (KRR).
#' The regularization parameter \eqn{\lambda} can be supplied by
#' the user or selected automatically using cross-validation or
#' restricted maximum likelihood (REML). For scalability,
#' three different kernel approximation strategies are supported (Nyström approximation,
#' Pivoted Cholesky decomposition, Random Fourier Features(RFF)), and kernel matrix
#' can be computed using two methods (Gaussian kernel, Laplace kernel).
#'
#' @param data A data frame containing the data point variables and response
#' variable. Alternatively, a design matrix \eqn{X \in \mathbb{R}^{n\times d}}
#' (or a numeric vector when \eqn{d = 1}) when \code{response} is a numeric
#' vector, as in \code{fastkrr(X, y)}.
#' @param response A character string specifying the name of the response
#' variable in \code{data}, or a numeric response vector
#' \eqn{y \in \mathbb{R}^{n}} when \code{data} is a design matrix.
#' @param kernel Kernel type either "gaussian"or "laplace".
#' @param rho Scaling parameter of the kernel(\eqn{\rho}),  specified by the user.
#'   Defaults to \code{1}.
#' \deqn{\text{Gaussian kernel : } \mathcal{K}(x, x') = \exp(-\rho \| x - x'\|^2_2)}
#' \deqn{\text{Laplace kernel : } \mathcal{K}(x, x') = \exp(-\rho \| x - x'\|_1)}
#' @param m Approximation rank(number of random features) used for the low-rank kernel approximation.
#'   If not provided by the user, it defaults to \eqn{\lceil n^{1/2} \cdot \log(d + 5) \rceil},
#'   where \eqn{n = nrow(X)} and \eqn{d = ncol(X)}. Also it must be a positive integer.
#' @param eps Tolerance parameter used only in \code{"pivoted"}
#'   for the stopping criterion of the Pivoted Cholesky decomposition.
#'   The default value is dynamically adjusted based on the mathematical smoothness
#'   of the selected kernel: it defaults to \code{1e-6} for the infinitely
#'   differentiable and smooth Gaussian kernel, and relaxes to \code{1e-4} for
#'   the non-smooth, rougher Laplace kernel to properly balance numerical precision
#'   and computational overhead.
#' @param lambda Regularization parameter. If \code{NULL}, the penalty parameter
#'   is chosen automatically via \pkg{CVST} package or REML: for \code{selection_method = "REML"}
#'   it defaults to the search range \eqn{[10^{-11}, 10^{-1}]} (a length-2 min/max vector), and for
#'   \code{selection_method \%in\% c("exactCV", "fastCV")} it defaults to a grid of 100 values over
#'   \eqn{[10^{-11}, 10^{-1}]}.
#' @param opt Method for constructing or approximating :
#'  \describe{
#'   \item{\code{"exact"}}{Construct the full kernel matrix
#'   \eqn{K \in \mathbb{R}^{n\times n}} using design matrix \eqn{X}.}
#'   \item{\code{"nystrom"}}{Construct a low-rank approximation of
#'       the kernel matrix \eqn{K \in \mathbb{R}^{n \times n}}
#'       using the Nyström approximation.}
#'   \item{\code{"pivoted"}}{Construct a low-rank approximation of
#'       the kernel matrix \eqn{K \in \mathbb{R}^{n \times n}}
#'       using Pivoted Cholesky decomposition.}
#' \item{\code{"rff"}}{Use Random Fourier Features to construct a feature map
#'   \eqn{Z \in \mathbb{R}^{n \times m}} (with \eqn{m} random features) so that
#'   \eqn{K \approx Z Z^\top}. Here, \eqn{m} is the number of features.}

#'  }
#' @param n_threads Number of parallel threads. Defaults to \code{1}, so that
#'   multi-threading is used only when a larger value is explicitly specified.
#'   Note that parallelization (implemented in C++) is applied for \code{opt = "nystrom"},
#'   \code{opt = "rff"}, or \code{kernel = "laplace"}.
#'   For these parallelizable cases, if the system has 3 or fewer processors, it automatically
#'   falls back to \code{1} thread; otherwise, it is capped at \code{max_threads - 1}.
#'   For all other settings, it is restricted to \code{1} thread.
#' @param selection_method Method used to select \eqn{\lambda} when a grid or \code{NULL} is
#'   passed. One of:
#'   \describe{
#'     \item{\code{"exactCV"}}{Full cross-validation via \pkg{CVST} (default).}
#'     \item{\code{"fastCV"}}{Accelerated sequential-testing CV via \pkg{CVST}.}
#'     \item{\code{"REML"}}{Restricted Maximum Likelihood.}
#'   }
#' @param verbose If TRUE, detailed progress and cross-validation
#' results are printed to the console. If FALSE, suppresses
#' intermediate output and only returns the final result.
#' @param na.rm Logical. If \code{TRUE}, rows containing missing values are
#'   removed before fitting. Defaults to \code{FALSE}.
#' @param x,y Optional design matrix (or numeric vector when \eqn{d = 1}) and
#'   numeric response vector, as in \code{fastkrr(x = X, y = y)}. An alternative
#'   to \code{data} and \code{response} that cannot be combined with them.
#'
#' @details
#' The function performs several input checks and automatic adjustments:
#'
#' \itemize{
#'   \item The data can be supplied in three equivalent ways:
#'     \code{fastkrr(data, "y")} (a data frame and the name of its response column),
#'     \code{fastkrr(X, y)}, or \code{fastkrr(x = X, y = y)} (a design matrix and a
#'     numeric response vector). Columns of \code{X} without names are named
#'     \code{X1}, \code{X2}, \ldots.
#'   \item \code{lambda} can be specified in four ways:
#'     \enumerate{
#'       \item A positive numeric scalar, in which case the model is fitted with
#'          this single value and no selection is performed (any \code{selection_method}).
#'       \item A numeric vector of length 2 giving \code{c(min, max)}; only valid when
#'          \code{selection_method = "REML"}, which optimizes \eqn{\lambda} within this range.
#'       \item A numeric vector (length >= 3) of positive values used as a tuning grid;
#'          only valid when \code{selection_method \%in\% c("exactCV", "fastCV")}, and
#'          selection is performed by \pkg{CVST} cross-validation (sequential testing if
#'          \code{selection_method = "fastCV"}).
#'       \item \code{NULL}: use a default range/grid (internal setting) and tune \code{lambda}
#'         via \pkg{CVST} or REML, depending on \code{selection_method}.}
#'}
#'
#' After fitting the model with \code{fastkrr()}, users can readily generate predictions
#' for new test data or out-of-sample observations using the standard generic
#' \code{\link[stats]{predict}} function, which is internally dispatched to \code{\link{predict.krr}}.
#'
#'
#' @return
#'
#' \itemize{
#'   \item{\code{coefficients}: Estimated coefficient vector. Accessible via \code{model$coefficients}.
#'     For \code{opt = "rff"}, this is an \eqn{m}-dimensional weight vector in the random feature space.
#'     For all other options (\code{"exact"}, \code{"pivoted"}, \code{"nystrom"}),
#'     this is an \eqn{n}-dimensional dual coefficient vector.}
#'   \item{\code{fitted.values}: Fitted values \eqn{\mathbb{R}^{n}}. Accessible via \code{model$fitted.values}.
#'     Computed as:
#'     \itemize{
#'       \item \eqn{\hat{y} = K \hat{\alpha}} for \code{opt = "exact"} (full kernel matrix \eqn{K}).
#'       \item \eqn{\hat{y} = \tilde{K} \tilde{\alpha}} for \code{opt = "pivoted"} or \code{"nystrom"} (low-rank kernel matrix \eqn{\tilde{K}}).
#'       \item \eqn{\hat{y} = Z \hat{\beta}} for \code{opt = "rff"} (random feature matrix \eqn{Z}).
#'     }
#'     Here, \eqn{\hat{\alpha}}, \eqn{\tilde{\alpha}}, and \eqn{\hat{\beta}} represent the estimated regression coefficient vectors (\code{coefficients}) obtained under each respective option \code{opt}.}
#'   \item{\code{opt}: Kernel approximation option.
#'   One of \code{"exact"}, \code{"pivoted"}, \code{"nystrom"}, \code{"rff"}.}
#'   \item{\code{kernel}: Kernel used (\code{"gaussian"} or \code{"laplace"}).}
#'   \item{\code{x}: Input design matrix.}
#'   \item{\code{y}: Response vector.}
#'   \item{\code{lambda}: Regularization parameter. If \code{NULL}, tuned
#'   by cross-validation via \pkg{CVST} or REML.}
#'   \item{\code{rho}: Additional user-specified hyperparameter.}
#'   \item{\code{selection_method}: Tunning method for select hyperparmeter lambda}
#'   \item{\code{call}: The matched function call used to create the object.}
#'   \item{\code{n_threads}: Number of threads used for parallelization.}
#'   \item{\code{removed_row_idx}: Indices of rows removed due to missing values.}
#'   \item{\code{interface}: How the data were supplied: \code{"data.frame"} for
#'     \code{fastkrr(data, response)} or \code{"matrix"} for \code{fastkrr(X, y)}.}
#'   \item{\code{response}: Name of the response column when \code{interface = "data.frame"};
#'     \code{NULL} otherwise.}
#' }
#'
#' Additional components depend on the value of \code{opt}:
#'
#' \subsection{opt = \dQuote{exact}}{
#' \itemize{
#'   \item{\code{K}: The full kernel matrix \eqn{K \in \mathbb{R}^{n \times n}}.}
#'   \item{\code{chol_factor}: Lower triangular Cholesky factor \eqn{L \in \mathbb{R}^{n \times n}}
#'     of \eqn{K + n\lambda I}; satisfies \eqn{K + n\lambda I = L L^\top}.}
#' }}
#'
#'
#' \subsection{opt = \dQuote{nystrom}}{
#' \itemize{
#'   \item{\code{m}: Kernel approximation degree.}
#'   \item{\code{approx_factor}: The method provides a low-rank approximation to the kernel matrix
#'     \eqn{R \in \mathbb{R}^{n \times m}} obtained via
#'     Nyström approximation; satisfies \eqn{K \approx R R^\top}.}
#' }}
#'
#' \subsection{opt = \dQuote{pivoted}}{
#' \itemize{
#'   \item{\code{m}: Kernel pproximation degree.}
#'   \item{\code{approx_factor}: The method provides a low-rank approximation to the kernel matrix
#'     \eqn{PR \in \mathbb{R}^{ n \times m}} obtained via
#'     Pivoted Cholesky decomposition; satisfies \eqn{K \approx PR\,(PR)^\top}.}
#'   \item{\code{eps}: Numerical tolerance used for early stopping in the pivoted Cholesky decomposition.}
#' }}
#'
#' \subsection{opt = \dQuote{rff}}{
#' \itemize{
#'   \item{\code{m}: Number of random features.}
#'   \item{\code{approx_factor}: Random Fourier Feature matrix \eqn{Z \in \mathbb{R}^{n \times m}} with
#'     \eqn{Z_{ij} = z_j(x_i) = \sqrt{2/m}\cos(\omega_j^\top x_i + b_j), \quad j = 1, \cdots, m,}
#'     so that \eqn{K \approx Z Z^\top}.}
#'   \item{\code{W}: Random frequency matrix \eqn{\omega \in \mathbb{R}^{m \times d}}
#'       (row \eqn{j} is \eqn{\omega_j^\top \in \mathbb{R}^d}), drawn i.i.d. from the spectral density of the chosen kernel:
#'       \itemize{
#'         \item {Gaussian: \eqn{\omega_{jk} \sim \mathcal{N}(0, 2\rho)}.}
#'         \item {Laplace: \eqn{\omega_{jk} \sim \mathrm{Cauchy}(0, \rho)} i.i.d.
#'       }}}
#'   \item{\code{b} Random phase vector \eqn{b \in \mathbb{R}^m}, i.i.d. \eqn{\mathrm{Unif}[0,\,2\pi]}.}
#' }}
#'
#' @seealso \code{\link{predict.krr}}, \code{\link{param.krr}}, \code{\link{make_kernel}}
#'
#'
#' @examples
#' # Data setting
#' set.seed(1)
#' lambda = 1e-4
#' d = 3
#' rho = 1
#' n = 50
#'
#' X = matrix(runif(n*d, 0, 1), nrow = n, ncol = d)
#' y = sin(2 * pi * rowMeans(X)^3) + rnorm(n, mean = 0, sd = 0.1)
#'
#' data = data.frame(X, y = y)
#'
#' # Example: pivoted cholesky
#' model = fastkrr(data = data, response = "y",  kernel = "gaussian",
#'                 opt = "pivoted", rho = rho, lambda = lambda)
#'
#' # The same model from a design matrix and a response vector
#' model = fastkrr(X, y, kernel = "gaussian",
#'                 opt = "pivoted", rho = rho, lambda = lambda)
#'
#' # Example: nystrom
#' model = fastkrr(data = data, response = "y", kernel = "gaussian",
#'                 opt = "nystrom", rho = rho, lambda = lambda)
#'
#' # Example: random fourier features
#' model = fastkrr(data = data, response = "y", kernel = "gaussian",
#'                 opt = "rff", rho = rho, lambda = lambda)
#'
#' # Example: Laplace kernel
#' model = fastkrr(data = data, response = "y",  kernel = "laplace",
#'                 opt = "nystrom", rho = rho)
#'
#' # Generate predictions for new data
#' new_X = matrix(runif(10 * d, 0, 1), nrow = 10, ncol = d)
#' pred = predict(model, new_X)
#' print(pred)
#'
#' @export
fastkrr = function(data, response,
                   kernel = "gaussian", # c(gaussian, laplace)
                   opt = "exact",  # c(exact, pivoted, nystrom, rff)
                   m = NULL,
                   eps = NULL,
                   rho = 1,
                   lambda = NULL,
                   selection_method = "exactCV",  # c(exactCV, fastCV, REML)
                   n_threads = 1,
                   verbose =  TRUE,
                   na.rm = FALSE,
                   x = NULL,
                   y = NULL)
{
  call = match.call()

  # Input: data frame + response column name, or design matrix + response vector
  has_data = !missing(data)
  has_response = !missing(response)
  if (!is.null(x) || !is.null(y)){
    if (is.null(x) || is.null(y))
      stop("Both x and y must be supplied.", call. = FALSE)
    if (has_data || has_response)
      stop("Use either data/response or x/y, not both.", call. = FALSE)
    data = x
    response = y
  }else{
    if (!has_data) stop("data must be supplied.", call. = FALSE)
    if (!has_response)
      stop("response is missing. Supply either a column name of data ",
           "(e.g. fastkrr(data, \"y\")) or a numeric response vector ",
           "(e.g. fastkrr(X, y)).", call. = FALSE)
  }

  if (is.character(response)){
    interface = "data.frame"
  }else if (is.numeric(response) && NCOL(response) == 1){
    interface = "matrix"
    X = data
    if (is.data.frame(X)){
      if (!all(vapply(X, is.numeric, logical(1))))
        stop("x must contain only numeric columns.", call. = FALSE)
      X = as.matrix(X)
    }else if (is.numeric(X) && is.null(dim(X))){
      X = matrix(X, ncol = 1)
    }else if (!(is.matrix(X) && is.numeric(X))){
      stop("x must be a numeric matrix, vector, or data frame.", call. = FALSE)
    }
    if (nrow(X) != length(response))
      stop("nrow(x) must match length(y).", call. = FALSE)
    if (is.null(colnames(X))) colnames(X) = paste0("X", seq_len(ncol(X)))
    response_name = make.unique(c(colnames(X), "y"))[ncol(X) + 1]
    data = data.frame(X, check.names = FALSE)
    data[[response_name]] = as.vector(response)
    response = response_name
  }else{
    stop("response must be a single column name of data or a numeric response vector.",
         call. = FALSE)
  }

  # Data frame
  if(!is.data.frame(data)) stop("data must be a data.frame", call. = FALSE)
  removed_row_idx = integer(0)
  if (anyNA(data)){
    na_cols = names(data)[colSums(is.na(data)) > 0]
    if(!na.rm){
      stop("Missing values (NA) found in: ",
           paste(na_cols, collapse = ", "),
           "\nSet na.rm = TRUE to remove rows containing missing values.",
           call. = FALSE)
    }else{
      removed_row_idx = which(!stats::complete.cases(data))
      data = stats::na.omit(data)
      message("Removed ", length(removed_row_idx),
              " row", if (length(removed_row_idx) != 1) "s" else "",
              " containing missing values.\n",
              "Removed row indices: ",
              paste(removed_row_idx, collapse = ", "), ".")
    }
  }
  if(!(length(response) == 1 && is.character(response) &&
       response %in% colnames(data)))
    stop("response must be a single column name in data.", call. = FALSE)

  # Kernel and approximation option
  if (!kernel %in% c("gaussian", "laplace"))
    stop("kernel must be one of 'gaussian', 'laplace'", call. = FALSE)
  if (!opt %in% c("exact", "pivoted", "nystrom", "rff"))
    stop("opt must be one of 'exact', 'pivoted', 'nystrom', 'rff'", call. = FALSE)
  if (!selection_method %in% c("exactCV", "fastCV", "REML"))
    stop("selection_method must be one of 'exactCV', 'fastCV', 'REML'", call. = FALSE)

  y = data[[response]]
  x = as.matrix(data[, setdiff(names(data), response), drop = FALSE])

  # Parameter setting
  if (is.null(eps)){
    eps = if (kernel == "gaussian") 1e-6 else 1e-4
  }else{
    if (eps <= 0) stop("eps must be a positive real number", call. = FALSE)}
  if (is.null(m))
    m = as.integer(max(1, ceiling(nrow(x)^(1/2) * log(ncol(x) + 5))))
  else if(m <= 0)
    stop("m must be a positive integer", call. = FALSE)
  if (rho <= 0)
    stop("rho must be a positive real number", call. = FALSE)


  # Complexity parameter setting
  if(is.null(lambda)){
    if(selection_method == "REML"){
      lambda = c(1e-11, 1e-1) # default min, max for REML
    }else{
      lambda = 10^seq(-11, -1, len = 100) # default grid for exactCV/fastCV
    }
  }else if(is.numeric(lambda) && length(lambda) == 1 && lambda > 0){
    lambda = lambda # scalar: lambda fixed, selection not performed
  }else if(is.vector(lambda) && all(lambda > 0) && length(lambda) == 2){
    if(selection_method != "REML")
      stop("A lambda vector of length 2 (min, max) is only supported when selection_method = 'REML'.",
           call. = FALSE)
    lambda = lambda # vector: REML min, max
  }else if(is.vector(lambda) && all(lambda > 0) && length(lambda) >= 3){
    if(selection_method == "REML")
      stop("REML does not support a lambda grid of length >= 3; provide a length-2 vector (min, max), a single value, or NULL.",
           call. = FALSE)
    lambda = lambda # vector: CV grid
  }else{
    stop("lambda must be a positive number, or a numeric vector of positive real numbers of length 2 (REML min/max) or length >= 3 (CV grid)",
         call. = FALSE)
  }


  # Adjust number of threads
  max_threads = get_num_procs()
  if (is.null(n_threads)) n_threads = 1
  if ((opt %in% c("nystrom", "rff")) || (kernel == "laplace")){
    n_threads = if (max_threads <= 3) 1 else min(n_threads, max_threads - 1)
  }else{
    n_threads = 1
  }

  n = nrow(x)
  d = ncol(x)
  m = as.integer(m)
  #rate = round(m / n, 5)
  idx_ny = NULL  # will be set during REML nystrom selection; reused in fitting

  # Lambda selection
  if(length(lambda) > 1){
    if(selection_method == "REML"){
      lambda = if(opt == "exact"){
        K_tmp = make_kernel(x, kernel = kernel, rho = rho, n_threads = n_threads)
        reml_exact(K_tmp, y, lambda, n_threads = n_threads)
      }else if(opt == "pivoted"){
        PR_tmp = pchol_kernel(x, rho = rho, kernel = kernel, m = m, eps = eps, verbose = FALSE)$PR
        reml_lowrank(PR_tmp, y, lambda, n_threads = n_threads)
      }else if(opt == "nystrom"){
        idx_ny = sample(seq_len(n), m)
        K_nm_tmp = make_kernel(x[idx_ny, , drop = FALSE], x,
                               kernel = kernel, rho = rho, n_threads = n_threads)
        K_mm_tmp = make_kernel(x[idx_ny, , drop = FALSE],
                               kernel = kernel, rho = rho, n_threads = n_threads)
        R_tmp = nystrom_kernel(K_mm_tmp, K_nm_tmp, m_in = m, n_threads = n_threads)$R
        reml_lowrank(R_tmp, y, lambda, n_threads = n_threads)
      }else if(opt == "rff"){
        rand_tmp = rff_random(m = m, rho = rho, d = d, kernel = kernel)
        Z_tmp = make_Z(x, rand_tmp$W, rand_tmp$b, n_threads = n_threads)
        reml_lowrank(Z_tmp, y, lambda, n_threads = n_threads)
      }

    }else{
      if(selection_method == "fastCV")
        CVSTmethod = function(...) CVST::fastCV(...,
                                                setup = CVST::constructCVSTModel(),
                                                verbose = verbose)
      else
        CVSTmethod = function(...) CVST::CV(..., verbose = verbose)

      data = CVST::constructData(x, y)
      if(opt == "exact"){
        ojct = CVST::constructLearner(krr_fit_exact, krr_pred)
        param_sets = CVST::constructParams(kernel = kernel, rho = rho, lambda = lambda,
                                           n_threads = n_threads, verbose = verbose)
      }else if(opt == "pivoted"){
        ojct = CVST::constructLearner(krr_fit_pivoted, krr_pred)
        param_sets = CVST::constructParams(kernel = kernel, m = m, eps = eps,
                                           rho = rho, lambda = lambda,
                                           n_threads = n_threads, verbose = verbose)
      }else if(opt == "nystrom"){
        ojct = CVST::constructLearner(krr_fit_nystrom, krr_pred)
        param_sets = CVST::constructParams(kernel = kernel, m = m,
                                           rho = rho, lambda = lambda,
                                           n_threads = n_threads, verbose = verbose)
      }else if(opt == "rff"){
        ojct = CVST::constructLearner(krr_fit_rff, krr_pred_rff)
        param_sets = CVST::constructParams(kernel = kernel, m = m,
                                           rho = rho, lambda = lambda,
                                           n_threads = n_threads, verbose = verbose)
      }
      best_param = CVSTmethod(data, ojct, param_sets)
      lambda = best_param[[1]]$lambda
    }
  }


  # Fitting
  result_values = list()
  class(result_values) = "krr"
  result_values$removed_row_idx = removed_row_idx

  if(opt == "rff"){
    rand_set = rff_random(m = m, rho = rho, d = d, kernel = kernel)
    rslt = rff(x, y, rand_set$W, rand_set$b, lambda = lambda, n_threads = n_threads)

    result_values$coefficients = rslt$coefficients
    result_values$fitted.values = as.vector(rslt$fitted.values)
    result_values$opt = opt
    result_values$kernel = kernel
    result_values$x = x
    result_values$y = y
    result_values$lambda = lambda
    result_values$rho = rho
    result_values$n_threads = n_threads
    result_values$selection_method = selection_method
    result_values$call = call
    result_values$interface = interface
    result_values$response = if (interface == "data.frame") response else NULL
    result_values$m = m
    result_values$approx_factor = rslt$Z
    result_values$W = rslt$W
    result_values$b = rslt$b
    return(result_values)

  }else if(opt == "exact"){
    K = make_kernel(x, kernel = kernel, rho = rho, n_threads = n_threads)

    rslt = solve_chol(K + diag(n * lambda, n), y)

    result_values$coefficients = rslt$coefficients
    result_values$fitted.values = as.vector(K %*% rslt$coefficients)
    result_values$opt = opt
    result_values$kernel = kernel
    result_values$x = x
    result_values$y = y
    result_values$lambda = lambda
    result_values$rho = rho
    result_values$n_threads = n_threads
    result_values$selection_method = selection_method
    result_values$call = call
    result_values$interface = interface
    result_values$response = if (interface == "data.frame") response else NULL
    result_values$K = K
    result_values$chol_factor = rslt$chol_factor
    return(result_values)

  }else if(opt == "pivoted"){
    rslt = pchol(x, y, lambda = lambda, rho = rho, eps = eps,
                 kernel = kernel, m = m, verbose = verbose)

    result_values$coefficients = rslt$coefficients
    result_values$fitted.values = as.vector(rslt$fitted.values)
    result_values$opt = opt
    result_values$kernel = kernel
    result_values$x = x
    result_values$y = y
    result_values$lambda = lambda
    result_values$rho = rho
    result_values$n_threads = n_threads
    result_values$selection_method = selection_method
    result_values$call = call
    result_values$interface = interface
    result_values$response = if (interface == "data.frame") response else NULL
    result_values$m = rslt$m
    result_values$approx_factor = rslt$PR
    result_values$eps = eps
    return(result_values)

  }else if(opt == "nystrom"){
    if(is.null(idx_ny)) idx_ny = sample(seq_len(n), m)

    K_nm = make_kernel(x[idx_ny, , drop = FALSE], x,
                       kernel = kernel, rho = rho, n_threads = n_threads)

    K_mm = make_kernel(x[idx_ny, , drop = FALSE],
                       kernel = kernel, rho = rho, n_threads = n_threads)

    rslt = nystrom(K_nm = K_nm, K_mm = K_mm, m = m, y = y,
                   lambda = lambda, n_threads = n_threads)

    result_values$coefficients = as.vector(rslt$coefficients)
    result_values$fitted.values = as.vector(rslt$fitted.values)
    result_values$opt = opt
    result_values$kernel = kernel
    result_values$x = x
    result_values$y = y
    result_values$lambda = lambda
    result_values$rho = rho
    result_values$n_threads = n_threads
    result_values$selection_method = selection_method
    result_values$call = call
    result_values$interface = interface
    result_values$response = if (interface == "data.frame") response else NULL

    result_values$m = rslt$m
    result_values$approx_factor = rslt$R
    return(result_values)
  }
}

krr_fit_exact = function(data, param) {
  x = data$x
  y = data$y
  n = nrow(x)

  lambda = as.numeric(param$lambda)

  K = make_kernel(x, kernel = param$kernel, rho = param$rho, n_threads = param$n_threads)
  rslt <- solve_chol(K + diag(n * lambda, n), y)

  return(list(data = data, kernel = param$kernel,
              coefficients = rslt$coefficients,
              rho = param$rho, lambda = param$lambda,
              n_threads = param$n_threads))

}

krr_fit_pivoted = function(data, param) {
  x = data$x
  y = data$y
  n = nrow(x)
  m = as.integer(min(n, param$m))  # as.integer(n * param$rate)
  lambda = as.numeric(param$lambda)

  rslt = pchol(x, y, lambda = lambda, rho = param$rho,
               kernel = param$kernel, m = m,
               eps = param$eps, verbose = FALSE)
  coefficients = rslt$coefficients

  return(list(data = data, kernel = param$kernel,
              coefficients = coefficients,
              rho = param$rho, lambda = param$lambda,
              verbose = param$verbose,
              n_threads = param$n_threads))

}


krr_fit_nystrom = function(data, param) {
  x = data$x
  y = data$y
  n = nrow(x)
  d = ncol(x)

  m = as.integer(min(n, param$m))  # as.integer(n * param$rate)

  lambda = as.numeric(param$lambda)

  idx_ny = sample(n, m)

  K_nm = make_kernel(x[idx_ny, , drop = FALSE], x,
                     kernel = param$kernel, rho = param$rho, n_threads = param$n_threads)

  K_mm = make_kernel(x[idx_ny, , drop = FALSE], x[idx_ny, , drop = FALSE],
                     kernel = param$kernel, rho = param$rho, n_threads = param$n_threads)

  rslt = nystrom(K_nm = K_nm, K_mm = K_mm, m = m, y = y,
                 lambda = lambda, n_threads = param$n_threads)

  coefficients = rslt$coefficients

  return(list(data = data, kernel = param$kernel,
              coefficients = coefficients,
              rho = param$rho, lambda = param$lambda,
              n_threads = rslt$n_threads))

}

krr_fit_rff = function(data, param) {
  x = data$x
  y = data$y
  n = nrow(x)
  d = ncol(x)

  lambda = as.numeric(param$lambda)
  rand_set = rff_random(m = as.integer(min(n, param$m)), d = d, param$rho, kernel = param$kernel)

  rslt = rff(x, y, rand_set$W, rand_set$b, lambda = lambda, n_threads = param$n_threads)
  coefficients = rslt$coefficients

  return(list(data = data,
              kernel = param$kernel,
              coefficients = rslt$coefficients,
              Z = rslt$Z,
              m = rslt$m,
              W = rslt$W,
              b = rslt$b,
              rho = param$rho, lambda = param$lambda,
              n_threads = rslt$n_threads))

}


krr_pred = function(model, newdata) {
  x = model$data$x
  x_new = newdata$x
  rho = model$rho
  kernel = model$kernel
  opt = model$opt

  K_new = make_kernel(x, x_new, kernel = kernel, rho = rho, n_threads = model$n_threads)


  return(as.vector(K_new %*% model$coefficients))
}


krr_pred_rff = function(model, newdata) {
  x_new = newdata$x
  W = model$W
  b = model$b
  coef = model$coefficients
  Z_new = make_Z(x_new, W = W, b = b, n_threads = model$n_threads)

  return(as.vector(Z_new %*% coef))
}
