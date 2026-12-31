\name{NEWS}
\title{Changes in spcaMethods}
\section{Changes in version 0.2.0}{
  \itemize{
    \item Added Witten et al.'s penalised matrix decomposition with \code{spca_pma()}.
    \item Added component and cumulative measures of explained variance with \code{compute_pev()}.
    \item Updated regularised SVD to use Shen and Huang's deflation only.
    \item Added argument help for fitted sparse PCA models.
  }
}
\section{Changes in version 0.1.0}{
  \itemize{
    \item Updated to \pkg{spca} > 2.0.0 and removed the duplicate fixed-cardinality implementation.
    \item Moved matrix operations and variance calculations to C++ and reduced memory use in signal recovery.
    \item Standardised Gram matrix validation for Zou's sparse PCA methods.
  }
}
