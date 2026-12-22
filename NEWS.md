
# spcaMethods 0.2.0


* added naive- SPCA, spca_naive()
* added SPECTRA truncated spectral decomposition to C-SPCA methods
* redesigned data generation to adjusting to Guerra-Urzula et al design

# spcaMethods 0.1.0
* Updated to `spca` 2.0.0 and removed the duplicate fixed-cardinality implementation.
* Moved matrix operations and variance calculations to C++ and reduced memory use in signal recovery.
* Standardized Gram matrix validation in `spca_zou()` and `spca_soft()`.
