# spcaMethods 0.1.0

* Updated to `spca` 2.0.0 and removed the duplicate fixed-cardinality implementation.
* Moved matrix operations and variance calculations to C++ and reduced memory use in signal recovery.
* Standardized Gram matrix validation in `spca_zou()` and `spca_soft()`.
