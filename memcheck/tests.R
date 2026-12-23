# Code to be run with
#   R -d "valgrind --tool=memcheck --leak-check=full --error-exitcode=1" --vanilla < memcheck/thisfile.R
# Test the installed copy: the default, "source", rebuilds the package with
# pkgload, which cannot load compiled code in development versions of R.
testthat::test_local(load_package = "installed")
