## testthat is a suggested package: without it, there is nothing to run
if(requireNamespace("testthat", quietly = TRUE)){
  library(testthat)
  library(NetMix)
  test_check("NetMix")
}
