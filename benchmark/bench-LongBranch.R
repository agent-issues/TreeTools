source("benchmark/_init.R") # sets seed

tr80 <- rtree(80)
tr2000 <- rtree(2000)

Benchmark(LongBranch(tr80), times = 50)
Benchmark(LongBranch(tr2000))
