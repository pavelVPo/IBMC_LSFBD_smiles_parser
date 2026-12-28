library(parallel)
cl <- makeCluster(10)
path_vars <- c(
'"\\code_v4\\describe_states\\1__Rcode.R"',
'"\\code_v4\\describe_states\\2__Rcode.R"',
'"\\code_v4\\describe_states\\3__Rcode.R"',
'"\\code_v4\\describe_states\\4__Rcode.R"',
'"\\code_v4\\describe_states\\5__Rcode.R"',
'"\\code_v4\\describe_states\\6__Rcode.R"',
'"\\code_v4\\describe_states\\7__Rcode.R"',
'"\\code_v4\\describe_states\\8__Rcode.R"',
'"\\code_v4\\describe_states\\9__Rcode.R"',
'"\\code_v4\\describe_states\\10__Rcode.R"'
)
exe_fun <- function(c_path) {
	system(c_path)
}

clusterApply(cl = cl, path_vars, exe_fun)

stopCluster(cl)
