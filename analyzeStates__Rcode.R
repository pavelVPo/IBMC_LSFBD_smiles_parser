## Input
files <- list.files("/data_v4/states_described",
										full.names = TRUE)
df_list <- rep(NA, files|>length()) |> as.list()
for	(i in seq(1 : length(files) ) ) {
	this_df <- read.csv(files[i], sep = ";")
	df_list[[i]] <- this_df
}
data <- do.call(rbind, df_list)
