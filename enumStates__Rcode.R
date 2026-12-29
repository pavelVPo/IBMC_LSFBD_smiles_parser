## Symbols
symbs <- read.csv(".../data_v4/symbols.tsv",
					sep = "\t")
## Enumerate states
# Where postions could be deciphered as follows, see readme.md:
# 1.  **status**, TRUE / FALSE, where TRUE is the absence of errors on the previous step and FALSE - error on the previous step.
# 2.  **is_first**, TRUE - if current symbol is the first symbol, FALSE - otherwise.
# 3.  **is_last**, TRUE - if current symbol is the last symbol, FALSE - otherwise.
# 4.  **is_branch_open**, TRUE - if branch(es) is/are open (unpaired **bm_ib\*** symbol), FALSE - otherwise.
# 5.  **is_ring_open**, TRUE - if ring(s) is/are open (unpaired **bm_ir\*** symbol), FALSE - otherwise.
# 6.  **is_ct_open**, TRUE - if **l_ct** symbol still has not matching **r_ct** symbol at this point, FALSE - otherwise.
# 7.  **pos_in_bracket**, position of the current symbol relative to the square brackets.
# 8.  **pos_in_bracket\_\_prev**, position of the previous symbol relative to the square brackets.
# 9.  **is_aromatic**, self-explanatory.
# 10. **class**, class of the symbol; numerics could be deciphered using **symbols.tsv**.
# 11. **class\_\_prev**, class of the previous symbol; numerics could be deciphered using **symbols.tsv**.
state_variants 		   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1, 1:42, 1:42) |>
														 apply(1, paste0, collapse = "-") |> unique()
## Enumerate forbidden states, see the readme.md for the current list
state_forbid_one   	 <- expand.grid(0, 0:1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1, 1:42, 1:42) |>
															 apply(1, paste0, collapse = "-") |> unique()
state_forbid_two   	 <- expand.grid(0:1, 1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1,
							    				c(3, 4, 6, 7, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 21, 23, 24, 25,
							    				  26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42),
							    					1:42) |>
							    				apply(1, paste0, collapse = "-") |> unique()
state_forbid_three 	 <- expand.grid(0:1, 0:1, 1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1,
													c(3, 4, 6, 7, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 22, 23, 24, 25,
													  26, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42),
														1:42) |>
													apply(1, paste0, collapse = "-") |> unique()
state_forbid_four  	 <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
								  									1,
								  									c(1,2,3,4,5,6,7),
								  									0:1, 1:42, 1:42) |>
								  				apply(1, paste0, collapse = "-") |> unique()
state_forbid_five    <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
								  										c(1,2,3,4,5,6,7),
								  										c(1,2,3,4,5,6,7),
								  										0:1, 1:42, 1:42) |>
					 								 subset(Var7 <= Var8) |>
					 								 apply(1, paste0, collapse = "-") |> unique()
state_forbid_six	   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
								  									c(2,3,4,5,6,7,8),
								  									0,
								  									0:1, 1:42, 1:42) |>
								  				 apply(1, paste0, collapse = "-") |> unique()
state_forbid_seven   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
								  									0,
								  									c(1,2,3,4,5,6,7), 0:1, 1:42, 1:42) |>
								  				 apply(1, paste0, collapse = "-") |> unique()
state_forbid_eight   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, c(0:8), c(0:8), 0:1,
								  									c(12,13,14,15,16,17,23,25,27,28),
								  									c(12,13,14,15,16,17,22,26)) |>
								  				 apply(1, paste0, collapse = "-") |> unique()								 
# Exclude states, which are definately not allowed
q_state_variants <- setdiff(state_variants,   state_forbid_one)
q_state_variants <- setdiff(q_state_variants, state_forbid_two)
q_state_variants <- setdiff(q_state_variants, state_forbid_three)
q_state_variants <- setdiff(q_state_variants, state_forbid_four)
q_state_variants <- setdiff(q_state_variants, state_forbid_five)
q_state_variants <- setdiff(q_state_variants, state_forbid_six)
q_state_variants <- setdiff(q_state_variants, state_forbid_seven)
q_state_variants <- setdiff(q_state_variants, state_forbid_eight)

## Exports the variants in 10 chunks
chunk_length <- length(q_state_variants) / 10
chunk_end		 <- 0
chunk_start  <- 1
for (i in seq(1:10)) {
	file_name <- paste0(".../data_v4/states_coded/chunk_", i, ".txt")
	chunk_end <- chunk_end + chunk_length
	if (chunk_end > length(q_state_variants)) {chunk_end <- length(q_state_variants)}
	chunk <- q_state_variants[chunk_start:chunk_end]
	write(chunk, file = file_name, sep = ";")
	chunk_start <- chunk_start + chunk_length
}
