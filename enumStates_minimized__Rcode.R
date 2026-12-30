library(tidyverse)
library(umap)
library(patchwork)
## Enumerate states
# Where postions could be deciphered as follows, see readme.md:
# 1.  **status**
# 2.  **is_first**
# 3.  **is_last**
# 4.  **is_branch_open**
# 5.  **is_ring_open**
# 6.  **is_ct_open**#
# 7.  **is_aromatic**
# 8.  **status_next**
state_variants 		   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:1) |>
																	 as_tibble() |>
																	 unite(id, Var1:Var8, na.rm = TRUE, remove = FALSE)
## Enumerate forbidden minimized states, see the readme.md for the current list
state_forbid_one   	 <- expand.grid(0, 0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:1) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid_two   	 <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid_three   <- expand.grid(0:1, 0:1, 1, 0:1, 1, 0:1, 0:1, 1) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid_four    <- expand.grid(0:1, 0:1, 1, 0:1, 0:1, 1, 0:1, 1) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid_five    <- expand.grid(0:1, 0:1, 1, 1, 0:1, 0:1, 0:1, 1) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid_six     <- expand.grid(0:1, 1, 0:1, 0:1, 0:1, 1, 0:1, 1) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid_seven   <- expand.grid(0:1, 1, 1, 0:1, 0:1, 0:1, 1, 1) |> 
																	 apply(1, paste0, collapse = "_") |> unique()
state_forbid         <- c(state_forbid_one, state_forbid_two)
state_forbid_special <- c(state_forbid_three, state_forbid_four,state_forbid_five,
													state_forbid_six, state_forbid_seven)
## Categorize states
state_variants <- state_variants |>
										mutate(category = if_else(id %in% state_forbid, "nope", "ok")) |>
										mutate(category = if_else(id %in% state_forbid_special, "impossible", category))

## UMAP states
set.seed(57)
umap_all <- umap( state_variants |> select(-id, -category) |> as.data.frame(), preserve.seed = TRUE, metric = "manhattan", n_neighbors = 7)
umap_all_coordinates <- umap_all$layout |> bind_cols(state_variants |> select(category), state_variants |> select(id)) |>
												rename(UMAP_1 = `...1`, UMAP_2 = `...2`) |>
												mutate(order = case_when(
														category == "ok" ~ 3,
														category == "nope" ~ 2,
														category == "impossible" ~ 1, 
														.default = 0
												)) |>
										mutate(category = fct_reorder(category, order)) |>
										arrange(order)
umap_all_plot  <- ggplot(umap_all_coordinates, aes(x = UMAP_1, y = UMAP_2)) +
															 geom_point(aes(color = category, fill = category, alpha = category), shape=21) +
															 scale_alpha_manual(values = c(.6, .9, 1)) +
															 scale_color_manual(values = c('black', 'black', 'black')) +
															 scale_fill_manual(values = c('#765d69', '#e37a85', '#7AB9E3')) +
															 theme_classic() +
															 theme(legend.position = "none") +
															 coord_fixed()
umap_all_plot
set.seed(47)
umap  <- umap( state_variants |> filter(category != "impossible") |>  select(-id, -category) |> as.data.frame(), preserve.seed = TRUE, metric = "manhattan", n_neighbors = 7)
umap_coordinates <- umap$layout |> bind_cols(state_variants |> filter(category != "impossible") |> select(category), state_variants |> filter(category != "impossible") |> select(id)) |>
																			rename(UMAP_1 = `...1`, UMAP_2 = `...2`) |>
																			mutate(order = case_when(
																								category == "ok" ~ 3,
																								category == "nope" ~ 2,
																								.default = 0
																			)) |>
																			mutate(category = fct_reorder(category, order)) |>
																			arrange(order)
umap_plot  <- ggplot(umap_coordinates, aes(x = UMAP_1, y = UMAP_2)) +
	 													geom_point(aes(color = category, fill = category, alpha = category), shape=21) +
	  												scale_alpha_manual(values = c(.9, 1)) +
	   												scale_color_manual(values = c('grey30', 'black')) +
	    											scale_fill_manual(values = c('#e37a85', '#7AB9E3')) +
	     											theme_classic() +
	      										theme(legend.position = "none") +
	       										coord_fixed()
	       										umap_all_plot  
umap_plot
figure <- umap_all_plot + umap_plot
ggsave(".../umap_status_plot.png", plot = figure, width = 7, height = 5, units = "in", dpi = 300)
