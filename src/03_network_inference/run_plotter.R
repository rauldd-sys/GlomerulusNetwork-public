library(jsonlite)
library(ggplot2)

# Load the JSON files and gather in a data frame
runs_dir <- paste0(
  "/users/biocomp/duran/glomeruli_project/GlomerulusNetwork/",
  "src/03_network_inference/runs/"
)
files <- list.files(runs_dir, pattern = "*.json", full.names = TRUE)

runs_list <- lapply(files, function(file) {
  data <- fromJSON(file)
  list(
    string_score  = data$params$string_score,
    bin_threshold = data$params$bin_threshold,
    experiments   = if (!is.null(data$params$include_exps)) {
      paste(sort(data$params$include_exps), collapse = "+")
    } else if (!is.null(data$params$experiments)) {
      data$params$experiments
    } else if (!is.null(data$params$single_exp)) {
      data$params$single_exp
    } else {
      "unspecified"
    },
    outcome       = data$outcome
  )
})

runs_df <- do.call(
  rbind, lapply(runs_list, as.data.frame, stringsAsFactors = FALSE)
)
runs_df$string_score  <- as.numeric(runs_df$string_score)
runs_df$bin_threshold <- as.numeric(runs_df$bin_threshold)

# Map outcome to shape: checkmark (unicode) for success, X for failure
success_outcomes <- c("SUCCESS", "SOLUTION_FOUND")
runs_df$result <- ifelse(
  runs_df$outcome %in% success_outcomes, "success", "failure"
)
runs_df$shape_label <- ifelse(runs_df$result == "success", "✓", "✗")

p <- ggplot(runs_df, aes(
  x     = experiments,
  y     = string_score,
  color = bin_threshold,
  label = shape_label
)) +
  geom_text(size = 5, fontface = "bold") +
  scale_x_discrete(name = "Experiment(s)") +
  scale_y_continuous(name = "STRING score threshold") +
  scale_color_continuous(name = "Binarization threshold") +
  labs(title = "Parameter sweep outcomes") +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

ggsave(
  "run_outcomes.pdf", plot = p, width = 15, height = 8,
  device = cairo_pdf
)
message("Saved run_outcomes.pdf")
