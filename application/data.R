# Reads the raw tree cover data of Lu, Kluger, Bates and Wang (2025) and gets it ready.
# The two raw files go in data/ (the README says where to get them):
#   tree_cover_lin_reg_1k_ground_truth_final.csv   the labeled pixels
#   tree_cover_ml_points.csv                        the pool pixels

load_data <- function(folder = "data") {
  covariates <- c("aridity_index", "elevation", "slope")
  columns <- c("NLCD_Percent_Tree_Canopy_Cover", covariates, "pixel_longitude", "pixel_latitude")
  read <- function(file, extra = NULL) {
    raw <- as.data.frame(data.table::fread(file.path(folder, file), select = c(extra, columns)))
    raw[complete.cases(raw[covariates]), ]  # drop pixels with a missing covariate
  }
  labeled <- read("tree_cover_lin_reg_1k_ground_truth_final.csv", "label")
  pool <- read("tree_cover_ml_points.csv")

  # Covariates: aridity index, elevation in km, slope in degrees, standardized with the
  # pool mean and SD.
  covariate_frame <- function(raw) {
    data.frame(aridity = raw$aridity_index, elevation = raw$elevation * 0.001, slope = raw$slope)
  }
  center <- colMeans(covariate_frame(pool))
  spread <- sapply(covariate_frame(pool), sd)
  standardize <- function(raw) as.data.frame(scale(covariate_frame(raw), center, spread))
  X <- standardize(labeled)
  pool_X <- standardize(pool)

  # Matrix that takes coefficients on the standardized scale back to the original units.
  to_original <- diag(4)
  to_original[1, 2:4] <- -center / spread
  diag(to_original)[2:4] <- 1 / spread

  # y is the human-labeled tree cover (%), and map is the tree cover (%) of the USFS map
  # product, which plays the role of the synthetic label.
  list(y = 10 * labeled$label, map = as.numeric(labeled$NLCD_Percent_Tree_Canopy_Cover),
       X = X, Z = cbind(1, as.matrix(X)),
       pool_map = as.numeric(pool$NLCD_Percent_Tree_Canopy_Cover),
       pool_X = pool_X, pool_Z = cbind(1, as.matrix(pool_X)),
       location = labeled[c("pixel_longitude", "pixel_latitude")],
       pool_location = pool[c("pixel_longitude", "pixel_latitude")],
       to_original = to_original)
}
