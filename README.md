Implementation code for the paper "Which Observations Should AI Label? Optimal Query Strategy for Optimal Statistical Inference" ([arXiv:2612.39758](https://arxiv.org/abs/2612.39758)).

## Simulation

Go to `simulation/` and run `main.R`.

- `main.R`: main file. Runs the simulation, then calls `table.R` and `figure.R`.
- `dgp.R`: data generation.
- `method.R`: the proposed method (query strategy and estimator).
- `table.R`: makes the simulation table.
- `figure.R`: makes the simulation figure.

## Application

The tree cover data are from Lu, Kluger, Bates and Wang (2025), "Regression coefficient estimation from remote sensing maps" ([arXiv:2407.13659](https://arxiv.org/abs/2407.13659)). Download the data from their [GitHub repository](https://github.com/Earth-Intelligence-Lab/uncertainty-quantification) and put these two files in `application/data/`:

- `tree_cover_lin_reg_1k_ground_truth_final.csv`
- `tree_cover_ml_points.csv`

Then go to `application/` and run `main.R`.

- `main.R`: main file. Runs the analysis, makes the table, then calls `figure.R`.
- `data.R`: reads the raw data.
- `method.R`: the proposed method (query strategy and estimator).
- `figure.R`: makes the application figure.
