# A matrix analysis exports

`export_final_A_samples.R` reads the final fit saved by `VB_master_A.R`. Named
fits are saved under `Brandon/gibbs_prior/logs/VB_master_A/<experiment-name>/`.
Pass an experiment name, its folder, or its `result.rds` path to select a fit.
The exporter uses the `experiment_id` setting near its top when no argument is
given; set that value to `NULL` to select the newest completed fit instead.

To name a future A-matrix run, set `vb_A_experiment_name <- "my_run_name"` near
the top of `VB_master_A.R` before running the whole file in RStudio, or call
`run_VB_master_A(experiment_name = "my_run_name")` after sourcing it. From the
repository root, the command-line form is:

```sh
Rscript Brandon/gibbs_prior/VB_master_A.R --name my_run_name
```

The joint `VB_joint_FA.R` script accepts the same `--name` option and writes
to `logs/VB_joint_FA/<experiment-name>/`. Its results use a different model and
are not inputs to this A-matrix exporter.

The renamed A-matrix fits are `n10_initbeta_0p01`, `n6_initbeta_0p01`,
`n10_initbeta_0p5`, and `n10_initbeta_1`. Here `initbeta` is the starting beta,
not an estimated final value. The first three have matching exported trees and
BEAST comparisons in `outputs/<experiment-name>/` and
`plots/<experiment-name>/`.

From the Enertree repository root, run:

```sh
Rscript "Brandon/gibbs_prior/A matrix analysis/export_final_A_samples.R"
```

In RStudio, with the working directory set to `Brandon/gibbs_prior`, use the
Console commands below. Clicking **Source** only defines the function; it
does not run the export. Running the entire script with **Run** also starts
the export, using the `experiment_id` set near the top of that file.

```r
source("A matrix analysis/export_final_A_samples.R")
export_final_A_samples("EXPERIMENT_ID")
```

When running the whole file with RStudio's **Run** button, set
`experiment_id <- "EXPERIMENT_ID"` near the top of the exporter. A command-line
argument overrides that setting. To select a fit and custom output folder from
the repository root, run:

```sh
Rscript "Brandon/gibbs_prior/A matrix analysis/export_final_A_samples.R" \
  "EXPERIMENT_ID" \
  "Brandon/gibbs_prior/A matrix analysis/outputs/EXPERIMENT_ID"
```

The default output folder is `A matrix analysis/outputs/<run-folder-name>`. It contains:

- `sequences.fasta`: the saved nucleotide alignment, with original taxon labels and site order.
- `sampled_trees.newick`: 1,000 trees, one per line, with the fit's fixed coalescent times as branch lengths.
- `sampled_trees.trees`: the same 1,000 trees in NEXUS format, suitable for reading with `ape::read.nexus()`.
- `sampled_A_matrices.rds`: the exact A matrices used to construct the exported trees.
- `sample_manifest.csv`: sample IDs, chain IDs, within-chain draw indices, and unnormalized log weights.
- `export_summary.rds`: source path, RNG seed, sampling schedule, acceptance rates, and distinct-tree count.
- `true_tree.newick`: the simulated true tree, when the saved fit contains one.

The script starts from the two saved final chain states, uses the fitted `theta`, and retains 500 draws from each chain. It uses the fit's saved burn-in and thinning settings, with RNG seed `20261024` for reproducibility. These are MCMC draws, so the file can include repeated trees. The original 400 final trees in `result.rds` are preserved separately and are not reused as the 1,000 exported draws.

Rows of `sample_manifest.csv`, lines of `sampled_trees.newick`, and trees in `sampled_trees.trees` are in the same sample order. NEXUS tree names may differ from the manifest's sample IDs, so use their order to pair records. The manifest's `log_unnormalized_q` is the A-matrix score `sum(theta * A)`, not a normalized log probability or sequence log likelihood.

## Compare with BEAST

See `BEAST_XML_MATCHING.md` for how the six-tip and ten-tip BEAST XML files
were built to match the fixed-times A-matrix model.

Place the BEAST `.trees` file in the same experiment output folder as
`sampled_trees.newick` and `sequences.fasta`, then run:

```sh
Rscript "Brandon/gibbs_prior/A matrix analysis/compare_tree_samples.R" n10_initbeta_0p01
```

You can use any output folder name or pass its full path instead of the example
ID. If there is only one exported folder, you can omit the ID. With multiple
folders, specify one; the script lists available IDs if none is selected. The script
looks for one additional `.trees` file inside that folder, regardless of its name; it
never selects BEAST trees from another experiment. If needed, give the BEAST
file and true-tree file explicitly as arguments 2 and 3. The true tree is
discovered from the experiment folder or a source folder with an exactly
matching FASTA alignment. For older exports without `true_tree.newick`, the
comparison script can recover it from the matching saved fit's `result.rds`.

In RStudio, with `Brandon/gibbs_prior` as the working directory, you can run
the entire `compare_tree_samples.R` file with **Run**. To choose among multiple
experiments this way, edit `experiment_id <- NULL` near the top of that file to,
for example, `experiment_id <- "n10_initbeta_0p01"`. Or use the Console:

```r
source("A matrix analysis/compare_tree_samples.R")
compare_tree_samples("n10_initbeta_0p01")
```

The script writes three PNG plots, `tree_summary.csv`, `ess_summary.csv`, and
`clade_ess.csv` to
`A matrix analysis/plots/<experiment-folder-name>/`. The plots compare the
rooted RF distance from the true tree and the number of cherries, using
proportions so BEAST and A-matrix samples of different sizes are comparable.
It includes all trees in each file without applying additional burn-in or
thinning.

`ess_summary.csv` reports `coda::effectiveSize` for the rooted RF distance,
cherry count, and the least efficient varying clade indicator. It has one row
per A-matrix chain and one row for the BEAST chain. `clade_ess.csv` gives the
frequency and ESS for each clade indicator in each chain; a constant indicator
has `NA` ESS because its autocorrelation cannot be estimated. `ess_per_draw.png`
shows these ESS values divided by the number of retained trees, allowing the
500-draw A-matrix chains to be compared with the larger BEAST sample. These
ESS values measure autocorrelation of tree summaries, not agreement with the
true tree or BEAST distribution.

## Four-panel BEAST comparison

`plot_beast_four_panel.R` creates a second figure in the same
`plots/<experiment-id>/` folder. It uses the exported A trees and the BEAST
`.trees` file inside that experiment's `outputs/<experiment-id>/` folder. It
does not need a simulated true tree. From the repository root, run:

```sh
Rscript "Brandon/gibbs_prior/A matrix analysis/plot_beast_four_panel.R" n10_initbeta_0p5
```

In RStudio, set `experiment_id` near the top and run the whole file, or use
`source("A matrix analysis/plot_beast_four_panel.R")` followed by
`plot_beast_four_panel("n10_initbeta_0p5")` from `Brandon/gibbs_prior`.
Optional command-line arguments 2 and 3 override the BEAST `.trees` file and
plot folder. The script reads all saved trees without additional burn-in or
thinning, matching `compare_tree_samples.R`.

The four panels show:

1. **Top five A-matrix VI ranked genealogies.** Bars show their frequencies
   in the VI sample and, for the same genealogies, in the BEAST sample.
2. **Clade support.** Each point is a rooted, nontrivial clade; frequencies
   come from BEAST and A samples.
3. **Top five BEAST ranked genealogies.** Bars show their frequencies in the
   BEAST sample and, for the same genealogies, in the VI sample. BEAST branch
   lengths determine rank; taxon labels are aligned with the exported A
   matrices.
4. **Structural spread.** For two independent draws from each empirical
   sample, the expected number of differing A entries is
   `2 * sum(mean_A * (1 - mean_A))`.

The script also writes `top_genealogy_distances.png`, a five-by-five comparison
of the most frequent BEAST and VI genealogies. Its two heatmaps report rooted
RF distance, which compares topology, and the number of differing A entries,
which also detects rank differences. The top-left cell compares each sample's
most frequent genealogy. The colors scale within each metric; the cell numbers
are raw distances. A table below the heatmaps gives each displayed tree's
frequency, sequence log likelihood, rooted RF distance from the simulated true
tree, and rooted RF distance from the other sample's most frequent tree.
The last column calls that tree the **other sample mode**: it is the BEAST mode
for a VI row and the VI mode for a BEAST row. For easier reading, the same
table is also saved alone as `top_genealogy_table.png`.
Log likelihoods use the same fixed HKY parameters and rate as `VB_master_A.R`;
the script verifies that the saved fit's alignment matches the exported FASTA.

The companion CSV files are `beast_four_panel_summary.csv`,
`beast_clade_support.csv`, `beast_top_ranked_genealogies.csv`,
`top_genealogy_distances.csv`, and `top_genealogy_diagnostics.csv`. The last
file has one row per displayed tree with its exact log likelihood, difference
from the true tree's log likelihood, rooted RF distance to the true tree, A
entry distance to the true tree, and RF distances to the other sample's most
frequent and closest top-five trees. The summary records sample sizes,
distinct and shared ranked histories, modal-tree distances, the true tree's
log likelihood, clade mean absolute error, and structural spread. The
genealogy CSV includes an example Newick tree for each displayed history.
No KL estimate is reported: with no observed overlap in
the ten-tip samples, the earlier coarse KL mostly reflected its smoothing
choice.
