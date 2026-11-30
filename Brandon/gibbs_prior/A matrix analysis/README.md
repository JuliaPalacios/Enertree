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

The seven original A-matrix fits end in `_original_two`: the three ten-tip
fits with `initbeta` 0.01, 0.5, and 1, and the four six-tip fits with
`initbeta` 0.01, 0.1, 0.5, and 1. The suffix records the original UPGMA-plus-
random two-chain initialization. `initbeta` is the starting beta, not an
estimated final value. Four fits have matching exported trees and BEAST
comparisons in `outputs/<experiment-name>/` and `plots/<experiment-name>/`:
`n10_initbeta_0p01_original_two`, `n10_initbeta_0p5_original_two`,
`n10_initbeta_1_original_two`, and `n6_initbeta_0p01_original_two`.

`rerun_A_chain_starts.R` reads each saved fit's sequences and fixed times. Its
default one-chain refits end in `_upgma_one`; `--mode=original_two` makes a
fresh two-chain repeat ending in `_original_two_repeat`. Pass the base ID
without a suffix, for example:

```sh
Rscript "Brandon/gibbs_prior/rerun_A_chain_starts.R" n10_initbeta_1
Rscript "Brandon/gibbs_prior/rerun_A_chain_starts.R" --mode=original_two n10_initbeta_1
```

The original fits and their outputs stay in their `_original_two` folders.

The completed ten-tip `_upgma_one` fits for `initbeta` 0.01, 0.1, 0.5, and 1
each have 10,000 exported VI trees in `outputs/<experiment-name>/` and
comparison figures and CSV tables in `plots/<experiment-name>/`. The 0.01,
0.5, and 1 output folders contain copies of their corresponding `_original_two`
BEAST runs. The 0.1 folder uses the BEAST run from
`n10_initbeta_0p5_original_two`, since its saved sequences, fixed times,
substitution rate, and UPGMA tree match. Each reused run has a
`BEAST_REFERENCE.txt` recording its source; no BEAST rerun was needed. All
four completed six-tip `_upgma_one` fits have exact-posterior
comparison plots in their log folders, following the original six-tip layout.

The four completed 20-tip `_upgma_one` fits each have 10,000 exported VI trees
in `outputs/<experiment-name>/`. Their fitting times and final diagnostics are
in `plots/n20_fit_summary/fit_summary.csv`. The shared matched BEAST XMLs and
run instructions are in `beast_references/n20_shared/README.md`: one 100-million
step option (10× the earlier chain length) and one 1-billion-step option
(100×). The BEAST reference targets the same posterior for all four VI fits
because their data, fixed times, and substitution model match. The completed
10× BEAST run has comparison plots and CSVs in
`plots/n20_initbeta_*/beast_10x/`; the cross-beta table is
`plots/n20_fit_summary/beast_10x_comparison_summary.csv`. These comparisons
use all 10,001 BEAST trees with no additional burn-in or thinning. The 100×
sample can be analyzed separately after it finishes.

Separate 10× BEAST XMLs for the shared six-tip and ten-tip data sets are in
`beast_references/n6_shared/` and `beast_references/n10_shared/`. Each folder
has a README with the run command. Their 100-million-step runs log every
10,000 steps. Both runs completed with 10,001 saved trees. Run
`analyze_n6_n10_beast_10x.R` to export missing final-weight VI samples and
compare every saved six- and ten-tip fit with its shared BEAST reference.
The per-fit figures and CSVs are in `plots/<experiment-id>/beast_10x/`, and the
combined results are in
`plots/n6_n10_beast_10x_summary/comparison_summary.csv` and
`plots/n6_n10_beast_10x_summary/beast_chain_diagnostics.csv`. The six-tip
BEAST chain is also checked against the exactly enumerated 2,700-history
posterior in `plots/n6_n10_beast_10x_summary/n6_beast_vs_exact.csv` by
`check_n6_beast_against_exact.R`. That script also evaluates each six-tip
learned variational distribution exactly and saves
`n6_vi_vs_exact.csv` and `n6_exact_total_variation_by_beta.png`. These
comparisons include state zero and use no additional BEAST burn-in or
thinning. The first- and second-half BEAST frequencies are similar within
each chain; that check does not exclude modes the chain never visited.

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
- `sampled_trees.newick`: 10,000 trees, one per line, with the fit's fixed coalescent times as branch lengths.
- `sampled_trees.trees`: the same 10,000 trees in NEXUS format, suitable for reading with `ape::read.nexus()`.
- `sampled_A_matrices.rds`: the exact A matrices used to construct the exported trees.
- `sample_manifest.csv`: sample IDs, chain IDs, within-chain draw indices, and unnormalized log weights.
- `export_summary.rds`: source path, RNG seed, sampling schedule, acceptance rates, and distinct-tree count.
- `true_tree.newick`: the simulated true tree, when the saved fit contains one.

The script starts from the saved final chain state or states, uses the fitted
`theta`, and shares 10,000 draws as evenly as possible among those chains. For
the existing `_original_two` fits, that means 5,000 draws from each chain. It
uses the fit's saved burn-in and thinning settings, with RNG seed `20261024`
for reproducibility. These are MCMC draws, so the file can include repeated
trees. The original 400 final trees in `result.rds` are preserved separately
and are not reused as the 10,000 exported draws. The earlier 1,000-tree exports
and their comparison plots are archived under
`prior_vi_1000_samples/<experiment-id>/`.

Rows of `sample_manifest.csv`, lines of `sampled_trees.newick`, and trees in `sampled_trees.trees` are in the same sample order. NEXUS tree names may differ from the manifest's sample IDs, so use their order to pair records. The manifest's `log_unnormalized_q` is the A-matrix score `sum(theta * A)`, not a normalized log probability or sequence log likelihood.

## Compare with BEAST

See `BEAST_XML_MATCHING.md` for how the six-tip and ten-tip BEAST XML files
were built to match the fixed-times A-matrix model.

Place the BEAST `.trees` file in the same experiment output folder as
`sampled_trees.newick` and `sequences.fasta`, then run:

```sh
Rscript "Brandon/gibbs_prior/A matrix analysis/compare_tree_samples.R" n10_initbeta_0p01_original_two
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
for example, `experiment_id <- "n10_initbeta_0p01_original_two"`. Or use the Console:

```r
source("A matrix analysis/compare_tree_samples.R")
compare_tree_samples("n10_initbeta_0p01_original_two")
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
5,000-draw A-matrix chains to be compared with the BEAST sample. These
ESS values measure autocorrelation of tree summaries, not agreement with the
true tree or BEAST distribution.

### Ten-tip `beta=1` sampling caveat

The 10,000 exported VI draws for `n10_initbeta_1_original_two` contain no UPGMA starting
tree. With the same final fitted `theta`, a separate 5,000-draw RNNI chain
started at UPGMA contained that tree 2,188 times and BEAST's most common tree
2,676 times. The saved final-state chains therefore did not mix with this
high-likelihood region. The fit's final `chain_mean_difference` is 1 and its
uniform-reference normalizer ESS is about 1.1. Treat the current ten-tip
`beta=1` VI comparison as provisional until sampling and optimization are
rechecked; starting all chains at UPGMA alone would not establish mixing.

## Four-panel BEAST comparison

`plot_beast_four_panel.R` creates a second figure in the same
`plots/<experiment-id>/` folder. It uses the exported A trees and the BEAST
`.trees` file inside that experiment's `outputs/<experiment-id>/` folder. It
does not need a simulated true tree. From the repository root, run:

```sh
Rscript "Brandon/gibbs_prior/A matrix analysis/plot_beast_four_panel.R" n10_initbeta_0p5_original_two
```

In RStudio, set `experiment_id` near the top and run the whole file, or use
`source("A matrix analysis/plot_beast_four_panel.R")` followed by
`plot_beast_four_panel("n10_initbeta_0p5_original_two")` from `Brandon/gibbs_prior`.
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
