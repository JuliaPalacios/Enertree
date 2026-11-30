# How the matched BEAST XML was made

**Current files (November 4, 2026):** The active
`outputs/<experiment-id>/beast_matched_A.xml` starts at the saved VI
`initial_tree`, built by UPGMA, for the four exported experiments. The earlier
ten-tip UPGMA-start BEAST results and their comparison plots are restored to
the usual output and plot folders. The random-start experiment is preserved
under `random_start_beast_runs/<experiment-id>/`. The earlier six-tip run
started at `estimated_tree` and remains under
`prior_beast_runs/n6_initbeta_0p01_original_two/`; its active XML now uses UPGMA and has a
completed BEAST run and comparison plots. The sections below through
"Experiment `n10_initbeta_1_original_two`"
describe how the older XMLs were originally made.

This note records how `outputs/n6_initbeta_0p01_original_two/beast_matched_A.xml` was made for
the six-tip A-matrix experiment. The same procedure was used earlier for
`outputs/n10_initbeta_0p01_original_two/beast_matched_A.xml` (ten tips). The purpose is to
compare BEAST tree samples with `VB_master_A.R` on the **same conditional tree
model**, rather than changing the sequence model or allowing BEAST to estimate
the node times that VI holds fixed.

## Source files

- Fitted VI result: `../logs/VB_master_A/n6_initbeta_0p01_original_two/result.rds`.
- Exported alignment: `outputs/n6_initbeta_0p01_original_two/sequences.fasta`, created by
  `export_final_A_samples.R` from that result. It has six taxa (`t1` through
  `t6`) and 1,000 DNA sites. The XML embeds these sequences, so BEAST does not
  read the FASTA separately when it runs.
- XML template: `outputs/n10_initbeta_0p01_original_two/beast_matched_A.xml`. I copied its
  structure, replaced all sequence entries with the six-tip FASTA, replaced
  the starting Newick tree, and set the clock rate from the six-tip fit.
  The ten-tip sequences and starting tree were **not** retained.

The fit's `coal_times` are
`2.65484128591686, 4.38592953009912, 4.8485895762994,
4.94371830246364, 6.41912658023266`, from youngest to oldest event.

## Match to `VB_master_A.R`

| VI setting | BEAST XML setting |
| --- | --- |
| `fit$sequences` | The same taxon sequences embedded as `<sequence>` elements. |
| `phangorn::pml(..., bf = rep(0.25, 4), Q = c(1, 2, 1, 1, 2, 1), rate = 0.01)` | HKY with fixed `kappa = 2`, fixed A/C/G/T frequencies of 0.25, and a fixed strict-clock rate of 0.01. |
| No among-site rate variation or invariant-site mixture | `gammaCategoryCount = 1`, `proportionInvariant = 0`, and site `mutationRate = 1`. |
| Every A tree uses the same `fit$coal_times` | The starting tree has those internal heights. Only BEAST `Exchange` topology operators are enabled; no operator changes a node height, the clock, or substitution parameters. |
| Uniform prior over valid labeled ranked A matrices, conditional on those times | A constant-population coalescent tree prior with fixed `popSize = 1`. For contemporaneous tips and fixed event times, its density depends on the event times and lineage counts, not on which taxa merge. It is therefore constant across the allowed topologies. The choice of fixed population size changes the absolute prior density, but not relative topology probabilities. |

The two methods use different samplers: the A exporter samples from the fitted
variational distribution, while BEAST targets the conditional posterior from
the sequence likelihood and uniform topology prior. Their raw `posterior` or
ELBO values have different additive constants and should not be compared
directly. Compare tree probabilities, clades, RF distances, or cherries instead.

## Starting tree

I compared the saved `initial_tree` and `estimated_tree` under the **same**
phangorn likelihood used in VI. From `Brandon/gibbs_prior` as the R working
directory:

```r
fit <- readRDS("logs/VB_master_A/n6_initbeta_0p01_original_two/result.rds")
score <- function(tree) as.numeric(phangorn::pml(
  tree, fit$sequences, bf = rep(0.25, 4),
  Q = c(1, 2, 1, 1, 2, 1), rate = fit$config$rate
)$logLik)
score(fit$initial_tree)    # about -2979.807
score(fit$estimated_tree)  # about -2975.059
```

I used `ape::write.tree(fit$estimated_tree)` as the XML `TreeParser` Newick
because it had the higher starting likelihood. This choice only initializes
the BEAST chain; it does not define the target posterior. For the earlier
ten-tip XML, the saved `initial_tree` had the higher likelihood, so that XML
starts there instead.

## Sampling and output

The XML sets `chainLength = 10000000` and logs every 1,000 steps. A complete
run writes 10,001 tree states including state 0 to
`beast_matched_A-tree.trees`, plus `beast_matched_A.log` and a state file in the
same experiment output folder. Keeping the XML and BEAST `.trees` file there
lets `compare_tree_samples.R` find the BEAST sample for this experiment.
The comparison script currently reads every tree in both files; it applies no
additional BEAST burn-in or thinning.

From the repository root, run in the six-tip output folder (the BEAST launcher
here does not handle a full input path containing spaces reliably):

```sh
cd "Brandon/gibbs_prior/A matrix analysis/outputs/n6_initbeta_0p01_original_two"
"/Applications/BEAST 2.7.7/bin/beast" beast_matched_A.xml
```

The installed launcher directory says `2.7.7`, but its BEAST runtime reports
`2.7.8`; the XML requests `BEAST.base v2.7.8`.

## Validation performed

I ran `beast -validate beast_matched_A.xml`. BEAST parsed the file, reporting
six taxa, 1,000 sites, 112 site patterns, equal starting frequencies, and HKY.
I then ran a separate ten-step smoke-test copy in `/private/tmp` so the full
experiment outputs were untouched. BEAST reported starting sequence log
likelihood `-2975.0591`, matching phangorn's score for the saved
`estimated_tree`. The full 10-million-step run was **not** started during XML
creation. A ten-step run is not a convergence or mixing test.

## Repeating this for another experiment

1. Export that fit with `export_final_A_samples.R`, and use its new
   `outputs/<experiment-id>/sequences.fasta` and
   `../logs/VB_master_A/<experiment-id>/result.rds` together. Check the export
   summary's `source_result` field to confirm the pairing.
2. Read `fit$config$rate`, `fit$coal_times`, and `fit$initial_tree`. To match
   VI's initialization, use the saved `initial_tree` as the BEAST starting
   tree. Check `fit$config$init_method` to confirm how it was built; the
   current fits use UPGMA.
3. Copy a matched XML as a template. Replace **every** `<sequence>` entry,
   replace `TreeParser`'s `newick`, and set `clockRate` to `fit$config$rate`.
   Keep HKY `kappa = 2`, frequencies `0.25` each, site rate `1`, one gamma
   category, invariant proportion `0`, the fixed-population coalescent prior,
   and only topology `Exchange` operators unless the VI model has changed.
4. Save as `outputs/<experiment-id>/beast_matched_A.xml`; run
   `beast -validate beast_matched_A.xml` from that folder. Before a long run,
   check that BEAST's state-0 **sequence likelihood** agrees with phangorn's
   likelihood for the chosen starting tree. Do not compare BEAST's total
   posterior with the phangorn sequence likelihood.

If `VB_master_A.R` changes its likelihood, rate, time treatment, or prior,
update the XML model accordingly; copying this file alone would then no
longer give a matched comparison.

## Experiment `n10_initbeta_0p5_original_two`

`outputs/n10_initbeta_0p5_original_two/beast_matched_A.xml` was made by the same procedure,
using `../logs/VB_master_A/n10_initbeta_0p5_original_two/result.rds` and the matching
`outputs/n10_initbeta_0p5_original_two/sequences.fasta`. This fit has ten taxa, 1,000 sites,
rate `0.01`, and the same fixed event times as the earlier ten-tip experiment.
The exported FASTA was checked against the saved fit's sequences.

The saved `initial_tree` scored about `-3928.134` under the VI sequence
likelihood, versus about `-3999.425` for `estimated_tree`, so the XML starts
at `initial_tree`. BEAST validation reported ten taxa and 210 site patterns.
A separate ten-step smoke-test copy in `/private/tmp` gave BEAST state-0
sequence log likelihood `-3928.1344`, matching phangorn. The full chain was
not started while creating this XML.

## Experiment `n10_initbeta_1_original_two`

`outputs/n10_initbeta_1_original_two/beast_matched_A.xml` uses the same ten-tip alignment,
fixed coalescent times, and rate `0.01` as `n10_initbeta_0p5_original_two`. The saved
`result.rds` and exported FASTA agree, and every sequence in the XML was
checked against that FASTA. I copied the matched ten-tip XML because its
starting Newick is exactly this fit's saved `initial_tree`; the other model
settings and 10-million-step chain length are unchanged.

Under the fixed VI likelihood, `initial_tree` scores `-3928.134498`, while
this fit's `estimated_tree` scores `-4008.531162`, so the XML starts at
`initial_tree`. BEAST's `-validate` check completed with ten taxa, 1,000 sites,
and 210 site patterns. A separate ten-step smoke-test copy in `/private/tmp`,
run with `-seed 42`, logged state-0 sequence likelihood `-3928.134498040`,
matching phangorn's `-3928.134498042`. BEAST can make a topology move before
the first logged sample, so a different random seed may give a different
state-0 logged likelihood. The full BEAST chain was not started here.

## Random-start experiment and return to the VI starting tree

For each tip count, I set R's seed to `99173`, drew a labeled ranked genealogy
with `vb_A_uniform_draw(labels)`, and assigned the saved `fit$coal_times` with
`vb_A_to_tree`. The random-start XMLs changed only the starting Newick and
comment; all model settings remained matched to VI. BEAST runs from those XMLs
for `n10_initbeta_0p01_original_two`, `n10_initbeta_0p5_original_two`, and `n6_initbeta_0p01_original_two`, along with
the `n10_initbeta_0p01_original_two` comparison plots, are preserved in
`random_start_beast_runs/<experiment-id>/`. The `n10_initbeta_1_original_two` random-start
XML is preserved there too, but it has no BEAST run.

The `n10_initbeta_0p01_original_two` random-start chain stayed on one ranked tree for
9,991 of 10,001 logged states. Its modal sequence log likelihood was about
`-4070.118`, versus `-3927.367` for the modal tree in the earlier UPGMA-start
run. Both modes had rooted RF distance 2 to the true tree, but differed in 40
and 13 A-matrix entries, respectively. RF ignores event ranks and branch
lengths, so a small RF distance alone did not imply similar sequence fit.
This start-dependent difference is evidence of poor exploration; it should
not be interpreted as a posterior comparison between the two chains.

The three ten-tip fits save the **same** `initial_tree` and
`fit$config$init_method = "upgma"`. Their original XMLs already use that tree,
so those XMLs were restored. The completed earlier BEAST runs for
`n10_initbeta_0p01_original_two` and `n10_initbeta_0p5_original_two`, plus their comparison plots and
CSVs, are back in the usual `outputs/` and `plots/` folders. The
`n10_initbeta_1_original_two` XML is restored, and its UPGMA-start BEAST run and both
comparison outputs are now in the usual folders.

The six-tip fit also saves `init_method = "upgma"`, but its earlier XML used
`estimated_tree`. Its old run and plots remain in
`prior_beast_runs/n6_initbeta_0p01_original_two/`, because they do not have the requested
UPGMA start. The active `outputs/n6_initbeta_0p01_original_two/beast_matched_A.xml` now
uses the saved `initial_tree`; a full BEAST run and both comparison outputs
are now in the usual folders. All four active XMLs passed `beast -validate`.
A ten-step test copy of the new six-tip XML logged state-0 sequence likelihood
`-2979.806685075`, matching the saved initial tree's phangorn score.

All active XMLs retain the narrow and wide `Exchange` operators, so BEAST
still estimates topology while node times remain fixed. To run an XML, change
into its experiment output folder and pass `beast_matched_A.xml` to BEAST:

```sh
cd "Brandon/gibbs_prior/A matrix analysis/outputs/n6_initbeta_0p01_original_two"
"/Applications/BEAST 2.7.7/bin/beast" beast_matched_A.xml
```

To regenerate the comparison outputs, from
`Brandon/gibbs_prior/A matrix analysis` run:

```sh
Rscript compare_tree_samples.R n6_initbeta_0p01_original_two
Rscript plot_beast_four_panel.R n6_initbeta_0p01_original_two
```
