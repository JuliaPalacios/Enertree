# Shared ten-tip BEAST 10× reference

All seven saved ten-tip VI fits have identical sequences, fixed coalescent
times, substitution rate, true tree, and UPGMA starting tree. Their beta and
chain-start choices affect VI, but they share one BEAST target. This XML was
prepared by `../../prepare_n6_n10_beast_10x.R` from the matched ten-tip XML.

`beast_n10_10x.xml` uses the same fixed-times HKY model and topology exchange
operators as the earlier 10-million-step run. It runs 100 million MCMC steps,
logs every 10,000 steps, and saves a checkpoint every 50,000 steps. A complete
run should contain 10,001 logged trees including state zero. The true tree is
included here for analysis; BEAST does not use it during sampling.

Run from this folder:

```sh
cd "/Users/brandonmarks/Desktop/Research/Palacios Lab/Untitled/Enertree/Brandon/gibbs_prior/A matrix analysis/beast_references/n10_shared"
"/Applications/BEAST 2.7.7/bin/beast" -seed 42 beast_n10_10x.xml
```

The completed outputs are `beast_n10_10x-tree.trees` and `beast_n10_10x.log`.
BEAST `-validate` passed with 10 taxa, 1,000 sites, and 210 site patterns.
Inspect the trace and choose burn-in before treating the logged trees as a
posterior sample. The longer chain alone does not establish mixing.

The comparison with all seven exported ten-tip VI fits is in
`../../plots/n10_initbeta_*/beast_10x/`; the combined table is
`../../plots/n6_n10_beast_10x_summary/comparison_summary.csv`.
