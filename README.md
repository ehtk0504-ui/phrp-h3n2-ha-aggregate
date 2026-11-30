# H3N2 hemagglutinin benchmark summaries

This package accompanies *Protein language models separate mutational tolerance, sequence context, epistasis and evolutionary fidelity in H3N2 hemagglutinin*. It contains the aggregate tables checked against the November 29, 2026 revision, the updated Figure 4 PDF, and code for verifying and plotting the supplied summaries.

## Verify the package

Run from an extracted copy with Python 3.9 or newer. The verifier uses the standard library.

```sh
python3 verify.py
```

The verifier checks the file hashes, cohort counts, model labels, interval ordering, and selected estimates and arithmetic relationships. Counts shared across panels, including the Figure 4c strata and Figure 3a cell-entry benchmark, are checked together.

## Regenerate summary plots

Install the plotting dependency with `python3 -m pip install -r requirements.txt`. The plotting script generates a four-page PDF using the aggregate tables. The plots cover regional and alignment summaries, landscape movement and median historical trajectories, the experimental benchmarks, and the base-versus-specialized comparisons.

```sh
python3 -B plot_summaries.py ../aggregate_summary_plots.pdf
```

The output is a set of summary plots. The manuscript's current Figure 4 is also supplied as `figures/Figure_4_PHRP.pdf`. See [table definitions and provenance](DATA.md) for the scope of each export.

## Verification scope

The inputs are aggregate results. Independent recomputation of model scores, rank correlations and bootstrap intervals from observation-level data requires the original inputs and analysis workflow. The package supports checking the reported summaries and reproducing the included summary plots.

## License

The original verification and plotting scripts and their documentation are available under the [MIT License](LICENSE). The figures and data retain their applicable terms.
