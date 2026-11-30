# Table definitions and provenance

The manuscript used for this reconciliation was `PHRP_v2_natural_variation_results_clean.docx`. Its SHA-256 is `f1e4a5d321db1f7a64538828c4e10c2267f4b530e6794372cf39ee1ed1c3ce0d`. The values in the assay and six-background tables were checked against the Word versions of Tables S2 and S1, respectively. Numbers are stored up to the available archived precision.

| CSV | What's included |
| --- | --- |
| `figure1_regions` | Mean base ESM-2 650M scores by annotated region. Fusion peptide, transmembrane and tail are subsets of HA2. The cleavage entry represents one position. |
| `figure1_quadrants` | Counts across the four position-level categories. |
| `alignment_agreement` | Pooled Spearman correlations and top-alternative match proportions for the two 650M models. |
| `figure2_movement` | Median and 95th-percentile absolute changes for adjacent or Hong Kong/1968-anchored comparisons. Each comparison includes 9,560 entries at 478 positions, including the identity entries. |
| `figure2_compatibility`, `figure2_trajectory_medians` | Means and event-bootstrap intervals for the 97-transition analysis, and the median traces at five offsets. Each offset has its own number of events. |
| `historical_summary` | Transition and position counts, the median landscape correlation across 15 historical pairs, and the separate 36-pair descriptive movement correlation. |
| `figure3a_4b_assays` | Five phenotypes with model–experiment Spearman correlations, 95% intervals and mean pairwise Pearson reproducibility. The Pearson values are from the revised Figure 3a and Table S2. |
| `cell_entry_subgroups` | Reported base-model correlation and count inside and outside the receptor-binding-site annotation. |
| `figure3b_backgrounds` | Table S1 values and combinatorial benchmark sample sizes. The Beijing construct differs from the natural reference. The Moscow library lacks the reference haplotype. |
| `figure3c_haplotypes` | Separate median correlations, median sample sizes and the median of paired within-background differences. Differences are calculated within backgrounds and then summarized by their median. |
| `figure3d_4d_epistasis` | Four eligible backgrounds. Base-model intervals correspond to Figure 3d. The Figure 4d comparison uses descriptive point estimates. |
| `figure3e_change` | Three plotted aggregate annotations for change in experimental and model rank percentiles across five adjacent pairs. The slope describes experimental change regressed on model change within each pair, averaged across pairs. |
| `figure4a_historical_gap` | Four means and 95% event-bootstrap intervals for the same 97 sampled transitions. Groups use all controls or the codon-accessible subset. |
| `figure4a_paired_model_contrast` | Paired specialized-minus-base contrast and 95% interval for all controls. |
| `figure4c_cell_entry` | Spearman correlations and sample sizes in the four alignment-frequency groups. Absence is defined relative to the sampled alignment. |
| `response_letter_sensitivity` | Aggregate results for the Brisbane zero-exclusion and leave-one-background-out comparisons reported in the response letter. |

The local numerical audit used archived outputs from two 650M runs. The archived computing environment was Python 3.9.6, PyTorch 2.2.0, fair-esm 2.0.0 or Transformers 4.38.2, and 32-bit precision on an Apple M1 Ultra with Metal Performance Shaders. The included verifier uses standard Python. Summary plots were checked with Matplotlib 3.9.4.

The original audit distinguished the per-model Figure 4a full-control intervals (4,000 event resamples, seed 0) from the paired full-control interval (4,000 event resamples, seed 1). The paired interval, its resample count, and its seed are recorded in the corresponding CSV. The two model columns in the experimental benchmark represent the base and H3-specialized 650M models. An older aggregate export mislabeled them as 3B. The deposited specialized checkpoint attribution is supported by local records. Exact identity of the recovered checkpoint bytes remains unverified.
