# Gleditsia thorn and ulcerative colitis evidence audit

**Version 1.0.0** · Analysis code and frozen derived inputs for chemical-source traceability, degree-matched protein-network comparisons and a clinical expression case study. The repository reproduces the subgroup sensitivity models and all seven main figures plus the graphical abstract. Analysis begins with the frozen tables. Raw instrument conversion, discovery-cohort differential analysis and collection of external activity records are upstream procedures.

Cite the release using [CITATION.cff](CITATION.cff). Source attribution and applicable reuse terms are recorded in [DATA_SOURCES.md](DATA_SOURCES.md).

## Study and design

This release reproduces the chemical-path subgroup comparison in *Chemical traceability and clinical specificity of candidate targets in a Gleditsia sinensis thorn and ulcerative colitis case study*. The unit of analysis for the clinical fits is the participant. Scores use frozen disease directions and sample standard deviations from 550 baseline biopsies. All healing models use the same 542 complete cases, 83 events, pooled active-treatment indicator, supplied Mayo score and prior anti-TNF exposure. The timing of the supplied Mayo field could not be independently verified. Public clinical samples were obtained under placebo or ustekinumab exposure.

## Reproduce the clinical analysis

Run the commands from the repository root. Use a Python 3.12 environment with the packages in requirements_lock.txt. The full replay uses Rscript on the executable search path (R 4.6.1, base and stats).

1. Run `python verify_all.py` to check frozen input hashes, the published precision, the baseline coefficients and the patient and compound draw tables.
2. Run `python verify_all.py --recompute` to execute the Python analysis and independent R verification in a temporary copy and compare all 115 full-precision results. To retain rerun tables, execute `python scripts/run_sensitivity_84_vs_121.py` followed by `Rscript scripts/check_clinical.R` from a working copy of this directory.
3. Find full-precision and four-decimal results under results/. Paired percentile intervals share 5,000 saved patient draws across specifications. Whole-compound reference intervals hold patients fixed and sample 17 of 117 activity-bearing compound nodes for each of 2,000 allocations (seed 2026). These intervals and the joint-model Wald intervals answer different questions.

## Reuse the framework

| Layer | What to freeze in another study | Minimal reproducible check |
|---|---|---|
| Sample and spectrum | One row per reported annotation, sample/scan links, ion mode, adduct, structure keys and reference candidates | Recount annotation coverage by tier. Preserve unscorable records and document alternative structures. |
| Assay and source | Compound, assay and activity IDs, original source location, species, endpoint and units | Record conflicts and unresolved source status separately. Quarantine verified conflicts and recalculate target membership. |
| Protein network | Network version, disease module, candidate universe, exclusions and target-directory background | Compare fixed candidate nodes across backgrounds. Record the denominator and degree-matching rule for each comparison. |
| Clinical expression | Disease directions, expression preprocessing, independent unit, endpoint and adjustment design | Fit both scores in the same patients. Reuse paired resampling indices. Compare matched genes and whole compounds, then test the score difference conditional on the shared mean. |

Replace the accession-specific adapters and commit the new schemas, eligibility criteria and expected denominators before running the analysis on a different natural product. Adapt the hard-coded membership and sample assertions only for a newly documented design. Preserve source versions, the provenance graph and input hashes. Independent clinical cohorts or experimental evidence are needed to extend conclusions to new populations or extract effects.

## Data provenance and deposit scope

The chemical workbook originated in Liu et al., Supplementary Table 1 (DOI 10.1016/j.jep.2024.119244). The release provides derived annotation-to-assay tables and figure inputs. Human expression and trial metadata derive from GEO, principally GSE206285 for the healing comparison, with directions previously estimated in GSE87466 and GSE224758. The clinical table retains the public repository identifiers to permit exact sample/order checks. Public cohort and library records retain their original terms. Local RAW files and third-party article PDFs are outside this release. The provenance tables retain external database accessions and study-derived evidence categories. Raw spectral-library payloads and article excerpts are excluded. Clinical rows use the public GEO accession and a release-local participant index where a unique-participant check is required.

Input manifests permit inspection without access to the authors' storage. Results cover the analyses specified here. Full instrument processing and discovery-model fitting require the historical inputs and procedures described in the article.

## Reproduce the publication figures

The graphical abstract uses Matplotlib and original numerical outputs. Its columns have distinct units. Of 241 annotations with scorable library comparisons, 34 satisfied the stricter metadata rule; 1,586 is the number of retained activity records. The network comparison uses the same 285 eligible nodes in both reference pools. Inkscape and PDFium were used to review the editable SVG and PDF independently.

Set PLOT_PYTHON to the interpreter with the plotting environment and QA_PYTHON to the one with the rendering tools. Pinned direct dependencies are in requirements_plot.txt and requirements_render.txt.

```sh
"$PLOT_PYTHON" scripts/plot_submission_evidence.py --source-root . --package-root reproduced --qa-dir figure_checks
"$QA_PYTHON" scripts/plot_submission_export.py --source-root . --package-root reproduced --qa-dir figure_checks --plot-python "$PLOT_PYTHON" --inkscape /path/to/inkscape
```

The second command redraws Figures 1–6, exports lossless 600-dpi RGB TIFFs for all eight plates (including the graphical abstract), and checks the TIFF pixels against each vector PDF. The graphical abstract also has a 300-dpi PNG. Each redraw preserves editable text in SVG and embeds the typefaces in PDF. For numerical detail use the source tables rather than digitizing a plot.

## Repository contents

| Location | Contents |
|---|---|
| inputs/clinical | Frozen 205-gene design and standardized expression inputs |
| inputs/chemical, inputs/provenance | Annotation-to-assay paths, public identifiers and gene memberships |
| inputs/figures | Derived tables for the other main-figure panels |
| inputs/previous_gene_reference | Original assignment rules, gene-level exchangeability diagnostics and stored draws |
| results | 115 full-precision statistics and individual resample tables |
| frozen_input_sha256.json | Digests of all 49 public input files |
