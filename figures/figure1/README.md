# Fig. 1

![Fig. 1](Fig1.png)

Vector version: [`Fig1.pdf`](Fig1.pdf). The panels, at final size, are in [`panels/`](panels) (SVG with
editable text, PDF, PNG). All four are drawn by [`code/figures/fig1.R`](../../code/figures/fig1.R).

| Panel | Shows | Data |
|---|---|---|
| a | Four chromosome architectures (schematic, not to scale) | none |
| b | Idealised telomere-to-centromere profile | [`canonical_chromosome_simulated_profiles.tsv`](../../data/supporting/canonical_chromosome_simulated_profiles.tsv) |
| c | The two axes, one idealised profile per quadrant | [`canonical_quadrant_tel_to_cen_profiles.tsv`](../../data/supporting/canonical_quadrant_tel_to_cen_profiles.tsv) |
| d | How the wall is measured, on *Arabidopsis thaliana* chromosome 1 | [`athaliana_window_scores.csv`](../../data/supporting/athaliana_window_scores.csv), [`pericentromere_calls.tsv`](../../data/pericentromere_calls.tsv) |

The profiles in b and c are drawn to show relative trends; they are not measured
([`canonical_profiles.R`](../../code/figures/canonical_profiles.R)).
