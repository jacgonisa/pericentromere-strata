# Time tree (Fig. 3a)

`timetree_review_species_tree.nwk` is a time-calibrated species tree (branch lengths in million years;
root, Viridiplantae, 991.8 Mya) built from TimeTree 5 (https://timetree.org) as follows.

1. The species in `timetree_species_list.txt` were uploaded to TimeTree's species-list tool on 2026-06-18
   (`POST https://timetree.org/ajax/prune/load_names/`, then `.../ajax/newick/prunetree/download`). The
   export is `timetree_review_species_tree.raw.nwk`. TimeTree substituted four taxa internally
   (*Marchantia paleacea* for *M. polymorpha*, *Brassica juncea* for *B. rapa*, *Triticum monococcum* for
   *T. aestivum*, *Zea diploperennis* for *Z. mays*); the requested labels were kept.
2. *Marchantia polymorpha* and *Physcomitrium patens* were constrained as sisters at their TimeTree
   pairwise age (479.8 Mya; `https://timetree.org/api/pairwise/3197/3218/json`), because the raw export
   separates them.
3. Four species absent from the export were grafted at TimeTree pairwise ages (`.../api/pairwise/<taxid>/<taxid>/json`):
   *Oryza sativa* sister to *O. australiensis* (7.0 Mya), *Rosa canina* sister to *Ziziphus jujuba*
   (87.6 Mya), *Chlorella sorokiniana* sister to *Chlamydomonas reinhardtii* (827.5 Mya) and *Anthoceros
   agrestis* at the bryophyte crown (483.7 Mya).
4. In `scripts/figures/fig3a.R`, *Aristolochia fimbriata* is added as a polytomy at the angiosperm crown
   (magnoliid; the monocot–eudicot split), and *Beta vulgaris*, which has no pericentromere call, is
   dropped.

`timetree_review_species_manifest.with_aristolochia.tsv` lists, per species, the tree tip used and whether it
was matched directly (`exact`), through a TimeTree substitute (`proxy_in_timetree`) or grafted, with the
pairwise ages and taxids. In Fig. 3a, grafted species are marked * and TimeTree substitutes +.
