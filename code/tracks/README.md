# Tracks: telomere-to-centromere (TEL→CEN) profiles, centromeres and tandem-repeat arrays

These scripts turn public genome assemblies, annotations and epigenome data into per-window feature tracks and folds them into one telomere-to-centromere profile per species. Each chromosome is cut into fixed windows (20 kb–1 Mb). Per window the scripts compute gene coverage, TE/repeat coverage (a classified TE GFF when one exists on the same assembly, otherwise the soft-masked fraction), tandem-repeat ("satellite") coverage from FasTAN arrays, and GC. ChIP-seq marks are aligned to the same assembly and counted as CPM. Optionally they are normalised to input as log2((ChIP+1)/(input+1)), floored at 0. WGBS/EM-seq becomes the mean CpG/CHG methylation fraction. A centromere interval per chromosome goes to `data/centromeres/<sp>.tsv`. It is called from the centromeric-satellite peak (`call_cen.py`), from a TE-rich × gene-poor "heterochromatin" peak, from a CENH3 peak, or taken from a publication. `metaprofile.py` then splits every chromosome at the centromere midpoint, orients both arms TEL(0)→CEN(1), cuts them into 100 bins and averages across arms and chromosomes.

The tracks were built up over several months and partly by hand: one generic driver plus species-specific builders and epigenome add-ons. Each add-on folds its own mark and swaps it into the existing table, so a final `data/profiles/<sp>.tsv` is the result of a sequence of scripts (table below). Steps that were run by hand, without a script, are described in words and marked *(by hand)*.

## External tools

`bash`, GNU `awk` (gawk: the scripts use `match(..., arr)`), `curl`, `wget`, `unzip`, `gzip`; BEDTools v2.31.1; SAMtools; SeqKit; FasTAN (G. Myers, commit d27f818) and `tanbed` (R. Durbin's alntools, commit 233bf8b); NCBI `datasets`; Bowtie2 v2.5.5; Bismark v0.25.1; MethylDackel v0.6.1; Liftoff with minimap2 (2.30-r1287 in the Liftoff logs); NCBI BLAST+ `windowmasker` (A. lyrata, C. reinhardtii and the `upgrade_t2t.sh` genomes only); `trf` (only called by `run_species.sh` for athaliana/osativa/zmays; its output, `trf_split/*.dat`, is no longer read by anything); miniprot (one-off gene tracks for Luzula and Brachypodium, no script). Python 3 with numpy, pandas, pysam, pyBigWig, openpyxl. Versions not listed were not recorded *(by hand)*. All tools are expected on `PATH`; `environment.yml` in this folder installs all of them except FasTAN and `tanbed`.

## Inputs

Most inputs are downloaded by the scripts themselves: Ensembl Plants release 60, NCBI `datasets`/FTP, Zenodo, ENA FASTQs, GEO and journal supplements. Files that need a login or were supplied by authors must be placed by hand under `raw/<name>/`:
- `raw/alyrata/MN47_23122021.fasta`: Novikova-lab MN47 assembly.
- `raw/creinhardtii/`: Phytozome v6.0 FASTA, v6.1 gene GFF3, v6.1 repeat GFF.
- `raw/rosa_canina/`: Mercator gene GFFs and the EDTA intact GFF.
- `raw/aristolochia_fimbriata/`: Figshare FASTA/GFF3, EDTA GFF and Table S3 xlsx.
- `raw/anthoceros_agrestis/`: Dataset S1/S3 and GEO GSE218880 processed files.
- `raw/chlorella_sorokiniana/`: NGDC genome, annotation and CENH3 FASTQs.

All datasets are listed in `datasets.tsv` (repository root) and on the datasets page.

## Outputs

- `data/profiles/<sp>.tsv` has the columns `species, bin, x, feature, value, relative`:
  - `bin` runs 0–99. `x` is the bin centre on the TEL(0)→CEN(1) axis.
  - `value` is the mean per-window value over all arms. Gene, TE and satellite values are covered fractions, GC is a fraction, ChIP marks are CPM or log2 enrichment, and mCG/mCHG are methylation fractions.
  - `relative` is `value` min–max scaled within the feature.
  - Possible features: `gene, TE, satellite, GC, CENH3, H3K9me2, H3K9me1, H3K27me3, H3K4me3, mCG, mCHG`.
  - `*_perchrom.tsv` tables (potato De_hap2, Rosa) add a `chrom` column and have no `relative`.
- `data/centromeres/<sp>.tsv` has the columns `chrom, cen_start, cen_end` (some files add a source column).
- `scratch/<sp>/` holds the intermediates. The pericentromere stage (`code/calls/`) reads `windows.bed` (chromosome list only), `genome.fa.fai` or `chrom.sizes`, `genes.bed`, `tan_arrays.bed` (raw FasTAN arrays: chrom, start, end, period, score) and, for soft-mask TE mode, `genome.fa`. The arrays ≥ 1 kb (all that the later stages use) are committed as `data/tandem_arrays/<sp>.bed.gz`, and the *Luzula* windows behind Fig. 2e as `data/supporting/luzula/{satcov,genecov,tecov,CENH3,H3K9me2}.bed`, so stages 2 and 3 run without `scratch/`; `code/calls/metrics.py` also reads `data/centromeres/<sp>.tsv`.

Caution: `run_species.sh` and `compute_tracks.sh` overwrite `data/centromeres/<sp>.tsv` in the `auto`/`hetero`/`genemin` modes and rewrite `data/profiles/<sp>.tsv`. `run_species.sh` also deletes `genome.fa` unless `--keep-fasta` is given. Re-running them for a species whose centromeres were later re-called (tomato, Chlorella, O. australiensis, C. reinhardtii) replaces those calls.

## Scripts

- **Generic:**
  - `run_species.sh <sp> [--keep-fasta]`: download (Ensembl r60 / Col-CEN / NCBI) and call `compute_tracks.sh`.
  - `compute_tracks.sh`: windows, GC, gene, TE (soft-mask, GFF or FasTAN), FasTAN satellite band, centromere call, fold. It is configured through environment variables.
  - `call_cen.py`: dominant smoothed peak of a signal, expanded while the signal is above a fraction of the peak.
  - `metaprofile.py`: the TEL→CEN fold.
  - `metaprofile_perchrom.py`: the same fold, kept per chromosome.
  - `softmask_windows.py`: per-window lowercase fraction.
  - `refold.sh <sp>`: re-fold all `.bed` tracks present.
  - `te_track.sh <sp>`: TE line from the EDTA annotation made here (`code/calls/te_gff.py` → `scratch/<sp>/te_edta.gff3.gz`, the file the calls read), swapped into an existing `data/profiles/<sp>.tsv` (Chlorella 2026-12-03, *A. lyrata* 2026-12-04).
  - `gene_track.sh <sp>`: gene line from the Helixer gene spans that the calls read (`data/gene_spans/<sp>.helixer.bed.gz`, `code/annotation/helixer.sh`), swapped into an existing `data/profiles/<sp>.tsv`. Since 2026-12-04 every profile on the calls' assembly has its gene line from Helixer (all but potato, *Rosa canina* and *Anthoceros agrestis*); the gene steps in the table below made the earlier lines, from the published models.
- **Assembly upgrades and species builders:**
  - `upgrade_t2t.sh <sp> <ACC> <window>`: NCBI T2T assembly, windowmasker, Liftoff from the older Ensembl annotation, FasTAN with an automatic satellite band.
  - `build_alyrata_mn47.sh`
  - `build_chlamy_v6.sh`
  - `rebuild_chlamy_te_from_phytozome_gff.sh`
  - `build_wheat_cs_iaas.sh`
  - `rebuild_bdistachyon_t2t.sh`: all *B. distachyon* columns on GCA_036872535.1, CentBd centromeres
  - `build_potato_perchrom.sh`
  - `build_rosa_canina_simple.sh` with `build_rosa_edta_te.py`
  - `build_aristolochia_fimbriata.py`
  - `build_anthoceros_processed.py`
- **Epigenome:**
  - `epi_track.sh <sp> <mark> chip|srna|bigwig <runs|bw>`: ENA FASTQ, Bowtie2, CPM per window. The bigWig mode uses `bin_bigwig.py`.
  - `run_wgbs.sh <sp> <run>`: Bismark, MethylDackel, mCG.
  - Species wrappers: `run_tomato_cenh3_inputnorm.sh`, `run_tomato_h3k9me2.sh`, `run_tomato_wgbs.sh`, `run_maize_h3k9me2.sh`, `run_bdistachyon_h3k27me3.sh`, `run_bdistachyon_wgbs.sh`, `run_rosa_canina_cenh3.sh`, `run_rosa_canina_methylation.sh`, `run_chlorella_cenh3.sh`, `run_ppatens_h3k9me2.sh`.

The working repository also held plotting scripts, a TRF parser, conda setup and grouped potato/Rosa "sidecar" builders. Those only fed earlier figures, so they are not part of this stage.

## Per-species recipes (19 species, pericentromere id in brackets where it differs)

Steps run in the order listed. "FasTAN" means `FasTAN -T8 genome.fa tan; tanbed tan.1aln` → `tan_arrays.bed`, as in `compute_tracks.sh`. "Fold" means `metaprofile.py` (or `refold.sh`) into `data/profiles/<sp>.tsv`.

| Species (sp) | Assembly | Genomic tracks and centromere | Epigenome columns |
|---|---|---|---|
| *Arabidopsis thaliana* (athaliana) | Col-CEN v1.2 | `run_species.sh athaliana --keep-fasta`: 50-kb windows; TE from the EDTA GFF; FasTAN satellite band 150–200 bp; CEN = satellite peak. These columns are unchanged since June 2026. `scratch/athaliana` was later rebuilt at 100-kb windows (genes.bed, te.bed, FasTAN tan_arrays.bed, allsat.bed = arrays ≥10 kb) with no script *(by hand)*; the pericentromere stage reads this rebuild. | `epi_track.sh athaliana H3K9me2 chip SRR11780913`; `… H3K27me3 chip SRR13520467`; `refold.sh`. CENH3: ERR9976401, 6 M read pairs, Bowtie2 `--very-fast -k 1`, CPM per 100-kb window, folded and appended with no script *(by hand)*. mCG: `run_wgbs.sh athaliana SRR1451328`. |
| *A. lyrata* (alyrata) | MN47 long-read (Novikova lab) | `run_species.sh alyrata --keep-fasta` (Ensembl v1.0 as Liftoff reference; its track is overwritten), then `build_alyrata_mn47.sh`: Liftoff, windowmasker, FasTAN (copied from `scratch/alyrata_mn47` if present), 100-kb windows, CEN = 165–185 bp satellite peak. The TE column (windowmasker fraction) was replaced on 2026-12-04 by the EDTA annotation made here (`te_track.sh alyrata`). | none |
| *Brassica rapa* (brapa) | GCA_052186715.1 | `run_species.sh brapa` (Ensembl Brapa_1.0 reference); place the NCBI zip in `scratch/brapa/t2t/` and `ref_genome.fa.gz` *(by hand)*; then `upgrade_t2t.sh brapa GCA_052186715.1 100000`. Automatic band 158–193 bp (176-bp CentBr); CEN = satellite peak. | none |
| *Rosa canina* (rcanina) | GCA_051942975.1 (S27) | `build_rosa_canina_simple.sh`: 100-kb windows, Mercator genes, FasTAN, band ±10% around the dominant 90–220 bp period, CEN = satellite peak. The TE column was switched to EDTA-intact (`build_rosa_edta_te.py`) on 2026-07-09 and the full table refolded with no script *(by hand)*. | `run_rosa_canina_methylation.sh` (EM-seq SRR32424403: mCG, mCHG). `run_rosa_canina_cenh3.sh` (SRR32424402, no input). The CENH3 column in the final table equals a chromosome-median-normalised CENH3 (`CENH3_chrmedian_norm.bed`) made with no script, not the raw CPM this script writes *(by hand)*. |
| *Solanum tuberosum* (track `stuberosum`; pericentromere `stuberosum_t2t`) | Track: SolTub_3.0 (DM, Ensembl r60). Pericentromere: De_hap2 GCA_049996055.1 | Track and `data/centromeres/stuberosum.tsv`: `run_species.sh stuberosum` (200-kb windows, soft-mask TE, CEN = heterochromatin peak). `scratch/stuberosum_t2t`: NCBI zip in `t2t/`, Liftoff of SolTub_3.0 genes to De_hap2 → `genes.bed` (logs only) *(by hand)*, then `build_potato_perchrom.sh` (100-kb windows, FasTAN, `stuberosum_pc.tsv`, `data/profiles/stuberosum_perchrom.tsv`). | none |
| *S. lycopersicum* (slycopersicum) | SL3.0 (Ensembl r60) | `run_species.sh slycopersicum --keep-fasta` (200-kb windows, soft-mask TE, heterochromatin CEN, kept as `slycopersicum_heterochromatin.tsv`). CEN re-called per chromosome from input-normalised CENH3 peaks, and the table refolded on those intervals, with no script *(by hand)*. FasTAN `tan_arrays.bed` for the pericentromere stage was made with no script on 2026-12-02 *(by hand)*. | `run_tomato_cenh3_inputnorm.sh` (SRR32058434 / input SRR32058433). `run_tomato_h3k9me2.sh` (SRR24709431, SRR24709430). `run_tomato_wgbs.sh` (SRR24733354: mCG, mCHG). |
| *Oryza australiensis* (oaustraliensis) | GCA_057379705.1 | Ensembl IRGSP-1.0 `ref_genome.fa.gz` + `genes.gff3.gz` *(by hand)*; then `upgrade_t2t.sh oaustraliensis GCA_057379705.1 100000` (155-bp band 139–170, satellite CEN). `data/centromeres` was replaced on 2026-06-17 together with the CENH3 refold, with no script (probably `call_cen.py` on CENH3) *(by hand)*. | `epi_track.sh oaustraliensis CENH3 chip DRR848186`; `refold.sh`. |
| *O. sativa* (osativa) | T2T-NIP AGIS1.0, GCA_034140825.1 | As for O. australiensis, with `upgrade_t2t.sh osativa GCA_034140825.1 100000`. The first run picked the 7.9-kb rDNA period; the rerun after the 90–200 bp cap is what `data/centromeres/osativa.tsv` holds *(by hand)*. | CENH3 SRR975438 and H3K9me2 SRR11107286: 8 M single-end reads each, Bowtie2 `--very-fast -k 1`, CPM, folded and appended with no script *(by hand)*. mCG: `run_wgbs.sh osativa DRR029410`. |
| *Zea mays* (track `zmays`; pericentromere `zmays_t2t`) | Mo17 T2T GCA_022117705.1 | Genome extracted from the NCBI zip (`upgrade_t2t.sh zmays_t2t …` step 1; the windowmasker step was abandoned). MaizeGDB Mo17 gene and TE GFFs renamed chrN→N with no script *(by hand)*. Then `compute_tracks.sh` with `SP=zmays DIR=scratch/zmays_t2t W=100000 TE_MODE=gff CEN_MODE=auto` and the CentC band (README states 150–162 bp) *(by hand)*. | `run_maize_h3k9me2.sh` (B73 root-tip H3K9me2 SRR7360442, SRR7360440 mapped to Mo17). |
| *Triticum aestivum* (taestivum) | CS-IAAS v1.1 (Zenodo 10716954; GCA_040256815.2) | `build_wheat_cs_iaas.sh`: Zenodo genome, high-confidence genes (`CS-IAAS_v1.1_HC.gff3`; until 2026-12-04 the script took the low-confidence file by mistake) and TE GFF; 1-Mb windows; CEN from Supplementary Table 18; FasTAN band from the curated-CEN overlap; `compute_tracks.sh` (curated) + `refold.sh`. | none |
| *Physcomitrium patens* (ppatens) | Phypa V3 (Ensembl r60) | `run_species.sh ppatens` (100-kb windows, soft-mask TE, heterochromatin CEN), re-run from `run_ppatens_h3k9me2.sh`. On 2026-07-02/08 FasTAN was re-run and the satellite column replaced by coverage of FasTAN arrays ≥10 kb (`all_tandem.bed`), with no script *(by hand)*. | `run_ppatens_h3k9me2.sh` (SRR765949, SRR765958; 6,068 aligned reads). `run_wgbs.sh ppatens SRR042644`. |
| *Marchantia polymorpha* (mpolymorpha) | MpTak1 v7.1 (Ensembl r60) | `run_species.sh mpolymorpha` (heterochromatin CEN). Satellite column swapped to FasTAN arrays ≥10 kb as for P. patens *(by hand)*. | `epi_track.sh mpolymorpha H3K27me3 chip SRR34473238`. H3K9me1: two replicate window tracks of log2-ratio values, averaged and floored at 0, with no script; accessions not recorded *(by hand)*. |
| *Chlamydomonas reinhardtii* (creinhardtii) | CC-4532 v6.0 FASTA / v6.1 genes (Phytozome) | `build_chlamy_v6.sh` (windowmasker, 20-kb windows, CEN = CENH3 peak), then `rebuild_chlamy_te_from_phytozome_gff.sh` (TE column from the Phytozome RepeatMasker GFF). FasTAN `tan_arrays.bed` was made with no script on 2026-12-02 *(by hand)*. | CENH3 (SRR27422943/46/47) and H3K4me3 (SRR28927281/82) inside `build_chlamy_v6.sh`. `SUB=8000000 run_wgbs.sh creinhardtii SRR5487335`. |
| *Chlorella sorokiniana* (chlorella_sorokiniana) | NS4-2, GWHBKBA00000000 (NGDC) | Built with no script *(by hand)*: 12 chromosomes, 20-kb windows, NS4-2 v2 gene GFF, FasTAN with every array kept. Its first TE column equalled the FasTAN coverage and was dropped; since 2026-12-03 the TE column comes from the EDTA annotation made here (`te_track.sh chlorella_sorokiniana`). CEN re-called from input-normalised CENH3 (≥25% of the peak; `call_source` column) and refolded with no script *(by hand)*. | `run_chlorella_cenh3.sh` (CRA007945: CRR934434 / input CRR934435; FASTQs placed by hand). |
| *Luzula sylvatica* (luzula) | lpLuzSylv1.1, GCA_946800325.1 | Holocentric, so there is no `data/profiles/` table and no centromere file. Every step was run without a script *(by hand)*: `datasets` download, chr1–6, 100-kb windows, FasTAN → `allsat.bed` (arrays ≥10 kb) → `satcov.bed`; genes = miniprot of rice IRGSP-1.0 proteins → `genes/gene_merged.bed` (symlinked as `genes.bed`) → `genecov.bed`; `tecov.bed` = soft-mask fraction minus satellite. | `epi_track.sh luzula CENH3 chip SRR29833401`; `epi_track.sh luzula H3K9me2 chip SRR29833399` (window beds only). |
| *Aristolochia fimbriata* (afimbriata) | AfiT2T (Figshare 10.6084/m9.figshare.29045354.v1) | `build_aristolochia_fimbriata.py`: 100-kb windows, mRNA spans, EDTA TE, FasTAN CEN34 band 30–38 bp, CEN from Table S3. The `genes.bed` the pericentromere stage reads was made with no script on 2026-12-02 *(by hand)*. | none |
| *Anthoceros agrestis* (anthoceros_agrestis) | AagrOXFv2 (coordinates only; no FASTA) | `build_anthoceros_processed.py` → `scratch/anthoceros_agrestis_aagrOXFv2/*.bed`, then a fold with `metaprofile.py` against `midpoints.tsv` (scaffold midpoint, not a centromere) with no script *(by hand)*. The pericentromere inputs in `scratch/anthoceros_agrestis/` (chrom.sizes, windows, Dataset S3 genes, one dummy 1-kb array) were made with no script *(by hand)*. | mCG, mCHG, H3K9me1, H3K27me3, H3K4me3 from GEO GSE218880 processed files, inside `build_anthoceros_processed.py`. |
| *Brachypodium distachyon* (bdistachyon) | Epigenome and pericentromere: GCA_036872535.1. Genomic columns: see notes | `run_species.sh bdistachyon` (Ensembl v3.0 reference), then `upgrade_t2t.sh bdistachyon <ACC> 100000` (156-bp arrays <1 Mb, so heterochromatin CEN). The Liftoff log shows Bd21 v3.0 chromosome lengths (chr1 75,071,545 bp), not GCA_036872535.1 (75,690,836 bp) *(by hand)*. On 2026-12-02, FasTAN and a miniprot gene set from Ensembl v3.0 proteins were made on GCA_036872535.1 with no script *(by hand)*. Finally `rebuild_bdistachyon_t2t.sh` recomputed gene, TE (soft-mask), satellite (CentBd band 150–165 bp) and GC on the GCA_036872535.1 windows, called the centromere from the CentBd peak and refolded all columns; this is the committed table. | `run_bdistachyon_h3k27me3.sh` (SRR5145022–24; also re-downloads GCA_036872535.1 and remakes windows). `run_bdistachyon_wgbs.sh` (PBAT SRR1972495; FASTQs pre-downloaded into `scratch/bdistachyon/epi_reads/`) *(by hand)*. |
| *Ziziphus jujuba* (zjujuba) | Dongzao T2T GCF_031755915.1 | `run_species.sh zjujuba` (100-kb windows, RefSeq genes, soft-mask TE, CEN = heterochromatin peak, approximate). `scratch/zjujuba` was rebuilt on 2026-12-02 for the pericentromere stage (genome, windows, genes.bed, FasTAN) with no script *(by hand)*. | none |

### Notes and open issues

- **Potato.** `data/profiles/stuberosum.tsv` and `data/centromeres/stuberosum.tsv` are on DM SolTub_3.0 and give the potato profile in Fig. 3a. The pericentromere calls are on De_hap2, so `metrics.py` folds them on `data/centromeres/stuberosum_t2t.tsv`, the De_hap2 gene-density minima written by `build_potato_perchrom.sh` (as `stuberosum_pc.tsv`). Both centromere sets are approximate.
- **Brachypodium.** The earlier genomic columns (Bd21 v3.0 coordinates) and heterochromatin-peak centromeres (chr3 at 10 Mb instead of the CentBd array at 25 Mb) were replaced on 2026-12-02 by `rebuild_bdistachyon_t2t.sh`: every column is now on GCA_036872535.1 and the centromere is the CentBd peak.
- **Approximate centromeres.** For *Z. jujuba*, *P. patens* and *M. polymorpha* the centromere intervals are the heterochromatin-peak call in `compute_tracks.sh` (`call_cen.py --frac 0.55 --smooth 5` on TE×(1−gene)), for potato De_hap2 the gene-density minimum and for *A. agrestis* the chromosome midpoint. Table S1 lists the source for every genome and Fig. 3b draws these five with open symbols. In *R. canina* the satellite peak locates the CANR4-type centromeres; on the ATHILA-type chromosomes it is approximate.
- **Tomato chr1.** The CENH3-defined tomato chr1 centromere sits at the chromosome end (98.0–98.46 Mb of 98.46 Mb) *(by hand)*.
- **Mixed window sizes.** In *A. thaliana* the genomic columns come from 50-kb windows and CENH3/mCG from 100-kb windows. The fold is per bin, so only the resolution differs. Its Helixer gene line was made on 50-kb windows too (`WINDOWS=` of `gene_track.sh`).
- **Satellite definition.** The satellite column is a period-band coverage in some species (athaliana, alyrata, brapa, osativa, oaustraliensis, zmays, taestivum, rcanina, afimbriata) and all-period FasTAN coverage (all arrays, or arrays ≥10 kb) in others (ppatens, mpolymorpha, chlorella, luzula, potato De_hap2).
