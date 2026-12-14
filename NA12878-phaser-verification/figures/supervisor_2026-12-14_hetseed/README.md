# Supervisor figures, updated for the het-only RefLinker input (2026-12-14)

**What changed:** RefLinker now gets only the heterozygous sites from SHAPEIT5.
- It reads every input site as heterozygous, so the homozygous sites (41% of sites) glued the two parents' reads together.
- RefLinker's reads keep only pieces with at least one usable het SNP letter, as for the brain data.

**Before vs now:**
- "Before" = the October runs: all Hi-C reads, with homozygous sites in RefLinker's input.
- "Now" = the het-only runs.
- Both are scored with the same current code on chr1–22 against the pedigree truth.
- The 2026-11-19 figures used even chromosomes and older scripts, so their values differ slightly.

| File | Content |
|---|---|
| fig1_pipeline_schematic.png | The pipeline; the SHAPEIT5 → RefLinker arrow now says "het sites only" |
| fig2_dipc17_steps.png | Dip-C 17 cells: each step, before vs now (Hamming, switch error, longest error-free segment, SNPs phased) |
| fig3_limca_cells_p2.png / _p0.png | LiMCA 17/50/100/220 cells, final phasing at pruning < 2 / < 0 (not made: paused 2026-12-14 while the pipeline is revised) |
| fig4_limca_cells_contacts.png | LiMCA contact labelling vs cells (not made: paused 2026-12-14 while the pipeline is revised) |

**Final pruning is now switchE < 2** (decided 2026-12-14). At pruning < 2:

| Dip-C 17 | Hamming error | Switch error | Longest error-free segment | Het SNPs phased |
|---|---|---|---|---|
| Before | 3.35% | 0.34% | 19.4 Mb | 72.9% |
| Now | 0.97% | 0.23% | 23.6 Mb | 71.8% |
