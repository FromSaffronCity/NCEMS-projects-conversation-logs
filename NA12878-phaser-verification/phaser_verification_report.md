# Phaser verification on NA12878: SHAPEIT5 → RefLinker with single-cell Hi-C
*Status report, updated 2026-12-13 (added 4.6: bisulfite-masking test, and homozygous sites in RefLinker's input). 2026-11-23 added 4.5: contact-label accuracy vs truth, HapCUT2 input, read pooling, an alternative
pipeline, and NA12878 contact files). Earlier: 4.3 nearest-anchor SNPs, 4.4 confidence scores (2026-10-23).*

**In short.** We phase NA12878's het SNPs the way we plan to phase the brain donors, and score the result against her pedigree-phased truth.
- SHAPEIT5 gets the local phase right but not the chromosome-scale phase.
- RefLinker (single-cell Hi-C) fixes the chromosome-scale phase but adds small local errors.
- A simple **hybrid** step keeps the best of both.
- HapCUT2 (WGS reads) adds a small further gain.

Proposed pipeline: **SHAPEIT5 → RefLinker (default) → hybrid → HapCUT2**.

## 1. Key findings
1. **SHAPEIT5 alone is locally accurate but has no chromosome-scale phase.** It has 0.4% switch error, yet ~45% of het SNPs sit on the wrong haplotype across whole chromosomes.
2. **RefLinker (Hi-C) restores chromosome-scale phase** in both independent datasets¹. Wrong-haplotype SNPs drop to 7.0% (Dip-C, 17 cells) and 2.1% (LiMCA, 220 cells), improving steadily with cell number.
3. **RefLinker leaves many tiny wrong-haplotype islands** (median 2 SNPs), which triple the switch error. Two fixes remove them and also improve whole-chromosome accuracy:
   - a **hybrid** post-processing step (keep SHAPEIT5's local phase, take block orientation from RefLinker), which reaches **0.6%** wrong-haplotype SNPs at 220 cells;
   - a **stricter RefLinker flip threshold**.
4. **Removing duplicate and low-quality Hi-C reads does not help.** The islands come from RefLinker's decisions, not from read noise.
5. **Without HapCUT2, error-free segments are no longer than SHAPEIT5's** (longest ~11.5 Mb, N50 ~1.3 Mb).
   - The breaks that remain are SHAPEIT5's own errors, which Hi-C cannot fix.
   - These breaks (non-flip switches) stay at ~0.1% of SNP pairs in every configuration except default RefLinker.
6. **Read-based patching (HapCUT2, NA12878 WGS ~50×)** adds a small gain:
   - **On its own:** HapCUT2 phases 69.2% of het SNPs, in small blocks (block-span N50 0.6 kb; switch error within blocks 0.12%).
   - **Added to the hybrid (even chromosomes):**
     - error-free N50 1.26 → 1.38 Mb (Dip-C) and 1.40 → 1.58 Mb (LiMCA 220);
     - longest error-free segment 11.55 → 13.41 Mb in both;
     - Hamming 0.0522 → 0.0521 (Dip-C) and 0.0058 → 0.0056 (LiMCA 220).
7. **SNPs without a Hi-C link can be kept** (4.3). Orienting them like their nearest Hi-C-anchored SNP raises coverage
   from ~95% to 96.1% of truth hets, at a negligible cost: added SNPs have Hamming 0.04–0.08 instead of 0.41.
8. **Confidence scores help a little; pruning helps more** (4.4).
   - RefLinker's switch energy and HapCUT2's SNP quality lift N50 by 2–3% without dropping SNPs.
   - Leaving the least-supported SNPs unphased (switchE < 2) gives N50 2.3–2.6 Mb and longest error-free segments of
     24–26 Mb, keeping 76% (Dip-C) / 89% (LiMCA 220) of SNPs.
9. **Contact labels from the current pipeline are almost always right** (4.5). Labelling each contact end from SNPs on
   its own read, 96.7% (Dip-C 17) and 99.5% (LiMCA 220) of labelled ends get the same parent as with the truth phasing.
10. **HapCUT2 must run on WGS reads, not on Hi-C reads** (4.5). Hi-C-mode HapCUT2 raised the LiMCA 220 Hamming error from
    0.006 to 0.042 and cut contact-end accuracy from 99.5% to 95.9%.
11. **Pooling reads from many cells beats using fewer whole cells** (4.5, a test suggested by Joe). With equal data,
    half of the reads of all 17 Dip-C cells gives 94.9% end accuracy; 8 whole cells give 81.2%.
12. **An alternative order (HapCUT2 → SHAPEIT4 → RefLinker) is not better overall** (4.5): equal on LiMCA 220, worse on
    Dip-C 17. We keep the current pipeline.
13. **Bisulfite masking (needed for brain reads) costs little** (4.6). It hides 17% of SNP letters. Final Hamming error
    rises by 0.03–0.25 points from 50 cells up (4.1 points at 17 LiMCA cells), and switch error by ≤ 0.015 points.
    About 16% fewer contact ends get a label, at the same accuracy (LiMCA 220: 99.62% vs 99.59%).
14. **RefLinker should get only het sites** (4.6). Homozygous sites in its seed VCF add uninformative read links and
    roughly double its errors. With a het-only seed, RefLinker's switch / Hamming error falls from 1.06% / 6.90% to
    0.40% / 1.26% (Dip-C 17, chr1–22). Earlier sections used the old input, so they understate the pipeline.

## 2. How the results are scored
All metrics compare a phasing with the truth, allowing one global swap of the two haplotypes. Only het SNPs present in both the phasing and the truth are scored. Each chromosome counts as one block.

| Metric | What it counts | Scale |
|---|---|---|
| **Hamming error** | SNPs on the wrong haplotype ÷ SNPs scored (0.5 = random) | whole chromosome |
| **Switch error** | switches ÷ adjacent SNP pairs scored. A switch is a pair of neighbouring SNPs whose relative phase is wrong. A single wrongly phased SNP (a *flip*) counts as 2 switches | local |
| **Flip error** | single wrongly phased SNPs ÷ adjacent SNP pairs (WhatsHap's "switch/flip decomposition") | local |
| **Non-flip switch error** | (switches − 2 × flips) ÷ adjacent SNP pairs. These are real block breaks: after one, a whole stretch is on the wrong haplotype (more severe) | local |
| **Longest error-free segment**, **error-free N50** | length (Mb) of the stretches between any two errors (flips included) | — |

- **Same SNPs:** within each table row group, every configuration is scored on the same SNPs (those RefLinker phased), so the rows are directly comparable.
- **Independent check:** `whatshap compare` (WhatsHap 2.8) reproduces every switch, flip, non-flip switch and Hamming rate in both results tables on the same SNPs (all 20 rows; differences ≤ 0.00001, from rounding only).
- **Fair testing:** the settings of the hybrid (window) and of tuning (threshold) are chosen on odd chromosomes. Results are reported on even chromosomes.

## 3. Pipeline and data
| Step | Tool | Input | Output |
|---|---|---|---|
| 1. Statistical phasing | SHAPEIT5 5.1.1 | unphased genotypes, reference panel, genetic map | complete phasing, one chromosome-long haplotype pair |
| 2. Hi-C read processing | `pre-meta` → `bwa mem -5SP` | raw single-cell Hi-C reads | merged BAM per dataset |
| 3. Hi-C refinement | RefLinker (`extract`, `pop`) | step-1 phasing + BAM | re-oriented phasing of Hi-C-linked SNPs |
| 4. Hybrid | our script | steps 1 + 3 | SHAPEIT5 phase with RefLinker's block orientation (majority vote over a window of SNPs) |
| 5. Read-based patching | HapCUT2 1.3.4 | WGS reads + genotypes | small read-backed blocks merged into step 4 |

- **Truth:** NA12878 pedigree-phased het SNPs (Platinum Genomes 2016-1.0, hg19).
  - 2,083,940 SNPs on chr1–22 and 63,598 on chrX.
  - Independent of any statistical or Hi-C phasing.
- **SHAPEIT5 input:** the truth het sites with the phase removed (plus hom-alt SNPs), mimicking a WGS genotype call set like the brain donors'.
  - Panel: 1000G phase3 without NA12878 and her relatives (2,501 samples; chrX: 1,269 women).
  - Genetic maps: b37.
- **Hi-C reads:** raw reads only, aligned by us to hg19. Two independent datasets¹:
  - Dip-C (Tan et al. 2018): 17 cells, 854 M read pairs.
  - LiMCA (Wu et al. 2024): 220 cells, 4,200 M read pairs, also run as nested subsets of 17, 50 and 100 cells.
- **WGS reads for HapCUT2:** NA12878 Platinum Genomes WGS (~50×). The brain donors' raw WGS reads are also available (Salk server).

## 4. Results

### 4.1 Hi-C restores chromosome-scale phase (SHAPEIT5 → RefLinker, default settings, chr1–22)
On the same SNPs, SHAPEIT5 alone has Hamming 0.446–0.447, switch error 0.38%, flip error 0.13–0.14% and non-flip switch error 0.11%.

| Hi-C data | het SNPs phased by RefLinker | Hamming | switch error | flip error | non-flip switch error | error-free N50 |
|---|---|---|---|---|---|---|
| Dip-C, 17 cells | 95.1% | 0.070 | 1.06% | 0.14% | 0.78% | 0.41 Mb |
| LiMCA, 17 / 50 / 100 / 220 cells | 87.4 / 94.5 / 94.9 / 95.2% | 0.217 / 0.057 / 0.035 / 0.021 | 0.87–1.29% | 0.13–0.28% | 0.61–0.83% | 0.36–0.53 Mb |

- Hamming falls steeply with more cells. Switch error rises about threefold because of RefLinker's tiny islands (fixed in 4.2).
- chrX shows the same pattern (Hamming 0.46 → 0.07 with Dip-C; 0.05 → 0.03 with 100–220 LiMCA cells). The exception is 17 LiMCA cells, which were too few on chrX (no gain).

![Metrics vs number of LiMCA cells](figures/fig1_cells_curve.png)
*Fig. 1. LiMCA: share of het SNPs phased, Hamming error, longest error-free segment and error-free N50 vs number of cells. Blue: + RefLinker. Orange: SHAPEIT5 alone, scored on the same SNPs. The SHAPEIT5 phasing itself is identical at every cell count; its orange values move only because the set of scored SNPs (those RefLinker phased) grows with cell number.*

### 4.2 Fixing RefLinker's islands, and adding HapCUT2 (even chromosomes, same SNPs in every row)
Each cell gives Hamming / switch / flip / non-flip switch / error-free N50 / longest error-free segment.

| Configuration | Dip-C, 17 cells | LiMCA, 220 cells |
|---|---|---|
| SHAPEIT5 alone | 0.442 / 0.35% / 0.13% / 0.10% / 1.28 / 11.5 Mb | 0.442 / 0.35% / 0.13% / 0.10% / 1.28 / 11.5 Mb |
| + RefLinker (default) | 0.064 / 1.03% / 0.13% / 0.76% / 0.41 / 11.5 Mb | 0.019 / 1.25% / 0.27% / 0.70% / 0.37 / 11.6 Mb |
| + RefLinker (tuned threshold²) | **0.028** / 0.39% / 0.13% / 0.14% / 1.24 / 11.5 Mb | 0.0075 / 0.37% / 0.14% / 0.10% / 1.35 / 11.5 Mb |
| + RefLinker + hybrid³ | 0.052 / 0.38% / 0.13% / 0.13% / 1.26 / 11.5 Mb | 0.0058 / 0.38% / 0.14% / 0.11% / 1.40 / 11.5 Mb |
| + RefLinker + hybrid + HapCUT2 | 0.052 / **0.34%** / **0.10%** / 0.14% / **1.38** / **13.4** Mb | **0.0056** / **0.34%** / **0.11%** / 0.11% / **1.58** / **13.4** Mb |

² Flip threshold `-e` −50 (Dip-C) and −100 (LiMCA 220), instead of the README default −10.
³ Window of 1,001 (Dip-C) and 101 (LiMCA 220) SNPs. Any window from 3 to 201 SNPs improves on default RefLinker in every dataset.

**Reading the table, step by step:**
- **RefLinker (default):** Hamming drops sharply. Its extra errors are mostly short wrong stretches of ≥2 SNPs, so they show up as non-flip switches (0.70–0.76%) and the N50 shrinks.
- **Hybrid or tuned threshold:** both remove those stretches, bringing switch error back to SHAPEIT5's level and lowering Hamming further.
- **HapCUT2:** lowers the flip rate (0.13–0.14% → 0.10–0.11%), which accounts for its switch-error gain. It also lengthens error-free segments.
- **Why segments stop growing:** apart from default RefLinker, non-flip switches (real block breaks) stay at ~0.1%.
  - RefLinker re-orients the long blocks between SHAPEIT5's breaks, which is what drops Hamming, but it rarely removes the breaks themselves.
  - The hybrid keeps 741 of SHAPEIT5's 995 non-flip switches (LiMCA 220, even chromosomes) and adds new ones a median of 5 SNPs (~21 kb) away.
  - Long-range errors thus become short misphased stretches.
- **Cleaner reads give no gain:**
  - About 53–54% of Hi-C alignments were duplicates; only ~37% of alignments remain after deduplication and MAPQ ≥ 20.
  - Re-running RefLinker on them leaves Hamming essentially unchanged (Dip-C 0.064 → 0.065; LiMCA 220 0.019 → 0.019).

![All configurations, Dip-C](figures/fig3_pipeline_steps_all17.png)
![All configurations, LiMCA 220](figures/fig3_pipeline_steps_limca_n220.png)
*Fig. 2. The four metrics for every configuration (even chromosomes, same SNPs per row), Dip-C (top) and LiMCA 220 cells (bottom). Blue: proposed pipeline SHAPEIT5 → RefLinker → hybrid → HapCUT2. Also shown: HapCUT2 merged onto SHAPEIT5 alone and onto default RefLinker.*

### 4.3 Keeping the SNPs that RefLinker did not link (nearest-linked-SNP orientation)
**What it does:**
- Until now, the output contained only RefLinker's scaffold SNPs. The ~1% of SHAPEIT5 SNPs without a usable Hi-C link
  were dropped.
- The extension keeps them. Each one keeps SHAPEIT5's phase, but is flipped if the hybrid flipped the nearest scaffold SNP
  (ties go to the right-hand neighbour). So its local phase comes from SHAPEIT5 and its orientation from its nearest Hi-C
  anchor. HapCUT2 blocks are then merged as before.
- We used it in the brain pilot; this is its test against the truth (even chromosomes).

| Dataset | SNP set | truth hets phased (chr1–22) | Hamming | switch / flip / non-flip | N50 | longest |
|---|---|---|---|---|---|---|
| Dip-C 17 | scaffold only (pipeline so far) | 95.05% | 0.0521 | 0.34 / 0.10 / 0.14% | 1.38 Mb | 13.4 Mb |
| Dip-C 17 | all SNPs (extension) | **96.06%** | 0.0523 | 0.35 / 0.11 / 0.14% | 1.35 Mb | 13.4 Mb |
| LiMCA 220 | scaffold only (pipeline so far) | 95.18% | 0.0056 | 0.34 / 0.11 / 0.11% | 1.58 Mb | 13.4 Mb |
| LiMCA 220 | all SNPs (extension) | **96.06%** | 0.0059 | 0.35 / 0.12 / 0.12% | 1.56 Mb | 13.4 Mb |

- **On the added SNPs alone** (10,682 Dip-C / 9,303 LiMCA on even chromosomes), Hamming falls from 0.42 / 0.41
  (SHAPEIT5 as is) to 0.077 / 0.035. So the nearest-anchor orientation works.
- The added SNPs are less accurate than scaffold SNPs, so overall accuracy dips very slightly.
- **Verdict:** +1% coverage (all SHAPEIT5 SNPs) for a negligible cost. It is kept in the brain pipeline.

### 4.4 Using confidence scores (RefLinker energy, HapCUT2 quality)
**Scores:**
- **RefLinker `switchE`:** a per-SNP energy for "a haplotype switch here". Low or negative means weak Hi-C support.
  - On odd chromosomes, SNPs with switchE < 0 are on the wrong haplotype 16–18% of the time, vs 2.0% (LiMCA 220) /
    7.5% (Dip-C) for switchE > 0.
  - The other RefLinker score, `deltaE`, is always 0 in `pop` output, so it is not usable.
- **HapCUT2:** per-SNP phred quality (0–100).

**How the refinement works (no SNP removed):**
- (R1) In the hybrid's window vote, only RefLinker SNPs with switchE ≥ t vote. Every scaffold SNP is then oriented by
  the nearest trusted vote.
- (R2) Only HapCUT2 SNPs with quality ≥ Q are merged.
- t and Q are chosen on odd chromosomes (lowest switch error with Hamming no worse than the pipeline) and tested on even
  chromosomes:
  - Dip-C: no switchE filter, Q ≥ 30.
  - LiMCA 220: switchE ≥ 0, Q ≥ 30.

**Pruning (SNPs removed):** after refinement, SNPs with switchE < p are left unphased, unless HapCUT2 phased them with
quality ≥ 30. Metrics are on the SNPs kept.

| Dataset | Configuration | SNPs kept | Hamming | switch / flip / non-flip | N50 | longest |
|---|---|---|---|---|---|---|
| Dip-C 17 | pipeline (4.2) | 100% | 0.0521 | 0.340 / 0.102 / 0.136% | 1.38 Mb | 13.4 Mb |
| Dip-C 17 | + confidence refinement | 100% | 0.0520 | 0.337 / 0.101 / 0.135% | 1.42 Mb | 13.4 Mb |
| Dip-C 17 | + pruning switchE < 0 | 99.1% | 0.0518 | 0.323 / 0.094 / 0.136% | 1.48 Mb | 13.4 Mb |
| Dip-C 17 | + pruning switchE < 2 | 76.3% | 0.0511 | 0.264 / 0.051 / 0.162% | 2.29 Mb | 23.6 Mb |
| Dip-C 17 | + pruning switchE < 6 | 71.5% | 0.0510 | 0.257 / 0.043 / 0.170% | 2.66 Mb | 23.6 Mb |
| LiMCA 220 | pipeline (4.2) | 100% | 0.0056 | 0.337 / 0.113 / 0.112% | 1.58 Mb | 13.4 Mb |
| LiMCA 220 | + confidence refinement | 100% | 0.0056 | 0.331 / 0.110 / 0.111% | 1.62 Mb | 13.4 Mb |
| LiMCA 220 | + pruning switchE < 0 | 98.8% | 0.0052 | 0.292 / 0.092 / 0.107% | 1.78 Mb | 13.8 Mb |
| LiMCA 220 | + pruning switchE < 2 | 89.4% | 0.0044 | 0.240 / 0.067 / 0.106% | 2.57 Mb | 25.6 Mb |
| LiMCA 220 | + pruning switchE < 6 | 81.3% | 0.0041 | 0.225 / 0.061 / 0.104% | 3.07 Mb | 25.6 Mb |

- **Refinement alone gives small gains:** N50 +2–3% (1.38 → 1.42; 1.58 → 1.62 Mb), switch error −1 to −2%.
- **Pruning trades coverage for accuracy:**
  - Dropping the ~1% of SNPs with switchE < 0 lifts N50 by 7–12% vs the pipeline.
  - Dropping more (switchE < 2) roughly doubles the longest error-free segment (13.4 → 24–26 Mb) and raises N50 to
    2.3–2.6 Mb, at a cost of 11% (LiMCA 220) to 24% (Dip-C) of SNPs.
  - It mostly removes flips. Real block breaks (non-flip) barely change, and rise slightly for Dip-C, because each break
    is now spread over fewer SNP pairs.
- The pruning level is a choice to make with the users of the haplotypes (more SNPs vs longer error-free stretches).

### 4.5 Contact labels and November tests (2026-11-16 to 11-23)
**Current pipeline:** SHAPEIT5 → RefLinker → hybrid refiner → HapCUT2 on NA12878 WGS reads (quality ≥ 30) → combine →
pruning (switchE < 2 unless HapCUT2 quality ≥ 30). This is the brain pipeline, except that the brain runs used HapCUT2 on
snM3C (Hi-C) reads.

**Contact-label test.** This is what the brain contact files need. In each cell, every contact end is labelled from the
het SNPs on its own read: read letters matching haplotype 1 → label 0, haplotype 2 → label 1, mixed or none → unlabelled.
The same reads are labelled once with the pipeline's phasing and once with the truth. End accuracy = share of ends,
labelled by both, that get the same parent (the pipeline's haplotypes are matched to the truth per chromosome).

| Phasing (all chromosomes) | Dip-C 17: end accuracy | LiMCA 220: end accuracy | Hamming (Dip-C / LiMCA) |
|---|---|---|---|
| SHAPEIT5 alone | 55.4% | 55.4% | 0.447 / 0.447 |
| pipeline with HapCUT2 on Hi-C reads (brain version) | 96.5% | 95.9% | 0.037 / 0.042 |
| pipeline without HapCUT2 | 96.7% | 99.46% | 0.036 / 0.0058 |
| **current pipeline (HapCUT2 on WGS reads)** | **96.7%** | **99.46%** | **0.036 / 0.0060** |
| alternative: HapCUT2 → SHAPEIT4 → RefLinker | 92.2% | 99.51% | 0.077 / 0.0053 |

- Ends labelled: 9.3% (Dip-C) and 6.2% (LiMCA) with any phasing, including the truth (9.7% / 6.5%). The low share comes
  from the data (few reads cover a het SNP), not from the phasing.
- **Ceiling of the truth-free check.** Even with the truth, only 95.6–95.8% of same-chromosome contacts > 10 Mb apart have
  the same label on both ends (real contacts between the two copies, plus read errors). The current pipeline reaches
  94.9% (Dip-C) and 95.7% (LiMCA) there.
- **HapCUT2 on Hi-C reads hurts.** It adds wrong-haplotype blocks: LiMCA 220 Hamming 0.0058 → 0.0417, switch error 0.34% →
  1.99%. On WGS reads it is neutral to slightly positive.
- **Alternative pipeline.** HapCUT2 blocks (WGS) are fed to SHAPEIT4 4.2.2 as phase sets (`--use-PS 0.0001 --sequencing`;
  SHAPEIT5 has no such option), then RefLinker, refiner, combine and pruning. SHAPEIT4 alone has a lower switch error
  than SHAPEIT5 (0.27% vs 0.39%), but after RefLinker the result is only equal (LiMCA 220) or worse (Dip-C 17: Hamming
  0.077 vs 0.036; end accuracy 92.2% vs 96.7%).

**Read pooling (Joe's suggestion), Dip-C, equal amounts of data, current pipeline:**

| Input | Hamming | contact-end accuracy |
|---|---|---|
| 8 whole cells | 0.193 | 81.2% |
| 50% of the read pairs of all 17 cells | 0.053 | 94.9% |
| all 17 cells (for reference) | 0.036 | 96.7% |

- Pooling is much better. We have not separated why: more independent cells give more distinct 3D links, and halving
  the reads mostly removes repeated contacts.

**More cells help, mostly up to ~50** (LiMCA, full pipeline at each cell count, even chromosomes; figure 3):

| Cells | Hamming | switch | longest error-free | SNPs kept after pruning |
|---|---|---|---|---|
| 17 | 19.76% | 0.43% | 12.0 Mb | 73% |
| 50 | 2.09% | 0.29% | 23.6 Mb | 78% |
| 100 | 0.77% | 0.25% | 23.6 Mb | 83% |
| 220 | 0.44% | 0.24% | 25.6 Mb | 89% |

**Which contact ends get a label at all (truth vs current pipeline; identical contacts in both files;
`results/contact_files/label_overlap.tsv`, `scripts/python/label_overlap.py`):**

| Contact ends | Dip-C 17 (58,515,380 ends) | LiMCA 220 (697,721,728 ends) |
|---|---|---|
| labelled by truth | 4,853,180 (8.29%) | 39,764,226 (5.70%) |
| labelled by pipeline | 4,548,155 (7.77%) | 37,315,768 (5.35%) |
| labelled by both (overlap) | 4,547,723 (7.77%) | 37,313,663 (5.35%) |
| truth only | 305,457 (0.52%) | 2,450,563 (0.35%) |
| pipeline only | 432 (0.0007%) | 2,105 (0.0003%) |
| neither | 53,661,768 (91.71%) | 657,955,397 (94.30%) |
| of the overlap: different label | 156,743 of 4,547,723 (3.45%) | 207,852 of 37,313,663 (0.56%) |

- Almost every end the pipeline labels is also labelled by the truth. The truth labels ~6% more ends, at SNPs the
  pipeline leaves unphased (pruned, or not phased by SHAPEIT5).

**Contacts with both ends labelled: how many mismatch**

| | Dip-C 17 | LiMCA 220 |
|---|---|---|
| truth: contacts with both ends labelled | 235,500 | 1,593,772 |
| truth: the two ends carry different labels, all contacts | 23,524 (9.99%) | 107,527 (6.75%) |
| truth: same-chromosome contacts with both ends labelled | 193,456 | 1,402,411 |
| truth: of those, the two ends differ | 2,437 (1.26%) | 11,847 (0.84%) |
| pipeline: contacts with both ends labelled | 216,952 | 1,484,883 |
| pipeline: the two ends carry different labels, all contacts | 23,034 (10.62%) | 99,807 (6.72%) |
| pipeline: same-chromosome contacts with both ends labelled | 179,635 | 1,315,769 |
| pipeline: of those, the two ends differ | 4,301 (2.39%) | 15,176 (1.15%) |
| both ends labelled in both files | 216,904 | 1,484,697 |
| of those, pipeline label differs from truth at ≥ 1 end | 8,133 (3.75%) | 10,110 (0.68%) |

- Contacts between different chromosomes often join different parental copies, so "the two ends differ" is high when they
  are included; the same-chromosome rows are the meaningful ones. Even with the truth, 0.8–1.3% of same-chromosome
  contacts join the two copies (real contacts or read errors).
- Pipeline labels are matched to the truth per chromosome before comparing (haplotype order is arbitrary).

**Contact phasing vs cells given to RefLinker** (LiMCA; figure 4; `results/contact_test/limca_cells_summary.tsv`). The
current pipeline built from N cells labels the contacts of all 220 cells (pruning < 0 / < 2):

| Cells | ends correct | contacts with both ends correct | ends labelled | same label > 10 Mb (truth 95.8%) |
|---|---|---|---|---|
| 17 | 80.5 / 80.7% | 76.5 / 77.3% | 6.1 / 4.4% | 71.8 / 73.1% |
| 50 | 97.6 / 97.9% | 97.2 / 97.6% | 6.2 / 4.8% | 92.9 / 93.6% |
| 100 | 99.0 / 99.2% | 98.9 / 99.1% | 6.2 / 5.2% | 94.9 / 95.5% |
| 220 | 99.5 / 99.5% | 99.4 / 99.4% | 6.2 / 5.7% | 95.7 / 96.2% |

- Contact phasing improves steeply up to 50 cells and levels off by 100–220. The stricter cut-off gains < 0.4 points of
  accuracy but labels fewer ends (it leaves more SNPs unphased), especially with few cells.

**NA12878 contact files** (same h5 layout as the brain contact files; hickit recipe on our alignments, hg19):

| File | Cells | Contacts | Ends phased |
|---|---|---|---|
| `contacts_truth/dipc17_truth_phased.h5` (truth phasing) | 17 | 29.3 M | 8.29% |
| `contacts_truth/limca220_truth_phased.h5` (truth phasing) | 220 | 348.9 M | 5.70% |
| `contacts_published/dipc14_published.h5` (authors' files; 3 cells not released) | 14 | – | – |
| `contacts_published/limca220_published.h5` (authors' files, hg38) | 220 | – | – |
| `contacts_pipeline/{dipc17,limca220}_pipeline_phased.h5` (current pipeline) | 17 / 220 | in progress | – |

**Contact-file numbers** (`results/contact_files/contact_file_stats.tsv`, `contact_file_agreement.tsv`;
`scripts/python/contact_file_stats.py`):

| File | Cells | Contacts | Ends phased | Contacts with ≥ 1 phased end |
|---|---|---|---|---|
| Dip-C, truth-phased | 17 | 29,257,690 | 8.29% | 15.78% |
| Dip-C, pipeline-phased | 17 | 29,257,690 | 7.77% | 14.80% |
| Dip-C, authors' published | 14 | 21,097,643 | 7.84% | 14.97% |
| LiMCA, truth-phased | 220 | 348,860,864 | 5.70% | 10.94% |
| LiMCA, pipeline-phased | 220 | 348,860,864 | 5.35% | 10.27% |
| LiMCA, authors' published (hg38) | 220 | 228,611,480 | 6.01% | 11.53% |

Agreement on contact ends labelled in both files (same cell, same contact):

| Comparison | Ends compared | Agreement |
|---|---|---|
| Dip-C: pipeline vs truth | 4.55 M | **96.55%** |
| LiMCA: pipeline vs truth | 37.31 M | **99.44%** |
| Dip-C: truth vs authors' published (14 cells) | 2.71 M | **99.992%** |
| LiMCA: truth vs authors' published (lifted hg38 → hg19; 65% of contacts matched) | 25.34 M | **99.999%** |

- Pipeline labels are the pipeline's haplotype 1/2 (order arbitrary per chromosome), so they are matched to the truth per
  chromosome before counting. The truth's own order is paternal/maternal.
- The Dip-C authors' labels use the same order as the truth on every chromosome (0 = paternal). The LiMCA authors' labels
  use the reverse order on 15 of 23 chromosomes, so their 0/1 is not consistently paternal/maternal. Matched per
  chromosome, they agree with the truth 99.999%.
- The authors' LiMCA files contain fewer contacts (229 M vs 349 M), probably due to stricter filtering in their processing.

- Checks: each file is identical to its per-cell source files. With truth phasing, contacts with both ends labelled
  carry the same label 99.4–99.6% of the time below 1 Mb, and 95.6–96.1% beyond 10 Mb.
- Compared with the authors' own Dip-C labels on the same contacts, 99.99% of 2.7 M ends agree. The 223 disagreements
  are scattered (no locus recurs across cells), consistent with slightly different SNP lists and reads whose SNPs conflict.
- In the pipeline-phased files, labels 0/1 are the pipeline's haplotypes 1/2. Which haplotype comes first is arbitrary
  per chromosome, as in the brain files, so 0 does not necessarily mean paternal. chr1–22 only.

### 4.6 Bisulfite-masking test (2026-12-13)
*Figures: `figures/bsmask_2026-12-13/` (README there).*

**Question.** Brain snM3C-seq reads are bisulfite-treated: unmethylated C reads as T, and on the copied strand G reads as A.
So in brain reads some SNP letters cannot be trusted and are ignored. How much does that cost? We applied the same rule to
NA12878 Hi-C reads, where the truth is known.

**Rule (same as brain processing).**
- A read piece's strand = (aligned forward) XOR (read 2); unpaired pieces count as read 1.
- On forward-strand pieces, a T at a C/T het SNP is ignored.
- On reverse-strand pieces, an A at a G/A het SNP is ignored (letters as on the forward strand).
- C at C/T, G at G/A and all other SNP types stay usable.
- SNPs are never removed; only letters in reads. A piece without a usable SNP letter is dropped.

On the 245 NA12878 runs, this hid 99,649,767 of 587,868,461 SNP letters (17.0%; 24.8% of letters at C/T and G/A SNPs).

**Setup.**
- Only RefLinker's Hi-C reads are masked; SHAPEIT5 and HapCUT2 (bulk WGS) are unchanged.
- Datasets: Dip-C 17 cells and LiMCA 17 / 50 / 100 / 220 cells (the same nested subsets as before).
- Pruning at switch energy < 0 (planned for brain) and < 2.

**Variants.** All variants use the same reads, keeping only records with at least one SNP letter.
- **No masking:** nothing hidden.
- **Brain masking:** the rule above.
- **Opposite-strand masking (control):** the same amount hidden, but on the other strand.
- **Masked labelling only:** unmasked phasing, but contacts are labelled from masked reads.

**Results.**
- **Masking costs little on SNP phasing.** Final Hamming error rises by 0.03–0.25 points from 50 cells up, and by
  4.1 points at LiMCA 17 cells (7.78% → 11.89%). Switch error rises by ≤ 0.015 points. SNPs phased fall by ≤ 0.8 points at pruning < 0 and by ≤ 2.1 points at < 2 (fewer SNPs pass the energy cut).
- **The opposite-strand control loses about as much**, so the loss comes from having fewer letters, not from biased masking.
  We also checked for DNA damage (C→T on one strand), which would mimic masked letters, and found no strand bias.
  For example, the T share at C/T SNPs was 49.5% on forward vs 49.2% on reverse pieces (LiMCA cell, chr1).
- **Contacts: about 16% fewer ends get a label, at the same accuracy.** For example, at LiMCA 220, pruning < 0,
  67,836,712 ends are labelled without masking and 57,147,167 with brain masking, at 99.62% vs 99.59% correct.
  Contacts with both ends labelled fall by ~28%, because both ends must survive.


**Final phasing, pruning < 0 (brain)** (chr1-22; vs pedigree truth)

| Dataset | Variant | Het SNPs phased (of 2,083,940 truth het SNPs) | Switch error | Hamming error | N50 (Mb) | Longest error-free (Mb) |
|---|---|---|---|---|---|---|
| Dip-C 17 | no masking | 1,987,122 (95.35%) | 0.356% | 1.37% | 1.49 | 18.4 |
| Dip-C 17 | brain masking | 1,985,740 (95.29%) | 0.362% | 1.62% | 1.43 | 18.4 |
| Dip-C 17 | opposite-strand masking | 1,985,859 (95.29%) | 0.366% | 1.69% | 1.42 | 18.4 |
| LiMCA 17 | no masking | 1,945,925 (93.38%) | 0.372% | 7.78% | 1.38 | 21.4 |
| LiMCA 17 | brain masking | 1,929,112 (92.57%) | 0.374% | 11.89% | 1.31 | 18.4 |
| LiMCA 17 | opposite-strand masking | 1,929,187 (92.57%) | 0.379% | 9.18% | 1.31 | 18.4 |
| LiMCA 50 | no masking | 1,988,214 (95.41%) | 0.338% | 0.99% | 1.63 | 21.4 |
| LiMCA 50 | brain masking | 1,986,925 (95.34%) | 0.346% | 1.19% | 1.58 | 21.4 |
| LiMCA 50 | opposite-strand masking | 1,986,998 (95.35%) | 0.343% | 1.23% | 1.56 | 21.4 |
| LiMCA 100 | no masking | 1,990,716 (95.53%) | 0.309% | 0.54% | 1.74 | 18.4 |
| LiMCA 100 | brain masking | 1,990,245 (95.50%) | 0.320% | 0.65% | 1.68 | 18.4 |
| LiMCA 100 | opposite-strand masking | 1,990,178 (95.50%) | 0.322% | 0.64% | 1.70 | 21.4 |
| LiMCA 220 | no masking | 1,992,605 (95.62%) | 0.272% | 0.42% | 2.06 | 18.4 |
| LiMCA 220 | brain masking | 1,992,194 (95.60%) | 0.282% | 0.45% | 2.04 | 18.4 |
| LiMCA 220 | opposite-strand masking | 1,992,095 (95.59%) | 0.286% | 0.46% | 1.94 | 21.4 |

**Final phasing, pruning < 2** (chr1-22; vs pedigree truth)

| Dataset | Variant | Het SNPs phased (of 2,083,940 truth het SNPs) | Switch error | Hamming error | N50 (Mb) | Longest error-free (Mb) |
|---|---|---|---|---|---|---|
| Dip-C 17 | no masking | 1,503,518 (72.15%) | 0.257% | 1.20% | 2.89 | 23.6 |
| Dip-C 17 | brain masking | 1,487,856 (71.40%) | 0.264% | 1.43% | 2.81 | 23.6 |
| Dip-C 17 | opposite-strand masking | 1,488,008 (71.40%) | 0.270% | 1.48% | 2.75 | 23.6 |
| LiMCA 17 | no masking | 1,444,448 (69.31%) | 0.290% | 7.50% | 2.39 | 20.6 |
| LiMCA 17 | brain masking | 1,431,557 (68.69%) | 0.304% | 12.02% | 2.22 | 22.5 |
| LiMCA 17 | opposite-strand masking | 1,431,753 (68.70%) | 0.303% | 8.97% | 2.33 | 20.6 |
| LiMCA 50 | no masking | 1,536,832 (73.75%) | 0.230% | 0.81% | 3.15 | 23.6 |
| LiMCA 50 | brain masking | 1,510,248 (72.47%) | 0.241% | 1.00% | 3.17 | 23.6 |
| LiMCA 50 | opposite-strand masking | 1,510,514 (72.48%) | 0.235% | 1.06% | 3.13 | 23.6 |
| LiMCA 100 | no masking | 1,629,858 (78.21%) | 0.198% | 0.41% | 3.54 | 23.6 |
| LiMCA 100 | brain masking | 1,592,258 (76.41%) | 0.207% | 0.50% | 3.38 | 23.6 |
| LiMCA 100 | opposite-strand masking | 1,592,323 (76.41%) | 0.209% | 0.49% | 3.46 | 23.6 |
| LiMCA 220 | no masking | 1,768,475 (84.86%) | 0.177% | 0.33% | 3.74 | 25.6 |
| LiMCA 220 | brain masking | 1,725,385 (82.79%) | 0.180% | 0.34% | 3.81 | 25.6 |
| LiMCA 220 | opposite-strand masking | 1,725,767 (82.81%) | 0.184% | 0.36% | 3.67 | 24.1 |

**Each pipeline step, Dip-C 17** (switch error / Hamming error)

| Step | no masking | brain masking | opposite-strand masking | October run (full Hi-C BAM, no filter) |
|---|---|---|---|---|
| SHAPEIT5 | 0.395% / 44.66% | 0.395% / 44.66% | 0.395% / 44.66% | 0.395% / 44.66% |
| + RefLinker | 0.519% / 2.07% | 0.532% / 2.45% | 0.532% / 2.48% | 1.056% / 6.98% |
| + refiner | 0.435% / 1.43% | 0.438% / 1.68% | 0.441% / 1.75% | 0.479% / 3.66% |
| + HapCUT2 | 0.389% / 1.42% | 0.391% / 1.67% | 0.395% / 1.74% | 0.433% / 3.64% |
| pruned < 0 | 0.356% / 1.37% | 0.362% / 1.62% | 0.366% / 1.69% | 0.407% / 3.58% |
| pruned < 2 | 0.257% / 1.20% | 0.264% / 1.43% | 0.270% / 1.48% | 0.337% / 3.35% |


**Contact labelling, pruning < 0** (labelled = by the cell's own reads; accuracy only over labelled ends/contacts, vs truth labels)

| Dataset | Variant | Ends labelled (of all ends) | Contacts with >= 1 end labelled | Contacts with both ends labelled | Ends correct (of labelled) | Contacts correct (of both-labelled) |
|---|---|---|---|---|---|---|
| Dip-C 17 | no masking | 11,171,102 (9.43%) | 10,566,571 (17.84%) | 604,531 (1.02%) | 11,031,980 (98.75%) | 598,369 (98.98%) |
| Dip-C 17 | masked labelling only | 9,504,414 (8.02%) | 9,065,758 (15.31%) | 438,656 (0.74%) | 9,382,369 (98.72%) | 433,785 (98.89%) |
| Dip-C 17 | brain masking (phasing + labelling) | 9,500,606 (8.02%) | 9,062,439 (15.30%) | 438,167 (0.74%) | 9,356,891 (98.49%) | 432,667 (98.74%) |
| Dip-C 17 | opposite-strand masked phasing | 11,167,803 (9.43%) | 10,563,906 (17.83%) | 603,897 (1.02%) | 10,995,387 (98.46%) | 596,184 (98.72%) |
| LiMCA 17 | no masking | 66,316,961 (6.16%) | 63,581,791 (11.81%) | 2,735,170 (0.51%) | 61,417,634 (92.61%) | 2,500,498 (91.42%) |
| LiMCA 17 | masked labelling only | 55,895,843 (5.19%) | 53,938,802 (10.02%) | 1,957,041 (0.36%) | 51,771,216 (92.62%) | 1,789,427 (91.44%) |
| LiMCA 17 | brain masking (phasing + labelling) | 55,414,776 (5.15%) | 53,485,226 (9.93%) | 1,929,550 (0.36%) | 49,295,469 (88.96%) | 1,661,558 (86.11%) |
| LiMCA 17 | opposite-strand masked phasing | 65,694,827 (6.10%) | 63,002,926 (11.70%) | 2,691,901 (0.50%) | 60,077,435 (91.45%) | 2,413,102 (89.64%) |
| LiMCA 50 | no masking | 67,774,571 (6.29%) | 64,934,312 (12.06%) | 2,840,259 (0.53%) | 67,167,092 (99.10%) | 2,811,158 (98.98%) |
| LiMCA 50 | masked labelling only | 57,105,981 (5.30%) | 55,075,098 (10.23%) | 2,030,883 (0.38%) | 56,587,625 (99.09%) | 2,009,844 (98.96%) |
| LiMCA 50 | brain masking (phasing + labelling) | 57,081,649 (5.30%) | 55,052,475 (10.22%) | 2,029,174 (0.38%) | 56,461,507 (98.91%) | 2,003,410 (98.73%) |
| LiMCA 50 | opposite-strand masked phasing | 67,746,147 (6.29%) | 64,908,534 (12.05%) | 2,837,613 (0.53%) | 66,982,758 (98.87%) | 2,800,347 (98.69%) |
| LiMCA 100 | no masking | 67,806,143 (6.30%) | 64,962,895 (12.06%) | 2,843,248 (0.53%) | 67,468,176 (99.50%) | 2,827,566 (99.45%) |
| LiMCA 100 | masked labelling only | 57,131,639 (5.30%) | 55,098,757 (10.23%) | 2,032,882 (0.38%) | 56,839,564 (99.49%) | 2,021,212 (99.43%) |
| LiMCA 100 | brain masking (phasing + labelling) | 57,125,127 (5.30%) | 55,092,804 (10.23%) | 2,032,323 (0.38%) | 56,776,432 (99.39%) | 2,019,054 (99.35%) |
| LiMCA 100 | opposite-strand masked phasing | 67,795,812 (6.29%) | 64,953,217 (12.06%) | 2,842,595 (0.53%) | 67,400,476 (99.42%) | 2,824,498 (99.36%) |
| LiMCA 220 | no masking | 67,836,712 (6.30%) | 64,988,825 (12.07%) | 2,847,887 (0.53%) | 67,581,968 (99.62%) | 2,835,829 (99.58%) |
| LiMCA 220 | masked labelling only | 57,156,895 (5.31%) | 55,120,965 (10.24%) | 2,035,930 (0.38%) | 56,933,739 (99.61%) | 2,026,803 (99.55%) |
| LiMCA 220 | brain masking (phasing + labelling) | 57,147,167 (5.31%) | 55,112,237 (10.23%) | 2,034,930 (0.38%) | 56,911,346 (99.59%) | 2,025,854 (99.55%) |
| LiMCA 220 | opposite-strand masked phasing | 67,819,514 (6.30%) | 64,973,403 (12.07%) | 2,846,111 (0.53%) | 67,545,597 (99.60%) | 2,833,654 (99.56%) |

**Contact labelling, pruning < 2** (labelled = by the cell's own reads; accuracy only over labelled ends/contacts, vs truth labels)

| Dataset | Variant | Ends labelled (of all ends) | Contacts with >= 1 end labelled | Contacts with both ends labelled | Ends correct (of labelled) | Contacts correct (of both-labelled) |
|---|---|---|---|---|---|---|
| Dip-C 17 | no masking | 8,357,001 (7.05%) | 7,768,125 (13.11%) | 588,876 (0.99%) | 8,269,988 (98.96%) | 583,108 (99.02%) |
| Dip-C 17 | masked labelling only | 7,175,818 (6.06%) | 6,748,259 (11.39%) | 427,559 (0.72%) | 7,096,988 (98.90%) | 423,024 (98.94%) |
| Dip-C 17 | brain masking (phasing + labelling) | 7,069,634 (5.97%) | 6,644,230 (11.22%) | 425,404 (0.72%) | 6,977,453 (98.70%) | 420,301 (98.80%) |
| Dip-C 17 | opposite-strand masked phasing | 8,210,258 (6.93%) | 7,645,153 (12.91%) | 565,105 (0.95%) | 8,105,116 (98.72%) | 558,626 (98.85%) |
| LiMCA 17 | no masking | 46,911,767 (4.36%) | 45,233,565 (8.40%) | 1,678,202 (0.31%) | 43,589,284 (92.92%) | 1,545,406 (92.09%) |
| LiMCA 17 | masked labelling only | 39,825,043 (3.70%) | 38,607,534 (7.17%) | 1,217,509 (0.23%) | 37,003,069 (92.91%) | 1,121,069 (92.08%) |
| LiMCA 17 | brain masking (phasing + labelling) | 39,378,053 (3.66%) | 38,183,984 (7.09%) | 1,194,069 (0.22%) | 34,974,251 (88.82%) | 1,029,860 (86.25%) |
| LiMCA 17 | opposite-strand masked phasing | 46,345,115 (4.30%) | 44,712,059 (8.30%) | 1,633,056 (0.30%) | 42,488,735 (91.68%) | 1,474,059 (90.26%) |
| LiMCA 50 | no masking | 51,140,983 (4.75%) | 49,084,670 (9.11%) | 2,056,313 (0.38%) | 50,775,972 (99.29%) | 2,040,040 (99.21%) |
| LiMCA 50 | masked labelling only | 43,326,854 (4.02%) | 41,843,661 (7.77%) | 1,483,193 (0.28%) | 43,009,531 (99.27%) | 1,471,092 (99.18%) |
| LiMCA 50 | brain masking (phasing + labelling) | 42,417,797 (3.94%) | 40,972,891 (7.61%) | 1,444,906 (0.27%) | 42,040,324 (99.11%) | 1,430,298 (98.99%) |
| LiMCA 50 | opposite-strand masked phasing | 49,973,500 (4.64%) | 48,006,177 (8.91%) | 1,967,323 (0.37%) | 49,504,843 (99.06%) | 1,946,750 (98.95%) |
| LiMCA 100 | no masking | 55,241,734 (5.13%) | 52,847,513 (9.81%) | 2,394,221 (0.44%) | 55,037,319 (99.63%) | 2,383,487 (99.55%) |
| LiMCA 100 | masked labelling only | 46,726,099 (4.34%) | 45,006,381 (8.36%) | 1,719,718 (0.32%) | 46,544,474 (99.61%) | 1,711,516 (99.52%) |
| LiMCA 100 | brain masking (phasing + labelling) | 45,487,446 (4.22%) | 43,808,398 (8.14%) | 1,679,048 (0.31%) | 45,278,389 (99.54%) | 1,670,144 (99.47%) |
| LiMCA 100 | opposite-strand masked phasing | 53,637,396 (4.98%) | 51,355,100 (9.54%) | 2,282,296 (0.42%) | 53,404,992 (99.57%) | 2,270,922 (99.50%) |
| LiMCA 220 | no masking | 61,041,148 (5.67%) | 58,225,172 (10.81%) | 2,815,976 (0.52%) | 60,860,087 (99.70%) | 2,804,425 (99.59%) |
| LiMCA 220 | masked labelling only | 51,525,979 (4.78%) | 49,512,771 (9.19%) | 2,013,208 (0.37%) | 51,364,220 (99.69%) | 2,004,443 (99.56%) |
| LiMCA 220 | brain masking (phasing + labelling) | 50,228,573 (4.66%) | 48,223,145 (8.96%) | 2,005,428 (0.37%) | 50,066,067 (99.68%) | 1,996,785 (99.57%) |
| LiMCA 220 | opposite-strand masked phasing | 59,367,874 (5.51%) | 56,630,273 (10.52%) | 2,737,601 (0.51%) | 59,183,205 (99.69%) | 2,726,407 (99.59%) |

- In the contact tables, "ends correct" compares each labelled end with its label from the truth phasing and unmasked reads.
  The opposite-strand rows use masked phasing with unmasked labelling.

**Side finding: homozygous sites in RefLinker's input.**
- The unmasked runs from October (full Hi-C BAMs) were clearly worse than the "no masking" runs above. Examples:
  - Dip-C 17, RefLinker stage: 6.98% vs 2.07% Hamming.
  - Final, pruning < 0: 3.58% vs 1.37%.
- Re-running RefLinker shows that it is deterministic (an identical rerun gives identical results) and that the new
  alignments are not the cause (the November full BAM gives 6.90%).
- The difference is the read filter. The SHAPEIT5 seed VCF given to RefLinker also contains homozygous-alt sites
  (chr21: 20,336 of 49,835), and RefLinker builds read links at them too. They carry no phase information.
- With the full BAM, chr21 has 1,042,457 extra (read, site) links, and 1,034,232 of them are at homozygous sites.
  Our filter (het SNPs only) dropped most of these reads.
- **Confirmed (chr21+22, RefLinker stage, switch / Hamming error):**

| Hi-C input | Seed given to RefLinker | Dip-C 17 | LiMCA 17 |
|---|---|---|---|
| full BAM (October alignments) | het + homozygous sites | 1.145% / 10.25% | 0.898% / 34.98% |
| full BAM (November alignments) | het + homozygous sites | 1.167% / 9.27% | 0.913% / 41.24% |
| reads with a het SNP letter only | het + homozygous sites | 0.658% / 3.59% | 0.597% / 15.17% |
| full BAM (November alignments) | **het sites only** | **0.548% / 2.37%** | **0.530% / 18.68%** |

  With two chromosomes, Hamming moves in whole-block steps and is noisy; switch error is the steadier measure.
- **Confirmed on chr1–22** (`results/bisulfite_mask/reflinker_hetseed.tsv`; RefLinker stage only, before refiner/HapCUT2):

| Hi-C input | Seed given to RefLinker | Dip-C 17: switch / Hamming / N50 | LiMCA 17: switch / Hamming / N50 |
|---|---|---|---|
| full BAM | het + homozygous sites | 1.062% / 6.90% / 0.41 Mb | 0.872% / 19.58% / 0.52 Mb |
| reads with a het SNP letter only | het + homozygous sites | 0.519% / 2.07% / 0.99 Mb | 0.490% / 8.24% / 1.12 Mb |
| full BAM | **het sites only** | **0.400% / 1.26% / 1.28 Mb** | **0.415% / 7.01% / 1.33 Mb** |
| reads with a het SNP letter only | het sites only | 0.399% / 1.26% / 1.29 Mb | 0.415% / 5.64% / 1.32 Mb |

  With a het-only seed, the read filter no longer matters, and RefLinker alone is already about as good as the
  earlier full pipeline (Dip-C 17 final p0 with the old input: 3.58% Hamming).
- **Consequences.**
  - The fix is to give RefLinker a seed with only het sites.
  - Earlier results that used full BAMs (sections 4.1–4.5, figures 2–4, the NA12878 pipeline-phased contact files)
    understate what the pipeline can do.
  - The brain RefLinker step also receives a seed with homozygous sites (donor-1 chr10: 70,325 of 164,940), so it gets
    the same fix before brain phasing.
  - The masking conclusions above are unaffected: all compared variants share the same seed and read filter.

## 5. Practical notes
- **RefLinker** needed three memory-safety patches to run on sparse single-cell Hi-C (hard-clipped reads; chromosomes with few linked SNPs). They are included in our build.
- **Transfer to brain data:**
  - **Hybrid over tuning:** tuned thresholds are data-specific (the best value grew from −20 to −100 with cell number), and there is no truth to tune on for the donors. The hybrid is more robust: a fixed window of ~100–200 SNPs worked everywhere.
  - **Bisulfite reads:** the donors' snm3C-seq Hi-C reads are bisulfite-converted. Before RefLinker they need bisulfite-aware alignment (e.g. Bismark), plus masking of conversion-ambiguous bases using the donors' WGS het SNPs.
- **SNPs not phased:** 3.9% of truth het SNPs are absent from the panel, so SHAPEIT5 can't phase them. Of the rest, ~1% have no Hi-C link; they are now kept (4.3).
- **Cost:** ~4.2k core-hours so far. RefLinker needs up to ~52 GB of memory per large chromosome at 220 cells.

## 6. Next steps (for discussion)
1. Final pipeline: SHAPEIT5 → RefLinker (default) → hybrid → HapCUT2 **on WGS reads**, keeping unlinked SNPs (4.3), with
   confidence refinement (4.4) and pruning (< 0 planned for brain). The second, independent phaser was dropped.
2. Brain donors: all available snM3C cells of the three donors are downloaded and processed (bisulfite-aware reads,
   masking as in 4.6). Still needed: the donors' WGS reads for HapCUT2.
3. Give RefLinker a seed with only het sites (4.6; confirmed on chr1–22). Then re-run the downstream steps and
   refresh figures 2–4 and the NA12878 pipeline-phased contact files.

¹ *The two datasets differ in depth, read length, lab and cell clone, so they are independent reference points and are not compared with each other.*

*Code, logs and data: `/anvil/projects/x-bio260019/x-aahmed7/phaser-verification/` on Purdue Anvil.*
