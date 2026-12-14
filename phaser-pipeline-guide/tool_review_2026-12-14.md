# Tool review: SHAPEIT5, RefLinker, HapCUT2 (2026-12-14)

We checked our use of each tool against its documentation and source code, then checked the important claims ourselves
on our own files.

- **Tool versions and sources:** SHAPEIT5 5.1.1; RefLinker commit 1e55de8, the same as the upstream repository
  gbrunette/refLinker; HapCUT2 1.3.4.
- **SHAPEIT5 documentation:** the GitHub repository is now disabled, so archived copies of its documentation pages were used.

**Status key:** fixed = already changed; proposed = waiting for a decision; note = no change needed.

## Pipeline decisions recorded today

| Decision | Status | Where |
|---|---|---|
| RefLinker gets SHAPEIT5 het sites only | fixed | `07_reflinker.sbatch`, brain `06_reflinker.sbatch`, guide step 3a |
| Reads given to RefLinker always keep only pieces with at least one usable het SNP letter, after optional bisulfite masking | fixed | guide step 2 (brain processing already did this) |
| Pruning at switchE < 2 (was < 0) | fixed | brain `combine_confidence.py` default, `run_donor_v2.sh`, guide step 6 |

## Bisulfite masking: verified correct

- **The rule.** Brain processing masks letters using Bismark's `XG` tag, all in forward-strand letters (as in the BAM and VCF):
  - `XG:CT` (copied from the forward strand): a T at a C/T SNP is masked.
  - `XG:GA` (copied from the reverse strand): an A at a G/A SNP is masked. On the reverse strand itself, that letter is a T.
- **Check on one donor-1 cell** (300,000 records):

  | Reads | Reference C read as T | Reference G read as A |
  |---|---|---|
  | `XG:CT` | 91.3% | 0.13% |
  | `XG:GA` | 0.10% | 91.4% |

  Every record has an `XG` tag. So the tag marks the converted strand exactly as the rule assumes.

## SHAPEIT5

| # | Finding | Severity | Status |
|---|---|---|---|
| S1 | `phase_common --reference` is the correct tool for one target sample. Whole chromosomes without chunking are fine (chr22 takes 8 s). Default settings. The target holds biallelic PASS SNVs only, het + hom-alt. The maps and contig names match. | OK | note |
| S2 | The NA12878 validation is easier than the brain runs. | should-fix (validity) | proposed |
| S3 | Het SNPs that are not in the panel are never phased (see details). | should-fix | proposed |
| S4 | Multi-allelic panel records are dropped by `-m2 -M2`. Splitting them first (`bcftools norm -m -any`) would keep their biallelic alleles. | minor | proposed |
| S5 | No leak: NA12878 and her relatives are excluded from the NA12878 panel (2,501 reference samples). No brain donor is in the 30x panel. | OK | note |

**S2 details:**
- The NA12878 validation uses the 1000G phase 3 panel (2,504 people, hg19).
- Its target is the truth het SNPs, so it contains no genotyping errors.
- The brain runs use the 30x panel (3,202 people, GRCh38) and real genotype calls.
- So NA12878's SHAPEIT5-stage accuracy is probably optimistic.
- Fix: rerun NA12878 on GRCh38 with the 30x panel and real WGS calls, after removing NA12878, NA12891 and NA12892 from the panel.

**S3 details:**
- SHAPEIT5 ignores sites that are not in the panel, and our combiner only goes through SHAPEIT5's sites.
- About 1.9% of each donor's het SNPs are therefore never phased.
- HapCUT2 (WGS) could phase many of them.

## RefLinker

| # | Finding | Severity | Status |
|---|---|---|---|
| R1 | Het-only seed: `load_vcf_file_pop` reads 1\|1 as 1\|0. The upstream example VCFs are het-only. | critical | fixed |
| R2 | RefLinker bug: `pop` drops half of the SNPs that were seen with only one allele (see details). | should-fix | proposed |
| R3 | Our description of switchE was wrong (see details). | should-fix (docs) | fixed |
| R4 | The NA12878 Hi-C BAMs used since 12-13 are not deduplicated; brain reads are. RefLinker skips only reads flagged as duplicates. Duplicates inflate link counts and switchE, so switchE cut-offs carry over from NA12878 to brain only roughly. | minor | proposed |
| R5 | `greedy_cut` updates shared arrays from 8 threads without locking. In practice a rerun gave identical results (flt2_all17 = flt_all17, 12-13), so no action unless differences appear. | minor | note |
| R6 | The README commands and pop flags are used as documented. No workflow steps are skipped: `recover` / `scaffold` / `solve` belong to the 10x / long-read workflow. | OK | note |
| R7 | Read linking works as intended: reads are linked by the last `/`-field of the name. Brain names are `c<cell>m<molecule>`; NA12878 names are `SRR<run>.<spot>`. | OK | note |
| R8 | `apply_reflinker.py` reads the columns correctly: col 4 = RefLinker, col 5 = SHAPEIT5, 0-based position, col 7 = switchE. | OK | note |

**R2 details:**
- **Cause:** `coord_dict.cpp:24` takes every 2nd sorted position, which assumes each position appears twice.
- **Effect:** those SNPs are missing from the output, and their Hi-C links are credited to the first SNP of the
  chromosome (`pos_index[]` defaults to 0).
- **Measured:**

  | Run | Linked positions | Seen with one allele | Lost |
  |---|---|---|---|
  | Dip-C 17, chr21 | 29,400 | 443 | 221 (0.75%) |
  | Brain n2474, chr21 | 27,324 | 1,304 | 652 (2.4%) |

- **Fix:** a two-line patch (unique positions; `find()` instead of `[]`), then rerun RefLinker.

**R3 details:**
- The final switchE is the energy change from flipping **that one SNP alone** (`block_flip_recursive_var_range`, range 1).
  It is not a swap after the SNP.
- Values just under 2 mean SHAPEIT5 agreement only, with no net Hi-C support. So pruning at < 2 is meaningful.
- But the refiner's voter rule (switchE ≥ 0) lets in SNPs with no Hi-C support. A stricter voter cut is worth testing.

## HapCUT2

| # | Finding | Severity | Status |
|---|---|---|---|
| H1 | Switches inside a block are not checked before the combiner orients the whole block (see details). | should-fix | proposed |
| H2 | The pruner keeps SNPs whose HapCUT2 block was never applied (see details). | should-fix | proposed |
| H3 | The guide still showed the Hi-C commands. | docs | fixed |
| H4 | The WGS usage matches the docs (see details). | OK | note |
| H5 | A quality of 30 is reached by some SNPs covered by only one read (chr22: 746). Requiring column 12 (reads) ≥ 2 would be stricter. | minor | proposed |

**H1 details:**
- Column 11 (the quality we use) covers single-SNP errors only. Switch quality is column 10, which is empty unless
  `--error_analysis_mode 1` is set.
- Fix: set that option and split blocks at SNPs with switch quality < 30 before orienting them.

**H2 details:**
- The pruner keeps every SNP with quality ≥ 30.
- That includes SNPs in blocks the combiner skipped (single-SNP blocks and ties), which still carry the refiner's phase.
- Fix: count only blocks that were actually merged.

**H4 details:**
- Duplicates are marked with `fixmate -m` + `markdup`, and extractHAIRS skips duplicate, secondary, supplementary and QC-fail reads.
- The same unzipped het-only VCF goes to both tools.
- Default settings fit 2×101 bp Illumina reads.
- Pruned SNPs (`-`) are dropped when parsing.
- Orienting each block to the backbone is correct.
