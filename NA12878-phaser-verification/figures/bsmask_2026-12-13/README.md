# Bisulfite-masking test on NA12878 (2026-12-13)

Question: brain (snM3C) reads are bisulfite-treated, so some SNP letters cannot be trusted and are ignored. How much does that
cost SNP phasing and contact labelling? Tested on NA12878, where the truth is known.

The masking rule (the same rule as in brain processing):
- A read piece's strand = (aligned forward) XOR (read 2).
- On forward-strand pieces, a T at a C/T SNP is ignored.
- On reverse-strand pieces, an A at a G/A SNP is ignored.
- Masking applies only to the Hi-C reads given to RefLinker (and, in the contact figures, to the reads used for labelling).

Variants (2026-12-14: the control variants were removed from the figures to keep them simple; their numbers stay in the report):
- **no masking**: the same reads and the same filter, nothing ignored.
- **with bisulfite masking**: the rule above, for both phasing (RefLinker input) and contact labelling.

Every point or bar is labelled with its value. Both variants gave RefLinker het + homozygous seed sites (before the
2026-12-14 fix), so absolute numbers are worse than the current pipeline; the masking comparison is unaffected.

| File | Content |
|---|---|
| figA_dipc17_steps_masking.png | Dip-C 17 cells: every pipeline step, 5 SNP metrics |
| figB_limca_cells_masking_p0.png / _p2.png | LiMCA 17/50/100/220 cells: final SNP metrics, pruning < 0 / < 2 |
| figC_limca_cells_contacts_masking_p0.png / _p2.png | LiMCA cells: contact ends and contacts labelled, and their accuracy |
| figD_dipc17_contacts_masking.png | Dip-C 17 cells: contact labelling |

Numbers are in `../../phaser_verification_report.md`, section 4.6.
