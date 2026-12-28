# The endocannabinoid system in colorectal cancer, by cell compartment

Working draft. Every number comes from `results/numbers.json`.

## Step 1: single-cell map (descriptive)

### What was pre-specified, and what it did

Before any expression value in this repository was read, `config.yaml` fixed the
{{n_genes}} genes of the endocannabinoid system, the three compartments (epithelial,
stromal, immune), and a rule assigning each gene to a compartment by that compartment's
share of the gene's counts in normal mucosa: epithelial above a 50 % share, non-epithelial
below 20 %, with a detection floor of 0.5 % of cells and agreement required in at least two
of the {{n_datasets}} datasets.

**The rule failed.** Of {{n_genes}} genes it placed {{n_class.epithelial}} as
epithelial and {{n_class.non-epithelial}} as non-epithelial, left
{{n_class.undetected}} undetected and {{n_class.mixed}} mixed, and returned
{{n_class.inconsistent}} that disagree between datasets. The disagreement is not noise.
A compartment's share of a gene's counts depends on how many cells of that compartment the
sample contains, and the three datasets differ in that mixture by an order of magnitude:

| GSE132465 epi / strom / imm | GSE144735 epi / strom / imm | GSE178341 epi / strom / imm |
|---|---|---|
| {{GSE132465.share_cells.epithelial:.1%}} / {{GSE132465.share_cells.stromal:.1%}} / {{GSE132465.share_cells.immune:.1%}} | {{GSE144735.share_cells.epithelial:.1%}} / {{GSE144735.share_cells.stromal:.1%}} / {{GSE144735.share_cells.immune:.1%}} | {{GSE178341.share_cells.epithelial:.1%}} / {{GSE178341.share_cells.stromal:.1%}} / {{GSE178341.share_cells.immune:.1%}} |

**Table 1.** Share of cells by compartment in normal mucosa. GSE178341 is an unsorted
atlas; the Lee datasets were enriched differently.

A gene expressed evenly per cell is therefore called epithelial in the epithelium-rich
dataset and non-epithelial in the immune-rich ones, which is what the
{{n_class.inconsistent}} inconsistent genes show. The rule was never put through a
simulation varying the cell mixture, which step 3 of the pre-locking protocol requires and
which would have caught this before locking. It is reported as failed, is not retuned
against the observed data, and no classification from it is carried into step 2.
`DEVIATIONS.md` records this.

### What the data do show

Per-cell levels are the quantity the mixture does not distort: counts per million within
each compartment, which divides each compartment's gene counts by that compartment's own
total. Read that way the three datasets agree closely.

| Gene | GSE132465 epi / strom / imm | GSE144735 epi / strom / imm | GSE178341 epi / strom / imm | Locked rule's class |
|---|---|---|---|---|
| *CNR1* | {{GSE132465.CNR1.epithelial.cpm:.0f}} / {{GSE132465.CNR1.stromal.cpm:.0f}} / {{GSE132465.CNR1.immune.cpm:.0f}} | {{GSE144735.CNR1.epithelial.cpm:.0f}} / {{GSE144735.CNR1.stromal.cpm:.0f}} / {{GSE144735.CNR1.immune.cpm:.0f}} | {{GSE178341.CNR1.epithelial.cpm:.0f}} / {{GSE178341.CNR1.stromal.cpm:.0f}} / {{GSE178341.CNR1.immune.cpm:.0f}} | {{class.CNR1}} |
| *CNR2* | {{GSE132465.CNR2.epithelial.cpm:.0f}} / {{GSE132465.CNR2.stromal.cpm:.0f}} / {{GSE132465.CNR2.immune.cpm:.0f}} | {{GSE144735.CNR2.epithelial.cpm:.0f}} / {{GSE144735.CNR2.stromal.cpm:.0f}} / {{GSE144735.CNR2.immune.cpm:.0f}} | {{GSE178341.CNR2.epithelial.cpm:.0f}} / {{GSE178341.CNR2.stromal.cpm:.0f}} / {{GSE178341.CNR2.immune.cpm:.0f}} | {{class.CNR2}} |
| *GPR55* | {{GSE132465.GPR55.epithelial.cpm:.0f}} / {{GSE132465.GPR55.stromal.cpm:.0f}} / {{GSE132465.GPR55.immune.cpm:.0f}} | {{GSE144735.GPR55.epithelial.cpm:.0f}} / {{GSE144735.GPR55.stromal.cpm:.0f}} / {{GSE144735.GPR55.immune.cpm:.0f}} | {{GSE178341.GPR55.epithelial.cpm:.0f}} / {{GSE178341.GPR55.stromal.cpm:.0f}} / {{GSE178341.GPR55.immune.cpm:.0f}} | {{class.GPR55}} |
| *GPR18* | {{GSE132465.GPR18.epithelial.cpm:.0f}} / {{GSE132465.GPR18.stromal.cpm:.0f}} / {{GSE132465.GPR18.immune.cpm:.0f}} | {{GSE144735.GPR18.epithelial.cpm:.0f}} / {{GSE144735.GPR18.stromal.cpm:.0f}} / {{GSE144735.GPR18.immune.cpm:.0f}} | {{GSE178341.GPR18.epithelial.cpm:.0f}} / {{GSE178341.GPR18.stromal.cpm:.0f}} / {{GSE178341.GPR18.immune.cpm:.0f}} | {{class.GPR18}} |
| *GPR119* | {{GSE132465.GPR119.epithelial.cpm:.0f}} / {{GSE132465.GPR119.stromal.cpm:.0f}} / {{GSE132465.GPR119.immune.cpm:.0f}} | {{GSE144735.GPR119.epithelial.cpm:.0f}} / {{GSE144735.GPR119.stromal.cpm:.0f}} / {{GSE144735.GPR119.immune.cpm:.0f}} | {{GSE178341.GPR119.epithelial.cpm:.0f}} / {{GSE178341.GPR119.stromal.cpm:.0f}} / {{GSE178341.GPR119.immune.cpm:.0f}} | {{class.GPR119}} |
| *TRPV1* | {{GSE132465.TRPV1.epithelial.cpm:.0f}} / {{GSE132465.TRPV1.stromal.cpm:.0f}} / {{GSE132465.TRPV1.immune.cpm:.0f}} | {{GSE144735.TRPV1.epithelial.cpm:.0f}} / {{GSE144735.TRPV1.stromal.cpm:.0f}} / {{GSE144735.TRPV1.immune.cpm:.0f}} | {{GSE178341.TRPV1.epithelial.cpm:.0f}} / {{GSE178341.TRPV1.stromal.cpm:.0f}} / {{GSE178341.TRPV1.immune.cpm:.0f}} | {{class.TRPV1}} |
| *PPARA* | {{GSE132465.PPARA.epithelial.cpm:.0f}} / {{GSE132465.PPARA.stromal.cpm:.0f}} / {{GSE132465.PPARA.immune.cpm:.0f}} | {{GSE144735.PPARA.epithelial.cpm:.0f}} / {{GSE144735.PPARA.stromal.cpm:.0f}} / {{GSE144735.PPARA.immune.cpm:.0f}} | {{GSE178341.PPARA.epithelial.cpm:.0f}} / {{GSE178341.PPARA.stromal.cpm:.0f}} / {{GSE178341.PPARA.immune.cpm:.0f}} | {{class.PPARA}} |
| *PPARG* | {{GSE132465.PPARG.epithelial.cpm:.0f}} / {{GSE132465.PPARG.stromal.cpm:.0f}} / {{GSE132465.PPARG.immune.cpm:.0f}} | {{GSE144735.PPARG.epithelial.cpm:.0f}} / {{GSE144735.PPARG.stromal.cpm:.0f}} / {{GSE144735.PPARG.immune.cpm:.0f}} | {{GSE178341.PPARG.epithelial.cpm:.0f}} / {{GSE178341.PPARG.stromal.cpm:.0f}} / {{GSE178341.PPARG.immune.cpm:.0f}} | {{class.PPARG}} |
| *NAPEPLD* | {{GSE132465.NAPEPLD.epithelial.cpm:.0f}} / {{GSE132465.NAPEPLD.stromal.cpm:.0f}} / {{GSE132465.NAPEPLD.immune.cpm:.0f}} | {{GSE144735.NAPEPLD.epithelial.cpm:.0f}} / {{GSE144735.NAPEPLD.stromal.cpm:.0f}} / {{GSE144735.NAPEPLD.immune.cpm:.0f}} | {{GSE178341.NAPEPLD.epithelial.cpm:.0f}} / {{GSE178341.NAPEPLD.stromal.cpm:.0f}} / {{GSE178341.NAPEPLD.immune.cpm:.0f}} | {{class.NAPEPLD}} |
| *DAGLA* | {{GSE132465.DAGLA.epithelial.cpm:.0f}} / {{GSE132465.DAGLA.stromal.cpm:.0f}} / {{GSE132465.DAGLA.immune.cpm:.0f}} | {{GSE144735.DAGLA.epithelial.cpm:.0f}} / {{GSE144735.DAGLA.stromal.cpm:.0f}} / {{GSE144735.DAGLA.immune.cpm:.0f}} | {{GSE178341.DAGLA.epithelial.cpm:.0f}} / {{GSE178341.DAGLA.stromal.cpm:.0f}} / {{GSE178341.DAGLA.immune.cpm:.0f}} | {{class.DAGLA}} |
| *DAGLB* | {{GSE132465.DAGLB.epithelial.cpm:.0f}} / {{GSE132465.DAGLB.stromal.cpm:.0f}} / {{GSE132465.DAGLB.immune.cpm:.0f}} | {{GSE144735.DAGLB.epithelial.cpm:.0f}} / {{GSE144735.DAGLB.stromal.cpm:.0f}} / {{GSE144735.DAGLB.immune.cpm:.0f}} | {{GSE178341.DAGLB.epithelial.cpm:.0f}} / {{GSE178341.DAGLB.stromal.cpm:.0f}} / {{GSE178341.DAGLB.immune.cpm:.0f}} | {{class.DAGLB}} |
| *FAAH* | {{GSE132465.FAAH.epithelial.cpm:.0f}} / {{GSE132465.FAAH.stromal.cpm:.0f}} / {{GSE132465.FAAH.immune.cpm:.0f}} | {{GSE144735.FAAH.epithelial.cpm:.0f}} / {{GSE144735.FAAH.stromal.cpm:.0f}} / {{GSE144735.FAAH.immune.cpm:.0f}} | {{GSE178341.FAAH.epithelial.cpm:.0f}} / {{GSE178341.FAAH.stromal.cpm:.0f}} / {{GSE178341.FAAH.immune.cpm:.0f}} | {{class.FAAH}} |
| *FAAH2* | {{GSE132465.FAAH2.epithelial.cpm:.0f}} / {{GSE132465.FAAH2.stromal.cpm:.0f}} / {{GSE132465.FAAH2.immune.cpm:.0f}} | {{GSE144735.FAAH2.epithelial.cpm:.0f}} / {{GSE144735.FAAH2.stromal.cpm:.0f}} / {{GSE144735.FAAH2.immune.cpm:.0f}} | {{GSE178341.FAAH2.epithelial.cpm:.0f}} / {{GSE178341.FAAH2.stromal.cpm:.0f}} / {{GSE178341.FAAH2.immune.cpm:.0f}} | {{class.FAAH2}} |
| *MGLL* | {{GSE132465.MGLL.epithelial.cpm:.0f}} / {{GSE132465.MGLL.stromal.cpm:.0f}} / {{GSE132465.MGLL.immune.cpm:.0f}} | {{GSE144735.MGLL.epithelial.cpm:.0f}} / {{GSE144735.MGLL.stromal.cpm:.0f}} / {{GSE144735.MGLL.immune.cpm:.0f}} | {{GSE178341.MGLL.epithelial.cpm:.0f}} / {{GSE178341.MGLL.stromal.cpm:.0f}} / {{GSE178341.MGLL.immune.cpm:.0f}} | {{class.MGLL}} |
| *ABHD6* | {{GSE132465.ABHD6.epithelial.cpm:.0f}} / {{GSE132465.ABHD6.stromal.cpm:.0f}} / {{GSE132465.ABHD6.immune.cpm:.0f}} | {{GSE144735.ABHD6.epithelial.cpm:.0f}} / {{GSE144735.ABHD6.stromal.cpm:.0f}} / {{GSE144735.ABHD6.immune.cpm:.0f}} | {{GSE178341.ABHD6.epithelial.cpm:.0f}} / {{GSE178341.ABHD6.stromal.cpm:.0f}} / {{GSE178341.ABHD6.immune.cpm:.0f}} | {{class.ABHD6}} |
| *ABHD12* | {{GSE132465.ABHD12.epithelial.cpm:.0f}} / {{GSE132465.ABHD12.stromal.cpm:.0f}} / {{GSE132465.ABHD12.immune.cpm:.0f}} | {{GSE144735.ABHD12.epithelial.cpm:.0f}} / {{GSE144735.ABHD12.stromal.cpm:.0f}} / {{GSE144735.ABHD12.immune.cpm:.0f}} | {{GSE178341.ABHD12.epithelial.cpm:.0f}} / {{GSE178341.ABHD12.stromal.cpm:.0f}} / {{GSE178341.ABHD12.immune.cpm:.0f}} | {{class.ABHD12}} |
| *NAAA* | {{GSE132465.NAAA.epithelial.cpm:.0f}} / {{GSE132465.NAAA.stromal.cpm:.0f}} / {{GSE132465.NAAA.immune.cpm:.0f}} | {{GSE144735.NAAA.epithelial.cpm:.0f}} / {{GSE144735.NAAA.stromal.cpm:.0f}} / {{GSE144735.NAAA.immune.cpm:.0f}} | {{GSE178341.NAAA.epithelial.cpm:.0f}} / {{GSE178341.NAAA.stromal.cpm:.0f}} / {{GSE178341.NAAA.immune.cpm:.0f}} | {{class.NAAA}} |
| *FABP5* | {{GSE132465.FABP5.epithelial.cpm:.0f}} / {{GSE132465.FABP5.stromal.cpm:.0f}} / {{GSE132465.FABP5.immune.cpm:.0f}} | {{GSE144735.FABP5.epithelial.cpm:.0f}} / {{GSE144735.FABP5.stromal.cpm:.0f}} / {{GSE144735.FABP5.immune.cpm:.0f}} | {{GSE178341.FABP5.epithelial.cpm:.0f}} / {{GSE178341.FABP5.stromal.cpm:.0f}} / {{GSE178341.FABP5.immune.cpm:.0f}} | {{class.FABP5}} |
| *FABP7* | {{GSE132465.FABP7.epithelial.cpm:.0f}} / {{GSE132465.FABP7.stromal.cpm:.0f}} / {{GSE132465.FABP7.immune.cpm:.0f}} | {{GSE144735.FABP7.epithelial.cpm:.0f}} / {{GSE144735.FABP7.stromal.cpm:.0f}} / {{GSE144735.FABP7.immune.cpm:.0f}} | {{GSE178341.FABP7.epithelial.cpm:.0f}} / {{GSE178341.FABP7.stromal.cpm:.0f}} / {{GSE178341.FABP7.immune.cpm:.0f}} | {{class.FABP7}} |

**Table 2.** Counts per million within each compartment, normal mucosa. The last column is
the failed rule's output, shown for comparison, not as a result.

Descriptively, and with no threshold applied: *FAAH* and *PPARG* sit highest in epithelial
cells in all three datasets; *MGLL* and *FABP5* are at least as high in stromal cells as in
epithelial ones; *CNR2*, *GPR55* and *GPR18* are confined to immune cells; and *CNR1*,
*GPR119* and *FABP7* are at or near zero in every compartment, so this repository can say
nothing about them from single-cell data. These are statements about where transcripts are
detected, not about protein, activity, or any difference between tumour and normal tissue.

## Step 2: bulk cohorts (predictions to be pre-registered)

Not started. Every single-cell dataset above has now been read, so the single-cell work is
the development set and the bulk colorectal cohorts are held out: no bulk expression value
has been examined in this repository. Per-gene predictions will be written and committed
before any bulk data is opened, and wrong predictions reported as wrong.
