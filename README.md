# Copy number change and selection in canine transmissible venereal tumour (CTVT)

Analysis code from a project in the Transmissible Cancer Group of Prof Elizabeth Murchison,
Department of Veterinary Medicine, University of Cambridge (2022 to January 2023).

The aim was to find genes under selection in CTVT from recurrent copy number change.
The data were whole-genome sequencing of 45 CTVT tumours and their matched hosts, with RNA
sequencing for a subset of tumours.

The input data and the results are not included in this repository, because they belong to
the Murchison group. The scripts contain absolute paths from the original computing
environment (the Wellcome Sanger Institute Farm cluster and a local machine), so they will
not run without changes.

## Analysis steps

### Step 0. Correct copy number and place change events on the tumour phylogeny
`Step0_Correct_CNC_events/`

- Correct the estimated integer copy number of each segment after manual review of the
  copy number plots, for four sources of error.
- Map the copy number of each segment onto a phylogenetic tree of the tumours, built from
  substitutions, and reconstruct the ancestral copy number by maximum parsimony
  (`phangorn::ancestral.pars`, type MPR).
- Merge a change shared by one clade into a single event, and count independent changes
  separately. Output: matrices of gain and loss events.
- Draw the tumour trees with copy number per segment, and chromosome maps of gain and loss
  events.

`Step0_Correct_events_dev/`: earlier development versions of the Step 0 scripts.

### Step 1. Select segments with recurrent change and annotate genes
`Step1_selected_CNC_Events/`

- Keep segments with at least 5 copy number change events (1,160 segments).
- Remove 19 segments in which host DNA affects the copy number estimate (Welch's t-test on
  host read depth inside and outside the segment). 1,141 segments remain.
- Annotate the genes located within or next to each segment, and select candidate genes.

### Step 2. Link copy number changes through structural variants
`Step2_SVs_within_events/`

- Take structural variants (Manta and SvABA calls) with breakpoints within 2.5 kb of the
  segment boundaries.
- Group structural variants that share target regions (99 groups), and draw circos plots of
  the links between copy number change events.

### Step 3. Exon connections for candidate genes from RNA split reads
`Step3_Exon_connection/`

- Find split reads in RNA sequencing that join exons of different genes, and count the
  reads that support each junction.
- Combine the junctions with structural variants and copy number from DNA. For *ANGPT1*,
  this identified a *KIT*–*ANGPT1* fusion and allowed reconstruction of the rearranged
  allele.
- Plot copy number and variant allele frequency across the *ANGPT1* region.

### Step 4. Splicing pattern and protein structure
`Step4_Protein_structure_prediction/`

- Derive in-frame splicing patterns from the exon phases.
- Predict the structure of the fusion protein with AlphaFold2 (Slurm job script).

## Software

Python (pandas, pysam, Biopython, gffpandas), R (ape, phangorn, phytools, data.table),
AlphaFold2.
