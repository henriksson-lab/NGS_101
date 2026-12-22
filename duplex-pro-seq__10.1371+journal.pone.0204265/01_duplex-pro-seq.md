# Duplex Proximity Sequencing (Pro-Seq)

Duplex Proximity Sequencing (Pro-Seq): A method to improve DNA sequencing accuracy without the cost of molecular barcoding redundancy. PLoS ONE (2018), [doi:10.1371/journal.pone.0204265](https://doi.org/10.1371/journal.pone.0204265).

Source scope: 🟢 published main PMC6168144 (Results 70–99, Materials and methods 194–240, Supporting information captions 242–305), S1–S3 Tables in full, and the original S1, S2 and S3 Figure TIFFs from the PMC Cloud bucket. S4 Fig is identified by its caption as mutation pileups (analysis output). The superseded bioRxiv 163444v1 was checked for identity only: same authors, title and Methods text, no additional oligo. The mandatory scraper was rerun on the whole bundle. BioStudies S-BSST191 run metadata and leading reads were sampled (below). No confirmed-absence claim is made.

🟢 DNA Pro-Seq is separate from RNA precision-run-on PRO-seq. The selected route partitions non-denatured dsDNA so both original senses can remain together. Multiplex gene-specific PCR and5′PEG-linked universal primers generate physically linked copies that seed one optical cluster. The target is mixed-cluster signal redundancy, not a tandem DNA concatemer or a barcode-family computational collapse. The paper says only about50% of two-linker complexes represent both senses; duplex classification uses custom index evidence after sequencing. No universal two-original-strand guarantee is modeled. The manuscript's whole-genome PEG-loop/strand-displacing single-extension scheme is a distinct, unmodeled route.

🟢 Plasma is spun2000g10min4°C; QIAampCirculatingNucleicAcidKit extracts DNA with2×100µl0.1×TE10min/20000g3min elutions. Monarch cleanup elutes15µl0.1×TDTE; material not used within24h is frozen−20°C. COG5/ALB qPCR serial dilution/standard curves estimate input genomic copies. The source40µl droplet mix contains Q5HotStart0.02U/µl,dNTP0.2mM,Q5buffer,RDTstabilizer,index1/index2 gene-specificforward primers each25nM,gene-specificreverse50nM,universalreverse400nM and linked universalprimer200nM. RainDropSource/ThunderBolts produces droplets; printed approximate count is `8,000,0000`, retained without silently repairing typography. Occupancy is statistical.

🟢 Universal reverse primer as written5′→3′ (source spacing retained):

```
CAAGCAGAAGACGGCATACGAGAT GCGACGGTTAGACGAACGGTACG
```

🟢 Linked ordering as printed, with the first arm written3′→5′ and a5′–5′ `/Sp9/` connection:

```
3'-AGTCAACGTCGTCTTCTTCCACATCTAGAGCCACCAGCGGCATAGTAA-5'/Sp9/5'-AATGATACGGCGACCACCGAGATCTACACTCCCTCCTATCATGGACAC-3'
```

The first printed arm runs 3′→5′. Reverse its printed order to express both arms 5′→3′. A shared Sp9 PEG attaches at both 5′ ends. Exact gene-specific and custom sequencing primer inventories remain unassembled. The recovered S2 figure is discussed below.

🟢 PCR98°C30s;38cycles98°C10s/60°C30s/72°C30s,1°C/s ramp,4°Chold. Emulsions are broken with62.5µl destabilizer;0.8:1AMPure elutes20µl. T7exonuclease6.7U+RecJf41.7U in50µlNEBuffer4 digests unlinked DNA37°C1h/70°C20min.1.6:1AMPure elutes25µl. Cleavage is not physical removal until this cleanup, and neither digestion nor purification is assumed perfect. Standard amplicon controls use unlinked primers and omit digestion; they are not the selected route.

🟢 KAPALibraryQuantKit QC precedes loading:18µllibrary+2µl1NNaOH5minRT/ice,5%denaturedPhiX,2µl1NHCl,HT1to600µl/5.5pM. MiSeq acquisition uses overlappingR1/R2 lengths selected per amplicon. CustomR1 is a1:1 index1/index2primer mix plus standardR1; each index read uses its custom primer plus standardR1; customR2 is3.5µl100µM inwell14. Index2 is sequenced before turnaround and dark cycles omitted by XMLchanges. Intensity files, non-pass-filter clusters and indexFASTQs are retained. Doubly-seeded checks and mixed-base masking are computational, not physical library selection.

Not printed in any reviewed source: the gene-specific primer sequences (S1 Table gives GRCh38 target coordinates only) and the custom Read 1, index and Read 2 primer sequences. The Methods cite no predecessor library protocol. RainDance, Q5, AMPure, T7 exonuclease, RecJf and KAPA reagents set conditions without contributing sequence; P5, P7 and the standard Read 1 primer are standard Illumina components. The whole-genome route in S1 Fig (adapter ligation to a PEG-looped adapter, then strand-displacing extension) is a separate design without reported data and is excluded from the model.

🔴 Published discrepancy: the Methods print the droplet yield as `8,000,0000` per 40 µl sample (the preprint prints the same). The grouping fits neither 8,000,000 nor 80,000,000. The model uses no droplet number; the page states the printed value, and the register row is in `catalogue/published_discrepancies_extra.tsv`.

## Physical droplet transitions

The published Results, Methods and S2 figure caption (PMC6168144 JATS
90, 204–210 and 284–286) describe partitioning undenatured template with
the PCR components already in the emulsion. The model tracks
target-containing and other droplets as representative classes in one
physical PCR program, then shows recovery by emulsion breaking before
bead cleanup. The unresolved PCR geometry now points to that incoming
compartment preparation. Gene-specific primer sites and complete
PEG-linked products remain open.

## PEG-linked product through recovery and loading

The selected extended arms remain attached by their shared 5′ PEG
spacer through droplet breaking, linked-complex enrichment and loading.
The diagram follows that class alongside the source's physical cleanup
and QC allocations. Read 1, Read 2 and both custom index acquisitions
are declared. The exact target-dependent cycles, read-primer contacts
and two-arm duplex geometry remain open.
[Published article, Pro-Seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6168144/)

### Target amplicon contacts for the linked universal primer

The published S2 TIFF was recovered from the official PMC Cloud bucket
and inspected directly. Its final product shows two parallel DNA copies
linked by one PEG bridge at their 5′ ends. The 5′ P5 and distinct linking
regions precede the target. Each distal end contains the copied
universal-reverse interval, modeled as the reverse complement of the
printed primer. S2 brackets custom Index 1 and Index 2 at their
respective linking regions and Read 2 in the shared distal region.
Exact target and loaded sequencing oligo sequences remain open.
[Published S2 figure](https://doi.org/10.1371/journal.pone.0204265.s005) ·
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6168144/)

The conditional contact view pairs each universal linked primer's 3′
tail to a candidate target-amplicon linking site. The SNV analysis
retains clusters with both expected index signals before masking mixed
bases. The two index signals establish detection of the two assigned
linking sequence types.

## Deposited run layout and read evidence

BioStudies S-BSST191 deposits whole MiSeq run folders of the 10-amplicon panel
(MolecularSensitivity and LimitOfDetection series). `tools/sample_biostudies_runs.py`
reads only each ZIP's directory, the run XML files, the sample sheet and the
leading FASTQ records through HTTP range requests; data stay under
`$CHEM_DATA/reads/duplex-pro-seq__10.1371+journal.pone.0204265/`.

🟢 RunInfo.xml of runs 170515_M01171_0134 (MA1), 170519_M01974_0535 (MC1) and
170526_M01171_0141 (LB1) each list Read 1 71, index read 86, index read 86 and
Read 2 82 cycles, in that order. The sample sheets set `CustomRead1PrimerMix C1`
and `CustomIndexPrimerMix C2`. These are observed instrument cycles for the
deposited runs, not fixed physical lengths; the Methods say read lengths were
set per amplicon panel.

🟡 First 20,000 Undetermined records of run MA1, per read:
Read 1 and both index reads start directly in target bases (for example the
KRAS exon 2 start `GCCTGCTGAAAATGACTGAATATAAACTTG`); none contains either
linking tail. About 20–25% of Read 1 and index reads run through a short
insert into `CGTACCGTTCGTCTAACCGTCGC` followed by `ATCTCGTAT…`, the reverse
complement of the universal-reverse tail and then of P7. Read 2 contains no
universal-reverse tail; 2,731 records contain the reverse complement of the
first printed linking tail and 2,964 that of the second, each followed directly
by the reverse complement of P5 (`GTGTAGATCTCGGTGGTCGC…`). This establishes
the printed arm junctions (P5 followed directly by each linking tail) and that
the sequencing primers end at the linking and universal-reverse regions, as S2
Fig shows. It does not give the custom primer 5′ extents, nor which printed arm
the custom Index 1 primer targets: both index reads start in the same target
bases.
