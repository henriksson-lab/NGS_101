# scNMT-seq — RNA, methylation and accessibility

Clark et al., *Nature Communications* (2018), [doi:10.1038/s41467-018-03149-4](https://doi.org/10.1038/s41467-018-03149-4).

## Selected EL16 preparation

The 2018 [published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5823944/) describe chromatin marking with M.CviPI and SAM, followed by oligo-dT capture of mRNA. The lysate and three bead washes contribute to the DNA fraction. RNA and DNA are separate molecular populations with shared plate-well provenance.

The RNA branch copies bead-bound mRNA by SuperScript II and template switching, then amplifies the cDNA with ISPCR. The named Nextera XT preparation takes a selected cDNA aliquot at one-fifth kit volumes. The compatible s5/s7 class acquires adapters on opposite strands during tagmentation. The opening extension fills the two nine-base gaps. Inward i5/i7 PCR primers add the P5 and P7 ends, and library cleanup recovers the indexed DNA. The diagram shows the retained transcriptome library, leaving individual index words and other tagmentation product fates open. [Illumina Nextera adapter and PCR sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm)

The DNA branch purifies lysate and washes together, bisulfite-converts the original DNA, and then performs five first-strand synthesis rounds with 6NF and Klenow. Exonuclease I treatment precedes the first bead recovery. A second priming and Klenow extension precedes the second bead recovery, PE1.0/iTAG amplification and library cleanup. Original converted DNA can carry U. The readout reports T after copying and alignment.

### DNA primer evidence and the second-stage discrepancy

The 2018 publication calls both synthesis oligos **6NF**. The first detailed scNMT-seq protocol from Clark prints the first-strand oligo as `/5SpC3/CTACACGACGCTCTTCCGATCTNNNNNN` and the second-strand oligo as `TGCTGAACCGCTCTTCCGATCTNNNNNN`. It also prints the PE1.0 PCR primer, the iPCRTag primer family with an eight-base index and a custom iPCRTag sequencing primer. The later workflow matches the named PCR pair and first-primer lineage, but differs in its second primer label and some bench conditions. The second-strand contact is a compatible candidate rather than an assignment to an EL16 well. [Clark’s scNMT-seq protocol v1, oligo table and synthesis / amplification steps](https://www.protocols.io/view/scnmt-seq-wfgfbjw.pdf)

| Reference oligo | Ordered 5′→3′ |
|---|---|
| PE1.0 | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T` |
| iPCRTag family | `CAAGCAGAAGACGGCATACGAGATNNNNNNNNGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATC*T` |
| Candidate iPCRTag sequencing primer | `AAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTC` |

The PE1.0 primer binds the inferred first-strand oligo domain and adds P5. The iPCRTag primer can bind a copy of the proposed second-strand domain and supplies P7 and i7. The diagram computes both contacts. The two N6 intervals lie next to the insert and represent random synthesis-primer bases. The eight-base i7 identifies the library; its exact study member and acquired cycles remain open. No RNA UMI or inline cell barcode is assigned.

## Regional capture duplex

Clark et al., Methods (PMC5823944 § scNMT-seq library preparation), identify bead-bound Smart-seq2 oligo-dT for mRNA capture. The cited G&T-seq original Methods (2015, accepted manuscript lines 319–324) and detailed protocol (2016, Reagents lines 644–645) both specify oligo-dT30VN. The workflow shows an inferred 12-base paired interval within the dT/poly(A) duplex during capture and washing. The choice of 12 bases is illustrative. The full study-specific oligo, its terminal anchor, and the occupied register remain open.

## TSO boundary

Earlier model notes compared the AC linker in Picelli2013 SupplementaryTable2, rGrG+G row, with ACAT in Picelli2014 ReagentSetup. The study cites both sources, which does not choose its ordered TSO. The current model retains an unassigned native TSO role and inherits neither sequence. This removes the previous guessed ACAT declaration; historical source-review records are retained without upgrading their scope.

The scNMT-seq Methods name ISPCR and cite both Picelli originals. Their
Online Methods and Reagent Setup print the same ISPCR sequence. The
page checks its pairing to a copy of the common Smart-seq2 TSO handle.
This alignment depends on RT reaching that handle. The actual
switched product, native linker choice, and occupied sites remain open.
[2013 Online Methods](https://doi.org/10.1038/nmeth.2639) · [2014 Reagent Setup](https://doi.org/10.1038/nprot.2014.006)

## Cohorts and interpretation

🟢 The graph selects EL16 RNA and DNA libraries sequenced on HiSeq2500 with paired125-base reads. The initial20-library DNA QC cohort, including3controls, used MiSeq single-end50. The separate E14 embryoid-body cohort used NextSeq paired75 for DNA and single-end75 for RNA. Its RNA run has no acquired Read2. Index acquisition remains unassigned for all these recipes; separate runs are not merged into one cycle mask.

🟢 GCG contexts are ambiguous between GpC accessibility marking and endogenous CpG methylation; CCG can reflect off-target marking. Their exclusion is computational interpretation, not physical DNA removal. The GpC and CpG readouts therefore retain their context restrictions after sequencing.

Open details include the historical 6NF second-stage oligo, the exact Exiqon TSO and the selected index words, run primers and index acquisition. The displayed terminal arm families remain inferred. No reads were sampled in this bounded pass while historical procedural details remained open.

## The second ISPCR contact

The cited G&T-seq protocol's reagent list prints the common Smart-seq2
handle on the biotinylated oligo-dT. In the conditional scNMT-seq RNA
reference, extension from the copied TSO site creates a complementary
copy of that handle. The same ISPCR primer can then bind this second
site. The preview checks both contacts on consecutive reference strands.
The native TSO linker, occupied precursor population and full amplicons
remain open. [G&T-seq reagent list](https://www.research.ed.ac.uk/files/181359881/Separation_and_parallel_sequencing_of_the_genomes_and_transcriptomes_of_single_cells_using_G_T_seq.pdf#page=14)

### Converted DNA into first-strand synthesis

The defining Methods (PMC5823944, text line 136) elute the converted DNA
into the first-strand mix containing Blue Buffer, dNTPs and 6NF. They heat
and chill that mixture before adding Klenow. The schematic now follows the
converted DNA through that elution and thermal setup into first-strand
synthesis, with the primer and nucleotides carried from the same mix.
The exact MagBead recovery chemistry and native 6NF contact remain open.


The published Library preparation section adds 6NF, Blue Buffer and dNTPs before heating and cooling the second-strand master mix. Klenow enters afterward. The graph carries each prior contribution into extension in the same mixture. The occupied 6NF site and resulting complete duplex remain open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5823944/)

## TSO assigned from the cited G&T-seq protocol, 2026-12-20

🟢 The Methods prepare the libraries "according to the published protocols for
G&T-seq" (refs 24, 25) and buy the TSO from Exiqon. The cited G&T-seq protocol
(ref. 25, Reagents, extracted lines 645–653) prints the Exiqon TSO
`{{= scnmt_seq.GT_TSO_AS_PRINTED }}` and the bead oligo bio-Smartseq2-dT
(5′ biotin-TEG, the Smart-seq2 handle, dT30VN). Clark's 2019 protocols.io v1
prints the same two oligos. This delegated method, rather than the two Picelli
papers, selects the ACAT linker variant. That supersedes the "TSO boundary" note
above.

🟡 The switched cDNA is now drawn with `CCC` copied from the rGrG+G, the copied
`AT` linker and the copied shared handle. The cDNA's 5′ end is drawn as the
oligo-dT primer handle, dT30 and VN anchor. The C run and the copy itself are
inferred from standard Smart-seq2 template switching.
