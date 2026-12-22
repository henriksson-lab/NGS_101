# scM&T-seq — research notes

## Current source scope

This note describes the source-qualified native graph migration, not a complete chemistry
or missing-information review. Historical source-review records remain in the catalogue.

- 🟢 Angermueller et al. 2016, [defining article](https://doi.org/10.1038/nmeth.3728),
  published PMC4770512 JATS, Online Methods lines 82–88 and the main-text primer
  contamination observation. This pass did not reread Supplementary Fig. 3e; earlier
  review records describe its first-strand-primer concatemer observation.
- 🟢 Smallwood et al. 2014, [cited scBS-seq predecessor](https://doi.org/10.1038/nmeth.3035),
  PMC4117646 Methods, Single-Cell Library Preparation. Inherited component scope is
  limited by the explicit scM&T changes below.
- 🟢 Macaulay et al. 2015, [cited G&T-seq predecessor](https://doi.org/10.1038/nmeth.3370),
  original publisher article PDF including Online Methods, cached as
  `zenodo895966_nmeth.3370_article.pdf.txt` in the G&T source bundle, printed pages
  13–14 / text lines 315–350. This is the cited 2015 article, not the later detailed
  G&T protocol revision.

The sequencing-end pass checked the defining Methods, [Quail’s iPCRTag table](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.1814/MediaObjects/41592_2012_BFnmeth1814_MOESM37_ESM.pdf), and the [Illumina Nextera adapter and PCR sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm). The exact [G&T-seq Supplementary Text and Figures](https://authors.library.caltech.edu/records/9f5m8-s4p41/files/nmeth.3370-S1.pdf?download=1) was recovered and validated against the Caltech repository’s MD5. Its contents remain a follow-up because this pass had reached the three-original limit.

## Physical separation and RNA route

🟢 Cells enter RLT Plus with SUPERase-In. The cited G&T method uses magnetic
streptavidin beads and a 5′-biotin-triethyleneglycol capture primer:
`AAGCAGTGGTATCAACGCAGAGTAC` followed by `T30VN`. RNA and genomic DNA are distinct
physical populations; bead washes are retained with the DNA. Shared cell identity
is well provenance, not an invented covalent barcode.

🟢 The cited 2015 G&T original prints TSO
`AAGCAGTGGTATCAACGCAGAGTACrGrG+G` and ISPCR
`AAGCAGTGGTATCAACGCAGAGT`. Its RT and cDNA amplification reference uses SuperScript II,
KAPA HiFi and 1:1 AMPure recovery. 🟡 The model explicitly qualifies these as inherited
2015 reference components. The exact study-specific TSO assignment and complete copied
end geometry remain inferred; a later ACAT-containing reference does not override the
cited AC form. The public page retains the caveat, inferred caption and inferred linker.

The graph shows first-strand cDNA beside the independent RNA template, followed by a
switched single-strand precursor. That actual precursor enters one-species ISPCR;
a completed duplex is not substituted for its input. Native first-cycle geometry is
unassigned. The cited G&T primer matches the TSO-derived end if the full SMART
handle was copied. The page shows this local match as a conditional reference.
Recovered cDNA enters the article’s one-fifth-volume Nextera XT preparation. The illustrated s5/s7 class acquires adapters on opposite strands during tagmentation. The first PCR extension fills the two nine-base gaps. The index-primer families then supply P5, i5, i7 and P7. The graph follows the compatible duplex through library cleanup, multiplexing and submission to sequencing. Exact study index alleles and the specific reagent lot remain open. [Illumina Nextera XT Rev. C workflow](https://hahana.soest.hawaii.edu/cmoreserver/summercourse/2015/documents/Metagenomics_06-22/nextera_xt_sample_preparation_guide_15031942_c.pdf) · [Illumina adapter and PCR arms](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm)

## DNA route and inherited changes

🟢 The defining article specifies DNA elution into 10 µl water, EZ Methylation Direct
conversion with AMPure XP present, and magnetic-bead purification/desulphonation into
first-strand mix. Physical converted DNA contains uracil before copying; a sequenced
T call is not substituted for the converted molecule.

🟢 Smallwood prints oligo1 handle `CTACACGACGCTCTTCCGATCT` and oligo2 handle
`TGCTGAACCGCTCTTCCGATCT`, each followed by N9 in its own method. Angermueller explicitly
changes **both primers to N6**, omits first-strand biotin capture and adds **0.8× AMPure
between second-strand synthesis and PCR**. Omission of capture does not establish
that the original 5′ biotin primer modification was removed; native 5′ chemistry
remains unassigned.

🟢 The cited scBS recipe supplies repeated Klenow exo-minus first-strand synthesis,
Exonuclease I excess-primer digestion, 0.8× bead recovery, oligo2 copying,
PE1.0/iPCRTag amplification and 0.8× post-PCR recovery. The graph retains originals
and independently copied strand classes. Exonuclease hydrolysis is chemical conversion,
not physical removal. No streptavidin/alkali capture is inherited into the modified
scM&T branch. The selected 2016 cycle count and the historical iPCRTag member remain open.

The representative N6-bearing second copy provides two opposing terminal contacts after the extra 0.8× bead cleanup. The cited Smallwood method supplies PE1.0 and uses Quail’s indexed iPCRTag family. Quail’s Supplementary Table 1 prints the indexed oligos, the historical Read 2 primer and a dedicated index primer. The inferred amplicon carries P5, two N6 sites beside the insert, and the eight-base i7 interval beside P7. No particular index member is assumed. [Smallwood, Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4117646/#S4) · [Quail, Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.1814/MediaObjects/41592_2012_BFnmeth1814_MOESM37_ESM.pdf)

| Reference DNA oligo | Ordered 5′→3′ |
|---|---|
| PE1.0 | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| iPCRTag family | `CAAGCAGAAGACGGCATACGAGATNNNNNNNNGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATC*T` |
| Candidate iPCRTag sequencing primer | `AAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTC` |

The terminal star in the iPCRTag family represents Quail’s printed phosphorothioate bond.

## Sequenced products and read layout

🟢 The defining article reports substantial primer contamination among sequenced DNA
and points to Supplementary Fig. 3. Earlier independent reads record a first-primer
concatemer observation there. Its assembly and formation stage remain unresolved.
The graph treats primer-derived non-genomic DNA as a **sequenced coexisting library
class**, including through final bead recovery. Computational failure to align is
not an experimental discard; bead cleanup does not establish complete removal.

🟢 The two independent libraries use HiSeq 2000 paired 125-base reads. RNA reads enter the transcript-derived insert from the s5 and s7 ends. Both methylome mates begin with the N6 synthesis-primer interval. The study trims those six bases and uses separate single-end, nondirectional alignments for methylation calling. The study index members, acquired index cycles and physical sequencing-primer stocks remain open. [Angermueller, Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4770512/)

Open follow-up includes the recovered G&T supplement, the exact study TSO choice, primer-derived off-product assembly and index acquisition. Public reads were not sampled while the linked source inventory remained open.


## Primer and adapter placeholders (2026-12-20)

🟡 The template-switched cDNA end now shows CCC (copy of the TSO terminal GGG) and GT (copy of the AC linker) from the cited 2015 G&T TSO, then the copied SMART handle. 🔴 The 2016 TSO stock is not printed.
