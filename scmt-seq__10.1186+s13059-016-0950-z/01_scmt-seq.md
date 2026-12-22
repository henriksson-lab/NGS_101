# scMT-seq — transcriptome and DNA methylome

## Sequencing boundaries for paired fractions of neuron 6

Cytosol-6 (GSM2026402, SRX1514134, SRR3082214) and Nucleus-6
(GSM2026504, SRX1514236, SRR3309845) are fractions of the same mouse
DRG neuron. Both GEO records explicitly identify common terminal
sample numbers as matched cells. ENA lists both runs as single-end
HiSeq 2000. It reports 1,183,409 reads / 60,353,859 bases for Cytosol-6
and 8,406,436 reads / 840,643,600 bases for Nucleus-6. The sampled
archive lengths are 51 and 100 bases, respectively. The nuclear
Methods of the paper instead lists HiSeq 2500. Instrument cycle counts,
loaded primer stocks and index acquisition remain open.
[Cytosol-6 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2026402) ·
[Nucleus-6 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2026504) ·
[Cytosolic ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR3082214) ·
[Nuclear ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR3309845)

The cytosolic route retains the source's SuperScript III substitution
and 0.1 ng of purified cDNA. The exact cited Picelli procedure names
the Nextera XT preparation for tagmentation, N5xx/N7xx primers for
final PCR, the initial 72 °C extension and AMPure recovery. The
diagram follows a representative fragment with opposed S5 and S7
arms. The indexing primers supply the inferred P5 and P7 ends.
The first 4 MiB compressed bytes of the Cytosol-6 ENA FASTQ yielded
99,080 complete 51-base records. At offsets 12 or later, 300 reads
match the first 12 bases expected on Nextera read-through and 36
match the full 19-base mosaic end. None reaches a matching complete
33-base arm in the subset. The recurrent motif is consistent with
Nextera, while the named precursor and fixed Nextera XT design support
the remainder of the inferred library. The Cytosol-6 index members
are unassigned. This view gives a physical design consistent with
the data without fixing the original study's Nextera PCR cycle count.
[Hu et al., RNA library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4858893/) ·
[Picelli et al., steps 28–36](https://doi.org/10.1038/nprot.2014.006)

The nuclear route follows the methylated adapter option
printed in the cited Guo Table 1. Its universal 3′ dT pairs with
a repaired fragment's 3′ dA, and both ligated flanks pass through
bisulfite conversion. QP2 binds the indexed terminal part of the
converted strand. QP1 then binds the new copy. Both primer sites and
both termini are carried through the source's 20-cycle and 12-cycle
rounds and PAGE recovery. The diagram preserves the physical U
stage before PCR and the later ordinary DNA copy.

The first 4 MiB compressed bytes of the Nucleus-6 ENA FASTQ yielded
75,209 complete 100-base reads. At offsets 12 or later, 37,471
carry the full 34-base expected TruSeq read-through arm. The next
six bases are exactly `TTAGGC` in 29,610 reads, matching Guo's
printed Index 3. In 2,190 reads the same `TTAGGC` is followed by all
24 exact terminal P7-complement bases. This supports an Index 3-compatible
nuclear library for this sample and a physical orientation consistent
with the printed adaptor order. Exact commercial-versus-custom
adapter stock and i7 acquisition are unassigned.
[Hu et al., methylome library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4858893/) ·
[Guo et al., Table 1 and steps 16–31](https://www.researchgate.net/publication/274395574_Profiling_DNA_methylome_landscapes_of_mammalian_cells_with_single-cell_reduced-representation_bisulfite_sequencing) ·
[Nucleus-6 ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR3309845)

Hu et al., *Genome Biology* (2016), [doi:10.1186/s13059-016-0950-z](https://doi.org/10.1186/s13059-016-0950-z).

🟢 scMT-seq physically separates a nucleus from cytosol before constructing matched RNA and DNA-methylome libraries. It is distinct from scM&T-seq.

## Historical source scope

The 2026-10-18 bounded pass inspected three originals: published PMC4858893 Methods205,215,219 and the predecessor identities in references18/19; the study's AdditionalFile1 PDF contents/figuresS1–S5; and the cited 2015 scRRBS protocol's MOESM430 supplement, figures1–5. The supplements inspected contain performance/methylome-coverage material; this is not a publication-wide search for absent sequences. The mandatory bundle scraper was run; its five source-data files exceeding10MB were not scanned. Superseded preprint hits were excluded.

🟢 Cell lysis uses2% Triton,20mM NaCl/Tris and RNase inhibitor with ERCC RNA. The nucleus is physically pipetted in0.2µl into4µl RRBS lysis buffer; cytosol and ERCC RNA remain in the RNA branch.

🟢 The cytosolic branch follows Smart2-seq with SuperScript III in place of SuperScript II. After amplification and purification, the study uses 0.1 ng cDNA for Nextera library preparation and assesses the library with an Agilent Bioanalyzer 2100. The representative cDNA amplification reference follows the cited 2014 Smart2-seq oligo architecture. See the preamplification audit below. RNA templates remain independent molecules.

The schematic tracks the material used for quality assessment separately from the retained RNA library. The Methods identify the instrument and leave the amount used for QC and the resulting trace unassigned.

🟢 Released nuclear DNA is digested with MspI with a lambda-DNA spike-in. End repair/dA tailing precedes adapter ligation, bisulfite conversion and purification. Lambda DNA remains an independent population, first introduced at digestion. The ligation-ready drawing shows opposed3′ A ends derived from the supplied duplex, while5′ phosphorylation and adapter geometry remain unassigned. A canonical Y-adapter or TruSeq index length is not substituted.

The ligation panel shows the dA-tailed genomic and lambda duplexes with the
adapter stock drawn separately. The 2015 protocol cited by the study
specifies TruSeq DNA FC-121-2001 or separately ordered methylated adapters.
Its Table 1 specifies a 3′ dT on the universal strand and 5′ phosphorylation
of the indexed strand. The study's selected stock and occupied junctions
remain unresolved. [Guo et al. 2015, Materials and Table 1](https://doi.org/10.1038/nprot.2015.039)

🟢 Two methylome PCR rounds use20 then12 cycles, followed by180–500bp PAGE selection and HiSeq2500 sequencing. The first PCR receives actual purified converted strands, where converted unprotected cytosines are physical U. T/A pairs arise on copying; final sequencing signal is not substituted for that substrate. The second PCR receives the first-round product. Primer identity relations, nestedness, aliquot choice and any inter-round purification remain unassigned; two cycle counts do not establish those details.

🟡 Both native endpoints and sequencing-primer landing remain roles. Acquired read/index cycles and index identities are unassigned. Nonamplified RNA/DNA or candidate tagmentation outcomes are not automatically physical discard fractions. Explicit cleanup/PAGE fractions state only their described physical separation.

## Predecessor boundaries and retired model choices

The Methods cites Picelli2014, *Nature Protocols*, doi:10.1038/nprot.2014.006, and Guo2015, doi:10.1038/nprot.2015.039. The prior bounded pass deferred version-specific source verification of these inherited molecular components. The previous model selected a Smart-seq2 TSO linker through a shared constructor and used an older generic RRBS endpoint with inferred canonical TruSeq arms. Those choices have been removed. Earlier review records remain historical; they do not establish native oligo identity for this study.

Open targets include exact study adapter and primer assignments, native
gap-fill and PCR geometry, inter-round methylome handling, and read and
index acquisition.

## Inherited Smart2-seq preamplification

Hu et al. Methods (PMC4858893 JATS lines 213–215 and reference 18)
explicitly applies the cited Smart2-seq protocol with SuperScript III
in place of SuperScript II. Picelli et al. 2014 Reagent Setup (PDF
text lines 331–347) and steps 12–14 print the shared ISPCR sequence,
the RT-primer and TSO handles, and the preamplification reagent. The
model checks the copied TSO site and then the newly copied RT-primer
site for the same ISPCR oligo. The opposing sites on this representative
duplex are distinct from the native Nextera indexing boundary. The
exact switch junction, reaction population and physical recovery
remain unassigned.

## Cited RRBS primers and amplification

The published Guo 2015 protocol was checked in the full article copy with
matching DOI and journal pagination. Materials, Table 1 and steps 24–31
specify QP1 and QP2 for both rounds. The page shows their computed contacts
on a reference duplex carrying the cited adapter windows. The actual first
PCR starts with converted single strands. The study's occupied primer sites
and exact adapter and index assignments remain unresolved.

Guo's protocol uses 25 cycles in each round and two AMPure cleanups between
rounds. Hu et al. specify 20 and 12 cycles and do not describe the inter-round
workup. The graph follows Hu's cycle counts and leaves the transfer conditions
open. [Full copy of the cited Guo protocol](https://www.researchgate.net/publication/274395574_Profiling_DNA_methylome_landscapes_of_mammalian_cells_with_single-cell_reduced-representation_bisulfite_sequencing)

The methylome graph now follows the cited scRRBS handoff from T4 DNA
ligase to heat inactivation and direct bisulfite treatment of the
ligation mixture. An inset pairs the local Table 1 adapter arms and
shows the candidate 3′ dT opposite the recessed, phosphorylated 5′ end.
The study’s selected stock and sealed junction remain open.
[Cited Guo protocol, Table 1 and steps 16–20](https://www.researchgate.net/publication/274395574_Profiling_DNA_methylome_landscapes_of_mammalian_cells_with_single-cell_reduced-representation_bisulfite_sequencing)

The historical Illumina guide identifies FC-121-2001 as TruSeq DNA LT
Set A and specifies a single 3′ dT on its adapter. Guo’s separately
ordered methylated alternative also carries a 3′ dT in Table 1.
The ligation panel now marks that common end as an inference for the
Hu workflow. The separate Table 1 inset retains the alternative
design’s explicitly documented strand chemistry. The study’s actual
stock and sealed junction remain open.
[Illumina TruSeq DNA Guide 15026486 Rev. C, pp. 27 and 67](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf)


## Separate storage of the two cell fractions

In the mouse DRG neuron workflow, Hu et al. pipette the nucleus into
RRBS lysis buffer and leave cytosol with ERCC in its own tube. They add
oligo(dT) and dNTPs to the cytosol before a brief spin, freezing on dry
ice and storage at −80 °C. The printed dNTP volume unit is incomplete.
Both tubes enter the next stage independently.
The graph carries the loaded cytosol to reverse transcription and the
separately stored nucleus to DNA release.


### Earlier nuclear RRBS instrument review

The Methods specify HiSeq 2500 for the nuclear RRBS library. The
[GSM2026504 Nucleus-6 sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2026504)
names HiSeq 2000 and links SRX1514236. The model follows the common recovered
library and reports both instrument records separately from the unassigned
cycle mask and physical primer contacts.

## Polymerase labels (2026-12-20)

The two methylome PCR polymerases stay unnamed. Hu et al. specify only the 20- and
12-cycle rounds. The cited Guo 2015 protocol uses separate polymerase mixes for the two
rounds, but its full text is not on disk and the ResearchGate copy returned HTTP 403 in
this pass. The earlier Guo 2013 Genome Research scRRBS paper uses PfuTurbo Cx in round
one and Phusion in round two. That paper is cited by Hu et al. only as background, so
it does not assign the enzymes here. The input labels now say "not named by Hu et al."
rather than "study stock unassigned". These are enzymes, not oligos, so no primer or
adapter sequence depends on them. The cDNA aliquot amount moved from its product label
into the existing condition input.
