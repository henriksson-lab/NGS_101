# Histone H4S47C chemical mapping: source-qualified private model

Brogaard, Xi, Wang and Widom (2012), **A map of nucleosome positions in yeast at base-pair resolution**, Nature. [Defining article](https://doi.org/10.1038/nature11142).

Sources read: associated main PMC3786739 Results30–40/Methods75–77; associated SI Supplement3 sections1–4; then authoritative published SI MOESM262 sections1–4/source24–112. The published SI controls the modeled preparation. Main article version remains associated and qualified. Two administrative files were identified before the chemistry SI: Supplement1 is a revision-change summary; Supplement2 is the SI guide, not an additional recipe. This source-sorting pass exceeded the nominal three-original cap (five identities including those two administrative files); no linked references were followed. Remaining SI/results/linked source scope is open, not confirmed absent.

🟢 The established input is yeast carrying HHF1 H4S47C with HHF2 deleted. The mapping method covalently tethers a copper-chelating label to histone cysteine, then generates local hydroxyl radicals with copper/reductant/peroxide. This is not free MPE-Fe cleavage and does not require a predicted restriction motif. Label is protein-bound, not a DNA barcode.

🟢 Published SI: harvest/sorbitol wash, immediate lyticase/BME permeabilization5min, two washes and labeling-buffer resuspension. N(1,10phenanthroline-5yl)iodoacetamide1.4mM in20%DMSO labels2h at room temperature and overnight4°C, then two washes. CuCl2 final150µM loads5min, followed by two mapping-buffer washes. MPA final6mM reacts5min; H2O2 final6mM initiates20min cleavage. Neocuprine final2.8mM quenches. Pelleting/resuspension precedes SDS2%/NaCl2M disruption1h, phenol-chloroform extraction/ethanol precipitation and RNase1mg/ml overnight42°C. No formaldehyde crosslinking or unreported intermediate cleanup is inserted.

🟢 DNA is run on2%agarose; the shortest band is extracted. Main Methods gives approximately150–200bp while Results describes approximately125–200bp; these descriptive ranges remain separate rather than defining a computed perfect selection threshold. All cleavage daughters remain present until physical extraction/gel selection, not removed by subsequent nucleosome calling.

🟢 Library preparation order matters: FIRST Klenow large fragment blunting, THEN Lucigen DNATerminator further end repair/phosphorylation, THEN ABI SOLiD adapter ligation, nick translation and PCR under the cited historical Fragment Preparation protocol. Adapter sequences/end geometry, nick-translation internals and PCR parameters remain unassembled. Six experiments include fourSE/twoPE; no modern Illumina handles are supplied.

🟢 A distinct higherMW follow-up isolates200–500bp and preserves mapped ends using a biotinylated adapter/MmeI shortening strategy attributed to Boyle2008. Published SI describes blunt adapter ligation/pulldown/MmeI distal cleavage/second adapter, nick translation/PCR and SOLiDSE. The private graph resolves the reported shortening stages below. The exact ABI guide revision and SOLiD adapter sequences remain open.

Mandatory scraper:0 sequences in0 sequence-positive files;14MB published Table3 data was skipped as large. SI guide identifies that file as genomic nucleosome-position data, not an oligo inventory; no absence conclusion follows. No sequence table was inferred from an empty scrape. The private `SelectedCleavage` helper only conserves caller-selected fragments and rejects invalid coordinates; it defaults to inferred and never predicts dyad-relative cuts. No accepted missing-information claim or public promotion.


## Higher-molecular-weight shortening

The published supplement, section 4, describes ligating a biotinylated
adapter at the mapped end, enriching the tagged material, cutting
downstream with MmeI, and adding a second sequencing adapter. The graph
preserves the mapped end and models the distal cleavage products
separately. Their downstream handling is unassigned.

The cited [Boyle et al. 2008 Experimental Procedures](https://med.stanford.edu/content/dam/sm/genetics/documents/gene211/schedule/Boyle-open-chromatin-2008.pdf#page=10)
describe MmeI shortening for Solexa DNase-seq and place affinity
enrichment after digestion. The local graph follows the order presented
in the mapping supplement. The Boyle sequence and acquisition details
apply to the Solexa method. Their applicability to the yeast SOLiD
adaptation remains open.

The ligation inputs distinguish the repaired blunt phosphorylated duplex from
the shortened MmeI duplex and show each separately from its adapter stock.
Supplementary Information §4, lines 104–110, specifies a two-base overhang
after shortening. [The NEB MmeI entry](https://enzymefinder.neb.com/?category=cutsLong&exact=yes&exactlen=no&type=any)
establishes its 3′ polarity. The genomic overhang bases, ordered SOLiD adapter
strands, and sealed junctions remain open.


## Blunt SOLiD adapter interface

The defining Supplementary Information §3 assigns ABI adapter ligation to DNA that has been blunted and phosphorylated. The period Applied Biosystems SOLiD 4 Fragment Library Preparation guide, Chapter 2, specifies duplex P1 and P2 adaptors for the corresponding blunt, phosphorylated fragment preparation. The graph now shows the blunt adapter interface for the shortest-band branch and a representative joined strand from the adapter 3′ end into the mapped DNA 5′ end. The historical guide revision, adapter orders, opposing seal and nick-translation details remain unverified.

The higher-molecular-weight branch retains its distinct MmeI procedure. The cited Boyle article prints Solexa linker orders and places MmeI digestion before affinity enrichment. The yeast SOLiD supplement describes affinity recovery first and does not establish that it reused those Solexa strands. No reads were sampled. [Defining Supplementary Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature11142/MediaObjects/41586_2012_BFnature11142_MOESM262_ESM.pdf) · [Applied Biosystems SOLiD 4 Library Preparation Guide](https://tools.thermofisher.com/content/sfs/manuals/SOLiD4_Library_Preparation_man.pdf#page=18) · [Boyle et al., Experimental Procedures](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)

The higher-molecular-weight workflow now shows the blunt interface
specified for the first biotinylated adapter in the defining supplement.
The representative joined strand is carried into biotin enrichment. The
cited Boyle DNase-seq method prints its own linker orders for Solexa.
The H4S47C supplement instead specifies SOLiD and leaves its ordered
strands, opposing seal and distal adapter details open.
[Boyle et al., High-Throughput Sequencing and Data Analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669738/)

## SOLiD nick translation and amplification

The defining Supplementary Information specifies nick translation
followed by PCR. The period SOLiD 4 guide shows both stages in the
same mix with Library PCR Primers 1 and 2. The model uses that common
inventory, with historical chemistry marked inferred. The exact
study revision, cycle counts, primer orders and contacts remain open.
[Applied Biosystems SOLiD 4 guide](https://tools.thermofisher.com/content/sfs/manuals/SOLiD4_Library_Preparation_man.pdf#page=33)

## Shortest-band SOLiD fragment guide comparison

The published supplement delegates nick translation and amplification to
the ABI Fragment Preparation protocol. Chapter 2 of the contemporary
SOLiD 4 guide PN 4445673B describes these operations for standard fragment
libraries. Appendix D lists the P1 and P2 strand orders and both PCR primers.
The shortest-band diagram uses the paired arm intervals from the guide and
checks the inward PCR contacts on that conditional duplex. The study-selected
ABI revision, adapter seals and sequencing registers remain open. The
higher-molecular-weight shortening route retains its source-specific
adapter placeholders.
[Published supplement, §3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature11142/MediaObjects/41586_2012_BFnature11142_MOESM262_ESM.pdf)
[SOLiD 4 System Library Preparation Guide, Chapter 2 and Appendix D](https://documents.thermofisher.com/TFS-Assets/LSG/Package-Inserts/SOLiD4_Library_Preparation_man.pdf)

## Publication review, 2026-12-21

🟡 The supplement (MOESM262 §3) follows ABI's SOLiD Fragment Preparation
protocol. Under the 2026-12-20 vendor-chemistry rule the library uses the
SOLiD 4 guide (PN 4445673B) Appendix D P1 and P2 adaptors and Library PCR
Primers 1 and 2, marked inferred. The insert 5′ phosphates seal to the adaptor
3′ ends; the unphosphorylated adaptor 5′ ends leave nicks that nick
translation copies through. Only P1–insert–P2 molecules amplify. 🔴 SOLiD F3/F5
sequencing-primer orders are not in the library guide. The higher-molecular-weight
follow-up (SI §4) uses study-made biotinylated MmeI and second adapters whose
sequences the supplement does not print; that branch stays a separate held view.
Published discrepancy: the SI gives 150 µM CuCl₂ and GEO GSM880650 prints 150mM;
the model uses the SI value.
