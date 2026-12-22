# BisMapR

Defining DOI: https://doi.org/10.7554/eLife.65146.

## Actually inspected sources

🟢 Published PMC7901872 Fig1/Results52–76 and Methods142–156; source-cited2019 MapR frontend inspected separately. Whole-bundle mandatory primer scraper run; hits are reading aids and not independent evidence. Superseded preprints, when automatically fetched, are not read or used.

## Scope and boundaries

Selected2021 BisMapR route omitsRNaseA from source-cited MapR stop buffer. Do not use original MapR RNaseA digestion or infer protocol-wide equality between2019 and2020 MapR versions. C-to-U on exposed DNA and dUTP second-strand marking create distinct physical species; UDG does not physically remove DNA from the tube. Exact enzymes/end cleavage/adapter geometry and complete uracil depletion remain unassembled.

## Readout

Source NextSeq500PE38; Read1 mapping strand reports hybrid-template DNA. Computational strand separation is not physical molecular purification.

The private graph records source-known operations, while unresolved exact molecular geometry is an explicit model boundary. This capped pass is not a complete source review or a missing-information audit.

## Full source-known route

🟢 Methods144 explicitly uses MapR (Yan2020 andYan2019) on5million cells **withoutRNaseA in the stop buffer**. The local frontend is independently declared from source-cited2019operations with version-specific quantities left qualified; it does not import theMapR recipe. Native RNA/DNA hybrid RNA persists through release/extraction for subsequent protection. TheMapR-only/MNase control andRNaseA/NBSS controls are separate controls, not silently substituted into the selected chemistry.

🟢 Tenµlsample+10µlwater+130µlZymoD5005CTreagent at25°C3h performs non-denaturing bisulfite conversion. Exposed displaced-DNA C-to-U is a selected chemical class; hybrid-protected DNA remains distinct. Kit desulfonation/column purification yields20µlM-Elution. NEBE7760buffer8µl/enzyme4µl/water48µl,16°C1h, performsRNaseH/dUTP second-strand synthesis, followed by1.8×AMPure. RNA digestion products and the new dU-containing DNA are independent physical species.

🟢 Methods152: EnzymaticsEnd-RepairMix→Klenowexo-minus A-tail→MinElute→NEBE7600 adapters/T4DNAligase→AMPure greater150bp→Q5dual-indexPCR withUDG **in that PCRmix**→MinElute→NextSeq500PE38. The graph representsUDG before copying as an ordered view of the coupled PCRmix, not a source-described separately purified reaction. Uracil excision/depletion is not physical disappearance: AP-DNA/possible secondary fragmentation, excised uracil and original templates remain until actual column cleanup. Adapter hairpin processing is source-reported but the exact historical molecules and mechanism are unassembled. No exact tag/UMI/index architecture or perfectUDG specificity/depletion is inferred.

## Scoped ancestry

Explicit `mapr__10.1016+j.celrep.2019.09.052`→`bismapr__10.7554+eLife.65146`: Methods144 directly citesYan2019 andYan2020 (10.1002/cpmb.113) for theMapR frontend, with the explicitRNaseA omission. Results52/Fig1 then adds non-denaturing bisulfite anddUTP/UDG selection. Scope is nuclease-guided nativeR-loop release, not identical strand handling or entire library construction. Both named precursor versions remain distinguishable;2020fulloriginal deferred.


## Bounded publication adjudication — 2026-10-30, batch 18

🟢 BisMapR omitsRNaseA from MapRSTOP to retain RNAhybrids. Non-denaturing25C3h bisulfite converts exposed DNA CtoU while hybrid-template DNA is protected; a distinct dUTP-containing secondstrand replacesRNA. Source callsUDGdegradation/adapterhairpin removal duringPCR, while model conservatively retains uracil/AP/reaction products until actualcleanup rather than physical disappearance. SourceNextSeq500PE38 firstmate mapping strand reports templateDNA; computational strand separation is not a molecular purification.

Source Enzymatics End-Repair and Klenow exonuclease-minus are now catalyst contributions, with the unresolved nucleotide/end chemistry retained. The typed second-strand extension carries the bisulfite eluate into the reaction and distinguishes the supplied enzyme mix from the reaction buffer and water. Figure 1 supports dU incorporation and RNA processing. The specific kit stock that supplies dUTP remains open. End repair and A-tailing are distinct enzyme-driven operations after the second-strand cleanup. Literal reviewed inventory covers only source-supported component/operation scope; MapR-specific ConA/washes/permeabilization/activation/recovery details remain uncovered because the cited2019/2020 originals have not been reviewed here.

🟡 Original pending_originals is untouched and uncovered: MapR2020, named vendor documents and exact UDG/adapter/primer assembly. Twenty precursor-specific input/operation inventory targets also remain unaccounted; cited MapR does not establish full2019/2020 equivalence. No sequencing terminal or full library geometry has been declared.

The curator-written inventory is literal and does not enumerate graph construction. The original broad required source item remains uncovered; nothing is excluded, renamed or satisfied through an opaque endpoint. BisMapR UDG base excision is not complete physical DNA disposal, and ini-seq matched input is not the uncoupled-bead negative control. No source information is claimed confirmed absent.

Closed inspected scopes: Published eLife65146 main PMCXML/publisherPDF representations: Actual published identity; Results52–76 and originalFigure1PDFp3; full Methods142–156 modified MapR/noRNaseA, non-denaturingbisulfite, RNaseH/dUTPsecondstrand and library/UDG/PE38; Published transparent reporting form DOCX: Original reporting-form title and sample-size/replicate scope; administrative metadata, no bench chemistry adopted.

No additional originals were acquired, no predecessor or kit recipe was imported, and no shared architecture was changed. Existing private builders remain stable and have no finished-page markers.

## Acquisition and adapter-guide follow-up

The defining “Library preparation and sequencing” methods (PMC7901872
line 152) specify a NextSeq 500 run at 38 cycles for each mate. The
post-PCR MinElute library now has a sequencing endpoint declaring Read 1
and Read 2 at 38 cycles each. The paper’s dual-index PCR establishes the
primer roles, while index identities and acquired index cycles remain open.

The current NEB E7600 manual describes a hairpin adapter with a loop
uracil and recommends USER, a combination of UDG and Endonuclease VIII,
to open it. BisMapR reports adding Enzymatics UDG to its PCR mix. The
vendor manual establishes the current product’s mechanism and does not
resolve the historic BisMapR adapter purchase or exact cleavage products.
No Endonuclease VIII addition is assigned to the BisMapR reaction. The
defining bundle scraper found no candidates in this pass. No reads were
sampled while required historical preparation sources remained open.
[Defining article](https://doi.org/10.7554/eLife.65146) · [NEB E7600 manual](https://www.neb.com/en/en/-/media/nebus/files/manuals/manuale7600)

The cited MapR detailed procedure separates the STOP addition from the
warm release and supernatant recovery. BisMapR Methods specifies a local
exception for the STOP buffer. The modeled release therefore preserves
the RNA-containing state through collection, with no RNase A in that
mixture. The later library second-strand reaction retains its own
reported RNase H contribution. [Cited MapR procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC6870988/)
## Ligation-ready BisMapR DNA

The published “Library preparation and sequencing” Methods place
Klenow exonuclease-minus A-tailing and MinElute purification
before ligation to the named E7600 adapter. The private model
carries a selected paired duplex with an opposing 3′ dA overhang
at each end into this ligation. The current E7600 guide confirms
the dA-tailed substrate requirement for its hairpin adapter.
The historical adapter strand, genomic sequence, uracil positions,
sealed junction, and subsequent cleavage and primer geometry
remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7901872/)
[NEB E7600 manual, Figure 1](https://www.neb.com/en/en/-/media/nebus/files/manuals/manuale7600)

The preceding end-repair step now shows the selected blunt duplex feeding
the existing dA-tailing step. The Enzymatics Y9140-HC-L Rev 02 Product
Description identifies blunt, 5′-phosphorylated DNA as the product of that
formulation. The BisMapR paper names the mix without a catalogue number.
The model uses the documented blunting endpoint and leaves the historical
formulation and terminal phosphate assignment open. The paired insert in both
steps uses the same schematic placeholder. The current NEB E7600 Product
Information corroborates the hairpin and dA-tail requirement, and the BisMapR
methods identify the local UDG treatment. Exact adapter ends and the
sealed junction remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7901872/)
[Enzymatics product specification](https://www.qiagen.com/en-us/resources/download/protocols/end-repair-mix-high-concentration-manual)
[NEB E7600 Product Information](https://www.neb.com/en/products/e7600-nebnext-multiplex-oligos-for-illumina-dual-index-primers-set-1)

Page 3 of the current E7600 manual prints the adapter order, including a
5′ phosphate, internal dU, and a phosphorothioate bond immediately before
the terminal 3′ dT. The private preview now displays that order as a
vendor reference. The study's historical stock and sealed geometry
remain open. The study reports UDG in the PCR mixture, while the
vendor workflow describes a separate USER treatment.
[NEB E7600 manual, pp. 2–3](https://www.neb.com/en/en/-/media/nebus/files/manuals/manuale7600#page=3)

The published library method adds Enzymatics UDG to the same amplification mixture as the Q5 polymerase and dual-index barcode primers. The graph shows the two chemical events within that mixture. Uracil excision products stay in the reaction until the reported post-PCR MinElute cleanup. [BisMapR, Library preparation and sequencing](https://elifesciences.org/articles/65146).

The current E7600 v6.0_6/24 order supports a 12-base-pair stem and terminal 3′ dT adjoining a phosphorothioate linkage. A conditional view pairs this dT with one of the prepared duplex’s 3′ dA overhangs. The BisMapR paper names E7600 but leaves the study revision, occupied junction and primer members unresolved. The current guide uses USER, whereas the study explicitly adds Enzymatics UDG to its PCR mixture. [NEB E7600 manual, pp. 2–3](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf).

Figure 1 and Results identify the original hybrid-template DNA strand as the
retained strand that is directionally tagged and amplified. The Library
preparation and sequencing section names both dUTP-containing molecules and
adapter hairpins as targets of the UDG treatment. The private handoff now shows
the selected adapter-bearing template and the uracil-excision products in the
same reaction. The exact adapter opening, junctions and primer contacts remain
unresolved. [BisMapR, Figure 1 and Methods](https://elifesciences.org/articles/65146).

## Source of uracil in the copied DNA strand

The published BisMapR second-strand synthesis uses the NEB E7760
directional-kit buffer and enzyme mix. NEB’s [directional second-strand
module](https://www.neb.com/en/protocols/protocol-e7550) and its
[stock description](https://www.neb.com/en-fr/faqs/what-is-the-difference-between-the-nebnext-ultra-directional-rna-second-strand-module-and-the-neb)
identify dATP, dCTP, dGTP and dUTP in the same buffer stock. The diagram
follows that nucleotide contribution into the selectively removable
daughter without adding a separate dUTP dose. Exact study lot,
adapter geometry and MapR predecessor coverage remain open.

The directly cited Yan et al. 2019 MapR original supports the pre-immobilization wash and calcium chloride activation of already bound fusion enzyme. BisMapR explicitly omits RNase A from the stop buffer. The applicable 2020 protocol details and native E7600 library sequence remain open. [Yan et al. 2019, STAR Methods and detailed MapR protocol](https://doi.org/10.1016/j.celrep.2019.09.052).

## Cited MapR 2020 recovery and paired readout

Reviewed Yan and Sarma (2020), the directly cited 10.1002/cpmb.113
protocol, via the PMC6986773 archived text. The MNase activation, STOP
and chromatin release sections confirm transfer of the released
supernatant, proteinase treatment, aqueous phase transfer, pellet
recovery, wash and resuspension. The 2019 detailed STAR Methods
also describes those transfers. BisMapR omits RNase A in the STOP
stock and follows its own non-denaturing conversion at the
recovered-material handoff. The delegate’s final library-kit recipe
and library aliquot do not carry into BisMapR.

The BisMapR paper’s data-processing section specifies the alignment
strand of Read 1 for the template-strand assignment. The next-generation
sequencing section gives 38 cycles for each mate on NextSeq 500.
The historical E7600 adapter and primer assignments, uracil-dependent
backbone opening and index-cycle mask remain unknown. No reads were
sampled.
[MapR 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC6986773/) ·
[BisMapR](https://elifesciences.org/articles/65146)

### Mate lengths and the E7600 family reference

GEO matches the selected mouse embryonic stem-cell BisMapR replicates
GSM4875571 and GSM4875572 to NextSeq 500 runs SRR12959071 and SRR12959072.
The archive stores variable-length mates averaging about 37.5 bases.
The paper separately reports 38 acquisition cycles for each mate. Both
mates contribute to genomic alignment, and Read 1 supplies the alignment
orientation used for the template-strand assignment. No raw reads were
sampled. [GSE160578 and its sample records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160578)

The amplified duplex now shows the inferred completed arms of the E7600
family. The modern vendor oligo manual supplies the reference arms and both
index intervals. The study's historical adapter version, native PCR
contacts, index members and cleavage beyond the UDG-generated abasic sites
remain open. [NEB E7600 manual, pp. 2–3](https://www.neb.com/en-au/-/media/nebus/files/manuals/manuale7600.pdf?rev=cb9607f8d9b9466a834ef3c206ff2600)

## Uracil excision and backbone opening

A separate reference view shows the current E7600 adapter in sequence
order after excision of its loop uracil. The abasic position retains the
sugar-phosphate backbone. The current supplier's description of its
two-enzyme uracil-cleavage system distinguishes this base-excision
activity from subsequent backbone cleavage. The study names standalone
UDG in the indexed PCR mixture. This evidence leaves the native adapter
revision, its opening mechanism and primer occupancy open.
[Published BisMapR library Methods](https://elifesciences.org/articles/65146)
[Enzymatics reagent-family product specification](https://www.qiagen.com/en-us/resources/download/protocols/uracil-cleavage-system-manual)

## Standard NEBNext library and publication review (2026-12-20)

The `pending_originals` hold covered the two cited MapR originals (2019 and
2020, both already read; see above), the historical E7600 adapter and primer
revision, and the UDG opening of the adapter. Under the 2026-12-20 rule, the
NEBNext hairpin adapter and E7600 dual-index primers are standard vendor
chemistry. They are now drawn from `lib/illumina.py` as 🟡 inferred:

- 🟡 The hairpin adapter (`NEBNEXT_HAIRPIN`, its 3′ dT on the insert dA) seals
  at both dA-tailed ends. The ligation, the >150 bp selection and the PCR
  mixture now carry that closed molecule.
- 🟡 UDG in the PCR mixture excises the loop dU and the dU second strand.
  Opening the loop is necessary for PCR. The study names UDG alone rather than
  USER, so the backbone break at the abasic site is drawn as an inference
  (heat in the PCR). The opened arms equal the vendor's USER-opened arms.
- 🟡 i7 (P7 + 8-nt window + Read 2 arm) spans the opened Read 2-side arm and
  insert dA. i5 (P5 + 8-nt window + Read 1 arm) primes on the copy. The final
  library is the standard NEBNext dual-indexed structure. Read 1 and Read 2 are
  38 cycles each. The index cycles are not reported, so both index roles are
  unassigned.

The page now shows the workflow before the sequencing readout and carries the
graph-completion marker.
