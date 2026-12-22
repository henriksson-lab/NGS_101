# HydEn-seq: sequence a hydrolysis-generated5′DNA end

Clausen et al. (2015), [Tracking replication enzymology in vivo by genome-wide mapping of ribonucleotide incorporation](https://doi.org/10.1038/nsmb.2957).

## Capped sources and qualification

One reader,28October2026; article-associated accepted manuscript PMC4351163, complete HydEn protocol/analysis Methods; publisher Supplementary Information MOESM6, Table1 physically rendered page4 and relevant figure captions. Mandatory full-bundle scraper run. Its concatenated98nt “ARC140” hit is a table-extraction artifact joining ARC49 and ARC76; individual rows/modifications were checked against the rendered original. No sequence is adopted from that concatenated hit.

The complete corrected version-of-record Methods and source-linked originals remain deferred; no complete manuscript/publisher equivalence is assumed. Two chemistry originals inspected; no missing-information acceptance.

## Actual end chemistry and preparation

1. MasterPure extraction from yeast omits RNaseA. Treat1µg DNA with0.3MKOH2h55°C, ethanol precipitate, heat85°C3min. Hydrolysis generates downstream5′OH DNA ends; the hydrolyzed rNMP is immediately adjacent and is not the first base of that downstream fragment. Potential RNA carryover/hydrolysis products are separate species, not covalent DNA extensions.
2. Use **3′-phosphatase-minus T4PNK**,10U37°C30min, then65°C20min and HighPrep purification. This phosphorylates5′OH while preserving the hydrolysis-associated3′phosphate class; do not substitute ordinary PNK with a3′phosphatase activity.
3. Heat85°C3min; T4RNA ligase joins ARC140's3′OH to DNA5′phosphate overnight at room temperature with25%PEG8000 and1mMCoCl3(NH3)6. ARC140 has a **5′amine/C6 linker**, not5′OH. HighPrep purify.
4. Heat85°C3min. Anneal ARC76/ARC77 at room temperature5min; T7DNA polymerase synthesizes the second strand. ARC76's six random bases are priming degeneracy, **not a UMI**; ARC77 has two terminal phosphorothioate bonds. HighPrep purify.
5. KAPA HiFi PCR with ARC49 and a source indexed primer, HighPrep purify and pool. The article reports HiSeq2500 paired-end50base sequencing. Source PCR-cycle counts are not fixed in this Methods paragraph.

## Source oligos and naming discrepancy

| Name | Verbatim5′→3′ sequence/modification |
|---|---|
| ARC140 | /5AmMC6/ACACTCTTTCCCTACACGACGCTCTTCCGATCT |
| ARC76 | GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTNNNN*N*N |
| ARC77 | AGATCGGAAGAGCACACGTCTGAACTCCAGTC*A*C |
| ARC49 | AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT |
| ARC84, represented example | CAAGCAGAAGACGGCATACGAGATACATCGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT |

The accepted-manuscript Methods text names **ARC79**, whereas the first indexed row in Table1 is **ARC78**. The table also has six- and eight-base index members. The model selects the unambiguous printed ARC84 example and does not silently rename ARC78 as ARC79 or make all indices eight bases long. This source/version difference is shown on the schematic; fullVORMethods remains unread, so it is not classified as a publication error. It does not affect the selected ARC84 sequence.

## Physical product versus analysis

The sequenced end is a captured downstream DNA5′end. Source processing shifts end counts **one base upstream** to assign the hydrolyzed rNMP. Native DNA ends/background can also contribute; the source uses RER/genotype controls and background subtraction, not a chemical guarantee that every read is a newly incorporated ribonucleotide. Nonunique/short and source-oligo-derived read pairs are filtered computationally, not destroyed in the molecular workflow.

Source-local inferred fragment-end assembly and conditional PCR reference can be drawn from the printed primer arms. Exact genomic sequence, random priming positions, selected study index and loaded run primers remain unassigned. RNaseH2-based HydEn adaptations are separate later branches, not silently substituted for this original alkaline preparation.

## Public schematic readiness, 30 October 2026

The public graph consumes ARC76/77 once at annealing, carries its retained same-tube component forward into T7 synthesis, and declares the synthesis nucleotide-containing supply with formulation/dose unresolved. One actual source KAPA ReadyMix addition is decomposed into copresent catalyst, nucleotide and buffer classes, not separate fresh doses. ARC140 5′amine/C6 and ARC76/77 terminal phosphorothioates are retained in chemical-state declarations. Actual other library contributions, represented-library aliquot/remainder and pool loading/remainder are explicit. The shared PCR_PRODUCT checker currently treats all structural inputs as primer polymers; it therefore cannot accept the truthful molecular dNTP contribution. Exact primer geometry remains checked; a protocol-local construction invariant validates the actual typed OLIGO ports, actual template and actual amplicon against it. Mutating either an actual primer input or actual product is rejected; nucleotide supplies remain molecular structural inputs. This is a scoped reference relation, not proof of whole experimental recovery or full Methods equivalence.

All inferred reference assemblies and source/version differences above remain visible on the schematic. The full workflow and unresolved molecular checks are available in its expandable section. The capped source pass was not expanded and establishes no confirmed missing-information claim.

## Molecular walkthrough review — 17 November 2026

Re-read the associated published author manuscript's HydEn protocol and end-count
analysis (PDF477–525), plus publisher Supplementary Table1 and the original rendered
PDF p4. The whole-bundle oligo scraper was rerun; its concatenated ARC49/ARC76 hit
is still not an oligo order. The printed rows and phosphorothioate/amino legend
were checked directly. No new version-of-record equivalence, historical kit or
linked predecessor recipe is asserted by this bounded two-original follow-up.

The reader-facing preparation is now organized as a connected molecular walkthrough:
extracted DNA; alkaline cleavage and separate upstream/downstream end classes;
5′ phosphorylation without claiming 3′ dephosphorylation; ARC140 ligation at the
captured 5′ end; incoming preannealed ARC76/77 and its random-priming role; conditional
second-strand reference; indexed PCR; cleanup, pooling and physical readout. The
ARC76/77 duplex is checked from its actual complementary arms. Unknown random
priming coordinates do not justify placing N6 against an invented genomic site.
Primer-arm and final-library references derive from the existing protocol-owned
constructors and PCR geometry. Their genomic interval stays an unlengthened role,
and inferred assemblies retain explicit captions and inferred sequence marking.

The source's ARC79-versus-ARC78 naming difference remains visible. Six random
priming bases remain distinct from the ARC84 sample index. The one-base upstream
analysis shift is described after the physical readout, not drawn as a base deletion
or as a new product of a reaction. Complete native fragment occupancy, carried-through
RNA, yields, study-specific index allocation and loaded read-primer masks remain
unassigned. This is a presentation and source-transcription pass, not a complete
biochemical or missing-information audit.

Represent ReadyMix composition as an inventory of one added stock and show the checked ARC49/ARC84 contacts before the PCR product. Native target ends, selected study indexes and run-primer assignment remain unresolved.

The original procedure heat-inactivates T4 PNK before bead recovery. During the next ligation, T4 RNA ligase joins the Table 1 ARC140 adapter to the phosphorylated DNA end in the reported PEG and cobalt hexammine conditions. The schematic marks the local junction and retains ARC140’s 5′ amino modification. [HydEn-seq Methods and Supplementary Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4351163/).

## Random-hexamer contact in the template (2026-12-20)

🟡 The second-strand template and final library now split the genomic
interval into the captured genomic DNA and the six genomic bases under
the ARC76 random hexamer (drawn as NNNNNN, inferred). ARC76 primes with
its 3′ N6, so those six bases are the last genomic positions before the
Read 2 adapter arm and the first bases of Read 2. The former label
"random-primer extent unassigned" is replaced; the genomic length and
priming positions remain sample-specific.
