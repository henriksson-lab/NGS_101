# FICC-Seq — endogenous TRMT2A selected preparation

[FICC-Seq: a method for enzyme-specified profiling of methyl-5-uridine in cellular RNA](https://doi.org/10.1093/nar/gkz658), published NAR2019. Inspected published PMC6821191 main identity, introduction/Fig1 mechanism, Methods FICC-Seq and computation, plus the original SupplementaryMethods DOCX. Two originals; complete current-source/absence review is not claimed.

## Current readout inference

The published Supplementary Methods print both Solexa PCR primers, the
5′-phosphorylated RT primer, L3 and the BamHI annealing oligo. The 3′
end of the RT primer pairs to the terminal nine bases of the L3 body
in the representative contact. Extension copies the remaining L3 bases
before the RNA fragment. The terminal ddC lies outside the copied
interval. The model preserves that L3 copy and the split UMI through
circularization and reopening at the source BamHI site. P5 binds the
linearized first strand. Its daughter restores the complete L3 interval
that supports the printed P3 primer. Reciprocal copying accounts for
both outer PCR ends.

The compatible P5-side Read 1 primer then faces three UMI bases, four
sample-code bases, and two more UMI bases before the cDNA insert. The
first three bases derive from the RT primer's last UMI segment because
the indexed library carries its reverse complement. Actual sample barcode
values, the loaded sequencing primer and full native insert sequences
remain unassigned. The supplement reports a single-end 50-cycle
HiSeq 4000 run. [Published FICC-Seq article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6821191/)

Earlier statements about open P3-side geometry below describe the
previous model.

## Physical principle and scope

🟢 HEK293 or HAP1 cultures receive100µM5-fluorouracil for24h. Its FUTP metabolite competes with uridine incorporation into nascent RNA. Endogenous TRMT2A methylation proceeds through a covalent enzyme–base intermediate;5FU prevents normal release. This is a chemical catalytic trap, not UV crosslinking, cytidine5aza incorporation or an imported mutant-miCLIP construct. Select HEK293/endogenousTRMT2A. The source compares HAP1/iCLIP/mutant-miCLIP and LCMS controls separately; those are not additional counted methods or silently merged preparations. Covalent protein/RNA adduct classes and unreacted/off-target molecules remain unresolved.

🟢 The published supplement gives the full selected library recipe. Lysis0.8ml/4°C30min→2µlTurboDNase+2µlRNaseI1:200/37°C3min/ice5min→clarify13000rpm15min4°C. Separately prepare100µlProteinG beads with5µgantiTRMT2A OTI1C3/0.5mlbuffer30min4°C, wash/resuspend in lysate/IP2h4°C. Wash5×lysis/2×PNK. ATP-free listed20µlPNKpH6.5 setup healsRNA3ends37°C20min; wash3×PNK. AddpreAppL3 withT4RNA ligase/PEG40016°Covernight. The listed ligation components total12µl, without a further water addition supplied here; no normalizing volume is invented.

🟢 Afterwash, addfreshPNK/gamma32P-ATP37°C5min, remove supernatant, heat20µlNuPAGEbuffer70°C5min. Run4–12%BisTris/MOPS, transfer to nitrocellulose, exposefilm and excise radioactiveRNP membrane regions. PK200µg/200µl37°C20min precedes addition200µl7Mureamix/further20min (3.5M finalurea). Phenol/chloroform400µl, retainaqueousphase;1µlGlycoBlue/40µl3MNaOAc5.5/1mlEtOH/−20°Covernight→pellet/wash/resuspend5µl. The RNA may retain a crosslinked peptide remnant; it is not asserted to be completely unmodified naked RNA.

🟢 Add1µlRTprimer and1µldNTP to the actual RNA before65°C5min/ice5min. AddSSII/buffer/DTT/RNaseinhibitor/water, then25°C5min/42°C20min/50°C40min/80°C5min. The original external RT primer and dNTPs are retained from this annealing mixture rather than freshly added twice. Ethanolprecipitation with1µlGlycoBlue; resuspend6µl, add2µlTBEureabuffer/70°C3min, run6%TBEurea40min180V and select70–150ntcDNA. Recovergel-elutedflowthrough, add1µlglycogen/NaOAc/EtOH andresuspend6.5µl.

🟢 CircLigaseII0.3µl/buffer0.8µl/Mn0.4µl yields8µlreaction,60°C1h. Add26µlwater/3µlFastDigestbuffer/1µl10µMBamHIoligo;95°C2min then70cycles95°Cdown1°C/min. Add2µlFastDigestBamHI37°C30min. GlycoBlue/NaOAc/EtOH recovery/resuspend20µl. Select10µlforPCR and retain the other stock;1µleach10µMP5/P3/20µlAccuprimeSupermix/8µlwater,94°C2min then25cycles94°C15s/65°C30s/68°C30s,68°C3min. Run6%TBEgel, SYBRGreenI staining, select150–200nt amplified library, elute/filter,1µlglycogen/NaOAc/EtOH, resuspend20µl. Final sourceHiSeq4000singleend50cycles; loading allocation and full read landing remain unassembled.

## Exact source oligos and limits

🟢 L3-App: `rAppAGATCGGAAGAGCGGTTCAG/ddC/`. Preadenylation is an activated5prime end; terminalddC is an additional physical C nucleotide, not an omitted nonnucleotide label.

🟢 RT: `5Phos/NNXXXXNNNAGATCGGAAGAGCGTCGTGGATCCTGAACCGC`. N positions are the five random UMI bases, split2+3; X is a fixed 4-nt sample-demultiplexing code; the paper and Supplementary Methods print it only as XXXX. In the RT-primer contact view, the 23 nt 5′ of the 9-nt L3 contact are named by their printed roles: the 18-nt TruSeq Read 1-site complement and the first 5 nt of the BamHI site. Read 1 is drawn as the standard TruSeq Read 1 primer (🟡 inferred; the loaded sequencing primer is not named). The fixed adapters and BamHIsite are local source components; complete occupied cDNA/circle products remain unassembled.

🟢 BamHIoligo: `GTTCAGGATCCACGACGCTCTTCAAAA`.

🟢 P5Solexa: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.

🟢 P3Solexa: `CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT`.

The original DOCX XML was checked for all five whole orderings and modifications. No oligos from separate iCLIP/miCLIP protocols were inherited. Shared canonical sequence bodies are used only where exact local whole-ordering fixtures match.

🟢 The supplement twice prints **400mlTE** forgelcrushing/extraction, followed by collection into a1.5mltube; other workup volumes are inµl. The literal400ml wording is retained as an apparent unit inconsistency in this original, with executed extraction volume unassigned. No silent400µl repair or complete source-error audit is claimed. The listed12µlligation mixture is likewise not silently normalized.

The results workbook and supplement figures are ordinary unread originals under the capped pass; linked iCLIP/miCLIP/vendor originals were not followed. Unknown whole RNA/cDNA molecules, end distributions, trapped-adduct geometry, conversion/yield and exact read landing are unassembled, not confirmed absent. The partial graph is private and does not pass the missing-information audit gate.

## Public schematic scope

The schematic shows the published endogenous HEK293/TRMT2A preparation through its physical HiSeq 4000 single-end 50-cycle library contribution. Literal source inventories cover the selected actual operations and supplies; new inputs are not automatically source-reviewed. The catalytic-trap and source-unit findings remain required and mapped locally, without excluding or deleting a source obligation. Full preparation and chemistry warnings are retained below the overview in a collapsed workflow.

The two literal “400ml TE buffer” gel-extraction instructions remain visible on the public page alongside their subsequent 1.5-ml collection-tube instruction. The model does not decide the executed extraction volume. Whole occupied RNA/cDNA/circle products and identifier read-cycle spans remain unresolved even though all five source oligo orders and the local BamHI pairing are represented.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read published introduction/Figure1A for 5FU/FUTP catalytic trapping and source-specific truncation interpretation, and the complete FICC-Seq Supplementary Methods paragraph for HEK293 library preparation. Eleven visible states connect RNA terminal changes, protein removal, RT, cDNA topology, BamHI opening and PCR. Existing source volume ambiguity and exact oligos remain visible.

🟡 Circle/PCR reference classes carry inferred occupied geometry and unknown copied-RNA sequence. The BamHI duplex remains a checked local view, not a fully assembled circle or cut product. The native input is explicitly before 5FU trapping. Split N2+N3 UMI pieces now have distinct part identities under one shared molecule group; the earlier duplicate feature ID with conflicting definitions is corrected without changing the source five-base UMI or X4 sample-code meanings. This is a bounded presentation review, not complete reaction/source validation.

Rotate the conditional cDNA reference at the BamHI cut. Carry that linearized class through workup and aliquoting into typed PCR, with an exact P5 contact and a regional P3 contact. Native occupied circle and exact opposite founding contact, final readout remain unresolved.

## RT primer contact on ligated L3

The FICC-seq Supplementary Methods give the whole L3 and RT
primer orders and describe annealing before SuperScript II.
The contiguous 3′ match pairs nine RT-primer bases to the terminal
part of the L3 body. The additional physical ddC remains adjacent
to that footprint. The prepared mixture now has a typed
hybridization step with a local reference drawing, followed by
reverse transcription. The full occupied RNA and peptide-bearing
context remain unresolved. The sequencing plan records the reported
single 50-cycle read.
[Published article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6821191/)

## Catalytic crosslinking and lysis

The published introduction and Figure 1A describe the covalent bond
between the enzyme and C6 of the incorporated fluorouridine base, and
its retention after methyl transfer. The graph types cell exposure as
catalytic crosslinking and follows the trapped material into detergent
lysis and nuclease treatment. The selected adduct class is representative.
The occupied sites and trapping yield remain open.
[Published article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6821191/)


The library PCR starts with the recovered linear BamHI product. The P5 primer contacts the incoming strand directly. The inferred P3 contact pairs to the reconstructed L3 interval on the P5 daughter.
