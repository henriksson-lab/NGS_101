# Methyl-MAPS

Edwards et al. (2010), *Chromatin and sequence features that define the fine and gross structure of genomic methylation patterns*. [Defining article](https://doi.org/10.1101/gr.101535.109)

## Human DNA mate-pair capture and PCR handoff

The Methyl-MAPS paper prepares separate genomic compartments with methylation-sensitive restriction enzymes or methylation-dependent McrBC. The private preview follows the human restriction-enzyme compartment after EcoP15I digestion and P1/P2 linker ligation. The retained substrate for amplification is the mate-pair preparation captured through biotin on its internal adaptor. The original paper describes washing this bead fraction and treating it with DNA polymerase I before the bead material enters test and production PCR.

The paper reports a selected 156-bp amplified band and SOLiD sequencing of 25-base R2 and F2 tags. Those observations define the downstream scope of this handoff. Exact adaptor molecules, synthesis geometry and primer landing remain open. The private graph connects the bead-bound PCR precursor to the selected library.

## Source scope

The publisher early-online PDF is browser-readable. Direct standard fetching of the final and early-online PDF URLs returned HTTP 403, and the PMC Cloud route returned no usable file. The published Methods locates adaptor sequence in the manufacturer’s instructions for the SOLiD mate-paired library procedure. The exact applicable historical revision and local applicability still require review. [Publisher early-online Methods](https://genome.cshlp.org/content/early/2010/05/20/gr.101535.109.full.pdf)

## Production PCR and SOLiD handoff

The defining Methods separate a test PCR for the expected 156-base
band from production PCR with L-PCR-P1, L-PCR-P2 and Platinum
PCR SuperMix. The private workflow carries only the production
amplicons into recovery of the 156-base PAGE band, followed by
bead templating and 25-base R2 and F2 SOLiD reads. The 2009
SOLiD 3 Plus guide, document 4442697A, §§3.2 and Figs. 7–9,
shows the corresponding P1/P2 primer roles for the kit family.
The exact revision used by the study, actual oligo orders,
occupied junctions and emulsion-PCR template geometry remain
open. No reads were sampled.
[SOLiD 3 Plus library preparation guide](https://tools.thermofisher.com/content/sfs/manuals/4442697A.pdf)

### Historical 2 × 25 mate-pair primer contacts

The Applied Biosystems SOLiD 3 Plus System Library Preparation Guide
(PN 4442697A, October 2009) shows opposing mate-pair amplification contacts
in Fig. 9. Appendix D, pp. 216 and 218, identifies P1/P2 and both library
primers for the EcoP15I 2 × 25 route and prints their sequences. The
private schematic shows the guide's 28-base P1 and 21-base P2 contacts
on a representative duplex with a symbolic mate-pair center. The study
names the same primer classes. The exact study guide revision and native
bead-bound precursor and sequencing contacts remain open.
[SOLiD 3 Plus guide, Appendix D](https://documents.thermofisher.com/TFS-Assets/LSG/Package-Inserts/4442697A.pdf#page=218)

### SOLiD bead preparation after production PCR

The defining Methods delegate emulsion PCR to the SOLiD standard
procedure. The period Applied Biosystems Templated Bead Preparation
Guide 4442695A identifies P1 DNA beads and separates emulsion break
and wash, enrichment of templated beads, and 3′ end modification.
The private schematic follows those reference operations and identifies
the terminal transferase and dUTP inputs for the last operation.
The study-specific historical revision, preparation scale, occupied
contacts and raw sequencing geometry remain open.
[Applied Biosystems 4442695A, pp. 1–3 and 8–11](https://tools.thermofisher.com/content/sfs/manuals/4442695.pdf#page=9)

### SOLiD System 2 historical procedure

The December 2008 SOLiD System 2 procedure, PN 4415134 Rev. A, specifies
on-bead nick translation with DNA polymerase I followed by test and
production PCR. Edwards et al.'s paired-end library Methods give the
corresponding retained-bead reaction and their own PCR settings. The
schematic identifies nick translation before the split and shows the
different functions supplied by Platinum PCR SuperMix in each PCR.
A later Methyl-MAPS sample record links the 2008 procedure explicitly.
It supports the document's provenance as a Methyl-MAPS comparator.
The 2010 study's exact revision and ordered oligos remain unresolved.
The 2008 procedure names P1/P2 and the library primers without printing
their bases in the relevant sections. The separately cited 2009 sequence
reference remains conditional.
[Edwards et al., Paired-end library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892098/) ·
[SOLiD System 2 procedure, pp. 4–6](https://tools.thermofisher.com/content/sfs/manuals/cms_059675.pdf#page=4) ·
[Later Methyl-MAPS sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM809301)

### Recovery of the human mate-pair production band

The published paired-end library Methods separate excision of the
156-base production band, elution and spin filtration of the shredded
gel, ethanol precipitation and resuspension, and MinElute purification.
The private schematic now carries the gel slice, filtered DNA eluate,
resuspended pellet and purified DNA through those steps in order. SOLiD
emulsion PCR receives the purified product. The exact ordered adaptors,
bead-bound primer contact and study-specific SOLiD revision remain open.
[Edwards et al., Paired-end library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892098/)

The production reactions are combined and ethanol-precipitated before
PAGE. The private graph carries the recovered pool into the 156-base
band selection and keeps the separate test PCR outside that pool.
[Publisher Methods, p. 7](https://genome.cshlp.org/content/early/2010/05/20/gr.101535.109.full.pdf#page=7)

### Checkpoint 3980 source follow-up

The Applied Biosystems SOLiD 4 guide separates the library PCR primer ends and the downstream sequencing primer contacts in its 2 × 25 mate-pair architecture. The conditional P1/P2 diagram now explicitly identifies its two captured sites as PCR contacts. The earlier study stock and native ePCR junction remain open. [SOLiD 4 guide, pp. 44–46](https://tools.thermofisher.com/content/sfs/manuals/SOLiD4_Library_Preparation_man.pdf#page=46)

### SOLiD sequencing-slide handoff

Applied Biosystems PN 4442357A, chapter 2, Deposit the beads and Install slide(s), distinguishes the aliquot transferred for deposition from remaining templated beads. The selected beads are deposited on the slide before it is installed in the instrument. The schematic marks this as a historical comparator. No study-specific guide revision, chamber type or loaded bead amount is assigned. [Applied Biosystems instrument guide](https://tools.thermofisher.com/content/sfs/manuals/4442357A.pdf#page=24)

The SOLiD 3 Plus guide lists two ePCR primers, AmpliTaq Gold polymerase and P1 DNA beads. The conditional bead amplification now shows these distinct inputs. The historical study stocks, occupied contacts and detailed tether geometry remain open. [Applied Biosystems 4442695A, Appendix A Table 18](https://tools.thermofisher.com/content/sfs/manuals/4442695.pdf#page=90)

## Selected native restriction-enzyme archive

The original GSE21242 restriction-enzyme library for human breast sample
1, GSM531008, links SRX025115 / SRR063392. Official RunInfo records an
AB SOLiD System run with layout PAIRED, 26,808,224 spots and 1,340,411,200
bases, averaging 50 deposited bases per spot. The same row records zero
spots with mates. The defining Methods report two 25-base color-space
tags from the same bead. The archive fields do not establish how those
tags were represented within each deposit spot or their occupied primer
contacts. The later GSE32647 adaptation remains a separate source. No
reads were sampled.
[Defining paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892098/)
[Original study GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21242)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP003182)

## EcoP15I mate-pair handoff

The 2010 Methods specify the T30B internal adaptor before circular
molecules are cut with EcoP15I, then Klenow repair before P1ds/P2ds
attachment. The graph starts with the duplex interior of the released
mate pair. It shows the two genomic tags on either side of T30B and
preserves the unassigned raw cut ends until the repair step. The early
Applied Biosystems application note confirms the mate-tag organization and
the repair step in its reference workflow. The study's exact SOLiD kit
revision, T30B order and occupied primer contacts remain open.
[Edwards et al., Paired-end library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892098/) · [Applied Biosystems application note, Figures 1 and 2](https://documents.thermofisher.com/TFS-Assets/LSG/Application-Notes/cms_057555.pdf)
