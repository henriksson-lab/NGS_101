# DNase-seq (Boyle 2008)

Boyle et al. (2008), High-Resolution Mapping and Characterization of Open Chromatin across the Genome. DOI: https://doi.org/10.1016/j.cell.2007.12.014

This entry represents the explicitly described Solexa/Illumina branch in the 2008 paper. The paper also sequences DNase tags on 454 and includes a different DNase-chip array branch; those preparations are not merged into the Solexa graph.

## Sources and scope

🟢 Associated accepted author manuscript, PMC2669738, identity text lines1003–1006; Results initial library paragraph; Experimental Procedures / DNase Sample Preparation (line1303) and High-Throughput Sequencing and Data Analysis (1307–1309). The full article links a 9.2 MB supplemental PDF, whose generic fetch returned the PMC “Preparing to download” gate. That relevant original is uninspected, not absent.

🟢 The final Cell article, printed p. 320 (PDF p. 10), independently confirms all seven Solexa oligos, the printed terminal modifications, the linker I–MmeI–streptavidin–linker II order, PCR/PAGE, and the 20 bp Illumina tags. It points to Supplemental Experimental Procedures. The available author copy contains the main article only. [Version of record](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)

## Verbatim oligos from DNase Sample Preparation

All sequences are written 5′→3′ as in the original; modifications belong to the particular oligo. Their original linker names are retained.

- 🟢 Linker I top: 5′ Bio-ACAGGTTCAGAGTTCTACAGTCCGAC.
- 🟢 Linker I bottom: 5′ P-GTCGGACTGTAGAACTCTGAAC.
- 🟢 Linker II top: 5′ P-TCGTATGCCGTCTTCTGCTTG.
- 🟢 Linker II bottom: 5′ CAAGCAGAAGACGGCATACGANN.
- 🟢 PCR primer: 5′ CAAGCAGAAGACGGCATACGA.
- 🟢 PCR primer: 5′ AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA.
- 🟢 Sequencing primer: 5′ CCACCGACAGGTTCAGAGTTCTACAGTCCGAC.

The terminal NN in linker II is a degenerate ligation end, not an asserted UMI, index or barcode. The sequencing primer differs from the PCR primer: the latter does not include the final C of linker I. Copying that remaining C is a candidate extension relation, not a fully validated final-library assembly.

## Preparation and readout

1. 🟢 Digest intact primary human CD4+ T-cell nuclei with DNase I. The accessible main text does not itself resolve the source-local nuclease titration, end polishing or exact substrate-end distribution; the supplement remains a relevant follow-up. No canonical repair step is inserted merely because ligation needs a compatible end.
2. 🟢 Ligate biotinylated linker I to DNase ends. Its 3′ end contains the stated MmeI recognition site. A model can compute linker oligo pairing, but pairing alone does not establish the actual genomic-end ligation geometry.
3. 🟢 Digest with MmeI, then enrich DNase ends on streptavidin beads. Cleaved unbound genomic DNA stays in the reaction after digestion and is physically separated only at capture/washing. MmeI offsets and exact tag-end geometry remain deferred pending the chemistry supplement/original enzyme conditions.
4. 🟢 Ligate linker II, then amplify with the printed linker-specific primers and PAGE-purify. The partial model does not invent bead-release conditions, cycler settings or an N-window identifier meaning.
5. 🟢 Sequence with the printed linker-I primer; the analysis reports 20 bp Illumina tags used for alignment. Raw Solexa cycle counts are unresolved. The 454 ~108 bp data constitute another readout branch, not a second read of each Illumina molecule.
6. 🟢 Uniquely align and collapse reads sharing a 5′ start on the same strand. This is computational duplicate filtering after sequence acquisition; no UMI or molecular pre-sequencing discard is implied.

## Modelling and source boundaries

🟡 Exact oligo strings and computed linker-overlap states are owned locally; the complete PCR/readout topology is unassembled. Adapter input states retain their original biotin/phosphate modifications. A valid primer landing proves a supplied sequence relation, not that an unread supplement establishes all joining substrates, enzyme behavior or amplification conditions. Source caveats remain on the preview.

The author manuscript and printed main-text primers are source-positive. Complete VOR/supplement review, primary preparation details and the 454 branch remain deferred. No missing-information claim has passed the independent two-reader gate.

## Lineage

The introduction cites Crawford et al. (2006), DOI 10.1101/gr.4074106, as earlier DNase-seq using MPSS, and refCrawford2006a for DNase-chip. These establish historical relationships at assay scope; the Solexa MmeI/linker recipe must not be imported from the different MPSS or sonication/array branches without specific original evidence.


## Public-page hold adjudication, 2026-10-30

**Hold: required source scope remains unreviewed.** The actual normal graph still
reports `authoritative source item 'unreviewed_original' is not accounted for`.
Its requiredness and coverage are unchanged. Source-exact oligos and local
pairing checks do not cover the relevant original chemistry supplement.

The only validated local original in this pass is the associated accepted
manuscript, [PMC2669738](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669738/),
external `j.cell.2007.12.014_PMC2669738.html(.txt)`. Its own header at text1003–1006
says “Author manuscript” and separately cites the final Cell2008 publication;
complete accepted/final-version equivalence is not asserted. Experimental
Procedures1303 prints the seven modified oligos and Solexa
linkerI→MmeI→streptavidin→linkerII→PCR/PAGE order; readout1309 reports20bp
Illumina tags. The454 and array branches remain separate. The degenerate
linkerII NN end is not assigned UMI or sample-index meaning.

The actual linked [NIHMS106456 supplemental PDF](https://pmc.ncbi.nlm.nih.gov/articles/instance/2669738/bin/NIHMS106456-supplement-supplemental.pdf)
has only a manual “Preparing-to-download” manifest row and no validated local
body. Nuclei preparation/titration, DNase-end preparation, MmeI end/offset
geometry and intervening workup/ligation conditions remain source-review
obligations. This is an unreviewed/unavailable original, **not** evidence those
details are absent from the publication. No new source was fetched or
substituted in this pass.

Mandatory scraper: `/tmp/unlinked-dnase7-scraper.log`; relevant main-text orders
and modifications were checked. Nine preflight source/guard checks passed;
chemistry7steps/4localpairingrelations/8unresolved/0contradictory. These results
validate only the stated local relations and intentional publication hold, not
a finished preparation. No code or graph gate was changed; no tests repeated
for this documentation-only adjudication.


## Published version recheck, 2026-12-03

The final Cell Methods support the preview's current sequence and operation claims. Publisher supplemental routes and the linked NIHMS106456 PDF did not supply a readable supplement in this pass. The source item blocking publication remains active. Detailed nuclei preparation, DNase-end conditioning, complete linker junctions, and reaction workups remain source review obligations.

The private preview now shows two pairing references derived from the
sequences on printed p. 320. The forward primer has a 21-base terminal
match on the linker I bottom strand, with one linker base beyond the
primer's 3′ end. The reverse primer matches the linker II top strand
throughout. These references assume retention of the printed strands.
The actual PCR input, full amplicon and sequencing-primer placement
remain unresolved. [Cell Experimental Procedures](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)

The earlier Crawford MPSS Methods use a different biotinylated linker with
the same terminal MmeI recognition motif. Its finishing workflow uses MPSS
and provides no authority for the Solexa oligos. The private page now shows
a conditional downstream cut-end reference from Boyle's printed linker I
site and MmeI's nominal 20/18 offsets. It leaves tag bases and the actual
genomic junction unassigned.
[MPSS predecessor](https://doi.org/10.1101/gr.4074106)
[MmeI recognition and cut positions](https://www.neb.com/en/products/r0637-mmei)

The captured tag now carries the nominal 20/18 MmeI stagger into linker II ligation. The published linker II has a 3′ NN on its opposite strand, compatible with the selected two-base genomic overhang. The later DNase protocol corroborates this end class in Figure 2 and steps 29–34. Its linker I bottom-strand modifications differ, so its workup does not establish which bonds were sealed in the 2008 experiment. [Later DNase protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC3627383/)

## Conditional Solexa amplicon and sequencing primer

The published experimental procedures on p. 320 give both PCR primers
and the longer linker I sequencing primer. In the conditional copy of
the paired linker strands, PCR extension adds the one remaining C
from linker I after the printed forward primer. The reverse primer
accounts for the opposite linker-derived end. With the nominal MmeI
offsets already used for the captured tag, the constructed example
places the exact full sequencing-primer site immediately before the
DNase-adjacent genomic tag. The private graph carries that example
through the reported PAGE purification. Actual junctions and products
remain conditional on the original end preparation.
[Published Cell experimental procedures](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)

The linked NIHMS106456 PDF and the publisher supplement routes still
returned no inspectable document in this pass. The original source
item remains open. No reads were sampled.
[Linked NIHMS supplement](https://pmc.ncbi.nlm.nih.gov/articles/instance/2669738/bin/NIHMS106456-supplement-supplemental.pdf)


## Ordered copy reference

The private preview now derives both strands of the conditional amplicon from the printed linker and primer sequences. The reference starts with a continuous linker II–tag–linker I strand and assumes the nominal MmeI stagger. The variable linker II dinucleotide occupies the two staggered tag positions in that reference. The forward primer has a 21-base contact on the printed 22-base linker I bottom strand, leaving one C to be added during copying. The reverse primer then pairs on the copied linker II core, and extension gives the complementary library strand. The full sequencing primer still lands immediately before the tag.

This copy route checks the sequence relation under the stated continuity assumption. The historical junctions and actual first-cycle geometry still require the [original supplement](https://pmc.ncbi.nlm.nih.gov/articles/instance/2669738/bin/NIHMS106456-supplement-supplemental.pdf). The original PDF and publisher attachment route remained unreadable in this pass. No sequencing files were sampled.

### MmeI cleavage before capture

The [published Cell Methods, p. 320](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10) place MmeI digestion before streptavidin enrichment. The private schematic now shows the same nominal staggered tag end at both stages. The untagged cleavage products remain in the digest mixture until the physical enrichment. The initial linker I input view also retains the distinct DNase-derived substrate and linker inventory. The original source details of genomic end preparation and the sealed linker junctions remain unresolved.

### Biotin-bearing linker through MmeI cleavage

The source linker I order puts biotin on the strand that carries the
terminal MmeI recognition sequence. The selected cut-end drawing now
retains that whole linker, including the biotin, through the
streptavidin handoff. The genomic junction and nominal MmeI stagger
remain conditional. [Defining Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669738/)

The linker II ligation output now shows the same conditional strand used
in the PCR reference and marks both linker junctions. The tag bases and
native bond occupancy remain open. The version of record confirms the
linker orders and reaction order. The original methods supplement is
still unreadable through the publisher routes checked in this pass.
[Published Experimental Procedures](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)

## DNase offset before linker I

The Results describe staggered DNase I cuts and point to Figure S11 for their analysis. One conditional drawing shows three unpaired positions to illustrate a stagger. The study's non-hypersensitive-region estimate describes a population, so the model leaves the native overhang polarity, endpoint distribution and preparation for linker I unresolved. The Cell contents list summarizes the supplement as figures, tables and references. Figure S11 and the rest of the supplement remained unreadable at the associated manuscript, publisher and CDN routes tested here. [Published Results and supplement listing](https://boylelab.org/pubs/Cell_2008_Boyle.pdf)

The published Cell experimental procedures place the MmeI site at the
3′ end of linker I and place MmeI digestion after ligation and before
streptavidin capture. The private workflow now shows the site in the
conditional intact-DNA precursor as well as in the retained cut-end
view. The reference assumes direct adjacency to genomic DNA and does
not establish the native linker-genome junction. The Cell and PMC
attachment routes did not yield the original supplement on recheck.
No reads were sampled.

[Published article](https://www.cell.com/article/S0092867407016133/pdf#page=10)

Published Experimental Procedures, Cell p. 320, report PAGE purification
of the PCR products before sequencing. The workflow now follows the
selected PAGE material into recovery and no longer treats the gel
selection as an eluate. The gel interval and extraction method
remain unresolved.

The official GEO series GSE8486 identifies GSM252783 as the Solexa-treated
CD4+ preparation, separate from the 454 sample GSM252271 and the array
samples. The exact sample page and alternate Europe PMC supplemental
export did not yield new source detail. No sequencing reads were sampled.

[Official GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8486)

🟢 Cell p. 320 names the linker-I sequencing primer. The acquisition declaration checks its pairing on the same conditional amplicon shown in the schematic; exact native preparation and raw cycles remain unresolved.

## Solexa sample and cited method scope

The original [GEO GSM252783 sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM252783)
names the selected human CD4+ Solexa material, platform GPL6314, and links
GSE8486. Its extraction protocol cites Crawford 2006a, 2004 and 2006b.
[Crawford et al. 2006b, MPSS Methods](https://doi.org/10.1101/gr.4074106)
uses a different biotinylated MmeI linker and a blunt-end attachment in
that route. That document provides no basis to assign a filled-in end
to the later Solexa input. Boyle’s Methods assign the
[Crawford et al. 2006a](https://doi.org/10.1038/nmeth888) route to the
separate DNase-chip branch. Crawford 2004 plasmid cloning remains
deferred. The exact NIHMS106456 supplement and original Solexa
ligation substrate remain open. No reads were sampled, and the
sample metadata does not establish a raw read cycle count.

### Checkpoint 4020 source follow-up

The cited 2004 Crawford original describes cloning DNase hypersensitive sites into a separate library. Its endpoint supplies no native Boyle Solexa contacts. The defining article independently identifies 20-base Solexa tags as the input to MUMmer alignment and uses unique genomic positions for analysis. The graph records that processing scope while leaving instrument cycles open. Official PMC Cloud lists no objects for the Boyle article; NIHMS106456 remains inaccessible. [Crawford 2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC327130/) [Boyle published article](https://boylelab.org/pubs/Cell_2008_Boyle.pdf)

The conditional linker II ligation product now displays the retained complementary linker I and linker II intervals aligned to the copied strand. Pairing is computed from the printed source stocks. The other continuous backbone and linkage at the original genomic end remain open. The publisher attachment URL tested here did not return the original supplemental PDF. [Boyle et al., p. 320](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)


The PAGE-selected library now carries a separate handoff to the CD4+ Solexa acquisition specified for GSM252783. Exact loading and the supplemental attachment remain unresolved. [GEO sample GSM252783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM252783)

The private Solexa primer view follows the conditional PCR duplex through
PAGE selection, recovery and loading. It uses the primer order printed
in the Experimental Procedures. The source supplement and exact
instrument cycles remain open.
[Boyle et al., Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669738/)

The selected GEO sample record has no supplementary file or direct
SRA link. No sequencing reads were examined.
[GEO GSM252783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM252783)

### Recovered Supplemental Figure S11

The publisher supplement shows a staggered 3′ end from DNase I
digestion and T4 DNA polymerase removing the overhang before linker
addition. The diagram shows the blunt class and the printed linker I
face. Individual offsets, phosphate states and complete sealed
junctions remain unassigned.
[Cell Supplemental Data](https://ars.els-cdn.com/content/image/1-s2.0-S0092867407016133-mmc1.pdf)

The linker-I ligation output now reuses the incoming trimmed duplex and
the printed linker strands. The reference marks the predicted junction
immediately after the terminal MmeI site. This placement follows from
the blunt faces. The native sealing state and the terminal phosphate
states remain open.
[Boyle published article, p. 320](https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10)

The conditional PCR route checks the forward primer against the retained
linker-I tract, carries the first daughter into the reverse-primer
reaction and checks both contacts on the resulting duplex. The founding
strand remains in the PCR mixture. Native sealing, the initiating
strand in the original preparation and the Solexa cycle count remain
open.

The later Song and Crawford protocol explicitly describes modifications
to the Boyle workflow. Its linker-I bottom strand has a 3′ amino
modification and its post-ligation alkali wash removes the
nonbiotinylated strand. Those changes do not establish which strand
entered PCR in 2008. [Song and Crawford, Related Information, Linkers and primers, and step 34](https://pmc.ncbi.nlm.nih.gov/articles/PMC3627383/)

The private schematic now derives its conditional Solexa amplicon
directly from the linker-bearing strand retained in the reaction graph.
The product, PAGE-recovered DNA and sequencing-primer placement use
that same sequence model. Figure S11 supports the end-trimming stage,
while the native linker junctions and acquired cycle allocation remain
open.


### Archive and source scope at checkpoint 13440

The [GSM252783 text record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM252783&targ=self&form=text&view=quick) has no sample-level supplementary file or SRA relation. [GSE8486](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8486) lists a combined GFF/PAIR archive. The defining article specifies 20-base Solexa alignment tags. No exact instrument cycle mask was established and no reads were sampled.

## Nominal MmeI cut and the reported alignment tag

The publisher supplement's Figure S11 supports the representative
blunt end after T4 DNA polymerase trimming. The displayed linker I
positions the nominal MmeI cuts 20 and 18 bases from the recognition
sequence, leaving a two-base 3′ overhang. The manufacturer's cleavage
note also permits a shift by one base in either direction. The 20-base
genomic alignment tag reported for Solexa is a separate analytical
length. The original acquisition cycles and native linker sealing states
remain open. [Published supplemental data](https://ars.els-cdn.com/content/image/1-s2.0-S0092867407016133-mmc1.pdf),
[MmeI cleavage positions](https://www.neb.com/en-fr/faqs/is-mmei-cutting-exact-or-is-the-spacing-variable)


### Disabled-protocol re-enable pass, 2026-12-20

The [Crawford et al. 2006b Methods](https://doi.org/10.1101/gr.4074106) were re-read from the PMC article page (PMC1356136). Nuclei were prepared and digested "as previously described (Crawford et al. 2004)"; the brief restatement gives NP40 lysis, DNase I titration for 10 min, EDTA stop, embedding in InCert agarose, LIDS washes, in-gel T4 DNA polymerase blunting, melting and phenol extraction. A blunt biotinylated MmeI linker was then ligated and MmeI left a 2-base overhang for an NN linker. Together with Boyle Supplemental Figure S11, this supports the drawn T4-blunted end and the two linker contacts as inferred geometry. The Solexa sample record GSM252783 delegates nuclei preparation and DNase digestion to Crawford 2006a, 2004 and 2006b. [Crawford 2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC327130/) has so far been checked only at abstract level. [Crawford 2006a](https://pmc.ncbi.nlm.nih.gov/articles/PMC2698431/) has not been read. Neither is in the PMC open-access bucket, and the PMC host is in fetcher cool-down, so the nuclei-preparation and DNase-digestion step stays open and the protocol stays disabled. Both now have fetch rows in `catalogue/extra_sources.tsv`.

The GSM252783 data table reports counts of 20-base tag sequences. No reviewed record gives the instrument cycle count, so the Solexa run-assignment hold is recorded as not applicable and the cycle count remains a stated read limitation. The page now shows the workflow before the sequencing readout and adds the completeness marker only when the graph is publishable.

