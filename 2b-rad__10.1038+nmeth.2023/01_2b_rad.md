# 2b-RAD: published SOLiD/AlfI scope

Wang, Meyer, McKay and Matz2012, *2b-RAD: a simple and flexible method for genome-wide genotyping*, DOI10.1038/nmeth.2023.

## Original evidence

🟢 One published original read: SupplementaryFile MOESM591, title/DOI verified. Selected scopes: Table6 actual SOLiD/AlfI libraries; Table8 imperfect RTR enrichment; Table10 lines528–580 and originalp11 rendered; DetailedProtocol848–1029; Appendix1031–1067. Mandatory scraper found87 candidates in this SI; relevant oligos were checked against the actual text/table. Defining main DOI route found no open full original; softwareZIP is not treated as chemical evidence. At that time this was a private incomplete model; see the 2026-12-20 review below. It is not a missing-information audit.

## Oligos and noncanonical cap

🟢 AlfI long adapters are `CTCTCTATGGGCAGTCGGTGATNN` and `CTGCTGTACGGCCAAGGCGAANN`. Their terminalNN is the two-base **3′ cohesive-end** family, **not a UMI**. The ligation geometry now explicitly preserves each reported long-strand body and3′NN end via the neutral end constructor; this partial known end does not assemble the short cap, genomic junction or full sealed duplex. BsaXI NNN and RTR NNG are separate source branches. Table8 reports55.6% target specificity for selective adapters; the graph does not predict perfect restriction/ligation specificity or represent all non-target DNA as discarded.

🟢 Table10 short1 is written `3'-(invT)ACCCGTCAGCCACTA-5'`; short2 `3'-(invT)GCCGGTTCCGCTT-5'`. Reversing only the ordinary cores gives `ATCACCGACTGCCCA` and `TTCGCCTTGGCCG`, respectively. Each is followed by **one invertedT nucleotide cap**, making16 and14 nucleotide residues. Appendix writes `5'-ATCACCGACTGCCCAT(invT)-3'` and `5'-TTCGCCTTGGCCGT(invT)-3'`. Its postfix notation may annotate the terminalT or indicate addition; **full chemical equivalence and applicability to the Table10 form are unreviewed**. The model chooses the Table10 inventory of ordinary15/13nt cores plus one invertedT nucleotide, preserving both raw source forms. It does not add an invented extraT or erase the inverted base. Exact cap bond, polarity and placement remain unassembled; the selected Table10 class has blocked extendability and is not drawn as ordinary3′OH DNA. This source-form ambiguity is not asserted to be a publication error.

🟢 DetailedProtocol calls the four-primer mixture sld-p5/sld-p6 plus sld-p3/sld-p4; Appendix names them sld-5/6 and3/4. The selected complete primers are:

- sld-3: `CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT`
- sld-4: `CTGCCCCGGGTTCCTCATTCTCT[bc]CTGCTGTACGGCCAAGGCG`
- sld-5: `CCACTACGCCTCCGCTTTCCTCTCTATG`
- sld-6: `CTGCCCCGGGTTCCTCATTCT`

Table10 separately lists sld-p1/p2 as the shorter adapter-body primers. This is a source naming/set scope distinction, not an asserted erratum. Appendix/Table10 permit6–10nt sample barcodes; the study used6nt. The model represents an unassigned6nt sample-index family and does not instantiate a barcode or infer barcode acquisition cycles. It is not a UMI. The strict source matcher cannot instantiate the width of generic `[bc]`/`(bc)`. The coordinator independently checked the whole Table10/Appendix prefix, suffix and actual-study6nt width and authorized one narrowly documented p4-family source-transcription exemption. All five other exact source strands remain checked; capped short-strand bond geometry is deliberately unassembled. No source text or chemistry was altered, and this independent selected-source transcription review is not a missing-information audit.

## Source operation order and fractions

🟢 Prepare1µg intactDNA in4µl, add2µl bufferR/SAM/AlfI master mix,37°C1h, then65°C20min and ice. Split1µl for digest gelQC; the retained5µl goes to ligation. Independently combine the long and capped short oligos for each4µM adapter stock. The graph checks the ordinary short core against the matching interval of its long strand and shows the long strand’s 3′ NN end. The short strand label retains the inverted dT beyond the displayed core, whose placement remains open. Add20µl ligationmix to the5µl digest,16°C1h forAlfI, then hold onice. The source warns not to expose ligated material above65°C beforePCR. No cleanup occurs merely because restriction digestion produces short tags: flanking/uncutDNA and all reaction companions remain physical material.

🟢 Allocate4µl ligation to20µl testPCR and20µl to100µl preparatoryPCR; the unallocated physical remainder has unresolved fate. The testPCR's four5µl samples at6/8/10/12cycles go to analytical gels. Its products are not mixed into the productionPCR. Source Phusion four-primer PCR uses the minimum cycle count yielding a visible~130bp product, not a universal12cycle rule. Native templates, cap-bearing strands, unextended primers and PCR remnants are not assumed absent from the PCR mixture.

🟢 Load the entire prepPCR on2%gel and recover~130bp band while avoiding high-molecular-weight material and≤90bp dimers. The selected water-elution branch adds40µl water to the gel slice, spins2min, holds4°C overnight and transfers~50µl eluent next day to a new tube. Gel material is physically separated at collection. Commercial gel extraction is an explicit alternative, not the chosen route. Table6 verifies actual SOLiD/AlfI acquisition; exact run cycles/bead enrichment/read-primer geometry remain unreviewed.

## Conditional reference and boundaries

🟡 The optional two-sided-cut helper requires explicit complementary top/bottomDNA and **four caller-supplied cut coordinates** in each strand's5′→3′coordinate system. It returns left/tag/right fragments for both strands and retains the complete nucleotide inventory. The reference is inferred by default and rejects coordinate choices whose selected central strands have no shared duplex interval after mapping the bottom coordinates onto the top axis. It is a selected cleavage reference, not an AlfI recognition/offset/tag-length predictor. Finite test strings are illustrative inferred references, not a published genome sequence or evidence for cleavage yield. Native genomic bases, digestion fragments, PCR copies and reported genotype calls remain separate.

The model covers the source-known SOLiD/AlfI route while complete cap, ligation, PCR and acquisition geometry is unresolved. The recovered version of record describes two PCR stages separated by gel recovery and reports 35-base reads in the filtering analysis under SRP008452. The private graph follows the differently organized detailed AlfI supplement. SRA SRR374361 identifies the selected Ler-1 AlfI SOLiD 3.0 library. It has one forward application read per spot, with a fixed deposited length of 50 bases. The difference from the paper’s reported 35-base filtering input leaves the original instrument cycles and prior processing open. Adapter cap topology and occupied contacts remain unresolved. No reads were sampled.
[Official SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR374361&rettype=full&retmode=xml)

The published reference-based analysis aligns the SOLiD read to
reference AlfI sites in color space after filtering. The library diagram
shows physical DNA bases. It leaves individual instrument color calls
unassigned. [Published Online Methods](https://webdoc.agsci.colostate.edu/mckaylab/publications/wang_etal_2012.pdf#page=4)
[Version of record, Online Methods](https://webdoc.agsci.colostate.edu/mckaylab/publications/wang_etal_2012.pdf#page=4)

## Scoped verification

The16 focused checks pass, including strand conservation, overlapping duplex support, cap inventory/blocking and separate analytical/preparative fates. Source guard checks five complete literal source strands, with one independently authorized unassigned p4-family macro exemption and two capped strands left without invented full canonical geometry. Chemistry13unresolved/0contradictory; source-review schema validates. The transferred, source-ready eluate is a library endpoint, while its complete molecular/run geometry remains unresolved. This verification is an implementation review, not a full-source or missing-information audit.

The AlfI cleavage diagram supplies the central tag register. The private
preview shows the 32 paired bases and one 3′ dinucleotide at each end.
It keeps the genomic bases at those overhangs symbolic and shows the
paired adapter stocks with their source-defined 3′ cohesive pools.
Actual sealed products and inverted cap chemistry remain open.
[Thermo Scientific AlfI cleavage diagram](https://tools.thermofisher.com/content/sfs/manuals/MAN0012346_AlfI_2_UuL_50U_UG.pdf#page=1)
## sld-3 register on the reported adapter 1 short core

The published oligo appendix and detailed SOLiD PCR protocol
identify sld-3 as a member of the four-primer pool. Its terminal
15 bases pair to the entire ordinary DNA core of anti-sld-ada1.
The isolated adapter-core view places the primer’s 3′ end at
the template’s 5′ terminus. That short core ends at the contact
and supplies no subsequent bases for extension. The productive
PCR precursor still requires the source-supported sealed or copied
template, including the genomic insert and opposite primer contact.
[Published supplement, detailed protocol and oligo appendix](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.2023/MediaObjects/41592_2012_BFnmeth2023_MOESM591_ESM.pdf)


### Checkpoint 4360

The supplemental procedure declares the transferred eluate ready for sequencing. The preview carries it into the documented Ler-1 SOLiD handoff while leaving the exact adapter and read geometry unresolved.

## Differences between the two SOLiD PCR descriptions

The published Online Methods place a 76-bp gel recovery between the first SOLiD PCR and the barcode PCR. The detailed SOLiD AlfI supplement instead describes a separate diagnostic cycle check, four-primer preparative PCR and recovery of a band near 130 bp. The graph follows the detailed AlfI preparation. The exact sample mapping between the two descriptions remains open. [Published Wang et al. Online Methods](https://webdoc.agsci.colostate.edu/mckaylab/publications/wang_etal_2012.pdf)

## AlfI tag interval through final recovery

The selected AlfI duplex interior stays visible through both PCR branches
and through the preparative gel selection, elution and SOLiD handoff.
The view leaves the complete primer-derived arms, occupied cap bonds
and study index member open.

### Inferred molecular continuity

🟡 The selected compatible NN adaptor and tag can seal the Adapter 1 long-strand 3′ hydroxyl to the tag 5′ phosphate. The inferred copy is retained through the analytical/production split. Native cap and reciprocal seal, exact PCR branch mapping and SOLiD run mask remain open. The matched archive cannot identify cap chemistry or which PCR preparation was used.

### Opposed long-strand ligation in the Ler-1 route

Supplementary Table 6 identifies the Ler-1 AlfI library as Arabidopsis
thaliana. Table 10 and the detailed appendix give two adapter stocks with
3′ NN ends. The selected drawing shows one complementary member from
each stock with the long strand sealed to the tag's opposite 5′ end.
Both original tag strands and their 3′ dinucleotides remain present.
The capped short cores retain their local pairing. The complementary
short-strand seals, inverted-dT bonds, actual NN members, correspondence
between the two published amplification descriptions and instrument
read mask remain open. No reads were sampled.
[Published article](https://webdoc.agsci.colostate.edu/mckaylab/publications/wang_etal_2012.pdf) ·
[Supplementary Methods and Table 10](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.2023/MediaObjects/41592_2012_BFnmeth2023_MOESM591_ESM.pdf)

### Preparative library lineage

The compact view now follows the exact graph path from the retained AlfI
digest to the sequencing eluate. It distinguishes ligation, allocation
of the production aliquot, PCR, gel selection, elution and transfer of the
recovered liquid. The diagnostic PCR informs the preparative reaction
through the cycle choice and remains a separate analytical path. The gel
condition and the fates of the excluded regions are in the full workflow.
The selected route follows the SOLiD supplement’s preparation and
purification sections. Native adapter contacts and the exact instrument
program remain open.

The ligation-ready view marks the two intended contacts for the
representative Ler-1 tag. Adapter 1 pairs with the bottom strand's
3′ dinucleotide while its long strand can join the top 5′ end. Adapter
2 pairs with the opposite dinucleotide. The actual NN member and cap
bonds are unresolved. Supplementary Table 10 and the detailed
amplification section place the six-base sample barcode inside the
sld-4 primer arm; the barcode stays visible in the selected gel product.
SRR374361 declares a single forward application read. Its fixed
50-base stored length does not assign a separate barcode read or explain
the 35-base analysis span.
[Supplementary Methods and Table 10](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.2023/MediaObjects/41592_2012_BFnmeth2023_MOESM591_ESM.pdf)
[Selected run](https://www.ncbi.nlm.nih.gov/sra/SRR374361)

## Short-adapter cap and first PCR contact

Supplementary Table 10 and Appendix 1 write each short strand in
opposite directions. Both specify a terminal inverted dT at the 3′ end.
The local sld-4 3′ footprint pairs to eleven ordinary bases on the
represented Adapter 2 short strand. Two template bases remain toward its
5′ end. Extension into the tag depends on the short strand's unassigned
seal. At the opposite end, sld-3 pairs through the 5′ boundary of the
isolated Adapter 1 short core. This comparison checks its contact
without asserting a continuous extension path.
[Published supplementary material, pp. 11 and 18](https://doi.org/10.1038/nmeth.2023)

## Source review and publication readiness (2026-12-20)

🟢 Both published accounts were already read: the version of record (author
laboratory mirror, Online Methods) and Supplementary File MOESM591 (detailed
SOLiD AlfI protocol, Table 10 and Appendix 1). Their different PCR
organizations stay declared as a source discrepancy on the page. The graph
follows the detailed AlfI preparation.

🟢 Standard vendor chemistry (2026-12-20 user decision): the Applied
Biosystems *SOLiD 4 System Library Preparation Guide* (PN 4445673B, Appendix
D; cached as a vendor original in another protocol's source folder) prints the
P1 Adaptor `CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT` (identical to sld-3),
Library PCR Primer 1 `CCACTACGCCTCCGCTTTCCTCTCTATG` (sld-5), Library PCR
Primer 2 `CTGCCCCGGGTTCCTCATTCT` (sld-6) and multiplex P2 adaptors made of P2,
a barcode and the internal adaptor ending `CTGCTGTACGGCCAAGGCG` (the sld-4
layout). The guide states that the P1 3′ region is needed for the sequencing
primer and that the internal adaptor is used to sequence the barcode. 🟡 The
page therefore states, as an inference, that the forward SOLiD read is primed
at the 3′ end of P1 and reads into the AlfI tag. The study used SOLiD System
3.0; no exact historical manual revision is required for these standard
components.

🟡 Still open and labelled on the page: inverted-dT cap bonds and short-strand
seals, occupied PCR contacts, sample mapping between the two PCR
descriptions, the barcode member, any barcode read and the instrument cycle
count (35-base analysis versus 50-base deposit, declared as a discrepancy).

Both source items are covered and the selected Ler-1 AlfI graph is
publishable. No reads were sampled.
