# PAR-CLIP: photoactivatable ribonucleoside crosslinking

Hafner et al., *Cell* (2010), [doi:10.1016/j.cell.2010.03.009](https://doi.org/10.1016/j.cell.2010.03.009).

This is a bounded first source pass. The local graph now continues from the selected 4SU crosslink/recovery front end into the explicitly cited small-RNA RT/PCR DNA-library route. Exact inherited reagent variants and whole occupied strands remain unassigned. Source availability and remaining linked sources are recorded in `catalogue/source_reviews/par-clip__10.1016+j.cell.2010.03.009.json`; no missing-disclosure claim is accepted.

## Sources inspected

- Defining article `j.cell.2010.03.009_PMC2861495.xml.txt`: Summary 59–61; Introduction 71–79; Results 101–103 (T→C controls); Discussion 179–189 (mutation interpretation and 6SG); Methods PAR-CLIP 201–205; library-predecessor citation 365–367.
- The defining chemistry supplement `NIHMS195398-supplement-Supplement.doc` and Supplementary Tables S1–S7 are actual linked originals, but the standard fetcher could not retrieve them. Their manifest gives each gated URL. Their contents were not inspected; tables were not judged irrelevant from filenames.
- Directly cited predecessor Hafner et al., *Methods* (2008), [doi:10.1016/j.ymeth.2007.09.009](https://doi.org/10.1016/j.ymeth.2007.09.009), `doi_10.1016+j.ymeth.2007.09.009/j.ymeth.2007.09.009_PMC2847350.html.txt`: overview 1143–1163; platform-specific Solexa oligos 1352–1399; 3′ ligation 1402–1430; 5′ ligation 1439–1463; RT/hydrolysis/PCR 1470–1504. Its explicit alternatives are retained as alternatives; the missing PAR-CLIP supplement is not silently replaced.

The complete PAR-CLIP bundle scraper returned zero sequence hits. The predecessor bundle scraper found 16, and the Solexa-specific hits were checked in the original table. Zero hits in the incomplete defining bundle establish no absence.

## Defining chemistry

🟢 Live cultured cells incorporate 4-thiouridine, followed by 365 nm UV irradiation. Isolated crosslinked RNA yields enriched T→C changes in sequenced cDNA. The original also explores 6-thioguanosine, with G→A changes and lower crosslink efficiency; the local graph scopes the principal 4SU route only.

The mutation is a sequencing signature, not a declaration that irradiation physically converts every RNA U into C. The original observes background changes in non-crosslinked material and context-dependent variation; the graph therefore does not rewrite the RNA sequence or assume complete modification/crosslink occupancy. The source recommends interpreting conversion enrichment across read clusters rather than replacing high read counts with an assertion of binding.

## Original preparation order

1. 🟢 Grow FLAG/HA-tagged RBP-expressing HEK293 cells overnight with 100 µM 4SU; irradiate live cells at 365 nm.
2. 🟢 Lyse with NP40, digest with RNase T1, immunoprecipitate with anti-FLAG/Protein G Dynabeads, then digest again on beads.
3. 🟢 Calf intestinal alkaline phosphatase dephosphorylates the RNA; PNK with radioactive ATP labels it. The compact graph records these operations without claiming nucleotide-resolution labeling occupancy.
4. 🟢 SDS-PAGE, electroelution, proteinase K digestion, acidic phenol/chloroform and ethanol precipitation recover RNA. The graph preserves the biological-RNA provenance and explicitly accounts for IP flow-through.
5. 🟢 The article says the recovered RNA was converted to cDNA “as described” by Hafner 2008 and Solexa sequenced. The 2008 platform-specific library uses preadenylated blocked DNA 3′ adapter, RNA 5′ adapter, RT, RNA hydrolysis and PCR. Applicability of every detailed alternative to each PAR-CLIP instance remains deferred until the defining supplement is read.

## Predecessor Solexa inventory: supporting source, not substituted PAR-CLIP constants

🟢 Hafner 2008's platform-specific table prints:

| Component | Verbatim sequence |
|---|---|
| 3′ adapter | `AppTCGTATGCCGTCTTCTGCTTG-L` |
| 5′ adapter | `rGrUrUrCrArGrArGrUrUrCrUrArCrArGrUrCrCrGrArCrGrArUrC` |
| PCR 5′ primer | `AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA` |
| PCR 3′ primer | `CAAGCAGAAGACGGCATACGA` |

Its table defines `L` as a 3′-OH blocking group; Fig. 1 caption identifies an aminolinker. Its protocol permits truncated Rnl2 and the K227Q alternative for the first ligation, then Rnl1 with ATP for the second. Which alternative was used for the defining PAR-CLIP experiments is not assigned here. These historical Solexa PCR adapters are not modern P5/P7 sequences with missing tails filled from a contemporary kit.

## Reported readout, metadata and remaining model work

🟢 The original discusses 32-nt Solexa sequence segments as representative (Discussion 187), and its mutation-control example discusses 40-nt reads (Results 103). These contextual values are not promoted to one universal run length. The selected IGF2BP1 sample now shows the inferred historical Solexa library and a compatible read entry. Index acquisition and loaded primer orders remain open.

Proposed source-supported metadata: RNA; bulk cultured cells; metabolic 4SU labeling; 365 nm crosslink/IP; RNase fragmentation; ligation/RT/PCR library as an explicitly cited downstream route; Solexa sequencing; published instance. Keep `pending_source_review` until the complete molecular/readout scope is curated.

Deferred: retrieve the defining supplement and linked tables; compare its actual library choices with the 2008 alternatives; separate source-known retained/rejected gel fractions and RNA-end chemistry; build exact adapter/RT/PCR and sequencing states. No additional fetcher or challenge workaround was attempted.

## Component ancestry candidates

Explicit predecessor: Hafner 2008 (DOI above) → this PAR-CLIP directory, limited to recovered-RNA cDNA library preparation; evidence is original Methods 205 and reference 365–367. The predecessor's own sequence tables were read, but the original supplement remains unavailable and exact variant inheritance is not established. That predecessor does not yet have a registered directory.

Conceptual CLIP precedent is explicit in Introduction 71–73 (Ule 2003 and later CLIP originals); its component scope is UV crosslink/IP/RNA-fragment isolation, not adapters or photoactivatable labeling. Existing eCLIP's original also cites PAR-CLIP as an earlier CLIP improvement, but that comparative citation does not prove direct component inheritance. Similar primers establish no ancestry.

## Source-qualified DNA-library completion, 30 October 2026

Original Methods 205 explicitly says recovered RNA was converted to cDNA libraries as described by Hafner 2008 and Solexa sequenced. The public graph now declares that actual source-positive common-core path: adapter ligation, carrier-primer recovery, RNA→DNA reverse transcription, post-RT RNA hydrolysis/neutralization, DNA PCR and finishing. The sequencing terminal receives PCR-derived DNA, not recovered RNA relabelled as a library.

The original Solexa adapter/primer polymers are **inferred source-specific references by constructor**, because exact 2010 variants and defining-supplement applicability remain unresolved. They retain App/L, RNA5 sugar identity and historical PCR bodies, with no modern tail filling or arbitrary Rnl2-vs-K227Q choice. Actual control/calibrator/marker/pooling schedules and guide worked-example doses are not assigned to the 2010 experiments by default. The precursor's carrier-primer and common RT/PCR route are represented; exact occupied products, recovery and run geometry remain unassembled. No full defining/predecessor VOR equivalence is asserted; both inspected originals are author manuscripts.

The source fresh on-bead RNase T1 addition is now distinct from the lysate dose. Radioactive ATP is a contributing molecular phosphate donor, not buffer-only. The T→C read signature is not literal RNA U→C chemistry, and 32-nt representative context versus 40-nt mutation-control context is not converted into one universal run. QKI oligo controls are not fabricated as paired control lysates. Guide control/titration/marker and accessory-buffer/carryover details remain qualified, not complete measured target-study operations.

The full workflow opens by default so the cited Solexa adapter sequences are visible in their ligation steps. The diagrams mark the adapter polymers as inferred for the 2010 samples. Existing legacy selftest entry points remain; a single wrapper-free page declaration was added to the existing protocol module. No source acquisition or source-obligation exclusion occurred.

The 2026-12-03 visibility recheck compared the defining Methods “PAR-CLIP” library delegation with the predecessor Solexa adapter table and ligation sections. PMC still returns browser verification for the defining chemistry supplement, so assignments to individual 2010 experiments remain open. No public reads were analyzed.

## Recovery of amplified DNA

The selected cellular PAR-CLIP Methods delegate cDNA generation to Hafner
et al. (2008). Step 28 of that guide describes phenol/chloroform extraction
and ethanol precipitation after the production PCR. The schematic now shows
the aqueous DNA fraction from the extraction and the recovered DNA pellet
from precipitation as separate states, with the other fractions outside the
library route. Individual PAR-CLIP library settings, marker use, subsequent
marker removal, size selection and pooling remain open.
[Cited Hafner et al. library guide, PCR amplification step 28](https://pmc.ncbi.nlm.nih.gov/articles/PMC2847350/)

The cited Solexa table prints a 21-base reverse primer and its
complementary 3′ adapter body. Step 20 adds that primer during gel
elution as carrier, and steps 22–24 continue from the recovered
pellet into RT. The conditional panel checks the retained primer's
contact with the blocked adapter on a representative ligated strand.
Actual 2010 adapter stock and primer occupancy remain open.
[Cited Hafner et al. library guide](https://pmc.ncbi.nlm.nih.gov/articles/PMC2847350/)


## Sequencing boundaries for the HEK293 IGF2BP1 sample

The published Cell version of record delegates cDNA preparation to Hafner et al. 2008. The authors’ IGF2BP1 sample record specifies their Solexa adapter sets and describes gel recovery of the longer library when insertless products appear. The 2008 Solexa table prints both adapters and the two exact primer orders. A forward primer copy starts on the reverse complement of the RNA 5′ adapter and retains the other adapter. A reciprocal PCR copy pairs with that 3′ adapter’s body. The inferred duplex therefore carries the historical primer ends and preserves the 5′ adapter’s sequencing site. The study-selected preparation is the human 4SU IGF2BP1 sample. [Published article](https://courses.cs.duke.edu/cps262/compsci262/cps262/spring11/pdf/hafner.2010.pdf) · [Original sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM545206) · [Cited Solexa method](https://doi.org/10.1016/j.ymeth.2007.09.009)

The six archived libraries within SRX020777 are single-end Genome Analyzer runs and each averages 32 bases per deposited read. That archive statistic does not establish instrument cycle counts. The loaded primer remains inferred from the inherited Solexa 5′ adapter. The original chemistry supplement and tables remain in download request 19. No public reads were sampled while that source review is open.

## Unresolved-primer prose round (2026-12-20)

All adapter and primer inputs already carry bases from the cited Hafner 2008 Solexa table (3′ adapter, RNA 5′ adapter, 5′ and 3′ PCR primers, the 3′ primer also as gel-elution carrier), marked inferred for the 2010 samples. Their visible labels and the reagent inputs now name the cited component instead of a generic "unassigned". What stays open is stated at the source: the Cell Methods (JATS 205) and GEO GSM545206 cite "Solexa sequencing adapter sets" without reprinting them, and the 2010 Supplement (PMC NIHMS195398 .doc) is behind the PMC download gate, so a study-specific variant (Rnl2 truncation vs K227Q; any adapter change) cannot be checked. A Europe PMC supplementary-files request timed out on 2026-12-20.
