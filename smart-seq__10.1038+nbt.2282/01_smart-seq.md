# SMART-seq — original Tn5 branch

Ramskold et al. (2012), [doi:10.1038/nbt.2282](https://doi.org/10.1038/nbt.2282).

The selected page models the original Tn5 branch. The paper also prepares PE libraries by Covaris fragmentation, end repair, dA tailing, adapter ligation and PCR; its figure data use that route unless a legend says otherwise. That alternative route is not represented by a generic Nextera endpoint.

## Source facts and molecular scope

🟢 Methods print the CDS primer as `AAGCAGTGGTATCAACGCAGAGTACT(30)VN`. They name SMARTer II A and kit IS PCR reagents. The cited Clontech follow-on guide supports inferred local handles. The exact precommercial stock and the undisclosed TSO terminus remain unassigned.

🟢 The original Tn5 route uses approximately 5 ng amplified cDNA, 55 C tagmentation for 5 min, PB stripping and SPRI XP purification at sample:beads 1:1.6, followed by nine cycles of standard Nextera PCR. It is the modified Epicentre Nextera preparation, rather than Nextera XT.

🟢 Supplementary Table 1's opening caption explicitly says sequencing was single-end. Its Tn5 rows list 50-nt GAIIx or 40-nt MiSeq reads. The previous model overlooked that caption. Native primer sites, index members and acquired index reads remain unassigned.

🟡 Actual first-strand and template-switched cDNA are represented as single strands before amplification. Native tagmented substrates enter index PCR. Alternative end classes have unresolved recovery, because nonamplification does not establish physical removal.

## Oligos

The source CDS primer is given above; unassigned kit reagents remain named roles.

## Migration source pass (2026-10-18)

Read: PMC3467340 Methods; published Supplementary Figure 1; published Supplementary Table 1 caption and Tn5 rows. The bundle scraper was run and relevant source pointers checked. The contemporaneous Clontech manual, original Epicentre guide and alternative PE-route details remain deferred. This bounded source pass does not establish publication-wide absence or a complete review.

## Critical implementation follow-up (2026-10-18)

Retained the independent RNA template beside first-strand and switched cDNA. The PCR output includes an RNA-derived molecular population with unresolved thermal fate and later cleanup recovery; this conceptual class distinction does not assert physical isolation. Copied TSO orientation was rechecked against complement_segments: it already reverses order and complements bases while preserving UMI feature identity.

## First PCR landing

The defining Methods state that the study libraries predate the commercial
kit and identify its guide as a description of their approach. Clontech
PT5163-1 (March 2011), Box 1 and Box 2, gives the SMARTer II A handle with
five proprietary bases and the shorter IS PCR primer. The first PCR view
now shows the IS primer paired to its copied site on the single-stranded
cDNA. The unknown TSO bases and exact modifications are left unassigned.
The guide supports this local inference. Exact precommercial reagents,
the complete PCR duplex and the Epicentre indexing primers remain open.

### Transposase stripping and DNA recovery

The [original Smart-seq Methods, Construction and sequencing of Smart-Seq sequencing libraries](https://pmc.ncbi.nlm.nih.gov/articles/PMC3467340/) add PB to strip the Epicentre Nextera transposase, then use SPRI XP beads to retain the DNA. The graph shows these as separate steps. Tagged fragment classes remain together through stripping, and the molecular composition of the retained and discarded SPRI fractions remains unassigned.

The original Methods use approximately 5 ng of amplified cDNA for
Nextera library construction. The graph now follows that selected
portion into tagmentation. Any remaining cDNA and its later use are
unassigned. [Original Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3467340/)

### Matched human reference library

Published Supplementary Table 1 identifies s_7_HCT21007-UHR-1ng as a
tagmented 1 ng Universal Human Reference RNA library with 12 cDNA PCR
cycles and 50-base single-end GAIIx sequencing. GEO sample GSM967572
has the matching sample name and links to SRX160284. NCBI RunInfo reports
one run, SRR522145, with SINGLE layout and a mean read length of 50
bases. The schematic now selects this human reference sample for its
molecular and acquisition example. The exact native sequencing primer
contacts and index acquisition remain open. No reads were sampled.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM967572) ·
[NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX160284)

The commercial follow-on reference uses the same displayed switched
strand as the production graph. The reference checks how the commercial
IS primer would fit that handle. The historical reagent identity and
native primer occupancy remain open.
