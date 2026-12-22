# OTTR-seq

**Defining source:** Upton *et al.*, *PNAS* (2021), doi:10.1073/pnas.2107900118.
The published PMC article defines the active workflow. Earlier notes copied oligos
from bioRxiv v1; those sequences have been withdrawn pending verification against
published SI Table S1. The locally downloaded supplementary ZIP contains article
images, not the SI Appendix. This is an unresolved retrieval/checking obligation,
not a claim that the published oligos are absent.

## Evidence used

- 🟢 Published Methods specify ddA/ddG tailing, shrimp alkaline phosphatase,
  the primer duplex with +1T/+1C overhangs, terminating template and the two
  library branches.
- 🟢 Universal adapters use Q5 PCR (4–8 cycles); full-length adapters use
  RNase A/H treatment and omit PCR.
- 🟡 The graph selects the universal-adapter branch. Complete study adapter and index
  orders are printed only in the unretrieved SI Appendix Table S1; the published MiniSeq 75-cycle kit does not by
  itself establish the split of acquired reads and indexes.

## Positive sequence evidence

🟢 Published Figure 3B and the original Results identify R1/R2 universal adapter roles and P5-i5/P7-i7 indexing primers. The amplified library diagram shows the canonical P7 interval and the reverse complement of the canonical P5 interval in the primer-oriented strand. The complete historical primers and sample indexes remain open.

🟡 2026-12-20 unresolved-primer round: the R2 DNA primer ("complement of R2", Fig. 3B legend) is drawn as the standard Illumina TruSeq Read 2 site (`illumina.TRUSEQ_READ2`), and the P5-i5 / P7-i7 indexing primers as standard TruSeq dual-index PCR primers: P5 + 8-nt i5 window + the first 20 nt of the TruSeq Read 1 site, and P7 + 8-nt i7 window + the first 20 nt of the Read 2 site. All are marked inferred (2026-12-20 user rule for standard Illumina parts). The study's own orders are in SI Appendix Table S1, still unretrieved (HTTP 403); its index lengths and members are not known, so the 8-nt windows are placeholders. The superseded bioRxiv v1 primer table prints the same P5-i5 and P7-i7 layout; it is noted only as consistent and was not used as the source. The PCR view checks the P5-i5 contact on the copied terminating-template arm of the ss relay cDNA; the P7-i7 contact exists only on the first copy.

🟡 [Ferguson et al., RNA (2025), Table 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11789487/) attributes `c3t_NoUMI_6RNA` to Upton et al. (2021). The terminating template and the second-relay product show the shared fixed DNA arm from that entry, in the template and its reverse-complement orientation respectively. The 2021 Results corroborate the R1 terminating-template role. The historical terminal chemistry and complete reagent order remain open. Later recommended adapters and conditions are outside this model.

The publisher identifies the Appendix download as `pnas.2107900118.sapp.pdf` and records replacement of a damaged file in March 2023. The current attachment still could not be opened here. No public sequencing reads were analyzed.

## Construct logic

The nonextendable ddR both normalizes heterogeneous input ends and prevents RNA–RNA
cross-priming. Adapter order is chemical: the initial duplex can accept ddR-tailed input,
whereas the 3′C template is recruited only after the intermediate cDNA receives dG.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC8594491 JATS192–196; local PMC supplementary ZIP member inventory (article image files, no SI Appendix).

Withdrew active oligos transcribed solely from superseded bioRxiv; published SI TableS1 remains unverified. Added shrimp alkaline phosphatase treatment between ddNTP tailing and relay; specified Q5 4–8 cycles for universal adapters and kept PCR-free full-length branch separate.

Deferred: Published SI TableS1 retrieval/verification, exact template/primer modifications, RNA hydrolysis/recovery and acquired read mask; no absence claim accepted. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch03)

Inspected: Published PMC8594491 JATS Results/Fig3 around128–140 and Methods186–196 (RT assays and OTTR Library Generation/Sequencing). Whole-bundle scraper completed; its highest oligo hits identify superseded preprint, which was excluded. Existing manifest records published SI Appendix retrieval HTTP403; no new download/source hunting.

Native universal-adapter graph explicitly represents single-ddA/ddG capped RNA populations, free-ddNTP dephosphorylation without physical discard, blocked starter RNA/DNA and terminating adapter roles, and the two relay phases within one RT incubation. The cDNA retains its primer terminalY and relay dG without copying the matched ddR/AT terminalC twice. Methods194 processed-as-previously-discussed recovery is scoped through Methods186 RNA nuclease treatment and PCI/ethanol recovery. Original RNA/starterRNA persist until digestion; AT recovery remains unresolved. Half of the recovered10µL ss cDNA enters Q5 PCR4–8cycles, followed by source column/7.5%ureaPAGE/diffusion/PCI/ethanol recovery. The expected endpoint is never reused as PCR substrate. MiniSeq75-cycle kit does not assign read or index acquisition.

Deferred: Published SI TableS1 exact primer/template bases and blocking groups; full starter/first-copy/PCR geometry, AT nucleic-acid identity/recovery and actual index/read acquisition remain unassigned. Full-length PCR-free branch is not merged into selected universal branch. This capped pass does not establish complete molecular proof or publication-wide absence.
