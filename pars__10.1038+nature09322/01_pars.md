# PARS

**Defining source:** Kertesz *et al.*, *Nature* (2010), doi:10.1038/nature09322.
**Detailed protocol:** Wan *et al.*, *Nature Protocols* (2013),
doi:10.1038/nprot.2013.045. The PMC author manuscript, supplementary workflow and
protocol description were read. The 2010 Supplementary Information was recovered from
Springer Nature's static supplement and the [SOLiD Small RNA Expression Kit guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/cms_054973.pdf)
(Applied Biosystems PN 4399434 Rev. C, April2009) was checked.

## Evidence used

- 🟢 Poly(A)-selected RNA is refolded in vitro and divided between RNase V1 and S1.
- 🟢 V1 cleaves double-stranded and S1 cleaves single-stranded regions, both producing
  informative 5′-phosphate ends.
- 🟢 Random fragmentation precedes selective 5′-adapter ligation: random 5′-OH ends do
  not ligate, whereas nuclease-created 5′-P ends do. Phosphatase treatment and second
  adapter ligation are followed by RT-PCR and SOLiD sequencing.
- 🟢 Supplementary Methods lines 90–127 specify Adaptor Mix A of the SOLiD Small RNA
  Expression Kit, phosphatase treatment, the second adapter ligation and kit PCR
  primers. The Thermo Fisher guide, Appendix A printedp21, prints the common P1/5′ PCR
  primer and all ten indexed 3′ PCR primer sequences. The public oligo list shows
  index set 1 as a **kit example** because the paper does not identify which of the
  ten sets was assigned to each library.
- 🔴 The guide describes Mix A as a set of oligos with a degenerate end and a SOLiD
  arm but does not print its full ordered sequences or terminal modifications.
  Its protocol and the defining paper likewise do not print the instrument
  ligation-sequencing primer. These remain the exact-structure boundary.

## Construct logic

PARS is intrinsically a paired experiment. The molecular endpoint is a cleavage-defined
read start in each branch; the normalized log₂ V1/S1 ratio assigns double- versus
single-stranded character to the nucleotide immediately upstream.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC3847670 JATS68–82, Methods Summary and SOLiD mapping.

Made the original SOLiD branch explicit and recorded truncation to35 bases for mapping without inventing acquired cycle count. Added caveat that original supplementary library methods still need checking; later 2013 protocol cannot substitute for that verification.

Deferred: Original supplementary methods, random fragmentation/order, selective adapter capture geometry, SOLiD vendor original and actual acquisition; no source absence accepted. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch03)

Inspected: Published PMC3847670 JATS Results42–44, Methods74–80 and Fig1caption258; published MOESM294 SupplementaryMethods90–143, SOLiD Library construction and Sequencing; original kit guide cms_054973 printed identity PartNumber4399434 RevC04/2009 and AppendixA printedp21 text1570–1608 commonP1/6nt barcode primer descriptions. Mandatory whole-bundle scraper completed; P1 string verified directly in guide.

Native graph follows original2010 workflow, preserving independent V1/S1 aliquots. Added source alkaline fragmentation95°C3min and50–200nt6%denaturingPAGE recovery before first5′P-selective MixA ligation, AntarcticPhosphatase37°C1h and secondMixA16°C6h. First-strand ArrayScript cDNA remains ss target; RNA persists until sourceRNaseH digestion, whose products are molecular/unresolved. Actual ss postRNaseH targets enter18–20round PCR rather than an expected finished library. Physical gel exclusion is distinct from failed ligation and chemical hydrolysis. Historical2009RevC commonP1 primer is source-owned, selected indexed reverse member and completeMixA states remain unassigned. Two branch-specific terminal sequencing plans preserve35–50bp generated sequence lengths separately from35bp mapping truncation, without inventing color-space/index cycle acquisition.

Deferred: Exact MixA species/terminal chemistry, RT/reverse-primer member and native binding/first-copy geometry; color-space run cycles/barcode acquisition remain unassigned. Later2013 protocol is not substituted for original2010 chemistry; complete vendor instruction set outside selected Appendix scope not re-audited. This capped pass does not establish complete molecular proof or publication-wide absence.

The ligation model shows the local termini separately. The first addition
selects nuclease-created RNA 5′ P and requires the adapter-side 3′ OH. After
phosphatase, the second ligation uses the RNA 3′ OH and adapter-side 5′ P.
The kit guide describes a degenerate hybridization end, but its exact
annealing footprints and adapter strands remain unresolved.

🟡 Adapter-end reconstruction (2026-12-20, unresolved-primer round). The kit guide
(cms_054973 pp. 4–5, Figure 1 and "cDNA Library amplification") says the 5′ PCR primer
"corresponds to" emulsion PCR primer P1 and calls it "the P1 adapter", and that every
3′ reverse PCR primer carries P2, a 6-nt barcode and, "on the 3′ side", "the adapter
sequence". Figure 1 places P1 at the RNA 5′ side and the internal adapter and barcode
at the RNA 3′ side for Mix A. The diagrams therefore draw, all inferred:
the Mix A 5′ ligating end as the 41-nt P1 sequence
`CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT` (3′ OH); the Mix A 3′ ligating end as
`CGCCTTGGCCGTACAGCAG` (5′ P), the complement of the reverse primers' shared 3′ part
`CTGCTGTACGGCCAAGGCG`; and the unprinted kit RT primer as that same
`CTGCTGTACGGCCAAGGCG`, so the first strand is RT primer + cleavage-defined cDNA +
P1 complement with no extra adapter-derived copy. The P1 PCR primer contact on that
first strand is now checked locally. Still undisclosed: the degenerate hybridizing
partner strands of Mix A (sequence, length, modifications), any adapter bases
beyond the primer-matched intervals, the actual RT primer order, and which of the
ten barcoded reverse primers each library used.


The published supplementary SOLiD Sequencing section (lines 137–143) distinguishes amplification on beads by emulsion PCR from deposition of those beads on glass. The V1 and S1 diagrams now show both stages. The exact historical SOLiD guide revision and bead tether, primer occupancy, and cycle chemistry remain open.
