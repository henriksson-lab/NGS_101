# ChIRP-seq

Chu et al.2011, DOI https://doi.org/10.1016/j.molcel.2011.08.027 . Private capped source-qualified notes; no public promotion or accepted absence claim.

🟢 Final Molecular Cell article retrieved from author-lab PDF; printed title/DOI/date/issue checked on originalp1. Published Methods1143–1275 govern the local scope. Associated manuscript PMC3249421 Methods86–124 was read first and compared only in selected chemistry, not promoted to whole-version equivalence. Actual SI/probe-table files remain PMC-gated.

🟢 Capture uses odd/even pools of tiling DNA probes with3′biotin and an18-carbon spacer arm. The spacer's full composition is unreviewed; no vendor iSp18 chemistry is silently substituted. Captured chromatinDNA is released by two RNaseA/H elutions, separated from bead companions, followed by crosslinker-specific processing and organicDNA recovery. It is not a DNA-probe biotin transfer or an RNA-sequencing endpoint.

The final article's Methods text1143–1275 supports the operational graph. Odd and even probe pools are alternative capture reactions, not physically pooled input probes. Glutaraldehyde and formaldehyde crosslink branches remain distinct: the GA branch has ProteinaseK65°C45min, whereas the FA branch has overnight reversal. The two RNaseA/H DNA eluates are actually pooled; remaining bead-associated material has unresolved fate. Organic extraction and ethanol recovery precede the cited Johnson2007 library interface and GenomeAnalyzerIIx36bp acquisition. That cited library recipe was not followed within the cap; adapter, sample-index and read-primer geometry remains unassembled.

🟡 `ProbeBackbone` retains the ordered DNA/18-carbon arm/biotin relationship, without asserting the chemical identity of the spacer. Neither probe biotin nor its spacer is transferred onto captured chromatinDNA. Separate RNA/protein elutions, DNA dotblot and qPCR validation are not silently substituted for the DNA-sequencing preparation.

The mandatory scraper found12 candidates across the two read text sources; no exact tiling probe sequence is adopted. The actual supplement01.pdf route is blocked by PMC cooldown, and other named supplement targets remain uninspected. This is two-original capped reading, not confirmed missing information. The source checklist and actual URLs are in `ref/MANIFEST.md` and the review record. Seven local behavior/source checks pass; no public finished schematic is claimed.


🟡 Each DNA elution records RNase A and RNase H as distinct catalysts.
The pooled eluate enters the crosslinker-specific treatment, followed by
aqueous phase transfer and ethanol recovery. The graph keeps these
physical recovery steps separate from the delegated library construction.
