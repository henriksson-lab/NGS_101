# RAG-seq

[Published defining article](https://doi.org/10.1093/gpbjnl/qzae072).

🟢 Selected branch: the published detailed Methods describe RAG-seq3.0. Versions1.0/2.0 remain components/earlier branches of this entry. We do not combine an invented1.0 RT with3.0 downstream choices. A selected single-cell sample is isolated from source PBS/1%BSA into2µllysisbuffer (0.5%Triton,4URiboLock,DNasebuffer,0.4UDNaseI),20°C30min. Add1µl0.12U/µlthermolabilePK,25°C30min then55°C10min. Add50pmolNSR and5fmolP5-oligo-dT,0.8µl25mMdNTP andwater;72°C3min/ice. Add5µlRTmixture containing100UMaximaHMinus,10URiboLock,2µl5Mbetaine;25°C5min/37°C15min/40°C90min/70°C15min.

🟢 Tn5 adaptor factory: equimolar100µM T7-Tn5-MEB and5P ME-rev,94°C5min then−1°C/min to10°C; actual Tn5 loading delegates cited predecessor53 and remains unassembled. Whole upper oligo `GATCACTAATACGACTCACTATAGGGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`; lower `/Phos/CTGTCTCTTATACACATCT`. Compute exact19bp ME duplex locally, without inheriting SHERRY/Tn5 loading formulation. Select1µl produced loaded-stock aliquot; stock remainder retained as unresolved.

🟢 Add10µltagmentationmixture:1µltransposome,4µl5×TD(50mMTris/25mMMgCl2/50%DMF/4.25mMATP),4.5µl40%PEG8000/0.5µlwater;55°C30min. Add1µl0.4%SDS,55°C7min. Bst3.0(1µl8U/µl) and1×Q5mix fill/extend72°C15min/80°C5min. Fresh3µl2×Q5,4.5pmolT7customB andcustomP5 each;94°C2min then2cycles low40°C/2cycles60°C plus n=11 forsinglecell (8for10cells/1ng,5for100cells/10ng), sourceextensionadds10s percycle. Whole occupied RNA/hybrid junctions, products and strand-transfer distribution remain unassembled.

🟢 DASH:27published18S/28Stargets (not whole sgRNA-scaffold orderings). Source T7IVT guide production, purification/equalpool/storage are opaque precursor boundary. Cas9:sgRNA1:2,1×buffer3.1,37°C15min;5µlcomplex plus50µlPCRproduct37°C2h. PK1µl37°C15min/55°C10min;1×AMPure, elute5µl **do not discard beads**. DNA/beads continue into5µlIVTmix (1µl10×buffer,2µl10mMNTP,0.5µlRNaseinhibitor,0.5µl0.1U/µlYIPP,1µl50U/µlT7polymerase),37°C10–16h. Add45µlTrispH8→55µl then55µlHXP(20%PEG/2.5MNaCl); eluteRNA11µl.

🟢 SecondRT: whole11µlRNA+1µl10mMdNTP+1µl10µMP5primer65°C5min/ice≥2min;4µl5×buffer/1µlinhibitor/1µlSSIII200U/µl/1µlwater25°C5min/50°C1h/70°C15min. Select10µlcDNA and retain remainder. FinalPCR50µl:0.5µl10µMP7index,0.5µl10µMP5,25µl2×Q5,14µlwater;3–5cycles98°C30s/60°C20s/72°C2min.0.8×AMPure/elute20µl/Qubit/NovaSeq6000. Exact actual study index and whole library/read landing remain unassembled.

🟢 Whole TableS2: NSR `TCCGATCTGANNNNNNN` (last6N underlined in actual workbook; the precedingN is not called UMI). P5-oligodT `CCTACACGACGCTCTTCCGATCTCT`+T30+VN. CustomP5 `CCTACACGACGCTCTTCCGATCTCT`; T7customB `GATCACTAATACGACTCACTATAGGGTCTCG`. FinalP5 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCT`; finalP7 `CAAGCAGAAGACGGCATACGAGAT`+[8ntindex]+`GTCTCGTGGGCTCGGAGATGT`. NSR binding sequences are source-degenerate classes rather than a claimed enumerated pool. Smart-seq3 comparators in the same table are not inherited.

## Delegated originals reviewed (2026-12-20)

🟢 Every graph input and step of the selected RAG-seq3.0 route is now checked against the published Methods (PMC11658833 lines 196, 210, 216, 220, 224, 228 and 232) and Supplementary Tables S2 and S3. Each step's source location is recorded in the protocol module as a reviewed scope.

🟢 Tn5 loading (reference 53, Picelli et al. 2014, Genome Res 24:2033) was read earlier for transposome assembly. RAG-seq supplies its own T7-Tn5B duplex, so the loaded composition and the hybrid tagmentation products remain open in the model.

🟢 DASH (references 23 and 25): Gu et al. 2016 (Genome Biol 17:41, PMC4778327; sgRNA template, RNP assembly, digestion and Cas9 removal Methods) and Loi et al. 2021 scDASH (PeerJ 9:e10717, PMC7812930; Methods and the Supplemental protocol). RAG-seq states its own Cas9:sgRNA ratio (1:2), buffer 3.1, digestion, thermolabile Proteinase K and bead step. It differs from both originals: DASH comes before IVT, and no PCR enrichment follows it. Both originals transcribe sgRNAs from a T7 template made of a 20-nt spacer and a SpCas9 scaffold, but they print different scaffolds (Gu: `GTTTAAGAGCTATGCTG…`; Loi: `GTTTTAGAGCTAGA…`). RAG-seq does not say which one it used. The whole guide sequences therefore stay open. The guides only remove rRNA-derived amplicons and are not part of the retained library. References 17 (smRandom-seq) and 24 (Hardigan 2019) are cited as DASH applications. RAG-seq gives its own full DASH procedure, so they were not needed for the route shown.

🟡 Still open: the NSR pool members, occupied RNA/cDNA hybrid junctions, the adapter tract between insert and P7 footprint, the selected index member, Read 2 entry and run cycles. No source-absence claim is made.

## Second RT to indexing PCR

The local model follows the representative second-RT product of the
published mammalian RAG-seq3.0 route. The published P5 oligo is also the
second-RT primer, so its full sequence is present at the cDNA's 5′ end.
The opposite cDNA interval is the complement of the retained
T7-proximal adapter. That 21-base interval supports the inferred first
extension by the indexed P7 primer. In the resulting local pair, the
P5 primer has a 60-base footprint. Both actions occur within one
published 3–5-cycle indexing PCR.

The selected IVT RNA now shows the T7-proximal adapter interval and
the opposite region complementary to the published P5 primer. The
P5 terminal arm pairs in the same annealing preparation that feeds
the second reverse-transcription reaction. This is a local reference for
endogenous RNA under the published RAG-seq3.0 Methods. It leaves the
exact transcription start, native RNA ends and full insert unassigned.

The amplicon retains the P7-derived eight-position sample index as
a symbolic window. The full RNA-derived insert, intermediate adapter
tracts, actual member and acquired read cycles remain open. This local
repair leaves DASH depletion, the pre-amplification and upstream
RNA/DNA tagmentation outside its scope.
[Published RAG-seq article and Table S2](https://doi.org/10.1093/gpbjnl/qzae072)


## Reference primer contacts on the final DNA

🟡 The published library method names NovaSeq 6000, and the data-processing method identifies paired-end raw reads. The representative DNA product assembled from Table S2 supports a full TruSeq Read 1 reference contact on the P5-derived end. Extension from that contact starts with two primer-derived bases, `CT`, before reaching the unresolved interval. On the other end, the 21-base 3′ portion of the Nextera Index 1 reference contacts the P7-derived region adjacent to the symbolic eight-base index. These are computed reference-primer contacts. They leave the primers loaded in the study, Read 2 placement, exact insert boundary, and acquired cycles open.
