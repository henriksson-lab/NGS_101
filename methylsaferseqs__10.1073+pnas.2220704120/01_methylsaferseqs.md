# MethylSaferSeqS

Detection of rare mutations, copy number alterations, and methylation in the same template DNA molecules. PNAS (2023), [doi:10.1073/pnas.2220704120](https://doi.org/10.1073/pnas.2220704120).

🟢 Sources: published PMC10104560 main244/250–274/398–410; publishedSI TableS1 text and originalp4. TWO originals counted before opening. Mandatory scraper reviewed18hits/1SIfile; modifications/line wrapping were checked in the original table. This selected graph follows paired LA/LM WGS, not the48-target or hemi-nested validation branches. Main250/400 explicitly adapts SaferSeqS(10.1038/s41587-021-00900-z) with methylated adapters and strand copying/separation; unreviewed base-kit/end chemistry is not blindly imported.

🟢 The same original DNA duplex yields physically separate libraries: copied strands (LA) carry genetic sequence, while native strands (LM) retain original methylation until bisulfite conversion. There is no physical concatenation of the libraries. Single-primer copying is not exponential PCR. Recovery, carryover and conversion need not be perfect; computational UID matching does not physically join or discard DNA.

🟢 Modified adapter/primer examples, all5′→3′, fromTableS1:

```
3' adapter: /5Phos/ATAAAA/iMe-dC/GA/iMe-dC/GG/iMe-dC/NNNNNNNNNNNNNNAGAT/iMe-dC/GGAAGAG/iMe-dC/A/iMe-dC/A/iMe-dC/GT/iMe-dC/TGAA/iMe-dC/T/iMe-dC//iMe-dC/AG*T*/iMe-dC//3SpC3/
5' adapter: A/iMe-dC/A/iMe-dC/T/iMe-dC/TTT/iMe-dC//iMe-dC//iMe-dC/TA/iMe-dC/A/iMe-dC/GA/iMe-dC/G/iMe-dC/T/iMe-dC/TT/iMe-dC//iMe-dC/GAT/iMe-dC/T
copy primer: /52-Bio/iSp18/TTTTTTTTTTUGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
LA1: ACACTCTTTCCCTACACGACGCTCTTCCGATCT
LA2: /52-Bio/GACTGGAGTTCAGACGTGTGCTCTTCCGATCT
LM1: ACACTCTTTCCCTACACGACGC
LM2: /52-Bio/GACTGGAGTTCAGACGTGTGC
```

`/52-Bio/` is dual biotin, `/iSp18/` an18-atomhexaethyleneglycol spacer, U is DNAdeoxyuridine, `*` marks bonds and `/3SpC3/` blocks the3′end. The14N UID is not a sample index and its bases are not chemically declared methylated. AdapterCs outside theUID are source5mC. WGSprimers add8N well/sample indexes and two terminal phosphorothioate bonds; full raw modified fixtures and structured chemical states are in the module.

🟢 After the source-delegated SaferSeqS preparation reaches ligation with the modifiedYadapters, use one5µMdualbiotin/dUprimer for three denaturation/copying rounds with KAPAHiFiHotStartUracilPlus7959052001. Original methylation is not copied; hybridized original/copied strands and two earlier copied strands coexist in the source description. StreptavidinMyOneDynabeadsT1 captures copied strands. Heat beads in22.5µlwater75°C2min, retain original-enriched supernatant, repeat with22.5µlwater and combine45µl. Remaining beads/copies follow the separateLA path. Unbound/carryover classes remain unquantified.

🟢 LM: after denaturation add100µlD5004CTconversionreagent,50°C3h dark/4°C10min. SiliconAbindingplate/600µlMbinding/2800g5min;500µlMwash.200µlMdesulphonationRT15min,2800g5min;wash600µl then400µlMwash;elute2×21µl(~42µl). DNAU is the chemical conversion product; PCR later reportsT. LM100µlPCR uses5µMshortGC-endingprimers and KAPAHiFiHotStartUracilPlus. Short primers favor original methylated-adapter DNA after conversion; contaminating copied species are not asserted perfectly absent.

🟢 LA: USER3µl+EB37µl at37°C60min cleaves primerdU on bead-associated copies. Magnetic separation retains40µlsupernatant, removing bead/primer remnants only at this physical step. LA100µlPCR uses5µMfullprimers and KAPAHiFiHotStartK2601, distinct fromLMuracil-tolerant mix. Both branch PCR programs:98°C45s,8cycles98°C15s/60°C30s/72°C30s.180µlSPRISelect/elute100µlEB.100ng of each branch is allocated to WGS while remainder is unresolved;50µlUltraQ5/primers2µM,98°C30s then7cycles98°C10s/65°C75s. NovaSeq6000PE100 sequences the two separately indexed libraries; source index cycle counts remain unassigned.

Five narrowly documented whole-text exceptions cover one modified adapter and the same two wrapped WGS primer rows in each separate branch. Whole modified fixtures retain every fixed base; the local3adapter test normalizes the complete actual source ordering, and the original page is independently reviewable. Remaining exact reaction/primer landing/strand geometry and base/vendor originals are unresolved; no full molecular validation, final source audit or accepted missing-information claim.

## Local capture-primer landing

The published copying description (PMC10104560 Methods line 400) and
Supplementary Table S1 support a checked terminal footprint for the
dual-biotin, dU-containing copy primer on the methylated 3′ adapter.
The model shows the source spacer, dT block and dU on the unpaired
primer side. This establishes local pairing while leaving complete
ligation products, native ends and downstream indexing sites open.

The initial LM PCR receives converted original strands, while the initial
LA PCR receives the copy strands released by USER. In each branch, the WGS
PCR receives an aliquot of the purified amplified duplex preparation. The
diagram shows representative primer-derived intervals in successful copies.
Exact occupied sites and complete product boundaries remain unresolved.

## First methylated adapter junction

The published MethylSaferSeqS Methods delegate the library construction to SaferSeqS and change the custom donor and 5′ adapter to methylated orders. In the [SaferSeqS original](https://pmc.ncbi.nlm.nih.gov/articles/PMC8627329/), Figure 1a and “Primary library preparation” describe dephosphorylated, blunt cfDNA and the sequential 3′ and 5′ adapter steps. Its Supplementary Table 7 gives the blocked oligo that pairs across the donor’s 13-base constant region.

The graph uses that register with the methylated donor printed in MethylSaferSeqS Table S1. It shows a selected genomic 3′-OH joining the donor 5′ phosphate and marks the new covalent bond. The UID stays on the adapter beyond that blunt junction. The cited SPRI cleanup follows first ligation before the coupled UID-copying and 5′-adapter reaction. The exact MethylSaferSeqS blocker modifications, full second-ligation geometry, and downstream occupied PCR sites remain open. No reads were sampled.

The cited SaferSeqS Supplementary Note, p. 10, describes a coupled
polymerase, cohesive-end ligase and uracil glycosylase reaction. It copies
the UID, processes the blocker and joins the extended adapter to the
fragment. The selected MethylSaferSeqS view now shows the original
UID paired with its synthesized complement. The full second-ligation
register and sealed genomic junction remain open.

## WGS primer contacts after branch amplification

The published Methods allocate 100 ng of each independently purified
LA and LM library to a seven-cycle WGS indexing PCR. Table S1 prints
both indexed primer families. The private LA panel checks the inward
33-base and 32-base contacts on a representative product bracketed by
the first LA primer pair. The displayed barcode windows carry no
well assignment. Building an LM reference from its shorter initial
primers leaves the full WGS primer contacts open. The remaining
adapter and initial PCR transitions still need structural evidence
before the model can be published. No reads were sampled.
[Defining Methods and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/)

### WGS library handoff

The LM and LA branches each produce a barcoded WGS library in their own
seven-cycle Ultra Q5 PCR. Each PCR output feeds its own paired-end NovaSeq
acquisition in the model. The Methods leave any handling between the
barcoding PCR and sequencing unspecified.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/)

### Checkpoint 4040 source follow-up

The published LA workup identifies the glycosylase and Endonuclease VIII contributions of USER on the same captured copy mixture. The graph exposes their shared supplied stock and follows the cleaved product into magnetic recovery. Complete bead-side junctions and native downstream primer geometry remain open. [Published Library Preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/)

### Paired-cycle allocation in the separate LA and LM libraries

Published Sequencing and Analysis reports 100 bases per mate on NovaSeq 6000 for the barcoded WGS libraries. The plan records this length independently for the LA and LM material. LA mutation analysis groups demultiplexed reads into duplex families. LM methylation analysis aligns both mates to bisulfite-converted hg19. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/)

## LA whole-genome PCR daughter

🟡 Both Table S1 WGS primer orders support the displayed LA amplicon.
The WGS primer 2 daughter provides a matching 3′ footprint for WGS primer 1.
The next copy adds the P5-side arm and the study-variable index window.
The selected duplex in the ensuing NovaSeq submission carries both
primer-derived ends around a schematic insert. The LM precursor retains
its separate, unresolved PCR contact.

## Separate WGS readouts and archive record

The article specifies paired 100-base NovaSeq 6000 acquisition. LA
alignments are grouped into duplex families and LM alignments are mapped
to the bisulfite-converted hg19 reference. The shared molecule identifier
relates the separate LA and LM libraries. The EGA study metadata describe
the same separation of original and copied strands. The study page exposes
no sample-level run records or acquisition masks for these two library
preparations. No reads were accessed.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/)
[Official EGA study record](https://ega-archive.org/studies/EGAS00001006839)


## Physical separation and shared identity

The defining Library Preparation and Fig. 1 track the original strands
to the LM supernatant and the bead-captured complementary copies to
LA. The schematic leads with the two paired 100-base readouts and
makes the molecule identifier the link between the two libraries.
Both mates carry sequence from their own library material. LM calls
come from alignment to the converted reference; LA calls use
duplex families. The displayed indexing arms are the representative
LA WGS product. Actual LM primer occupancy and index acquisition
remain open. The new source coverage records the specified physical
separations and input roles; it leaves the inherited first-ligation
details and complete junction geometry open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/)
