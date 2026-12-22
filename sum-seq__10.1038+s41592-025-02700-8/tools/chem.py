"""SUM-seq sample pre-indexing and overloaded droplet RNA/ATAC profiling."""
import re
from batch_ngs import seg
from chemdraw import Construct, Scene, Segment, feature, revcomp
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Terminal, Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)
TITLE="SUM-seq — sample-indexed, overloaded single-cell RNA and ATAC"
NOTES="01_sum-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41592-025-02700-8">Llorens-Rico et al., <i>Nature Methods</i> (2025)</a>.'
SUMMARY=("Index 2 reads the 16-base droplet barcode in both modalities. The RNA "
         "library reads the UMI and sample index in Read 2. The ATAC library uses "
         "both mates for genomic DNA and reads the sample index in Index 1.")
CAVEAT="The final libraries are assembled from the Supplementary Table 1 oligos. <inf>Inferred:</inf> the 10x scATAC gel-bead oligo (P5 remainder and 16-nt droplet barcode in front of Nextera Read 1) is not printed in the article or Table 1, and the optional [library_index] length is unprinted (8-nt placeholder). Final-PCR sites are computed on representative preamplified templates. The mixed first preamplification remains unresolved."
ATAC_INDEX_1="CATACGGCAGAAGACGAACACCTCCAACTAGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
RNA_INDEX_1="CAGACGTGTGCTCTTCCGATCTNNNNNNNNNNAGTGATTAGCATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTVN"
TN5_ME_DDC="[Phos]CTGTCTCTTATACACATCT[ddc]"
TN5_BLOCK="GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG-[invdT]"
NEXTERA_READ_1="TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
PARTIAL_P5_PTO="AATGATACGGCGACCACCGAG*A"
TRUSEQ_R2="CAGACGTGTGCTCTTCCGATCT"
ATAC_SPACER="CATACGGCAGAAGACGAAC"
P7_I7_SPACER="CAAGCAGAAGACGGCATACGAGAT[library_index]CATACGGCAGAAGACGAAC"
PARTIAL_P7_PTO="CAAGCAGAAGACGGCATACGA*G"
P7_I7_TRUSEQ_R2="CAAGCAGAAGACGGCATACGAGAT[library_index]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
def oligos():
    return [f"<b>{name}</b> (Supplementary Table 1, 5′→3′): <code>{sequence}</code>"
            for name, sequence in (("ATAC sample-index 1", ATAC_INDEX_1),
                                   ("RNA sample-index 1", RNA_INDEX_1),
                                   ("Tn5 mosaic-end loading oligo", TN5_ME_DDC),
                                   ("Tn5 barcode-hopping blocker", TN5_BLOCK),
                                   ("Nextera Read 1", NEXTERA_READ_1),
                                   ("Partial-P5-PTO", PARTIAL_P5_PTO),
                                   ("TruseqR2", TRUSEQ_R2),
                                   ("ATAC-spacer", ATAC_SPACER),
                                   ("P7-i7-spacer", P7_I7_SPACER),
                                   ("Partial-P7-PTO", PARTIAL_P7_PTO),
                                   ("P7-i7-TruSeqR2", P7_I7_TRUSEQ_R2))]
# --- Final libraries, assembled from the Supplementary Table 1 oligos ---------
# Source scope (PMC12165849 Methods lines 400-427; MOESM3 Table 1b-d): the ATAC
# pre-index oligo is spacer-index-Read2N, the RNA RT primer is TruSeqR2 partial-
# UMI10-index11-T30VN, hybrid tagmentation adds Nextera Read 1, pre-amplification
# uses Partial-P5-PTO with TruseqR2/ATAC-spacer, and the final PCR adds P7 plus an
# optional [library_index].  The 10x scATAC gel-bead oligo (P5 remainder plus the
# 16-nt droplet barcode in front of the Read 1 site) is not printed in the article
# or Table 1, so those regions are inferred.  The [library_index] length is not
# printed either; an 8-nt placeholder is inferred.
SAMPLE_INDEX_NT=11
DROPLET_BARCODE_NT=16
UMI_NT=10
LIBRARY_INDEX_NT=8   # inferred placeholder; Table 1b prints only [library_index]
CELL_PARTS=(("sample index",SAMPLE_INDEX_NT),("droplet barcode",DROPLET_BARCODE_NT))
_P7=P7_I7_SPACER.split("[library_index]")[0]
_READ2N=ATAC_INDEX_1[len(ATAC_SPACER)+SAMPLE_INDEX_NT:]
_TRUSEQ_R2_FULL=P7_I7_TRUSEQ_R2.split("[library_index]")[1]
_POLY_T=RNA_INDEX_1[len(TRUSEQ_R2)+UMI_NT+SAMPLE_INDEX_NT:-2]
if not (ATAC_INDEX_1.startswith(ATAC_SPACER) and _READ2N==TN5_BLOCK.split("-[")[0]
        and _TRUSEQ_R2_FULL.endswith(TRUSEQ_R2) and set(_POLY_T)=={"T"}
        and PARTIAL_P5_PTO.replace("*","")==il.P5[:len(PARTIAL_P5_PTO)-1]):
    raise AssertionError("SUM-seq Table 1 oligo parts do not assemble as described")

def _cell_part(part,length,mark):
    key=part.replace(" ","_")
    return seg(part,mark*length,"cbc",placeholder=True,
               inferred=part=="droplet barcode",
               feature=feature(f"cell_barcode_{key}","cell_barcode","combinatorial",
                               group="cell_barcode",part=part))

def _library_index():
    return seg("library index (reverse complement)","I"*LIBRARY_INDEX_NT,"cbc",
               placeholder=True,inferred=True,
               feature=feature("library_index_i7","sample_index","unknown"))

def _bead_end():
    """Inferred 10x gel-bead contribution upstream of the Nextera Read 1 site."""
    return [seg("P5 (Partial-P5-PTO; remainder from 10x bead, inferred)",il.P5,"p5",inferred=True),
            _cell_part("droplet barcode",DROPLET_BARCODE_NT,"B"),
            seg("Nextera Read 1 (R1N)",NEXTERA_READ_1,"s5")]

ATAC=Construct([*_bead_end(),
    seg("accessible genomic DNA","X"*34,placeholder=True),
    seg("Read2N reverse complement",revcomp(_READ2N),"s7"),
    _cell_part("sample index",SAMPLE_INDEX_NT,"S"),
    seg("ATAC-spacer reverse complement",revcomp(ATAC_SPACER),"r2"),
    _library_index(),
    seg("P7 reverse complement",revcomp(_P7),"p7")],name="SUM-seq ATAC library")
RNA=Construct([*_bead_end(),
    seg("cDNA insert (sense)","X"*34,placeholder=True),
    seg("poly(A) (oligo-dT complement)",revcomp(_POLY_T)),
    _cell_part("sample index",SAMPLE_INDEX_NT,"S"),
    seg("UMI","U"*UMI_NT,"umi",placeholder=True,feature=feature("umi","umi","random")),
    seg("TruSeq Read 2 reverse complement",revcomp(_TRUSEQ_R2_FULL),"r2"),
    _library_index(),
    seg("P7 reverse complement",revcomp(_P7),"p7")],name="SUM-seq RNA library")
AP=(sp.NEXTERA["R1"],sp.NEXTERA["I1"],sp.NEXTERA["I2"],sp.NEXTERA["R2"])
RP=(sp.NEXTERA["R1"],sp.TRUSEQ["I1"],sp.NEXTERA["I2"],sp.TRUSEQ["R2"])
for _lib,_primers in ((ATAC,AP),(RNA,RP)):
    _problems=sp.verify(_lib,_primers,required_roles=tuple(p.role for p in _primers))
    if _problems:
        raise ValueError(f"{_lib.name}: "+"; ".join(_problems))
# Methods 'Sequencing' (line 427): NovaSeq6000/NextSeq2000 run lengths.  The Aviti
# runs (T cell, CRISPRi/a screen) used ATAC 79/11/16/79 and the same RNA lengths.
READ_LENGTHS={"ATAC":{"Read 1":55,"Index 1 (i7)":11,"Index 2 (i5)":16,"Read 2":55},
              "RNA":{"Read 1":95,"Index 1 (i7)":6,"Index 2 (i5)":16,"Read 2":21}}
READ_USES={"ATAC":{"Read 1":"include","Index 1 (i7)":"extract_and_demultiplex",
                   "Index 2 (i5)":"extract","Read 2":"include"},
           "RNA":{"Read 1":"include","Index 1 (i7)":"demultiplex",
                  "Index 2 (i5)":"extract","Read 2":"extract"}}
FINAL_LIBRARIES=(("RNA library",RNA,RP,
    "P5 and droplet barcode from the 10x bead (inferred), hybrid-tagmentation Read 1N, cDNA, RT-primer sample index and UMI, TruSeq Read 2 and the optional P7 library index.",
    "Read 2 (21 cycles) covers the UMI and RNA sample index; Index 2 (16) reads the droplet barcode; Index 1 (6) reads the optional library index."),
    ("ATAC library",ATAC,AP,
    "P5 and droplet barcode from the 10x bead (inferred), Nextera Read 1N, genomic insert, Read2N, ATAC sample index, ATAC-spacer and the optional P7 library index.",
    "Index 1 (11 cycles) from the Nextera Index 1 site reads the ATAC sample index; Index 2 (16) reads the droplet barcode. The optional library index lies beyond the spacer and is not reached by those 11 cycles."))

def _bases(written):
    """Ordering bases of a Table 1 oligo with its terminal/backbone modifications removed."""
    if "[library_index]" in written:
        raise ValueError("an oligo with an unprinted library index has no exact sequence")
    return re.sub(r"\[(Phos|ddc|invdT)\]|-|\*","",written)

def _atac_arm():
    return [
        Segment("ATAC spacer", ATAC_SPACER),
        _cell_part("sample index", SAMPLE_INDEX_NT, "N"),
        Segment("transferred Read2N", _READ2N),
        Segment("accessible genomic DNA", "X" * 34, placeholder=True),
    ]


def _indexed_nuclei(*, after_rt=False):
    preview = Scene()
    preview.strand("ATAC", _atac_arm(), label="INFERRED — selected ATAC strand with a sample index")
    if after_rt:
        umi = RNA.get("UMI")
        preview.strand("cDNA", [
            Segment("RNA priming handle", TRUSEQ_R2),
            Segment(umi.name, "N" * len(umi), umi.tag, placeholder=True, feature=umi.feature),
            _cell_part("sample index", SAMPLE_INDEX_NT, "N"),
            Segment("oligo(dT)", _POLY_T),
            Segment("VN anchor and transcript-derived insert", "X" * 36, placeholder=True),
        ], label="RT copy with the sample index and UMI")
        preview.anneal("original RNA", [
            Segment("original RNA insert and anchoring bases", "X" * 36, placeholder=True),
            Segment("poly(A) contact", "A" * len(_POLY_T)),
        ], to="cDNA", pair=("poly(A) contact", "oligo(dT)"),
            label="original RNA retained for hybrid tagmentation")
    return preview


def _droplet_product_region(rna_template, atac_template):
    preview = Scene()
    for template, label in ((rna_template, "RNA-derived cDNA"), (atac_template, "ATAC DNA")):
        preview.strand(label, template.segments, label=f"INFERRED — retained interval of {label}")
        preview.note(label, "The nucleus is identified by the sample index and the bead barcode. "
                            "Native primer occupancy and opposite-strand extent are unassigned.")
    return preview


def protocol_graph():
    source="Defining source: https://doi.org/10.1038/s41592-025-02700-8"
    m="PMC12165849 Methods"
    graph=ProtocolGraph("SUM-seq",authority=source)
    nuclei=graph.input("nuclei","glyoxal-fixed nuclei, one aliquot per sample (~40,000)",
                       MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("atac_transposome",
        "sample-indexed Tn5: Nextera Read1 + ATAC index oligo annealed 1:1:2 with [Phos]ME-ddC, loaded on in-house Tn5",
        MaterialKind.ADAPTER,state=(NEXTERA_READ_1,ATAC_INDEX_1,_bases(TN5_ME_DDC)))
    tn5=graph.input("tn5","in-house Tn5 transposase (Hennig et al. 2018 protocol)",MaterialKind.CATALYST)
    tagmented=graph.product("tagmented_nuclei","nuclei with sample-indexed ATAC fragments",
                            MaterialKind.MOLECULAR, state=_indexed_nuclei())
    graph.react("atac_tagmentation","Tagment chromatin with the barcoded Tn5 (30 °C, 30 min)",
                StepKind.TAGMENTATION,((nuclei,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                                          (tn5,InputRole.CATALYST)),
                (tagmented,),source=f"{m}, Transposome generation and DNA transposition")
    stop=graph.input("stop_buffer","2× stop buffer (20 mM EDTA, 2% BSA)",MaterialKind.CONDITION)
    stopped=graph.product("stopped_nuclei","stopped, washed transposed nuclei",MaterialKind.MOLECULAR,
                          state=tagmented.state)
    graph.react("stop_atac","Stop tagmentation and wash three times",StepKind.QUENCHING,
                ((tagmented,InputRole.TEMPLATE),(stop,InputRole.CONDITION)),(stopped,),
                changes_molecule=False,source=f"{m}, DNA transposition/In situ RT")
    rt_primer=graph.input("indexed_rt_primer","sample-indexed oligo(dT) RT primer (TruSeqR2–UMI10–index11–T30VN)",
                          MaterialKind.OLIGO,state=RNA_INDEX_1)
    rt=graph.input("reverse_transcriptase","Maxima H Minus RT (12% PEG 8000 in most experiments)",
                   MaterialKind.CATALYST)
    rt_nuclei=graph.product("rt_nuclei","nuclei with sample-indexed RNA–cDNA hybrids and ATAC fragments",
                            MaterialKind.MOLECULAR, state=_indexed_nuclei(after_rt=True))
    graph.react("indexed_rt","In situ RT with the sample-indexed oligo(dT), cycled 8–50 °C",
                StepKind.REVERSE_TRANSCRIPTION,
                ((stopped,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),
                (rt_nuclei,),source=f"{m}, In situ RT")
    others=graph.input("other_sample_nuclei","other samples' nuclei, processed identically with different ATAC/RNA index oligos",
                       MaterialKind.MOLECULAR)
    pooled=graph.product("pooled_nuclei","pooled sample-indexed nuclei",MaterialKind.MOLECULAR,
                         state=rt_nuclei.state)
    graph.react("pool_samples","Pool all samples and wash",StepKind.POOL,
                ((rt_nuclei,InputRole.TEMPLATE),(others,InputRole.TEMPLATE)),(pooled,),changes_molecule=False,
                source=f"{m}, In situ RT")
    r1_tn5=graph.input("rna_transposome","Read1N-only Tn5 (Nextera Read1 annealed 1:1 with ME oligo)",
                       MaterialKind.ADAPTER,state=(NEXTERA_READ_1,_bases(TN5_ME_DDC)))
    rna_template = Construct([
        *list(RNA)[:-3],
        seg("Copied RNA preamplification arm", revcomp(TRUSEQ_R2), "r2", inferred=True),
    ], name="Representative RNA preamp duplex")
    atac_template = Construct(list(ATAC)[:-2], name="Representative ATAC preamp duplex")
    post_tag = Scene()
    post_tag.strand("ATAC", _atac_arm(), label="INFERRED — retained sample-indexed ATAC strand")
    post_tag.strand("RNA-derived", rna_template.slice("Nextera Read 1 (R1N)").segments,
                    label="INFERRED — retained RNA-derived span with READ1N")
    post_tag.note("RNA-derived", "The drawing follows the selected interval. Native transfer "
                                "junctions, gaps and RNA-strand fate remain open.")
    hybrid=graph.product("hybrid_tagmented","nuclei with Read1N-tagged RNA–cDNA hybrids",
                         MaterialKind.MOLECULAR, state=post_tag)
    graph.react("rna_tagmentation","Tagment cDNA–mRNA hybrids in the pooled nuclei (37 °C, 30 min)",
                StepKind.TAGMENTATION,((pooled,InputRole.TEMPLATE),(r1_tn5,InputRole.STRUCTURAL),
                                          (tn5,InputRole.CATALYST)),
                (hybrid,),source=f"{m}, cDNA/mRNA hybrid tagmentation")
    gap_rt=graph.input("gap_fill_rt","Maxima H Minus RT (gap fill)",MaterialKind.CATALYST)
    exo=graph.input("exonuclease_i","Thermolabile Exonuclease I",MaterialKind.CATALYST)
    filled=graph.product("gap_filled","gap-filled nuclei; free single-stranded oligos digested",
                         MaterialKind.MOLECULAR, state=hybrid.state)
    graph.react("gap_fill_exo","Gap fill and ExoI digestion (37 °C, 15 min), wash and strain",
                StepKind.EXTENSION,((hybrid,InputRole.TEMPLATE),(gap_rt,InputRole.CATALYST),
                                    (exo,InputRole.CATALYST)),(filled,),source=f"{m}, Gap fill and ExoI")
    # 10x CG000209 names the released bead oligo as P5 + 16-nt 10x Barcode + Read 1N
    # without printing its bases. P5 and the Read 1N 5′ part (the Nextera S5 entry
    # shared by every Read 1N adapter) are drawn INFERRED; the barcode is a whitelist
    # member (737K-cratac-v1).
    bead_state=Construct([
        seg("P5",il.P5,"p5",inferred=True),
        _cell_part("droplet barcode",DROPLET_BARCODE_NT,"B"),
        seg("Read 1N 5′ part",NEXTERA_READ_1[:14],"s5",inferred=True)],
        name="INFERRED 10x scATAC gel-bead oligo")
    bead=graph.input("droplet_bead_oligo",
                     "INFERRED — 10x scATAC gel-bead oligo: P5, 16-nt 10x barcode, Read 1N "
                     "(10x names these parts but does not print the oligo)",
                     MaterialKind.ADAPTER,state=bead_state,inferred=True)
    enzyme=graph.input("barcoding_enzyme","10x barcoding reagent B / reducing reagent B / barcoding enzyme",
                       MaterialKind.CATALYST)
    blocker=graph.input("hopping_blocker","Blocking invdT oligo (~500 nM; omitted for macrophages)",
                        MaterialKind.OLIGO,state=_bases(TN5_BLOCK))
    mixed_precursor = _droplet_product_region(rna_template, atac_template)
    droplet=graph.product("droplet_products","sample × droplet barcoded RNA and ATAC fragments",
                          MaterialKind.MOLECULAR, state=mixed_precursor)
    graph.react("droplet_barcoding","Overload nuclei into 10x droplets; 72 °C 5 min then 4–12 linear barcoding cycles",
                StepKind.EXTENSION,((filled,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                                    (enzyme,InputRole.CATALYST),(blocker,InputRole.STRUCTURAL)),
                (droplet,),source=f"{m}, GEM generation")
    gem_source = f"{m}, GEM generation"
    recovery = graph.input("gem_recovery_reagent", "Recovery reagent for the barcoded emulsion",
                           MaterialKind.CONDITION)
    aqueous = graph.product("gem_aqueous", "Aqueous phase containing both barcoded modalities",
                            MaterialKind.MOLECULAR, state=mixed_precursor)
    oil = graph.product("gem_oil", "Separated pink oil phase", MaterialKind.WASTE)
    graph.react("break_gems", "Break the emulsion and recover the aqueous phase",
                StepKind.CLEANUP, ((droplet, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (aqueous, oil), changes_molecule=False, source=gem_source)
    graph.discard(oil, "The pink oil phase is removed after centrifugation.")
    silane = graph.input("gem_silane_beads", "Dynabeads MyOne Silane", MaterialKind.SELECTION)
    silane_buffer = graph.input("gem_silane_buffer", "Cleanup buffer and reducing reagent B",
                                MaterialKind.CONDITION)
    silane_eluate = graph.product("gem_silane_eluate", "42 µL Silane eluate of barcoded fragments",
                                  MaterialKind.MOLECULAR, state=mixed_precursor)
    silane_waste = graph.product("gem_silane_waste", "Silane cleanup supernatant and ethanol washes",
                                 MaterialKind.WASTE)
    graph.react("gem_silane_cleanup", "Recover barcoded fragments by Silane bead cleanup",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION),
                                   (silane_buffer, InputRole.CONDITION)),
                (silane_eluate, silane_waste), changes_molecule=False, source=gem_source)
    graph.discard(silane_waste, "Physical cleanup fractions separate from the Silane eluate.")
    spri = graph.input("gem_spri_beads", "1.4× SPRI beads for the Silane eluate",
                       MaterialKind.SELECTION)
    recovered = graph.product("recovered", "Silane- and 1.4× SPRI-purified barcoded fragments",
                              MaterialKind.MOLECULAR, state=mixed_precursor)
    spri_waste = graph.product("gem_spri_waste", "Excluded SPRI fractions", MaterialKind.WASTE)
    graph.react("gem_cleanup", "Purify the Silane eluate by 1.4× SPRI", StepKind.CLEANUP,
                ((silane_eluate, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                (recovered, spri_waste), changes_molecule=False, source=gem_source)
    graph.discard(spri_waste, "Physically excluded by the SPRI workup; composition remains open.")
    graph.declare_reviewed_scope((
        "gem_recovery_reagent", "break_gems", "gem_silane_beads", "gem_silane_buffer",
        "gem_silane_cleanup", "gem_spri_beads",
    ), gem_source)
    preamp_mix = graph.input("preamp_mix", "Prepared preamplification master mix",
                             MaterialKind.MOLECULAR)
    preamp_forward = graph.product("preamp_forward", "Partial-P5-PTO common forward primer",
                                   MaterialKind.OLIGO, state=_bases(PARTIAL_P5_PTO))
    preamp_rna = graph.product("preamp_rna", "TruseqR2 RNA reverse primer",
                               MaterialKind.OLIGO, state=TRUSEQ_R2)
    preamp_atac = graph.product("preamp_atac", "ATAC-spacer reverse primer",
                                MaterialKind.OLIGO, state=ATAC_SPACER)
    pcr = graph.product("pcr_polymerase", "NEBNext HF polymerase mix contribution",
                        MaterialKind.CATALYST)
    graph.react("preamp_components", "Identify the three primers and polymerase in the same mix",
                StepKind.GENERIC, ((preamp_mix, InputRole.TEMPLATE),),
                (preamp_forward, preamp_rna, preamp_atac, pcr), changes_molecule=False,
                source=f"{m}, Pre- and final library amplification")
    preamp=graph.product("preamplified","pre-amplified RNA and ATAC fragments",
                         MaterialKind.MOLECULAR, state=mixed_precursor)
    graph.react("preamp","Pre-amplify both modalities (5 cycles)",StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (preamp_forward, InputRole.STRUCTURAL),
                 (preamp_rna, InputRole.STRUCTURAL), (preamp_atac, InputRole.STRUCTURAL),
                 (pcr, InputRole.CATALYST)),
                (preamp,),source=f"{m}, Pre- and final library amplification",
                geometry=PCRGeometry.unavailable(
                    recovered.state,
                    reason="The recovered pool contains both modalities. The source assigns a common forward primer and modality-specific reverse primers. Their founding contacts in the mixed input remain unresolved."))
    preamp_beads = graph.input("preamp_beads", "1.2× SPRI beads", MaterialKind.SELECTION)
    preamp_eluate = graph.product("preamp_eluate", "Recovered mixed preamplification in 42 µL EB",
                                  MaterialKind.MOLECULAR, state=preamp.state)
    preamp_waste = graph.product("preamp_waste", "Physically separated SPRI fractions",
                                 MaterialKind.WASTE)
    graph.react("preamp_cleanup", "Recover both preamplified modalities by 1.2× SPRI",
                StepKind.CLEANUP, ((preamp, InputRole.TEMPLATE), (preamp_beads, InputRole.SELECTION)),
                (preamp_eluate, preamp_waste), changes_molecule=False,
                source=f"{m}, Pre- and final library amplification")
    graph.discard(preamp_waste, "SPRI separation removes physical fractions with unassigned composition.")
    rna_precursor = graph.product("rna_precursor", "Mixed aliquot used for RNA PCR",
                                  MaterialKind.MOLECULAR, state=rna_template, inferred=True)
    atac_precursor = graph.product("atac_precursor", "Mixed aliquot used for ATAC PCR",
                                   MaterialKind.MOLECULAR, state=atac_template, inferred=True)
    graph.react("library_split", "Split the recovered mixed preamplification into two fractions",
                StepKind.SPLIT, ((preamp_eluate, InputRole.TEMPLATE),), (rna_precursor, atac_precursor),
                changes_molecule=False, source=f"{m}, Pre- and final library amplification")
    p5 = _bases(PARTIAL_P5_PTO)
    final_forward = graph.input("final_p5", "Partial-P5-PTO", MaterialKind.OLIGO, state=p5)
    amplified = []
    for modality, precursor, reference, reverse_pattern, binding_arm in (
        ("rna", rna_precursor, RNA, P7_I7_TRUSEQ_R2, TRUSEQ_R2),
        ("atac", atac_precursor, ATAC, P7_I7_SPACER, ATAC_SPACER),
    ):
        right = reverse_pattern.replace("[library_index]", "N" * LIBRARY_INDEX_NT)
        reverse = graph.input(modality + "_pcr_primers",
                              ("P7-i7-TruSeqR2" if modality == "rna" else "P7-i7-spacer")
                              + " (Table 1; optional [library_index] bases not printed)",
                              MaterialKind.OLIGO, state=right, inferred=True)
        indexing_catalyst = graph.input(
            modality + "_indexing_polymerase",
            "NEBNext HF 2× PCR Master Mix (named for pre-amplification; final-PCR mix not restated)",
            MaterialKind.CATALYST, inferred=True,
            source=f"{m}, Pre- and final library amplification")
        graph.declare_reviewed_scope((indexing_catalyst.id,),
                                     f"{m}, Pre- and final library amplification")
        product = graph.product(modality + "_amplified", reference.name,
                                MaterialKind.MOLECULAR, state=reference)
        graph.react(modality + "_pcr", modality.upper() + " initial library PCR (5 cycles)",
                    StepKind.PCR,
                    ((precursor, InputRole.TEMPLATE), (final_forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (indexing_catalyst, InputRole.CATALYST)), (product,),
                    source=f"{m}, Pre- and final library amplification",
                    geometry=PCRGeometry.exact(
                        precursor.state, PCRPrimer("Partial-P5-PTO", p5, len(p5), inferred=True),
                        PCRPrimer(modality.upper() + " reverse PCR primer", right,
                                  len(binding_arm), inferred=True),
                        statement="Representative post-preamplification duplex. Both footprints "
                        "are computed; the placeholder library index is outside the binding arm."))
        endpoint_source = f"{m}, Pre- and final library amplification"
        sample = graph.product(modality + "_endpoint_qpcr_sample",
                               "One twentieth of the indexed reaction for analytical qPCR",
                               MaterialKind.QC, state=product.state)
        retained = graph.product(modality + "_retained_for_endpoint",
                                 "Indexed reaction retained for endpoint amplification",
                                 MaterialKind.MOLECULAR, state=product.state)
        sampling_step = modality + "_allocate_endpoint_qpcr"
        graph.react(sampling_step, "Sample the indexed reaction for endpoint-cycle estimation",
                    StepKind.SPLIT, ((product, InputRole.TEMPLATE),), (sample, retained),
                    changes_molecule=False, source=endpoint_source)
        assay = graph.input(modality + "_endpoint_qpcr_assay", "Library-specific analytical qPCR",
                            MaterialKind.CONDITION, source=endpoint_source)
        assayed = graph.product(modality + "_endpoint_qpcr_readout", "Analyzed qPCR material",
                                MaterialKind.QC)
        endpoint = graph.product(modality + "_cycle_estimate", "Estimated 50% saturation cycle",
                                 MaterialKind.CONDITION)
        assay_step = modality + "_estimate_endpoint_cycles"
        graph.react(assay_step, "Estimate endpoint cycle count in the separate assay",
                    StepKind.GENERIC, ((sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                    (assayed, endpoint), changes_molecule=False, source=endpoint_source)
        graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical qPCR sample."))
        selected = graph.product(modality + "_endpoint_product",
                                 "Retained indexed production reaction with endpoint cycle estimate",
                                 MaterialKind.MOLECULAR, state=product.state)
        select_step = modality + "_apply_endpoint_estimate"
        graph.react(select_step, "Use the analytical estimate as a production endpoint condition",
                    StepKind.GENERIC,
                    ((retained, InputRole.TEMPLATE), (endpoint, InputRole.CONDITION)),
                    (selected,), changes_molecule=False, source=endpoint_source,
                    reason="The original defines the analytical criterion. The sample-specific cycle count and any resulting change in copy number remain open.")
        graph.declare_reviewed_scope((sampling_step, assay.id, assay_step, select_step), endpoint_source)
        amplified.append(selected)
    rna_amp, atac_amp = amplified
    rna_library=graph.product("rna_library",RNA.name,MaterialKind.LIBRARY,state=RNA)
    atac_library=graph.product("atac_library",ATAC.name,MaterialKind.LIBRARY,state=ATAC)
    for ident,amp,library,ratio in (("rna_cleanup",rna_amp,rna_library,"0.72×"),
                                    ("atac_cleanup",atac_amp,atac_library,"1.2×")):
        waste=graph.product(f"{ident}_waste",f"{ratio} SPRI supernatant",MaterialKind.WASTE)
        beads=graph.input(ident+"_beads",f"{ratio} SPRI bead workup",MaterialKind.SELECTION)
        graph.react(ident,f"{ratio} SPRI cleanup",StepKind.CLEANUP,
                    ((amp,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                    (library,waste),changes_molecule=False,
                    source=f"{m}, Pre- and final library amplification")
        graph.discard(waste,f"{ratio} SPRI supernatant discarded")
    for material,library,primers,key in ((rna_library,RNA,RP,"RNA"),(atac_library,ATAC,AP,"ATAC")):
        prefix=key.lower()
        qubit=graph.product(prefix+"_qubit","Qubit concentration aliquot",MaterialKind.QC)
        sizing=graph.product(prefix+"_bioanalyzer","Bioanalyzer fragment distribution aliquot",MaterialKind.QC)
        retained=graph.product(prefix+"_sequencing_stock",key+" library retained after QC",
                               MaterialKind.LIBRARY,state=library)
        step=prefix+"_allocate_qc"
        graph.react(step,"Reserve material for "+key+" library QC",StepKind.SPLIT,
                    ((material,InputRole.TEMPLATE),),(qubit,sizing,retained),changes_molecule=False)
        graph.mark_terminal(Terminal(qubit.id,Disposition.QC,"Used for Qubit dsDNA-HS."))
        graph.mark_terminal(Terminal(sizing.id,Disposition.QC,"Used for Bioanalyzer sizing."))
        graph.declare_reviewed_scope((prefix+"_cleanup_beads",step,retained.id),
                                     f"{m}, Pre- and final library amplification")
        graph.sequence(retained,SequencingPlan(
            library=library,primers=primers,acquired_roles=tuple(p.role for p in primers),
            read_lengths=READ_LENGTHS[key],read_uses=READ_USES[key]))
    graph.annotate(Highlight("droplet_barcoding","Barcode-hopping mitigation",
        "Residual barcoded ATAC pre-index oligos released in multinucleated droplets can prime on ATAC fragments. The 3′-inverted-dT blocking oligo (Read2N) competes for those sites and cannot be extended; fewer linear cycles further reduce hopping. The blocker was omitted in the macrophage experiment."))
    graph.annotate(Highlight("atac_cleanup","Run lengths by platform",
        "NovaSeq6000/NextSeq2000 (benchmark, macrophage): ATAC 55/11/16/55, RNA 95/6/16/21 (Read 1/Index 1/Index 2/Read 2). Aviti (T cell, CRISPRi/a screen): ATAC 79/11/16/79, RNA unchanged. The page uses the Illumina lengths. The ATAC optional library index lies 19 nt beyond the 11 acquired Index 1 cycles; the native index acquisition remains open. The linked SUMseq pipeline supplies separate ATAC and RNA barcode files, with whitelist orientation dependent on instrument and reagent configuration."))
    graph.declare_reviewed_scope((
        "nuclei","atac_transposome","tn5","atac_tagmentation","stop_buffer","stop_atac",
        "indexed_rt_primer","reverse_transcriptase","indexed_rt","other_sample_nuclei","pool_samples",
        "rna_transposome","rna_tagmentation","gap_fill_rt","exonuclease_i","gap_fill_exo",
        "droplet_bead_oligo","barcoding_enzyme","hopping_blocker","droplet_barcoding",
        "gem_cleanup","preamp_mix","preamp_components","preamp_forward","preamp_rna","preamp_atac",
        "pcr_polymerase","preamp","preamp_beads","preamp_cleanup","library_split",
        "final_p5","rna_pcr_primers","atac_pcr_primers","rna_pcr","atac_pcr","rna_cleanup","atac_cleanup",
        "rna_library","atac_library"),source)
    return graph.require_publishable()
