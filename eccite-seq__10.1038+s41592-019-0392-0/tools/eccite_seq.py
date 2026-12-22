"""ECCITE-seq 5-prime multimodal tag and direct-guide capture."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,revcomp
from pcr import PCRGeometry,PCRStrandContact,PrimerExtension,StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tail_only, dA_tailed_scene
from protocol_graph import DetailView,Disposition,InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind,Terminal
from protocol_model import molecule, role

seg=Segment

TITLE="ECCITE-seq"
NOTES="01_eccite-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41592-019-0392-0">Mimitou et al., <i>Nature Methods</i> (2019)</a>.'
SUMMARY = (
    "Separate libraries share the cell barcode. Read 1 records the cell barcode and UMI. "
    "Index 1 demultiplexes the pooled sequencing libraries. Depending on the library, "
    "Read 2 identifies the transcript, antibody tag, sample hashtag or guide. "
    "The source reports 26 cycles for Read 1, 8 index cycles and "
    "39 or 91 cycles for Read 2, depending on the instrument."
)
CAVEAT = (
    "Receptor enrichment is a separate branch of the 10x workflow."
)
CELL=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x-chromium-5prime")
UMI=feature("umi","umi","random")
ANTIBODY_FEATURE=feature("antibody_barcode","feature_barcode","whitelist",whitelist="ECCITE-seq Supplementary Table 3")
HASHTAG_FEATURE=feature("hashtag_barcode","sample_index","whitelist",whitelist="ECCITE-seq Supplementary Tables 4–5")
GUIDE_FEATURE=feature("guide","guide_barcode","unknown")
CDNA_REVERSE_PRIMER="AAGCAGTGGTATCAACGCAGAG"  # CG000086 Rev K Appendix Step 3.1, PN-220106
ANTIBODY_LONG_BARCODE="TAGAACCGTATCCGT"
ANTIBODY_SHORT_BARCODE="AATAGCGGAGCC"
HASHTAG_A_BARCODE="AGGACCATCCAA"

# Source oligos (MOESM3 "Oligonucleotide sequences", lines 385–429; Methods "ECCITE-seq on
# 10x Genomics instrument").  Phosphorothioate marks (*) and the /5AmMC12/ conjugation
# amine are chemistry, not bases, so only the bases enter the constructs below.
SI_PCR="AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"
TAG_TSO_END="CCCATATAAGAAA"          # 3' end of both tag oligos, anneals to the bead TSO
PROTEIN_TAG_HANDLE="CCTTGGCACCCGAGAATTCCA"
HASHTAG_HANDLE="GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
RPI1_P7,RPI1_HANDLE="CAAGCAGAAGACGGCATACGAG","GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
D701S_P7,D701S_HANDLE="CAAGCAGAAGACGGCATACGAGAT","GTGACTGGAGTTCAGACGTGTGC"
NEXT_NST_P7,NEXT_NST_HANDLE,NEXT_NST_SCAFFOLD="CAAGCAGAAGACGGCATACGAGAT","GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG","TATTTCTAGCTCTAAAAC"
I7_TAG=feature("sample_index_i7","sample_index","unknown")
assert il.TRUSEQ_P5_FULL.startswith(SI_PCR)
assert RPI1_HANDLE.endswith(PROTEIN_TAG_HANDLE)          # RPI1 primes on the protein-tag handle
assert HASHTAG_HANDLE.startswith(D701S_HANDLE)           # D701_s primes on the hashtag handle
# Sequencing-primer candidates are derived from the antibody-tag PCR handle.
ADT_INDEX1=revcomp(RPI1_HANDLE)
ADT_READ2=RPI1_HANDLE
_DERIVED="derived from RPI1 primer, Mimitou et al. 2019 MOESM3 line 419; sequencing primer not stated"
ADT_PRIMERS=(sp.TRUSEQ["R1"],sp.custom("Index 1 (i7)","Antibody-tag index primer (inferred)",ADT_INDEX1,_DERIVED),
             sp.custom("Read 2","Antibody-tag Read 2 primer (inferred)",ADT_READ2,_DERIVED))
HTO_PRIMERS=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
GDO_PRIMERS=(sp.TRUSEQ["R1"],sp.NEXTERA["I1"],sp.NEXTERA["R2"])
READ_LENGTHS={"Read 1":26,"Index 1 (i7)":8,"Read 2":39} # selected published HiSeq route; NovaSeq alternative R2=91

def cell_side():
    """SI-PCR-derived P5/Read 1, bead cell barcode/UMI, and the TSO bases the tags pair with."""
    return [seg("P5 + Read 1 (SI-PCR primer)",SI_PCR,"p5"),
            seg("Read 1 end (bead oligo)",il.TRUSEQ_P5_FULL[len(SI_PCR):],"r1",inferred=True),
            seg("cell barcode","B"*16,"cbc",placeholder=True,feature=CELL,inferred=True),seg("UMI","U"*10,"umi",placeholder=True,feature=UMI,inferred=True),
            seg("TSO 3′ bases (complement of tag 3′ end)",revcomp(TAG_TSO_END))]

def p7_side(handle,p7,name):
    return [seg(name,revcomp(handle),"r2"),seg("i7 reverse complement","I"*8,"cbc",placeholder=True,feature=I7_TAG),seg("P7 reverse complement",revcomp(p7),"p7")]

def tag_library(name,barcode_name,barcode,feat,handle,primer_handle,p7,primers):
    lib=Construct([*cell_side(),seg(barcode_name+" reverse complement",revcomp(barcode),"cbc",feature=feat),*p7_side(primer_handle,p7,"tag handle / i7 primer arm")],name=name)
    # DNA tags prime extension on the bead TSO. The Read1-facing strand is
    # the complement of the complete ordered handle–barcode–TSO-end tag.
    # Checking the whole copied interval rejects a mixed-polarity barcode.
    if revcomp(handle+barcode+TAG_TSO_END) not in lib.top():
        raise ValueError(name+": copied interval does not preserve ordered-tag polarity")
    problems=sp.verify(lib,primers,required_roles=tuple(p.role for p in primers))
    if problems: raise ValueError(name+": "+"; ".join(problems))
    return lib,primers

GEX_ADAPTOR = "A" + il.INDEX1_PRIMER  # Rev K Appendix §6.3/6.5 product, including the ligation dA.
GEX_INDEX_ARM = il.TRUSEQ_READ2[:20]  # Rev K Appendix §6.5 PN-220103.
GEX_INSERT = Segment("Transcript fragment", "X" * 40, "insert", placeholder=True)
GEX_CELL_SIDE = tuple(cell_side())
GEX = Construct([
    *GEX_CELL_SIDE, GEX_INSERT,
    Segment("Read 2 site and ligation dA", GEX_ADAPTOR, "r2", inferred=True),
    Segment("i7 sample index", "I" * 8, "cbc", placeholder=True, feature=I7_TAG, inferred=True),
    Segment("P7", revcomp(il.P7), "p7", inferred=True),
], name="Inferred gene-expression library from the historical 10x guide")
GEX_P = tuple(sp.TRUSEQ[key] for key in ("R1", "I1", "R2"))

ADT,ADT_P=tag_library("ECCITE-seq 15-base antibody-tag example","antibody barcode, Table 3 first entry",ANTIBODY_LONG_BARCODE,ANTIBODY_FEATURE,PROTEIN_TAG_HANDLE,RPI1_HANDLE,RPI1_P7,ADT_PRIMERS)
HTO,HTO_P=tag_library("ECCITE-seq sample-hashtag example","Hashtag_A barcode",HASHTAG_A_BARCODE,HASHTAG_FEATURE,HASHTAG_HANDLE,HASHTAG_HANDLE,D701S_P7,HTO_PRIMERS)
GDO=Construct([*cell_side(),seg("sgRNA protospacer","G"*20,"cbc",placeholder=True,feature=GUIDE_FEATURE),
               seg("scaffold 5′ region (Next_nst_x annealing site)",revcomp(NEXT_NST_SCAFFOLD)),
               *p7_side(NEXT_NST_HANDLE,NEXT_NST_P7,"Nextera Read 2 / i7 primer arm")],name="ECCITE-seq guide-derived oligo library")
GDO_P=GDO_PRIMERS
if sp.verify(GDO,GDO_P,required_roles=tuple(p.role for p in GDO_P)): raise ValueError("guide library primers do not land")
FINAL_LIBRARIES=(
    ("Gene-expression library",GEX,GEX_P,"Library geometry inferred from the 10x guide CG000086 Rev K.","Final layout and primer sites follow the guide’s Step 6.5 appendix."),
    ("Antibody-tag library",ADT,ADT_P,"Representative 15-base tag from Supplementary Table 3. Index 1 and Read 2 sites are inferred from the antibody-tag PCR handle.","The protocol repurposes Illumina’s TruSeq Small RNA RPIx primer to add the i7 index to the DNA antibody-tag library."),
    ("Sample-hashtag library",HTO,HTO_P,"Mouse Hashtag_A from Supplementary Table 4.","D7xx_s supplies the i7 index and the TruSeq-side adapter."),
    ("Guide library",GDO,GDO_P,"Read 2 passes through the scaffold into the guide identifier.","Next_nst_x supplies the i7 index and the Nextera-side adapter."),)

GEX_LIMIT = "Primer sites follow the historical 10x guide. The study's exact kit revision and i7 sequence remain open."
def independent_populations(label,*groups):
    sc=Scene()
    for index,parts in enumerate(groups):
        sc.strand(f"population{index+1}",parts,label=f"{label}: population{index+1}")
    return sc


def identifier_copy(label,content,identifier=None):
    return molecule(label,(role("cell barcode",molecular_feature=CELL),role("UMI",molecular_feature=UMI),role(content,molecular_feature=identifier)))


def short_population(label):
    return independent_populations(label,
        (role("Antibody-tag copies",molecular_feature=ANTIBODY_FEATURE),),
        (role("Hashtag copies",molecular_feature=HASHTAG_FEATURE),),
        (role("Guide copies",molecular_feature=GUIDE_FEATURE),))


def tag_priming_window(handle, barcode, identifier, primer):
    """Show the supported contact and first copy in the local tag interval."""
    pairing_length = min(len(handle), len(primer.segments[-1]))
    copied = Construct((
        Segment("copied tag TSO-facing end", revcomp(TAG_TSO_END), inferred=True),
        Segment("copied tag barcode", revcomp(barcode), "cbc", feature=identifier, inferred=True),
        Segment("copied ordered tag handle", revcomp(handle), "r2", inferred=True),
    ), name="INFERRED — local tag-derived cDNA")
    extension = PrimerExtension(
        copied, primer, pairing_length,
        "The source reverse primer contacts the copied handle of the ordered tag.",
    )
    daughter = extension.product("INFERRED — reverse-primer copy of the visible tag interval")
    scene = Scene()
    scene.strand("copied tag interval", tuple(daughter), label=daughter.name)
    return (*extension.rows(), *scene.rows())



def primer_state(label,prefix,arm,index=False):
    parts=[Segment(label+"5′part",prefix)] if prefix else []
    if index:parts.append(Segment("i7 sample index","N"*8,placeholder=True,length_bp=8,feature=I7_TAG))
    parts.append(Segment(label+"3′part",arm,note="terminal phosphorothioates preserved in copyable source oligos"))
    return molecule(label,tuple(parts))


SOURCE_OLIGO_EXCEPTIONS={"next_primer":"Published MOESM3 line429 prints the complete Next_nst_x family with x8 and terminal *A*C. Bundle scraper/find does not return that complete long family string; local independent compact-source test checks every fixed base and the complete x8 interval against that exact original row. No altered sequence is substituted."}


def oligos():
    return ("SI-PCR, source phosphorothioates:5′-"+SI_PCR[:-2]+"*T*C-3′",
        "Protein-tag additive:5′-CCTTGGCACCCGAGAATT*C*C-3′",
        "Hashtag additive:5′-GTGACTGGAGTTCAGACGTGTGC*T*C-3′",
        "Guide-tag additive:5′-AGCAAGTGAGAAGCATCGTG*T*C-3′",
        "RPIx source family:5′-"+RPI1_P7+"xxxxxxxx"+RPI1_HANDLE[:-2]+"*C*A-3′",
        "D7xx_s source family:5′-"+D701S_P7+"xxxxxxxx"+D701S_HANDLE[:-2]+"*G*C-3′",
        "Next_nst_x source family:5′-"+NEXT_NST_P7+"xxxxxxxx"+NEXT_NST_HANDLE+NEXT_NST_SCAFFOLD[:-2]+"*A*C-3′")


def protocol_graph():
    source=SOURCE+" published Methods and March2019 MOESM3 protocol"
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input("cells","cells carrying coencapsulated RNA and tag molecules",MaterialKind.BIOLOGICAL,
        state=independent_populations("cell container",(role("poly(A) RNA"),),(role("antibody oligos"),),(role("hashtag oligos"),),(role("sgRNA"),)),primary=True)
    droplets=g.input("droplets","historical10x5′GEM condition",MaterialKind.CONDITION)
    occupied=g.product("occupied","occupied GEM reaction",MaterialKind.MOLECULAR,state=cells.state)
    failed=g.product("failed","empty/ambiguous GEM reaction material",MaterialKind.MOLECULAR)
    g.react("partition","Partition cells and barcoded beads",StepKind.PARTITION,((cells,InputRole.TEMPLATE),(droplets,InputRole.CONDITION)),(occupied,failed),changes_molecule=False)
    g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,"Unresolved cell assignments are computational; source does not establish physical exclusion of these molecules."))
    # CG000086 Rev K Appendix, Step 1.5 Gel Bead Oligo (TSO): partial Read 1, 16-nt
    # barcode, 10-nt UMI, TTTCTTATAT + rGrGrG.  INFERRED for the study (revision unspecified).
    bead=g.input("bead_oligo","10x 5′ gel-bead TSO (CG000086 Rev K Appendix)",MaterialKind.OLIGO,inferred=True,
        state=molecule("Gel bead TSO",(seg("Partial Read 1",il.TRUSEQ_P5_FULL[-22:],"r1",inferred=True),
            seg("cell barcode","B"*16,"cbc",placeholder=True,feature=CELL,inferred=True),
            seg("UMI","U"*10,"umi",placeholder=True,feature=UMI,inferred=True),
            seg("TSO, 3′ rGrGrG","TTTCTTATATGGG",inferred=True,note="three 3′ riboguanosines"))))
    rt=g.input("rt","10x5′RT mix with soluble poly(dT) primer",MaterialKind.CATALYST)
    guide_rt=g.input("guide_rt_primer","gd_RT_v4 / listed sg_RT_v4 (12pmol)",MaterialKind.OLIGO,
        state=Construct([Segment("sgRTv4","AGCAAGTGAGAAGCATCGTGTCAAAGCACCGACTCGGTGCCAC")]),source=source)
    cdna=g.product("cdna","single-strand template-switched transcript cDNA",MaterialKind.MOLECULAR,
        state=identifier_copy("transcript cDNA","5′transcript cDNA; distal RT end unassigned"))
    tag=g.product("copied_tag","single-strand protein/hashtag barcoded copies",MaterialKind.MOLECULAR,
        state=independent_populations("tag copies",tuple(identifier_copy("protein copy","protein-tag barcode",ANTIBODY_FEATURE).strands["molecule"].segs),tuple(identifier_copy("hashtag copy","hashtag barcode",HASHTAG_FEATURE).strands["molecule"].segs)))
    guide=g.product("guide_cdna","single-strand template-switched guide cDNA",MaterialKind.MOLECULAR,
        state=identifier_copy("guide cDNA","guide protospacer and copied scaffold",GUIDE_FEATURE))
    g.react("gem_rt","One GEM RT incubation: transcript/guide RT and tag annealing/extension",StepKind.REVERSE_TRANSCRIPTION,
        ((occupied,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(guide_rt,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,tag,guide),source=source)
    # Bookkeeping joins independent molecules into one recovered tube, not a strand.
    recovered=g.product("rt_products","recovered mixed GEM RT products",MaterialKind.MOLECULAR,
        state=independent_populations("recovered RT products",tuple(cdna.state.strands["molecule"].segs),
            *[tuple(st.segs) for st in tag.state.strands.values()],tuple(guide.state.strands["molecule"].segs)))
    g.react("recover_rt","Recover the RT molecular populations together",StepKind.POOL,
        ((cdna,InputRole.TEMPLATE),(tag,InputRole.TEMPLATE),(guide,InputRole.TEMPLATE)),(recovered,),changes_molecule=False)
    # CG000086 Rev K Appendix, Step 3.1 cDNA Primer Mix PN-220106 (INFERRED for the study).
    cdna_primers=g.input("cdna_primers","10x cDNA Primer Mix PN-220106 (partial Read 1 and non-poly(dT) primers)",MaterialKind.OLIGO,
        inferred=True,state=independent_populations("cDNA Primer Mix PN-220106",
            (seg("Forward: partial Read 1",il.TRUSEQ_P5_FULL[-22:],"r1",inferred=True),),
            (seg("Reverse: non-poly(dT)",CDNA_REVERSE_PRIMER,inferred=True),)))
    additives=g.input("tag_additives","hashtag1pmol,guide-tag1pmol,protein-tag2pmol additive oligos",MaterialKind.OLIGO,
        state=independent_populations("source additive oligos",(Segment("hashtag","GTGACTGGAGTTCAGACGTGTGCTC",note="terminal phosphorothioates"),),
            (Segment("guide","AGCAAGTGAGAAGCATCGTGTC",note="terminal phosphorothioates"),),
            (Segment("protein","CCTTGGCACCCGAGAATTCC",note="terminal phosphorothioates"),)),source=source)
    cdna_pol=g.input("cdna_polymerase","10x cDNA amplification master mix",MaterialKind.CATALYST)
    amplified=g.product("amplified","amplified transcript and short-product populations",MaterialKind.MOLECULAR,
        state=independent_populations("post-cDNA-PCR mixture",(role("amplified transcript cDNA; native ends unassigned"),),
            *[tuple(st.segs) for st in short_population("short products").strands.values()]))
    g.react("cdna_amplification","Amplify cDNA with source additive primers",StepKind.PCR,
        ((recovered,InputRole.TEMPLATE),(cdna_primers,InputRole.STRUCTURAL),(additives,InputRole.STRUCTURAL),(cdna_pol,InputRole.CATALYST)),(amplified,),
        geometry=PCRGeometry.unavailable(recovered.state,reason="Actual input is independent ss RT populations. Historical10x primer strands and per-species first-cycle geometry are unassigned; no completed library substitutes for them."),source=source)
    spri=g.input("spri_06x","0.6×SPRI",MaterialKind.SELECTION)
    large=g.product("large_cdna","bead-retained large transcript cDNA fraction",MaterialKind.MOLECULAR,state=molecule("large cDNA",(role("amplified transcript fraction; native ends unassigned"),)))
    small=g.product("small_fraction","saved protein/hashtag/guide supernatant",MaterialKind.MOLECULAR,state=short_population("saved short fraction"))
    g.react("spri_size_split","Retain large cDNA on beads and short products in supernatant",StepKind.SELECTION,
        ((amplified,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(large,small),source=source)
    first_beads = g.input("spri_topup", "Add 1.4× SPRI to reach 2.0×", MaterialKind.SELECTION)
    first_eluate = g.product("short_first_eluate", "Eluted mixed short-product fraction after first recovery",
                             MaterialKind.MOLECULAR, state=small.state)
    first_waste = g.product("spri_topup_waste", "First recovery supernatant and washes", MaterialKind.WASTE)
    g.react("recover_short_products", "Recover short products by bringing SPRI to 2.0×",
            StepKind.CLEANUP, ((small, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
            (first_eluate, first_waste), changes_molecule=False, source=source)
    g.discard(first_waste, "Removed during the initial short-product recovery.")
    clean_beads = g.input("spri_20x", "Fresh 2.0× SPRI for the eluate", MaterialKind.SELECTION)
    small_clean = g.product("small_clean", "Cleaned mixed short-product fraction",
                            MaterialKind.MOLECULAR, state=first_eluate.state)
    waste = g.product("excess_oligos", "Second SPRI supernatant and washes with excess oligos", MaterialKind.WASTE)
    g.react("spri_cleanup", "Clean the recovered short-product fraction with fresh 2.0× SPRI",
            StepKind.CLEANUP, ((first_eluate, InputRole.TEMPLATE), (clean_beads, InputRole.SELECTION)),
            (small_clean, waste), changes_molecule=False, source=source)
    g.discard(waste, "Removed during the second cleanup of the mixed short-product fraction.")
    adt_in=g.product("adt_aliquot","protein-tag PCR aliquot of mixed short fraction",MaterialKind.MOLECULAR,state=small_clean.state)
    hto_in=g.product("hto_aliquot","hashtag PCR aliquot of mixed short fraction",MaterialKind.MOLECULAR,state=small_clean.state)
    guide_in=g.product("guide_aliquot","guide PCR aliquot of mixed short fraction",MaterialKind.MOLECULAR,state=small_clean.state)
    g.react("split_tag_classes","Aliquot the same mixed fraction for three primer-selected PCRs",StepKind.SPLIT,
        ((small_clean,InputRole.TEMPLATE),),(adt_in,hto_in,guide_in),changes_molecule=False,source=source)
    gex_source = ("ECCITE-seq published Protocol, step 4, cDNA fraction handoff to standard 10x V(D)J; "
                  "CG000086 Rev K §6.1–6.6, conditional historical GEX guide because the study revision is unspecified.")
    partial_r1 = Segment("Retained partial Read 1", il.TRUSEQ_P5_FULL[-22:], "r1", inferred=True)
    insert = Construct([partial_r1, *GEX_CELL_SIDE[2:], GEX_INSERT])
    prepared = dA_tailed_scene(dA_tail_only(
        insert, top_five_prime_phosphate=None, bottom_five_prime_phosphate=None, inferred=True),
        "Conditional guide product: end-repaired cDNA carrying 3′ dA tails")
    manufacturer = g.input("gex_manufacturer", "10x fragmentation and end-preparation mixture", MaterialKind.CATALYST)
    tailed = g.product("gex_tailed", "Fragmented, end-repaired and dA-tailed cDNA",
                       MaterialKind.MOLECULAR, state=prepared, inferred=True)
    g.react("gex_library_prep", "INFERRED — fragment, end-repair and dA-tail retained transcript cDNA in one mixture",
            StepKind.FRAGMENTATION, ((large, InputRole.TEMPLATE), (manufacturer, InputRole.CATALYST)),
            (tailed,), source=gex_source)

    def gex_cleanup(key, label, material, destination):
        beads = g.input(key + "_beads", "Vendor GEX SPRIselect beads", MaterialKind.SELECTION)
        waste = g.product(key + "_waste", "Unretained material and washes", MaterialKind.WASTE)
        g.react(key, label, StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (destination, waste), changes_molecule=False, source=gex_source)
        g.discard(waste, "Removed during the corresponding vendor SPRI recovery.")

    ready = g.product("gex_ligation_input", "Size-selected dA-tailed cDNA", MaterialKind.MOLECULAR, state=prepared)
    gex_cleanup("gex_select", "Select the end-prepared cDNA fragments", tailed, ready)
    # Rev K Appendix Step 6.3 prints PN-220026: long strand
    # 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3' over short strand 3'-TCTAGCCTTCTCG-5'.
    # INFERRED for the study (revision unspecified; 2026-12-20 standard-chemistry rule).
    retained_top = ready.state.strands["top"].segs
    retained_bottom = ready.state.strands["bottom"].segs
    read2 = il.INDEX1_PRIMER
    stem = Segment("PN-220026 twelve-base stem", read2[:12], inferred=True)
    arm = Segment("PN-220026 single-strand continuation", read2[12:], inferred=True)
    donor = Segment("PN-220026 terminal dT", "T", inferred=True)
    short_stem = Segment("PN-220026 stem complement", revcomp(stem.top), inferred=True)

    def adaptor_duplex(scene):
        scene.strand("vendor adaptor long strand", [stem, arm],
                     label="INFERRED — CG000086 Rev K PN-220026 long strand")
        scene.anneal("vendor adaptor short strand", [short_stem, donor],
                     to="vendor adaptor long strand", pair=(short_stem.name, stem.name),
                     unpaired=(donor.name,), label="PN-220026 short strand with 3′ dT")
        return scene.overhang("vendor adaptor short strand", donor.name, polarity="3-prime",
                              owner="adapter", text="3′ dT")

    adapter_stock = Scene()
    adapter_end = adaptor_duplex(adapter_stock)
    adapters = g.input("gex_adaptors", "GEX Adaptor Mix (PN-220026 Read 2 adaptor)",
                       MaterialKind.ADAPTER, state=adapter_stock, inferred=True, source=gex_source)
    top_dA = next(end for end in ready.state.overhangs if end.strand == "top")
    ligated_view = Scene()
    read2_region = Segment("Read 2-side adaptor (guide)", GEX_ADAPTOR[1:], "r2", inferred=True)
    short_strand = Segment("Ligated PN-220026 short strand", short_stem.top + donor.top, "r2", inferred=True)
    ligated_view.strand("top", (*retained_top, read2_region),
                        label="INFERRED — retained end-prepared cDNA and adaptor long strand")
    ligated_view.anneal("bottom", (short_strand, *retained_bottom), to="top",
                        pair=(retained_bottom[-2].name, retained_top[0].name),
                        label="Complementary cDNA with the adaptor short strand")
    ligated_view.junction("top", retained_top[-1].name, read2_region.name, "ligation")
    ligated_view.junction("bottom", short_strand.name, retained_bottom[0].name, "ligation")
    ligated = g.product("gex_ligated", "Vendor-adapted cDNA", MaterialKind.MOLECULAR,
                        state=ligated_view, inferred=True)
    g.react("gex_ligation", "Ligate GEX adaptors to the size-selected cDNA", StepKind.LIGATION,
            ((ready, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", ready.state, adapter_stock,
                statement="INFERRED — CG000086 Rev K Step 6.3 prints the PN-220026 duplex with a 3′ dT "
                          "that pairs with the cDNA 3′ dA. The study's guide revision is unspecified.",
                contact_pairs=((adapter_end, top_dA),)),
            source=gex_source)

    # The same printed adaptor, shown docked on the retained cDNA end.
    reference = Scene()
    adaptor_duplex(reference)
    reference.anneal("retained cDNA strand", retained_top, to="vendor adaptor short strand",
                     pair=(retained_top[-1].name, donor.name),
                     unpaired=tuple(part.name for part in retained_top[:-1]))
    reference.ligation_end("retained cDNA strand", retained_top[-1].name, kind="cohesive",
                           polarity="3-prime", owner="substrate")
    g.annotate(DetailView("gex_ligation", "INFERRED — PN-220026 docked on the retained cDNA end",
                          "CG000086 Rev K Appendix Step 6.3 prints the adaptor stem and terminal dT. "
                          "The dT pairs with the retained cDNA 3′ dA before ligation. "
                          "The study's guide revision is unspecified.",
                          state=reference))
    clean_ligated = g.product("gex_clean_ligation", "Cleaned adaptor-bearing cDNA", MaterialKind.MOLECULAR, state=ligated.state)
    gex_cleanup("gex_clean_adapted", "Recover ligated cDNA by SPRI cleanup", ligated, clean_ligated)
    forward_state = primer_state("Guide SI-PCR", "", SI_PCR)
    reverse_state = primer_state("Guide i7 primer", il.P7, GEX_INDEX_ARM, True)
    SI_PCR_CONSTRUCT = Construct(forward_state.strands["molecule"].segs)
    I7_PRIMER_CONSTRUCT = Construct(reverse_state.strands["molecule"].segs)
    forward = g.input("gex_opposing_primer", "Guide SI-PCR primer, PN-220111", MaterialKind.OLIGO,
                      state=forward_state, chemical_state=SI_PCR_CONSTRUCT, inferred=True, source=gex_source)
    reverse = g.input("gex_index_primer", "Guide i7 primer family, PN-220103", MaterialKind.OLIGO,
                      state=reverse_state, chemical_state=I7_PRIMER_CONSTRUCT,
                      inferred=True, source=gex_source)
    indexed = g.product("gex_indexed", "GEX sample-index PCR product", MaterialKind.MOLECULAR, state=GEX, inferred=True)
    g.react("gex_index_pcr", "Add P5, P7 and i7 to fragments carrying the cell barcode", StepKind.PCR,
            ((clean_ligated, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL)),
            (indexed,), geometry=StrandPCRGeometry(clean_ligated.state, (
                PCRStrandContact("bottom", "gex_opposing_primer", SI_PCR_CONSTRUCT, 13),
                PCRStrandContact("top", "gex_index_primer", I7_PRIMER_CONSTRUCT, len(GEX_INDEX_ARM))),
                "INFERRED — CG000086 Rev K Step 6.5: SI-PCR primes on the retained partial Read 1 "
                "and the i7 primer on the ligated Read 2 adaptor; the study's i7 member is unassigned."),
            source=gex_source)
    gex = g.product("gex_library", "Cleaned transcript sequencing library", MaterialKind.LIBRARY, state=GEX)
    gex_cleanup("gex_final_cleanup", "Recover the indexed GEX library by double-sided SPRI cleanup", indexed, gex)
    g.declare_reviewed_scope(("gex_select", "gex_ligation", "gex_clean_adapted",
                              "gex_index_pcr", "gex_final_cleanup", "gex_adaptors", "gex_index_primer",
                              "gex_opposing_primer", "gex_select_beads", "gex_clean_adapted_beads",
                              "gex_final_cleanup_beads"), gex_source)
    g.sequence(gex,SequencingPlan(library=GEX,primers=GEX_P,
        acquired_roles=("Read 1","Index 1 (i7)","Read 2"),read_lengths=READ_LENGTHS, limitation=GEX_LIMIT))
    si=g.input("si_pcr","source SI-PCR (two terminal phosphorothioates)",MaterialKind.OLIGO,state=primer_state("SI-PCR","",SI_PCR),source=source)
    rpi=g.input("rpi_primer","source RPIx (RPI1 example family; i7=8positions)",MaterialKind.OLIGO,
        state=primer_state("RPIx",RPI1_P7,RPI1_HANDLE,True),source=source)
    d7=g.input("d7_primer","source D7xx_s",MaterialKind.OLIGO,state=primer_state("D7xx_s",D701S_P7,D701S_HANDLE,True),source=source)
    nextp=g.input("next_primer","source Next_nst_x v4",MaterialKind.OLIGO,state=primer_state("Next_nst_x",NEXT_NST_P7,NEXT_NST_HANDLE+NEXT_NST_SCAFFOLD,True),source=source)
    # Local source-defined PCRs have distinct conditions and explicit shared-pool inputs.
    def tag_pcr_mix(key, branch, temperature, cycles):
        authority = f"Published March 2019 ECCITE-seq protocol, MOESM3, {branch} library preparation"
        stock = g.input(key + "_polymerase", "2× KAPA HiFi PCR Master Mix supplied to the reaction",
                        MaterialKind.MOLECULAR, source=authority)
        enzyme = g.product(key + "_pcr_enzyme", "Polymerase in that master mix", MaterialKind.CATALYST)
        other = g.product(key + "_pcr_other", "Other constituents of the same master mix",
                          MaterialKind.MOLECULAR)
        inventory = key + "_pcr_mix_inventory"
        g.react(inventory, "Identify co-present master mix contributions", StepKind.GENERIC,
                ((stock, InputRole.TEMPLATE),), (enzyme, other), changes_molecule=False, source=authority)
        program = g.input(key + "_pcr_conditions",
                          f"{cycles} cycles with {temperature} °C annealing. "
                          "Both primers are supplied to the same reaction.",
                          MaterialKind.CONDITION, source=authority)
        g.declare_reviewed_scope((inventory, program.id), authority)
        return ((enzyme, InputRole.CATALYST), (other, InputRole.STRUCTURAL),
                (program, InputRole.CONDITION))

    adt_mix = tag_pcr_mix("adt", "Protein-tag", 60, "6–10")
    adt_raw=g.product("adt_raw","Amplified antibody-tag pool, represented by one 15-base tag",
                      MaterialKind.MOLECULAR,state=ADT)
    g.react("adt_pcr","Add the sample index to the antibody-tag copies with RPIx",StepKind.PCR,
        ((adt_in,InputRole.TEMPLATE),(si,InputRole.STRUCTURAL),(rpi,InputRole.STRUCTURAL),*adt_mix),(adt_raw,),
        geometry=PCRGeometry.unavailable(adt_in.state,reason="The aliquot contains all short-product classes. Full primer footprints across the antibody-tag precursors remain open."),source=source)
    hto_mix = tag_pcr_mix("hto", "Hashtag", 64, "8–12")
    hto_raw=g.product("hto_raw","amplified hashtag library",MaterialKind.MOLECULAR,state=HTO)
    g.react("hto_pcr","Hashtag PCR with SI-PCR/D7xx_s",StepKind.PCR,
        ((hto_in,InputRole.TEMPLATE),(si,InputRole.STRUCTURAL),(d7,InputRole.STRUCTURAL),*hto_mix),(hto_raw,),
        geometry=PCRGeometry.unavailable(hto_in.state,reason="Actual mixed short-product aliquot; native hashtag first-cycle geometry unassigned."),source=source)
    for material, handle, barcode, identifier, primer_stock in (
        (adt_in, PROTEIN_TAG_HANDLE, ANTIBODY_LONG_BARCODE, ANTIBODY_FEATURE, rpi),
        (hto_in, HASHTAG_HANDLE, HASHTAG_A_BARCODE, HASHTAG_FEATURE, d7),
    ):
        primer = Construct(primer_stock.state.strands["molecule"].segs, name=primer_stock.label)
        g.annotate(DetailView(material.id, f"INFERRED — first copy on a {len(barcode)}-base tag example",
                             "Published MOESM3 supplies the tag and indexing-primer family. "
                             "The local copy preserves the tag identifier and carries the primer's "
                             "sample index. Complete native cDNA ends and the selected index remain unassigned.",
                             state=tag_priming_window(handle, barcode, identifier, primer)))
    gd_add=g.input("guide_enrich_gd_add","gd_add_v4 named in MOESM3 enrichment; precise listed-member assignment unresolved",MaterialKind.OLIGO)
    enrich_pol=g.input("guide_enrich_polymerase","KAPA HiFi100µl,8–10cycles at64°C",MaterialKind.CATALYST)
    enriched=g.product("guide_enriched","guide-enriched PCR pool; native ends unassigned",MaterialKind.MOLECULAR,
        state=short_population("guide-enrichment product; residual non-guide recovery unassigned"))
    g.react("guide_enrichment","Optional source guide enrichment with SI-PCR/gd_add_v4 (selected)",StepKind.PCR,
        ((guide_in,InputRole.TEMPLATE),(si,InputRole.STRUCTURAL),(gd_add,InputRole.STRUCTURAL),(enrich_pol,InputRole.CATALYST)),(enriched,),
        geometry=PCRGeometry.unavailable(guide_in.state,reason="Actual mixed aliquot; gd_add_v4 species and native first-cycle geometry unassigned."),source=source)
    enrich_beads=g.input("guide_enrich_beads","1.6×SPRI,20µl water",MaterialKind.SELECTION)
    enrich_clean=g.product("guide_enrich_clean","cleaned guide-enriched pool",MaterialKind.MOLECULAR,state=enriched.state)
    enrich_waste=g.product("guide_enrich_waste","1.6×SPRI supernatant and washes",MaterialKind.WASTE)
    g.react("guide_enrich_cleanup","Purify guide enrichment with1.6×SPRI",StepKind.CLEANUP,
        ((enriched,InputRole.TEMPLATE),(enrich_beads,InputRole.SELECTION)),(enrich_clean,enrich_waste),changes_molecule=False,source=source)
    g.discard(enrich_waste,"MOESM3 physical supernatant/ethanol removal")
    guide_pol=g.input("guide_polymerase","KAPA HiFi100µl,SI/Next_nst_x25pmol each;6–10cycles at54°C",MaterialKind.CATALYST)
    guide_raw=g.product("guide_raw","indexed guide library PCR product",MaterialKind.MOLECULAR,state=GDO)
    g.react("guide_pcr","Index guide library using SI-PCR/Next_nst_x v4",StepKind.PCR,
        ((enrich_clean,InputRole.TEMPLATE),(si,InputRole.STRUCTURAL),(nextp,InputRole.STRUCTURAL),(guide_pol,InputRole.CATALYST)),(guide_raw,),
        geometry=PCRGeometry.unavailable(enrich_clean.state,reason="Actual enriched pool, not expected indexed GDO duplex; full native first-cycle geometry unassigned."),source=source)
    # Source gives the same1.6× physical cleanup for the separate tag PCRs.
    for key,inputs,outputs in (
        ("adt",(adt_raw,),(("adt_library",ADT,ADT_P),)),
        ("hto",(hto_raw,),(("hto_library",HTO,HTO_P),)),
        ("guide",(guide_raw,),(("guide_library",GDO,GDO_P),))):
        cleanup=g.input(key+"_cleanup_beads","source1.6×SPRI and20µl water eluate",MaterialKind.SELECTION)
        products=[g.product(name,"purified "+name+" (representative species)",MaterialKind.LIBRARY,state=lib) for name,lib,_ in outputs]
        discard=g.product(key+"_cleanup_waste","1.6×supernatant and ethanol washes",MaterialKind.WASTE)
        g.react(key+"_cleanup","Purify "+key+" PCR pool with1.6×SPRI",StepKind.CLEANUP,
            tuple((item,InputRole.TEMPLATE) for item in inputs)+((cleanup,InputRole.SELECTION),),(*products,discard),changes_molecule=False,source=source)
        g.discard(discard,"Removed supernatant and washes.")
        for product,(_,lib,primers) in zip(products,outputs):
            limitation = {
                "adt": "The kit source for the loaded antibody-tag sequencing primers remains open.",
                "hto": "The bead-derived Read 1 continuation is inferred.",
                "guide": "The bead-derived Read 1 continuation is inferred.",
            }[key]
            g.sequence(product,SequencingPlan(library=lib,primers=primers,acquired_roles=("Read 1","Index 1 (i7)","Read 2"),read_lengths=READ_LENGTHS,
                read_uses={"Read 2": "extract" if key != "hto" else "extract_and_demultiplex"},
                limitation=limitation))
    g.declare_reviewed_scope(("cells","droplets","partition","bead_oligo","rt","guide_rt_primer","gem_rt","recover_rt","cdna_primers","tag_additives","cdna_polymerase","cdna_amplification","spri_06x","spri_size_split","spri_topup","recover_short_products","spri_20x","spri_cleanup","split_tag_classes","gex_manufacturer","gex_library_prep","gex_library","si_pcr","rpi_primer","d7_primer","next_primer","adt_polymerase","adt_pcr","hto_polymerase","hto_pcr","guide_enrich_gd_add","guide_enrich_polymerase","guide_enrichment","guide_enrich_beads","guide_enrich_cleanup","guide_polymerase","guide_pcr","adt_cleanup_beads","adt_cleanup","adt_library","hto_cleanup_beads","hto_cleanup","hto_library","guide_cleanup_beads","guide_cleanup","guide_library"),source)
    return g.require_publishable()
