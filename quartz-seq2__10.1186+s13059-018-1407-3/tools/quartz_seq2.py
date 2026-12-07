"""Molecular construct model for Quartz-Seq2 (Sasagawa et al., 2018)."""
from __future__ import annotations

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp, complement_segments

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="quartz-seq2-v3.2-rt-primer-set")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")
FEATURES = {"cell barcode": CELL_BARCODE, "UMI": UMI_FEATURE, "i7": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


M = "TATAGAATTCGCGGCCGCTCGCGAT"
TAGGING_PRIMER = M + "T" * 23
GM_PRIMER = "G" + M
V32_BARCODE = "ATCAATCCTATCTGC"       # eMDRT0001
RT_PRIMER_1536_FIRST = M + "AC" + V32_BARCODE + "N" * 8 + "T" * 24
RYSHAPE_P5 = "GATCGGAAGAGCGTCGTGTA"
LT06_OLIGO_INDEX = "ATTGGC"
RYSHAPE_P7_LT06 = il.P7 + LT06_OLIGO_INDEX + il.TRUSEQ_READ2
P5_GMAC = il.P5[:28] + "TT" + GM_PRIMER + "AC"
READ1_DROPQUARTZ = "ACATT" + GM_PRIMER + "AC"
TPC2 = il.P7[:22]


def rt_primer(barcode_nt: int = 15) -> list[Segment]:
    return [seg("M handle", M, "tso"), seg("AC", "AC"),
            seg("cell barcode", V32_BARCODE if barcode_nt == 15 else "B" * barcode_nt, "cbc", placeholder=barcode_nt != 15),
            seg("UMI", "N" * 8, "umi", placeholder=True), seg("dT24", "T" * 24)]


def tagging_primer() -> list[Segment]:
    return [seg("M handle", M, "tso"), seg("dT23", "T" * 23)]


def mrna_rt_scene() -> Scene:
    mrna = [seg("RNA body", "X" * 28, placeholder=True), seg("poly(A)", "A" * 24)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA")
    sc.anneal("RT primer", rt_primer(), to="mRNA", pair=("dT24", "poly(A)"),
              label="barcoded RT primer")
    sc.arrow("RT primer", "reverse transcriptase")
    return sc


def first_strand() -> Construct:
    return Construct([
        *rt_primer(), seg("cDNA", "X" * 28, placeholder=True),
    ], name="Quartz-Seq2 barcoded first-strand cDNA")


def tailed_first_strand() -> Construct:
    return Construct([
        *first_strand(),
        seg("TdT poly(A)", "[variable TdT-added poly(dA)]", placeholder=True),
    ], name="poly(A)-tailed Quartz-Seq2 first strand")


def tagging_scene() -> Scene:
    target = tailed_first_strand()
    sc = Scene()
    sc.strand("first strand", list(target), label="first strand")
    sc.anneal("tagging primer", tagging_primer(), to="first strand",
              pair=("dT23", "TdT poly(A)"), label="tagging primer", unpaired=("dT23", "M handle"))
    sc.arrow("tagging primer", "second-strand synthesis")
    return sc


def wta_amplicon() -> Construct:
    """Long cDNA product with the single gM primer facing inward at both ends."""
    return Construct([
        seg("tagging-end gM", GM_PRIMER, "tso"),
        seg("tagging poly(T)", "T" * 23),
        seg("cDNA", "X" * 32, placeholder=True),
        seg("RT-primer poly(A)", "A" * 24),
        seg("UMI reverse complement", "N" * 8, "umi", placeholder=True, feature=UMI_FEATURE),
        seg("cell barcode reverse complement", revcomp(V32_BARCODE), "cbc", feature=CELL_BARCODE),
        seg("AC reverse complement", "GT"),
        seg("RT-end gM reverse complement", revcomp(GM_PRIMER), "tso"),
    ], name="Quartz-Seq2 suppression-amplified cDNA")


def truncated_adapter_scene() -> Scene:
    """Source-listed truncated Y adapter; Scene enforces its 12-base stem."""
    long = [seg("P7", il.P7, "p7"), seg("i7", LT06_OLIGO_INDEX, "cbc"),
            seg("Read 2 arm", il.TRUSEQ_READ2[:-13], "r2"),
            seg("stem complement", il.TRUSEQ_READ2[-13:-1], "r2"), seg("T", "T")]
    short = [seg("stem", RYSHAPE_P5[:12], "r1"),
             seg("unpaired Read 1 arm", RYSHAPE_P5[12:], "r1")]
    sc = Scene()
    sc.strand("long", long, label="P7 strand")
    sc.anneal("short", short, to="long", pair=("stem", "stem complement"),
              label="short strand", unpaired=("unpaired Read 1 arm",))
    sc.overhang("long", "T", polarity="3-prime", owner="adapter",
                text="adapter 3′-T ligation overhang")
    return sc


READ1_PRIMER = sp.custom("Read 1", "Read1DropQuartz", READ1_DROPQUARTZ,
                         "Sasagawa et al. 2018, Supplementary Table S4")
SEQ_PRIMERS = (READ1_PRIMER, sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])


def rt_end_fragment(insert_nt: int = 36) -> list[Segment]:
    """Representative sheared WTA fragment that retains the barcoded RT end."""
    return [seg("gM primer", GM_PRIMER, "tso"), seg("AC", "AC"),
            seg("cell barcode", V32_BARCODE, "cbc"),
            seg("UMI", "N" * 8, "umi", placeholder=True),
            seg("poly(T)", "T" * 24), seg("cDNA fragment", "X" * insert_nt, placeholder=True)]


def selective_pcr_template(insert_nt: int = 36) -> Construct:
    """Reference view of native LT-strand ligation before selective PCR."""
    return Construct([*truncated_adapter_scene().strands["long"].segs,
                      *complement_segments(rt_end_fragment(insert_nt)), seg("opposite dA", "A")],
                     name="native LT strand covalently ligated to opposite cDNA5′ end")


def final_library(insert_nt: int = 36) -> Construct:
    lib = Construct([
        seg("truncated P5", il.P5[:28], "p5"),
        seg("TT", "TT"),
        seg("gM primer", GM_PRIMER, "tso"),
        seg("AC", "AC"),
        seg("cell barcode", V32_BARCODE, "cbc"),
        seg("UMI", "N" * 8, "umi", placeholder=True),
        seg("poly(T)", "T" * 24),
        seg("3-prime cDNA fragment", "X" * insert_nt, placeholder=True),
        seg("TruSeq Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("i7", revcomp(LT06_OLIGO_INDEX), "cbc"),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="Quartz-Seq2 sequencing library")
    for primer in SEQ_PRIMERS:
        if sp.locate(lib, primer) is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
    return lib


def primer_landings(lib: Construct | None = None):
    lib = lib or final_library()
    out = []
    for primer in SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
        out.append((primer, hit))
    return out


def read1_layout(lib: Construct | None = None) -> list[tuple[str, str]]:
    return [(x.cycles, x.feature.label) for x in
            sp.feature_spans(lib or final_library(), SEQ_PRIMERS, {"Read 1": 23})]


# Native source-owned process declarations. Independent polymers are Scene rows;
# role labels bound geometry rather than supplying a canonical kit shell.
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition)


def role(name,text):
    return seg(name,"["+text+"]",placeholder=True)


def native_state(stage, *, tailed=None, adapter=None):
    sc=Scene()
    if stage=="sample":
        sc.strand("rna",[role("RNA","cellular RNA; polyadenylated transcripts selected by primer")])
        sc.strand("ercc",[role("ERCC","independent ERCC spike-in RNA; not covalently joined to cell RNA")])
        sc.strand("other",[role("other lysate","other cellular polymers; recovery not class-resolved")])
        return sc
    if stage in ("rt","exo","tail"):
        parts=list(first_strand())
        if stage=="tail":parts += [role("TdT tail","variable 3′ poly(dA); no fixed tail length assigned")]
        sc.strand("first",parts,label="actual first-strand DNA")
        if stage == "tail":
            sc.strand("rna_products", [role("RNA after RNase H", "RNA hydrolysates and possible residual RNA")],
                      label="RNA-derived products retained in the tailing mixture; extent unassigned")
        else:
            sc.strand("source_rna", [role("original RNA", "independent original RNA templates")],
                      label="Original cellular and spike-in RNA; hybrid extent unassigned")
    elif stage=="second":
        # First cycle has tagging M, not the extra5′G introduced by suppression primer.
        parts=list(wta_amplicon())
        parts[0]=seg("tagging-end M",M,"tso")
        parts[-1]=seg("RT-end M reverse complement",revcomp(M),"tso")
        sc.strand("second",parts,label="actual tagging-primer-extended ss DNA")
        sc.strand("original_first",list(tailed_first_strand()),label="original tailed first strand; pairing extent not fixed")
    elif stage=="wta":
        parts=list(wta_amplicon());sc.strand("wta",parts,label="suppression-PCR daughter",mod5="")
        sc.anneal("wta_complement",complement_segments(parts),to="wta",pair=(parts[0].name+"'",parts[0].name),mod5="")
        sc.strand("originals",[role("originals","possible residual native first/second strands; chemical modifications remain lineage-specific")])
        sc.strand("short_byproducts",[role("short byproducts","possible tailed-primer-derived short DNA; suppression is nonamplification, not physical discard")])
    elif stage in ("fragment", "repaired", "tailed_fragments"):
        if stage == "fragment":
            sc.strand("body", [role("fragment", "sheared cDNA; exact endpoints unassigned")])
            sc.strand("opposite", [role("opposite", "opposite cDNA strand; extent unassigned")])
        else:
            body = seg("Variable cDNA duplex interval", "XXXX...XXXX", placeholder=True)
            if stage == "repaired":
                sc = Scene.duplex([body], mod5="p", mod3="OH",
                                  label="Blunt phosphorylated internal cDNA fragment")
                sc.strands["top"].mod5 = "p"
                sc.strands["top"].mod3 = "OH"
            else:
                sc = dA_tailed_scene(EndPreparedDuplex(Construct([body])),
                                     label="Eligible cDNA duplex with opposed 3′ dA ends")
            sc.note("top", "Interior and fragment length are unassigned.")
            if stage == "tailed_fragments":
                rt_end = rt_end_fragment()
                opposite = complement_segments(rt_end)
                sc.strand("rt_end", [*rt_end, seg("RT dA", "A")], mod5="p",
                          label="Representative sheared WTA fragment retaining the complete RT end")
                sc.anneal("rt_opposite", [*opposite, seg("opposite dA", "A")],
                          to="rt_end", pair=(opposite[-1].name, rt_end[0].name), mod5="p",
                          label="Complementary WTA strand of the same selected fragment")
                for name, tail_name in (("rt_end", "RT dA"), ("rt_opposite", "opposite dA")):
                    sc.overhang(name, tail_name, polarity="3-prime", owner="substrate")
    elif stage=="ligated":
        donor = adapter.strands["long"].segs
        for input_name, output_name, label in (
                ("rt_end", "native_rt_end", "RT-end strand; gM remains internal to the LT ligation"),
                ("rt_opposite", "native_ligated_opposite", "Opposite cDNA strand used for selective PCR")):
            recipient = tailed.strands[input_name].segs
            sc.strand(output_name, [*donor, *recipient], label=label)
            sc.junction(output_name, donor[-1].name, recipient[0].name)
        sc.strand("short_adapter", adapter.strands["short"].segs,
                  label="Source short strand; covalent 5′ ligation is unassigned")
        sc.strand("nonselected",[role("nonselected","internal / tagging-end fragments, incompletely ligated RT-end classes and other adapter products; nonamplification is not removal")])
    elif stage=="library":
        parts=list(final_library());sc.strand("daughter",parts,label="library PCR daughter; primer-derived phosphorothioate bonds retained, no extra nucleotide")
        sc.anneal("daughter_complement",complement_segments(parts),to="daughter",pair=(parts[0].name+"'",parts[0].name))
        sc.strand("native_residuals",[role("native residuals","possible co-carried original ligated molecules, other fragment classes and WTA originals; class-specific clearance unassigned")])
    sc.strand("rna_residual",[role("RNA residual","original RNA / partial RNA hydrolysates; RNaseH activity" if stage not in ("rt","exo") else "original RNA templates; pairing extent not assigned")])
    if stage != "rt":sc.strand("other_well_lineages",[role("other well lineages","independent other-well DNA copies retain their own cell barcodes and N8UMIs through the same native operation; no covalent concatenation")])
    sc.strand("ercc_residual",[role("ERCC residual","independent ERCC RNA/copy lineage; corresponding DNA copies undergo same primer operations")])
    sc.strand("other_residual",[role("other residual","possible co-carried other lysate polymers; no complete class clearance assigned")])
    if stage not in ("rt",):sc.strand("oligo_residual",[role("oligo residual","possible surviving oligo / primer hydrolysates; class-specific fate unassigned")])
    return sc


def selective_pcr_copies():
    first = PrimerExtension(
        selective_pcr_template(), Construct([seg("P5-gMac", P5_GMAC)], name="P5-gMac"),
        len(GM_PRIMER + "AC"), "P5-gMac uses the internal gM–AC site on the opposite cDNA strand.",
    )
    copied = first.product("P5-gMac first extension")
    if copied.top() != final_library().top():
        raise ValueError("Selected P5-gMac extension does not preserve the library sequence")
    second = PrimerExtension(
        copied, Construct([seg("TPC2", TPC2)], name="TPC2"),
        len(TPC2), "TPC2 uses the copied rYshapeP7LT06 arm.",
    )
    return first, second


def protocol_graph():
    source="https://doi.org/10.1186/s13059-018-1407-3; published Methods232–258 and Additionalfile5 TableS4; selected v3.2/ligation-library branch"
    g=ProtocolGraph("Quartz-Seq2 native v3.2 ligation branch",authority=source)
    M,R,K=MaterialKind,InputRole,StepKind
    def inp(i,label,kind=M.CATALYST,state=None):return g.input(i,label,kind,state=state)
    def prod(i,label,stage,kind=M.MOLECULAR):return g.product(i,label,kind,state=native_state(stage))
    def cleanup(i,label,x):
        sel=inp(i+"_medium",label,M.SELECTION)
        y=g.product(i+"_retained",label+" retained mixture",x.kind,state=x.state)
        w=g.product(i+"_waste","physically unretained fraction; composition unresolved",M.WASTE)
        g.react(i,label,K.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(y,w));g.discard(w,"physically unretained fraction; no complete class-specific RNA/oligo/template removal asserted")
        return y
    sample=g.input("sample","single-cell lysate plus independent ERCC RNA",M.BIOLOGICAL,state=native_state("sample"),primary=True)
    primer=inp("rt_primer","source RT primer v3.2 selected eMDRT0001; N8DNA UMI",M.OLIGO,Construct(rt_primer()))
    rt=inp("rt","SuperScriptIII");first=prod("first","native ss cDNA plus independent RNA templates","rt")
    g.react("reverse_transcription","Reverse transcription 35°C5min/50°C50min;70°C15min",K.REVERSE_TRANSCRIPTION,((sample,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),(first,))
    peer_state=Scene();peer_state.strand("peer_copies",[role("other-well copies","independent first-strand DNA molecules with their own source well-barcode members and N8UMIs")]);peer_state.strand("peer_rna",[role("peer RNA","independent original cell/ERCC RNA templates and lysate residuals")])
    peers=inp("peer_wells","other independently barcoded wells; not a covalent concatenation",M.MOLECULAR,peer_state)
    pooled=prod("pooled","physically pooled independent well mixtures","rt")
    pooled.state.strand("peer_copies",[role("peer copies","other wells retain their own barcode/UMI identities; no barcode substitution or covalent joining")])
    g.react("pool_wells", "Collect four v3.2 plates into one cDNA reservoir", K.POOL,
            ((first,R.TEMPLATE),(peers,R.TEMPLATE)), (pooled,), changes_molecule=False,
            source="Sasagawa et al., Methods, Whole-transcript amplification, v3.2 paragraph")
    column_input = prod("column_input", "Selected aliquot for one of eight v3.2 purification columns", "rt")
    peer_columns = prod("peer_columns", "Remaining pooled cDNA routed to the other seven columns", "rt")
    g.react("allocate_columns", "Distribute the v3.2 reservoir pool across eight columns",
            K.SPLIT, ((pooled,R.TEMPLATE),), (column_input,peer_columns), changes_molecule=False)
    g.mark_terminal(Terminal(peer_columns.id,Disposition.UNRESOLVED,
                             "Parallel column lineages are outside the representative downstream workflow."))
    current=cleanup("pooled_column","DNA Clean & Concentrator5;20µl elution per column",column_input)
    tdt=inp("tdt","terminal deoxynucleotidyl transferase");rnase=inp("rnase_h","RNaseH; source tailing-mixture activity, not a separate prior incubation");datp=inp("datp","dATP",M.CONDITION)
    tailed=prod("tailed","native poly(dA)-tailed first DNA plus RNA hydrolysates/residuals","tail")
    g.react("tail_and_rnase_h","TdT plus RNaseH in one source mixture:37°C75s;65°C10min",K.TAILING,((current,R.TEMPLATE),(tdt,R.CATALYST),(rnase,R.CATALYST),(datp,R.CONDITION)),(tailed,))
    # Source physically distributes45µl into four approximately11µl reactions.
    aliquots=[]
    for n in range(4):
        aliquots.append(g.product("aliquot_"+str(n+1), "One of four physical TdT-mixture aliquots",
                                  M.MOLECULAR, state=tailed.state))
    g.react("split_four","Distribute45µl into four approximately11µl aliquots",K.SPLIT,((tailed,R.TEMPLATE),),tuple(aliquots),changes_molecule=False)
    tag=inp("tagging_primer","source M-dT23 tagging primer",M.OLIGO,Construct(tagging_primer()));pol=inp("wta_polymerase","MightyAmp DNA polymerase")
    suppression_order = Construct([seg("gM suppression primer", GM_PRIMER)],
                                  name="gM suppression primer")
    suppression = inp("suppression_primer", "gM primer; no source amine modification assigned",
                      M.OLIGO, suppression_order)
    amps=[]
    for n,aliquot in enumerate(aliquots,1):
        suffix="_"+str(n)
        second=prod("second"+suffix,"actual tagging-primer-extended second DNA plus first originals","second")
        g.react("second_strand"+suffix,"Tagging:98°C130s/40°C1min;0.2°C/s increment to68°C;68°C5min",K.EXTENSION,((aliquot,R.TEMPLATE),(tag,R.STRUCTURAL),(pol,R.CATALYST)),(second,))
        amp=prod("wta"+suffix,"suppression-PCR daughters plus unresolved originals/byproducts","wta")
        g.react("suppression_pcr"+suffix,"v3.2 suppression PCR, 9 cycles;98°C10s/65°C15s/68°C5min",K.PCR,((second,R.TEMPLATE),(suppression,R.STRUCTURAL),(pol,R.CATALYST)),(amp,),geometry=StrandPCRGeometry(
                    second.state,
                    (PCRStrandContact("second", suppression.id, suppression_order, len(M)),),
                    "The gM primer pairs at its M region on the tagging-primer extension. "
                    "The first-strand originals, variable tail and byproduct folding remain "
                    "separate features of the actual mixture.", symmetric_species=True))
        amps.append(amp)
    pooled_amp=prod("pooled_wta","pooled PCR mixtures from the representative column lineage","wta")
    g.react("pool_wta","Pool four PCR solutions from the representative column lineage",K.POOL,tuple((a,R.TEMPLATE) for a in amps),(pooled_amp,),changes_molecule=False)
    current=cleanup("wta_column","MinElute column;40µl water elution",pooled_amp)
    current=cleanup("wta_ampure","32µl AMPureXP;32µl final cDNA",current)
    amount = inp("shearing_mass", "5–10 ng amplified cDNA", M.CONDITION)
    shear_input = g.product("shearing_input", "Selected amplified cDNA in the Covaris tube",
                            M.MOLECULAR, state=current.state)
    remainder = g.product("wta_remainder", "Any untransferred amplified cDNA",
                          M.MOLECULAR, state=current.state)
    g.react("select_shearing_input", "Transfer the selected cDNA aliquot into the shearing tube",
            K.SAMPLING, ((current, R.TEMPLATE), (amount, R.CONDITION)),
            (shear_input, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Remaining stock amount and fate unassigned."))
    g.declare_reviewed_scope(("shearing_mass", "select_shearing_input"), source)
    shear=inp("covaris","Covaris LE220 shearing",M.CONDITION)
    fragmented=prod("fragmented","sheared native WTA DNA mixture","fragment")
    g.react("fragment","Physical cDNA shearing",K.FRAGMENTATION,((shear_input,R.TEMPLATE),(shear,R.CONDITION)),(fragmented,))
    current=cleanup("fragment_cleanup","DNA Clean & Concentrator5;10µl water",fragmented)
    mix=inp("endprep_mix","KAPA End repair & A-tailing Enzyme");tailed_frag=prod("tailed_fragments","native end-repaired3′A-tailed fragments","tailed_fragments")
    g.react("endprep","Source combined end-repair/A-tail mix;37°C60min then65°C30min",K.END_REPAIR,((current,R.TEMPLATE),(mix,R.CATALYST)),(tailed_frag,))
    adapter=inp("adapter","source truncated rYshapeP5/rYshapeP7LT06",M.ADAPTER,truncated_adapter_scene());ligase=inp("ligase","KAPA DNA ligase")
    ligated=g.product("ligated", "Native LT-ligated precursor strands", M.MOLECULAR,
                      state=native_state("ligated", tailed=tailed_frag.state, adapter=adapter.state))
    lt_end = adapter.state.overhangs[0]
    rt_ends = tuple(end for end in tailed_frag.state.overhangs
                    if end.strand in ("rt_end", "rt_opposite"))
    g.react("ligate","Adapter ligation20°C15min",K.LIGATION,((tailed_frag,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),geometry=AdapterLigationGeometry.known("cohesive", tailed_frag.state, adapter.state,
        contact_pairs=tuple((lt_end, end) for end in rt_ends),
        statement="The source LT strand provides 3′T at either 3′A end of the selected RT-end fragment. "
                  "Other fragment classes and short-arm sealing remain unresolved."))
    current=cleanup("ligation_cleanup","18µl AMPureXP per22µl ligation;20µl water",ligated)
    pcr_input = g.product("ligation_pcr_input", "18 µL of recovered adapter-ligated cDNA",
                          M.MOLECULAR, state=current.state)
    reserve = g.product("ligation_reserve", "Remaining ligated cDNA outside PCR",
                        M.MOLECULAR, state=current.state)
    g.react("allocate_ligation_pcr", "Draw the 18 µL indexing-PCR input", K.SPLIT,
            ((current, R.TEMPLATE),), (pcr_input, reserve), changes_molecule=False)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             "The source does not assign a downstream use."))
    fstate=Construct([seg("P5-gMac",P5_GMAC,note="source two3′-proximal phosphorothioate bonds; no extra nucleotide")]);f=inp("p5_gmac","P5-gMac_hybrid",M.OLIGO,fstate)
    r=inp("tpc2","TPC2 with terminal phosphorothioate bond",M.OLIGO,Construct([seg("TPC2",TPC2,note="source terminal phosphorothioate bond")]))
    libpol=inp("library_polymerase","KAPA HiFi ready mix");library=prod("amplified_library","native primer-selected library daughters plus unresolved originals","library",M.LIBRARY)
    g.react("library_pcr","P5-gMac/TPC2 selective PCR8cycles;98°C45s initial denaturation",K.PCR,((pcr_input,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(libpol,R.CATALYST)),(library,),geometry=StrandPCRGeometry(
                pcr_input.state,
                (PCRStrandContact("native_ligated_opposite", f.id, fstate,
                                  len(GM_PRIMER + "AC")),),
                "P5-gMac contacts the internal gM–AC site of the selected cleaned, ligated "
                "opposite strand. TPC2 binds the subsequent copied strand. Other sheared "
                "endpoints and their fill products remain unresolved."))
    final=cleanup("library_cleanup","40µl AMPureXP per50µl PCR;20–30µl water",library)
    concentration = g.product("quanti_fluor_aliquot", "Library concentration sample", M.QC)
    sizing = g.product("agilent_sizing_aliquot", "Library sizing sample", M.QC)
    retained = g.product("library_after_qc", "Library retained for sequencing",
                         M.LIBRARY, state=final.state)
    g.react("allocate_library_qc", "Withdraw separate aliquots for final library QC",
            K.SPLIT, ((final, R.TEMPLATE),), (concentration, sizing, retained),
            changes_molecule=False)
    for identifier, sample, label in (
        ("quantify", concentration, "QuantiFluor dsDNA concentration"),
        ("size", sizing, "Agilent High Sensitivity DNA sizing"),
    ):
        assay = inp(identifier + "_assay", label, M.CONDITION)
        result = g.product(identifier + "_result", label, M.QC)
        g.react(identifier, label, K.GENERIC,
                ((sample, R.TEMPLATE), (assay, R.CONDITION)), (result,),
                changes_molecule=False, source=source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, "Independent analytical material."))
        g.declare_reviewed_scope((assay.id, identifier), source)
    g.declare_reviewed_scope(("allocate_ligation_pcr", "allocate_library_qc", retained.id), source)
    run_source = "Published Quartz-Seq2 PMC5845169 Methods, Sequencing"
    platform = g.input("sequencing_platform", "NextSeq 500 or HiSeq 2500",
                       M.CONDITION, source=run_source)
    custom_read1 = g.input("custom_read1", "HPLC-purified Read1DropQuartz sequencing primer",
                           M.OLIGO, state=Construct([seg("Custom Read 1", READ1_DROPQUARTZ)]),
                           source=run_source)
    submitted = g.product("submitted_library", "QC-retained library submitted for sequencing",
                          M.LIBRARY, state=retained.state)
    g.react("submit_library", "Submit the retained Quartz-Seq2 library and custom Read 1 primer",
            K.GENERIC, ((retained, R.TEMPLATE), (platform, R.CONDITION),
                        (custom_read1, R.STRUCTURAL)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((platform.id, custom_read1.id, "submit_library", submitted.id), run_source)
    sequenced = Construct(submitted.state.strands["daughter"].segs,
                          name="Retained Quartz-Seq2 v3.2 PCR daughter")
    g.sequence(submitted,SequencingPlan(library=sequenced,primers=SEQ_PRIMERS,acquired_roles=("Read 1","Index 1 (i7)","Read 2"),read_lengths={"Read 1":23,"Index 1 (i7)":6,"Read 2":63},read_uses={"Read 1":"extract","Read 2":"include","Index 1 (i7)":"demultiplex"},limitation="The published Methods name NextSeq 500 and HiSeq 2500 without assigning an instrument to this representative v3.2 library. The selected mask is 23/6/63 with custom Read1DropQuartz. The separate v3.1 mask is 22/6/64–118. The source processing often trims Read 2 to 62 bases; v3.2 acquires 63 cycles. The cell barcode identifies the well, the eight-base UMI labels an original RNA-derived copy, and ERCC and cell RNA remain independent."))
    reviewed=('endprep_mix','fragment_cleanup_medium','library_cleanup_medium','library_cleanup_retained','ligation_cleanup_medium','pooled_column_medium','rt','wta_ampure_medium','wta_column_medium','sample','rt_primer','reverse_transcription','peer_wells','pool_wells','allocate_columns','pooled_column','tdt','rnase_h','datp','tail_and_rnase_h','split_four','tagging_primer','wta_polymerase','suppression_primer','second_strand_1','suppression_pcr_1','second_strand_2','suppression_pcr_2','second_strand_3','suppression_pcr_3','second_strand_4','suppression_pcr_4','pool_wta','wta_column','wta_ampure','covaris','fragment','fragment_cleanup','endprep','adapter','ligase','ligate','ligation_cleanup','p5_gmac','tpc2','library_polymerase','library_pcr','library_cleanup')
    g.declare_reviewed_scope(reviewed,source)
    return g.require_publishable()
