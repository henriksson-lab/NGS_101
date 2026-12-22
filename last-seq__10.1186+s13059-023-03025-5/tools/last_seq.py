"""Molecular model for LAST-seq (Lyu and Chen, 2023)."""
from __future__ import annotations

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow,
                      feature, oligo, complement_segments)
from pcr import PCRGeometry, PCRPrimer
from chemdraw import revcomp
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import molecule, role
from topology import HairpinTopology


def seg(name, bases, tag=None, **kw):
    return Segment(name, bases, tag, **kw)


T7_PROMOTER = "TAATACGACTCACTATAGGG"
RANDOM_RT_HANDLE = "TACACGACGCTCTTCCGATCT"
RANDOM_RT = RANDOM_RT_HANDLE + "NNNNNN"
DTRU_LINKER = "CCACCTTTCATTCACCCT"
DTRU_DNA = "TTTTTT"
DTRU_RNA = "U" * 19
DTRU_TAIL = DTRU_LINKER + DTRU_DNA + DTRU_RNA
HAIRPIN_LINKER_ARM = "GGGTGAATGAAAGGTGG"
HAIRPIN_CORE = "CTCTAATACGACTCACTATAGGGAGACGTGTGCTCTTCCGATCT"
HAIRPIN_CLOSING_ARM = "TCGTATTAGAG"
CELL_BARCODE_LEN = 6
UMI_LEN = 8
BC2 = "GTATCC"
BC2_HAIRPIN = HAIRPIN_LINKER_ARM + HAIRPIN_CORE + "N" * UMI_LEN + BC2 + HAIRPIN_CLOSING_ARM
BC2_HAIRPIN_TOPOLOGY = HairpinTopology(
    "LAST-seq BC2 hairpin module", BC2_HAIRPIN,
    first_stem_start=len(HAIRPIN_LINKER_ARM),
    second_stem_start=len(BC2_HAIRPIN) - len(HAIRPIN_CLOSING_ARM),
    stem_length=len(HAIRPIN_CLOSING_ARM), colour="var(--c-cbc)")

# Additional file 2, Table S3 library primers (NEBNext1 shown; index window CGTGAT).
NEBNEXT_UNIVERSAL = il.NEBNEXT_UNIVERSAL_PRIMER          # printed with a 3' phosphorothioate
NEBNEXT_INDEX_5 = "CAAGCAGAAGACGGCATACGAGAT"
NEBNEXT_INDEX_3 = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"  # printed ...GATC*T
NEBNEXT_INDEX_LEN = 6
LIB_P5 = "AATGATACGGCGACCACCGAGATCTACAC"
LIB_P7 = "CAAGCAGAAGACGGCATACGAGAT"


def _overlap_3prime_site(primer: str, site: str) -> int:
    """Longest primer 3' end found verbatim in ``site``."""
    for k in range(len(primer), 0, -1):
        if primer[-k:] in site:
            return k
    return 0


# Computed annealing of the Table S3 primers on the RT-product ends: the NEBNext
# primers have 21-nt 3' sites on the RandomRT handle / hairpin PCR handle, whereas the
# short P5/P7 primers have only 5 and 3 nt there.  Methods name "P5/P7 primers" for
# the first 8-cycle PCR; see CAVEAT.
NEB_SITE_NT = (_overlap_3prime_site(NEBNEXT_UNIVERSAL, RANDOM_RT_HANDLE),
               _overlap_3prime_site(NEBNEXT_INDEX_3, HAIRPIN_CORE))
SHORT_SITE_NT = (_overlap_3prime_site(LIB_P5, RANDOM_RT_HANDLE),
                 _overlap_3prime_site(LIB_P7, HAIRPIN_CORE))
if min(NEB_SITE_NT) < 18 or max(SHORT_SITE_NT) >= 10:
    raise ValueError("LAST-seq PCR primer site computation changed: %r %r"
                     % (NEB_SITE_NT, SHORT_SITE_NT))

CELL_FEATURE = feature("last_cell_barcode", "cell_barcode", "whitelist",
                       whitelist="Supplementary Table S3")
UMI_FEATURE = feature("last_umi", "umi", "random")
PROMOTER_OFFSET = HAIRPIN_CORE.index(T7_PROMOTER)


def hairpin_parts():
    return [seg("hairpin linker arm", HAIRPIN_LINKER_ARM),
            seg("leading hairpin segment", HAIRPIN_CORE[:PROMOTER_OFFSET]),
            seg("T7 promoter", T7_PROMOTER, "t7"),
            seg("hairpin PCR-side sequence", HAIRPIN_CORE[PROMOTER_OFFSET + len(T7_PROMOTER):]),
            seg("UMI", "N"*8,"umi",placeholder=True,feature=UMI_FEATURE),
            seg("cell barcode",BC2,"cbc",feature=CELL_FEATURE),seg("closingarm",HAIRPIN_CLOSING_ARM)]

def tail_parts():
    return [seg("paired DNA linker", DTRU_LINKER[:-1]), seg("junction dT", DTRU_LINKER[-1]),
            seg("dT6",DTRU_DNA),seg("rU19",DTRU_RNA,note="19 physical RNA uridines"),
            seg("physicalterminalddC","C",note="source /3ddC/ adds physical C without a 3′ hydroxyl")]

def capture_primer():return [*hairpin_parts(),*tail_parts()]

def capture_scene(primer_state=None):
    sc=Scene()
    parts = capture_primer() if primer_state is None else primer_state.strands["primer"].segs
    sc.strand("primer",parts,mod3="ddC-blocked",label="assembled capture primer")
    capture_nt = len(DTRU_DNA + DTRU_RNA) + 1
    body = role("original RNA body and variable poly(A) flank")
    sc.anneal("RNA", [body, seg("representative poly(A) pairing window", "A" * capture_nt, note="RNA")],
              to="primer", pair=("representative poly(A) pairing window", "junction dT"),
              unpaired=(body.name,), label="original RNA")
    sc.mark("primer", "junction dT", "dT region paired with RNA for RNase H", through="dT6")
    sc.strand("genomicDNA",[role("possible independent genomicDNA/othercellularpolymers; puritynotasserted")])
    return sc

def primer_ligation_geometry(hairpin, tail):
    sc = Scene()
    sc.strand("hairpin", list(hairpin), label="Source folded hairpin represented by its strand")
    tail_parts = tail.strands["rU-dT"].segs
    sc.anneal("rU-dTmodule", tail_parts, to="hairpin",
              pair=(tail_parts[0].name, hairpin.segments[0].name),
              unpaired=tuple(part.name for part in tail_parts[1:]),
              mod5=tail.strands["rU-dT"].mod5, mod3=tail.strands["rU-dT"].mod3)
    sc.ligation_end("hairpin", hairpin.segments[-1].name, kind="splinted",
                    polarity="3-prime", owner="substrate")
    sc.ligation_end("rU-dTmodule", tail_parts[0].name, kind="splinted",
                    polarity="5-prime", owner="adapter")
    return AdapterLigationGeometry.known(
        "splinted", sc,
        statement="Source Table S3 and Fig. S3 show the complementary linker and the E. coli DNA "
                  "ligase nick closure. The terminal ddC remains a physical 3′ blocker.")

def promoter_scene():
    sc = Scene()
    hairpin, tail = hairpin_parts(), tail_parts()
    sc.strand("capture primer", [*hairpin, *tail], mod3="ddC", label="original capture primer")
    context = [role("original RNA body"), role("retained poly(A) RNA"),
               role("new DNA before the paired linker; extent unresolved")]
    copied = complement_segments([*hairpin[2:], tail[0]])
    sc.anneal("RNA–DNA template", [*context, *copied], to="capture primer",
              pair=("T7 promoter'", "T7 promoter"), unpaired=tuple(part.name for part in context),
              label="original RNA with its covalent 3′ DNA extension")
    sc.junction("RNA–DNA template", context[1].name, context[2].name, "RNA-to-DNA backbone junction")
    sc.mark("RNA–DNA template", "T7 promoter'", "duplex T7 promoter")
    sc.note("RNA–DNA template", "Regional view. The nick coordinate, poly(A) remainder and upstream extension limit remain unresolved.")
    sc.strand("residuals",[role("RNaseH-cleaved originalRNA3′fragments, carrier/spikeRNA, residualprimerRNA and independentgenomicDNA; hydrolysisnotphysicalremoval")])
    return sc

def arna_scene():
    sc=Scene();sc.strand("aRNA",[role("T7initiatedRNA5′footprint fromsourcehairpin; nativeendpointunassigned"),seg("RNAcopiedUMI","N"*8,"umi",placeholder=True,feature=UMI_FEATURE),seg("RNAcopiedBC2",BC2,"cbc",feature=CELL_FEATURE),seg("RNAcopiedclosingarm",HAIRPIN_CLOSING_ARM.replace("T","U")),role("RNAcopyoflinker/polyAcontext and antisensetranscript; physicalU, junctionextentunassigned")],label="antisenseRNA copies; linear amplification")
    sc.strand("originals",[role("originalRNA–DNAtemplate/promoter and physicalddCcaptureprimer persist; not consumedbytranscription")])
    sc.strand("residuals",[role("carrier/spike/otherRNA, independentgenomicDNA/possibleofftargetcopies and primer/RNaseHfragments; unknownclassrecovery")])
    return sc

def random_rt_scene():
    sc=Scene();sc.strand("cDNA",[seg("RandomRT handle",RANDOM_RT_HANDLE),seg("randomN6","N"*6,placeholder=True,note="randomprimingpositions, not a newUMI"),role("actualssDNAcopyofantisenseRNA; nativeendpointunassigned"),role("copiedsourceUMI; orientationunassigned",length_bp=8,molecular_feature=UMI_FEATURE),role("copiedsourcecellbarcode; orientationunassigned",length_bp=6,molecular_feature=CELL_FEATURE)],label="actualincoming firstssDNA, not anannealedunextendedRTprimer")
    sc.strand("aRNA",[role("independent originalaRNAtemplates; physicalU; noRNAremovaloperation assigned")])
    sc.strand("template_residuals",[role("possible originalssRNA–DNAtemplate/captureprimer/carrier/spike/cleavedRNA/oligos and independentgenomicDNA/possibleofftargetcopies; physicalrecoveryunassigned")])
    return sc


FINAL_LIBRARY = Construct([
    seg("P5", LIB_P5, "p5"),
    seg("Read 1 arm", NEBNEXT_UNIVERSAL[len(LIB_P5):], "r1"),
    seg("random-primer N6", "N" * 6, placeholder=True, length_bp=6),
    seg("aRNA-derived cDNA", "X" * 38, placeholder=True),
    role("T-Acontext; sourceFigureS8 labels26bp, exactnickposition notassigned"),
    seg("rU-dT linker complement", revcomp(DTRU_LINKER[:-1]), "tso"),
    seg("hairpin closing-arm complement", revcomp(HAIRPIN_CLOSING_ARM)),
    seg("cell barcode", revcomp(BC2), "cbc",
        feature=CELL_FEATURE),
    seg("UMI", "N" * UMI_LEN, "umi", placeholder=True, feature=UMI_FEATURE),
    seg("Read 2 arm (NEBNext index primer)", revcomp(NEBNEXT_INDEX_3), "r2"),
    seg("i7 reverse complement", "I" * NEBNEXT_INDEX_LEN, "cbc", placeholder=True,
        feature=feature("last_sample_index", "sample_index", "whitelist",
                        whitelist="NEBNext1-9 and NEBNext12 index primers, Table S3")),
    seg("P7 reverse complement", revcomp(LIB_P7), "p7"),
], name="LAST-seq library")

SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
_errors = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                    required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _errors:
    raise ValueError("LAST-seq final library: " + "; ".join(_errors))


TITLE = "LAST-seq — direct linear amplification of single-stranded RNA"
NOTES = "01_last-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1186/s13059-023-03025-5">'
          'Lyu and Chen, <i>Genome Biology</i> (2023)</a>.')
SUMMARY = ("A ligated hairpin/rU-dT primer installs a short duplex T7 promoter at an mRNA’s "
           "3′ end. T7 polymerase then amplifies the original RNA directly, before any reverse transcription.")
CAVEAT = ("Published PCR-stage ambiguity: Methods names shortP5/P7 primers for8-cycle firstPCR, then furtherPCR, while sourceFigureS8 displays NEBNextUniversal/Index endpoints. TableS3 suppliesboth families. Source shortP5/P7 have only%d/%d nt3′matches onknownRT/hairpinends versus%d/%d forNEBNext. This graph preservesnamedP5/P7 reagentinput and actualssDNAprecursor while leaving firstcycle/productassembly unavailable; it doesnot silentlysubstituteNEBNext asactualfirstPCR. The unassignedsecondPCR is not assigned to a particularfamily/cyclecount. Endpointreference followsoriginalFigS8 without claimingstageidentity. SourceBC5 andBC7 bothprintCAGGAA despite80selectedbarcodes; BC2(GTATCC) is the selectedexample, no correctioninvented. " % (SHORT_SITE_NT+NEB_SITE_NT))
FINAL_CAPTION = ("Completed LAST-seq library from Figure S8a and Table S3, with "
                 "the BC2 example and a variable poly(A) interval.")
READ_LENGTHS = {"Read 1": 50, "Read 2": 25}
PCR_PRIMER_EXCEPTIONS = {}


def oligos():
    yield oligo("rU-dT module", [seg("linker", DTRU_LINKER, "tso"),
                                  seg("dT6", DTRU_DNA), seg("rU19", DTRU_RNA), seg("physicalterminalddC","C")],
                mods="5′ phosphate; 3′ ddC")
    yield oligo("NEBNext Universal (Table S3)",
                [seg("P5", LIB_P5, "p5"),
                 seg("Read 1 arm", NEBNEXT_UNIVERSAL[len(LIB_P5):], "r1")],
                mods="3′-terminal phosphorothioate (printed C*T)")
    yield oligo("NEBNext index primer (Table S3)",
                [seg("P7", NEBNEXT_INDEX_5, "p7"),
                 seg("i7 index", "I" * NEBNEXT_INDEX_LEN, "cbc", placeholder=True),
                 seg("Read 2 arm", NEBNEXT_INDEX_3, "r2")],
                mods="3′-terminal phosphorothioate (printed C*T)")
    yield oligo("P5 (Table S3)", [seg("P5", LIB_P5, "p5")])
    yield oligo("P7 (Table S3)", [seg("P7", LIB_P7, "p7")])
    yield oligo("RandomRT primer6", [seg("Read 1 handle", RANDOM_RT_HANDLE, "r1"),
                                      seg("N6", "N" * 6, placeholder=True)])


def first_pcr_state():
    # The 8-cycle product must still carry both template handles that the completed
    # library (Figure S8a, Table S3) retains: the RandomRT handle and the T7-transcribed
    # hairpin segment (GGG + Read 2-side sequence), with the copied UMI and well barcode
    # between them.  The bases are the printed oligo sequences; the interval assembly is
    # inferred.  Outer additions from the Methods-named short P5/P7 primers are not drawn
    # because their 3' ends match only SHORT_SITE_NT nt of these handles (see CAVEAT).
    t7_start = PROMOTER_OFFSET + len(T7_PROMOTER) - 3      # T7 initiates at the GGG
    top = [seg("RandomRT handle", RANDOM_RT_HANDLE, "r1", inferred=True),
           seg("random-primer N6", "N" * 6, placeholder=True),
           seg("aRNA-derived cDNA", "X" * 38, placeholder=True),
           seg("rU-dT linker complement", revcomp(DTRU_LINKER[:-1]), "tso", inferred=True),
           seg("hairpin closing-arm complement", revcomp(HAIRPIN_CLOSING_ARM), inferred=True),
           seg("cell barcode", revcomp(BC2), "cbc", inferred=True, feature=CELL_FEATURE),
           seg("UMI", "N" * UMI_LEN, "umi", placeholder=True, feature=UMI_FEATURE),
           seg("T7-transcribed hairpin segment complement", revcomp(HAIRPIN_CORE[t7_start:]),
               "r2", inferred=True)]
    sc = Scene()
    sc.strand("top", top, label="INFERRED — carried interval between the RandomRT handle and the "
                                "T7-transcribed hairpin segment; short-P5/P7 additions not assignable")
    bottom = complement_segments(top)
    sc.anneal("bottom", bottom, to="top", pair=(bottom[-1].name, top[0].name))
    sc.strand("originals",[role("possible originalssDNA/aRNA, RNA–DNAtemplate/promoter, physicalcaptureprimer/ddC, carrier/spikeRNA, independentgenomicDNA/possibleofftargetcopies; classrecoveryunassigned")])
    return sc


def protocol_graph():
    from protocol_graph import Terminal,Disposition
    g=ProtocolGraph(TITLE,authority=SOURCE)
    M,I,K=MaterialKind,InputRole,StepKind
    def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
    def op(i,l,k,x,extra,state,kind=M.MOLECULAR):
        y=g.product(i+"_out",l,kind,state=state);g.react(i,l,k,((x,I.TEMPLATE),*extra),(y,));return y
    def clean(i,l,x):
        sel=inp(i+"_selection",l,M.SELECTION);y=g.product(i+"_out",l+"retainedmixture",x.kind,state=x.state);w=g.product(i+"_waste","physicalnonretainedfraction",M.WASTE)
        g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(sel,I.SELECTION)),(y,w));g.discard(w,"Actualphysicalnonretainedfraction; no completeclassclearanceasserted.");return y
    h=inp("hairpin","originalBC2hairpinDNA; N8UMI/6ntwellbarcode",M.OLIGO,Construct(hairpin_parts()))
    tailstate=Scene();tailstate.strand("rU-dT",tail_parts(),mod5="p",mod3="ddC")
    tail=inp("ru_dt","source5′P mixedDNA/rU19/physicalterminalddCmodule",M.OLIGO,tailstate)
    lig=inp("ecoli_ligase","EcoliDNAligase16°C30min",M.CATALYST)
    primer_source = "Published LAST-seq Methods, Preparing the LAST-seq primer, and Fig. S3a–c."
    geometry = primer_ligation_geometry(h.state, tail.state)
    aligned = g.product("aligned_primer_modules", "Annealed hairpin and rU-dT modules in the ligation tube",
                        M.OLIGO, state=geometry.scenes[0])
    g.react("align_primer_modules", "Pair the complementary linker within the primer assembly",
            K.HYBRIDIZATION, ((h,I.TEMPLATE),(tail,I.STRUCTURAL)), (aligned,), source=primer_source)
    assembled=Scene()
    assembled.strand("primer", [*h.state, *tail.state.strands["rU-dT"].segs],
                     mod3="ddC-blocked", label="Covalently assembled capture primer")
    assembled.junction("primer", h.state.segments[-1].name,
                       tail.state.strands["rU-dT"].segs[0].name, "E. coli DNA ligase nick closure")
    capture=g.product("captureprimer","assembledcaptureprimer",M.OLIGO,state=assembled)
    g.react("assemble","Seal the nick between the aligned primer modules",K.LIGATION,
            ((aligned,I.TEMPLATE),(aligned,I.STRUCTURAL),(lig,I.CATALYST)),(capture,),
            geometry=geometry, source=primer_source)
    g.declare_reviewed_scope(("align_primer_modules", aligned.id), primer_source)
    capture=clean("primer_page","10%ureaPAGE;300µMNaOAc sourceunit;ethanolprecipitation",capture)
    sample=Scene();sample.strand("RNA",[role("singlecellRNA; physicalU andnativepolyA")]);sample.strand("other",[role("independent cellularDNA/otherpolymers")])
    cell=g.input("cell","onecell in2µllysisbuffer; selected10wellpoolroute",M.BIOLOGICAL,state=sample,primary=True)
    carrier=inp("carrier","60pg physicalRNAcarrier",M.MOLECULAR,Construct([seg("sourcecarrierRNA","AUCCGUCAGGUUUUCCUGAC")]))
    spike=inp("spike","independentERCCRNA source1:1000000; A60is separatealternative",M.MOLECULAR)
    ly=inp("lysis","0.1%Triton/RNaseinhibitor/dNTP;65°C5min/ice")
    lysed=g.product("lysed","nativeRNA plusindependentcarrier/spike andcaptureprimer",M.MOLECULAR,state=capture_scene(capture.state))
    lysed.state.strand("carrier",[role("independent60pgsourcecarrierRNA; no covalentjoining")]);lysed.state.strand("spike",[role("independentERCCRNA; samecaptureoperations applytoeligibleRNA")])
    g.react("lyse","Lyse independentlybarcodedcellwell",K.THERMAL_TREATMENT,((cell,I.TEMPLATE),(capture,I.STRUCTURAL),(carrier,I.SPIKE_IN),(spike,I.SPIKE_IN),(ly,I.CONDITION)),(lysed,))
    dry=inp("evaporation","Vacufuge30°C25min");x=op("dry","Evaporate eachsourcewelllysate",K.THERMAL_TREATMENT,lysed,((dry,I.CONDITION),),lysed.state)
    rh=inp("rnase_h","RNaseH0.02U/µl; nicksoriginalRNA withinRNA/dT hybrid",M.CATALYST);kl=inp("klenow","Klenowexo−0.3U/µl plusdNTP;37°C30min",M.CATALYST)
    x=op("install_promoter","Nick the poly(A)/dT region and extend the original RNA to form the duplex T7 promoter",K.EXTENSION,x,((rh,I.CATALYST),(kl,I.CATALYST)),promoter_scene())
    peers=inp("other_wells","nineother independent sourcebarcodedcelllysates/promotertemplates",M.MOLECULAR,promoter_scene());pooled=g.product("pooled","tenindependentwellmixtures pooled; not concatenated",M.MOLECULAR,state=x.state)
    g.react("pool","Physicallypool10barcodedlysates;80wellroute is separate",K.POOL,((x,I.TEMPLATE),(peers,I.TEMPLATE)),(pooled,),changes_molecule=False)
    x=clean("pool_cleanup","0.5×Alinebeads+1.3×buffer;rehydratebeadsin25µlIVTmix",pooled)
    t7=inp("t7","T7RNApolymerase2.5U/µl",M.CATALYST);ntp=inp("ivt_mix","sourceNTP1.25mM/Mg/DTT;37°Covernight≤16h")
    x=op("ivt","DirectlinearIVT from originalRNA–DNApromotertemplate",K.TRANSCRIPTION,x,((t7,I.CATALYST),(ntp,I.CONDITION)),arna_scene())
    x=clean("arna_cleanup","0.8× bead cleanup of the aRNA",x)
    rt_source = "Published LAST-seq Methods, PMC10413806, Library preparation of the amplified products"
    rp = g.input("random_rt", "RandomRT primer 6", M.OLIGO,
                 state=Construct([seg("RandomRT", RANDOM_RT)]), source=rt_source)
    annealing_program = g.input("random_rt_program", "70 °C for 2 min, then cool on ice",
                                M.CONDITION, source=rt_source)
    rt_dntps = g.input("random_rt_dntps", "0.5 µL of 10 mM dNTPs in the annealing mix",
                       M.MOLECULAR, source=rt_source)
    annealed = g.product("random_rt_annealed", "Heated and cooled aRNA with random RT primer",
                         M.MOLECULAR, state=x.state)
    rt_primer = g.product("random_rt_carried", "RandomRT primer already in the annealing mix",
                          M.OLIGO, state=rp.state)
    rt_nt = g.product("random_rt_dntps_carried", "dNTPs already in the annealing mix", M.MOLECULAR)
    g.react("random_rt_anneal", "Incubate the aRNA with random RT primer and dNTPs",
            K.THERMAL_TREATMENT, ((x,I.TEMPLATE),(rp,I.STRUCTURAL),(rt_dntps,I.STRUCTURAL),
                                  (annealing_program,I.CONDITION)),
            (annealed,rt_primer,rt_nt), source=rt_source, changes_molecule=False)
    g.declare_reviewed_scope((rt_dntps.id, annealing_program.id, "random_rt_anneal"), rt_source)
    rt = inp("ssiv", "SuperScript IV; 23 °C for 10 min, 50 °C for 15 min and 80 °C for 10 min", M.CATALYST)
    x = op("rt", "Copy the aRNA after random-primer annealing", K.REVERSE_TRANSCRIPTION,
           annealed, ((rt_primer,I.STRUCTURAL),(rt_nt,I.STRUCTURAL),(rt,I.CATALYST)), random_rt_scene())
    p5=inp("methods_p5","Methods first-PCR P5 (Table S3 short P5; stage applicability open)",M.OLIGO,Construct([seg("shortP5",LIB_P5)]));p7=inp("methods_p7","Methods first-PCR P7 (Table S3 short P7; stage applicability open)",M.OLIGO,Construct([seg("shortP7",LIB_P7)]))
    first_pcr_source = "Published LAST-seq Methods, PMC10413806 JATS line 167"
    q5 = g.input("q5", "Q5 High-Fidelity Master Mix for the first library PCR",
                 M.MOLECULAR, source=first_pcr_source)
    pol = g.product("q5_polymerase", "Polymerase from that Q5 master mix", M.CATALYST)
    q5_components = g.product("q5_components", "Other molecular components of that master mix",
                              M.MOLECULAR)
    g.react("q5_inventory", "Identify co-present Q5 master mix contributions", K.GENERIC,
            ((q5,I.TEMPLATE),),(pol,q5_components),changes_molecule=False,source=first_pcr_source)
    program = g.input("first_pcr_program", "Eight amplification cycles before 0.9× bead recovery",
                      M.CONDITION, source=first_pcr_source)
    g.declare_reviewed_scope((program.id, "q5_inventory"), first_pcr_source)
    amp=g.product("first_pcr","source8cyclePCRoutput; firstcycleassemblyunassigned",M.MOLECULAR,state=first_pcr_state())
    g.react("first_pcr_step","Methods8cyclePCR withnamedP5/P7; sourcephaseconflictbounded",K.PCR,((x,I.TEMPLATE),(p5,I.STRUCTURAL),(p7,I.STRUCTURAL),(pol,I.CATALYST),(q5_components,I.STRUCTURAL),(program,I.CONDITION)),(amp,),geometry=PCRGeometry.unavailable(x.state,reason="ActualrandomRTssDNA input; TableS3shortP5/P7 lack fullnativefirstcyclesites. Sourceknown8cyclePCRpreserved without silentlyusingNEBNext endpointsastemplate or assertedreactionreagents."))
    x=clean("pcr1_cleanup","0.9×Alinebeads",amp)
    f=inp("further_forward","NEBNext Universal primer (Table S3; PCR stage not stated)",M.OLIGO,Construct([seg("P5",LIB_P5,"p5"),seg("Read 1 arm",NEBNEXT_UNIVERSAL[len(LIB_P5):],"r1")]));r=inp("further_reverse","NEBNext index primer (Table S3; index member and PCR stage not stated)",M.OLIGO,Construct([seg("P7",NEBNEXT_INDEX_5,"p7"),seg("i7 index","N"*NEBNEXT_INDEX_LEN,"cbc",placeholder=True),seg("Read 2 arm",NEBNEXT_INDEX_3,"r2")]))
    further_pol = inp("further_polymerase", "Further PCR catalyst; formulation unassigned", M.CATALYST)
    endpoint_source = "Published LAST-seq Figure S8a and Supplementary Table S3."
    lib = g.product("amplified_library", "Completed LAST-seq library represented in Figure S8a",
                    M.LIBRARY, state=FINAL_LIBRARY, source=endpoint_source)
    g.react("further_pcr", "Recover the completed library after further PCR", K.PCR,
            ((x,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(further_pol,I.CATALYST)), (lib,),
            geometry=PCRGeometry.unavailable(
                x.state, reason="Figure S8a specifies both ends of the completed library. "
                                "The Methods leave their exact PCR-stage assignment open."),
            source=endpoint_source)
    retained = clean("final_cleanup", "Retain the further-PCR library on purification beads", lib)
    eluent = g.input("final_eluent", "11 µL 0.1× TE", M.CONDITION,
                     source=first_pcr_source)
    x = g.product("final_eluate", "Recovered LAST-seq library in 0.1× TE",
                  M.LIBRARY, state=retained.state)
    g.react("final_elution", "Elute the cleaned library for sequencing", K.EXTRACTION,
            ((retained, I.TEMPLATE), (eluent, I.CONDITION)), (x,),
            changes_molecule=False, source=first_pcr_source)
    g.declare_reviewed_scope((eluent.id, "final_elution"), first_pcr_source)
    acquisition_source = "Published LAST-seq Methods, PMC10413806, sequencing paragraph"
    instrument = g.input("nextseq_550", "Illumina NextSeq 550 with High Output v2.5",
                         M.CONDITION, source=acquisition_source)
    submitted = g.product("submitted_library", "Retained LAST-seq library for sequencing",
                          M.LIBRARY, state=x.state)
    g.react("submit_library", "Present the cleaned library for paired-end sequencing",
            K.GENERIC, ((x, I.TEMPLATE), (instrument, I.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, "submit_library", submitted.id), acquisition_source)
    g.sequence(submitted,SequencingPlan(library=submitted.state, primers=SEQ_PRIMERS, acquired_roles=("Read 1","Read 2"),read_lengths={"Read 1":50,"Read 2":25},read_uses={"Read 1":"include","Read 2":"extract"},unassigned_roles=("Index 1 (i7)",),limitation="Published NextSeq 550 High Output v2.5 with Read 1 at 50 bases and Read 2 at 25 bases; cartridge capacity and index acquisition remain open. R2sourcehairpin8ntUMI+6ntwellbarcode+11ntclosingarm; native6ntNEBindexfamily separatefromunassignedindexacquisition. Physicalcarrier/spike/originalRNA do not disappear by nonamplification or computationalQC."))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g.require_publishable()
REVIEWED=("hairpin","ru_dt","ecoli_ligase","assemble","primer_page_selection","primer_page","cell","carrier","spike","lysis","lyse","evaporation","dry","rnase_h","klenow","install_promoter","other_wells","pool","pool_cleanup_selection","pool_cleanup","t7","ivt_mix","ivt","arna_cleanup_selection","arna_cleanup","random_rt","ssiv","rt","methods_p5","methods_p7","q5","first_pcr_step","pcr1_cleanup_selection","pcr1_cleanup","further_forward","further_reverse","further_polymerase","further_pcr","final_cleanup_selection","final_cleanup","final_cleanup_out")
