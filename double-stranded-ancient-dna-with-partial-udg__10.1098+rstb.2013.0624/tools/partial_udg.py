"""Rohland et al. 2015 partial-UDG double-stranded ancient-DNA library."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from base_conversion import PartialUDGProduct
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Row, Scene, Workflow, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

TITLE = "Double-stranded ancient DNA with partial UDG"
NOTES = "01_partial-udg-ds-adna.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1098/rstb.2013.0624">Rohland et al., <i>Philosophical Transactions B</i> (2015)</a>.'
SUMMARY = ("The two insert reads begin with extract-identifying barcodes. The opening DNA comes "
           "from partial USER treatment, which preferentially removes internal uracils. "
           "Terminal damage remains available as an authenticity signal.")
CAVEAT = ("The article establishes the two 7-nt molecular barcodes and completed dual-index Illumina geometry. Its oligo orders are in electronic supplementary table S1, which is not in PMC and could not be retrieved, so the adapter arms and indexing primers are shown as inferred standard TruSeq-compatible parts. The paired inline barcodes identify a DNA extract, not individual molecules or UMIs. "
          "PreHyb-F and PreHyb-R are named but not drawn.")
# INFERRED standard TruSeq-compatible partial-adapter arms (2026-12-20 standard-chemistry
# rule): the Methods describe long oligos "with truncated Illumina-specific universal
# adapter sites" prepared as in Meyer & Kircher (ref. 29); Table S1 with the study's
# exact orders could not be retrieved.  Short oligos pair with the barcode plus the
# last ten arm bases, as in that cited adapter design.
P5_ARM = il.TRUSEQ_READ1
P7_ARM = revcomp("A" + il.INDEX1_PRIMER)
SHORT_ARM_NT = 10
# INFERRED standard TruSeq-compatible indexing primers (P5/P7 + 7-nt index + arm start).
I5_ARM = P5_ARM[:20]
I7_ARM = P7_ARM[:21]
INDEX_NT = 7
PCR_PRIMER_EXCEPTIONS = {
    "prehyb_pcr": "Methods §2e name PreHyb-F and PreHyb-R, which 'do not extend the adapter "
                  "sites', and print their sequences only in electronic supplementary table S1 "
                  "(rstb20130624supp1.pdf). That supplement is not in PMC and the publisher "
                  "download returned no file to the fetcher, so the two orders are not drawn.",
}
P5_BARCODE = "ATCGATT"  # representative source-printed barcode in Table 2
P7_BARCODE = "GACTTAT"  # paired representative source-printed barcode in Table 2


def library():
    def adapter(name, bases, tag=None, **kw):
        return seg(name, bases, tag, inferred=True, **kw)
    lib = Construct([
        adapter("P5", il.P5, "p5"),
        adapter("7-nt i5", "J"*7, "cbc", placeholder=True,
                feature=feature("sample_i5", "sample_index", "unknown")),
        adapter("Read 1 arm", il.TRUSEQ_READ1, "r1"),
        seg("P5-side 7-nt molecular barcode", P5_BARCODE, "cbc",
            feature=feature("molecular_barcode_p5", "sample_index", "whitelist", whitelist="published molecular barcode set", group="extract_id", part="P5 side")),
        seg("partial-UDG ancient DNA insert", "X"*36, placeholder=True),
        seg("P7-side 7-nt molecular barcode", revcomp(P7_BARCODE), "cbc", inferred=True,
            feature=feature("molecular_barcode_p7", "sample_index", "whitelist", whitelist="published molecular barcode set", group="extract_id", part="P7 side")),
        adapter("Read 2 site start", "A"),
        adapter("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        adapter("7-nt i7 reverse complement", "I"*7, "cbc", placeholder=True,
                feature=feature("sample_i7", "sample_index", "unknown")),
        adapter("P7 reverse complement", il.P7_RC, "p7"),
    ], name="partial-UDG ancient-DNA library")
    primers=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["I2"],sp.TRUSEQ["R2"])
    problems=sp.verify(lib,primers)
    if problems: raise ValueError("invalid partial-UDG library: "+"; ".join(problems))
    for primer, barcode in ((primers[0], P5_BARCODE), (primers[-1], P7_BARCODE)):
        if not sp.locate(lib, primer, n=len(barcode)).reads.startswith(barcode):
            raise ValueError(f"{primer.role} must enter through its representative extract barcode")
    return lib,primers


FINAL_LIBRARY, SEQ_PRIMERS = library()
FINAL_CAPTION = "INFERRED — completed dual-index Illumina endpoint around the two source-printed 7-nt molecular barcodes."
SEQUENCING_INTRO = ("Read 1 and Read 2 each begin with a seven-base extract barcode. The model "
                    "interprets the Table 2 pair in read orientation and therefore shows the "
                    "reverse complement of the Read 2 barcode on the top strand. The separate "
                    "i5 and i7 indexes distinguish experiments after indexing PCR.")


def partial_user_rows(product):
    damaged = [
        seg("left terminal U", "U", "w1"),
        seg("left surviving interior", "ACG"),
        seg("internal U cleavage site", "U", "w1"),
        seg("right surviving interior", "TCG"),
        seg("right terminal U", "U", "w1"),
    ]
    before = Scene()
    before.strand("damaged strand", damaged)
    before.mark("damaged strand", "internal U cleavage site", "USER cleavage")

    survivor = Scene()
    survivor.strand("left cleavage fragment", [seg("potentially retained left terminal U", product.left_terminal, "w1"), seg("left surviving interior", "ACG")])
    survivor.strand("right cleavage fragment", [seg("right surviving interior", "TCG"), seg("potentially retained right terminal U", product.right_terminal, "w1")])
    survivor.footer("Separate cleavage fragments: no covalent rejoining across the excised internal U is asserted.", "right cleavage fragment")
    return [*before.rows(), *survivor.rows()]



def short_adapter_precursor(*, filled):
    """Representative local architecture before either indexing handle is added."""
    p5 = seg("truncated P5-side adapter arm", P5_ARM, "r1", inferred=True)
    p7 = seg("truncated P7-side adapter arm", revcomp(P7_ARM), "r2", inferred=True)
    core = [FINAL_LIBRARY.get(name) for name in (
        "P5-side 7-nt molecular barcode", "partial-UDG ancient DNA insert",
        "P7-side 7-nt molecular barcode",
    )]
    if filled:
        scene = Scene.duplex([p5, *core, p7], label="INFERRED filled short-adapter library")
        scene.junction("top", core[0].name, core[1].name, "Retained P5-side adapter join")
        scene.junction("bottom", core[1].name+"'", core[2].name+"'", "Retained P7-side adapter join")
        return scene
    scene = Scene()
    p5_short = seg("P5-side short-oligo contact", P5_ARM[-SHORT_ARM_NT:], "r1", inferred=True)
    p7_short = seg("P7-side short-oligo contact", revcomp(P7_ARM)[:SHORT_ARM_NT], "r2", inferred=True)
    p5_far = seg("P5-side single-stranded arm", P5_ARM[:-SHORT_ARM_NT], "r1", inferred=True)
    p7_far = seg("P7-side single-stranded arm", revcomp(P7_ARM)[SHORT_ARM_NT:], "r2", inferred=True)
    scene.strand("top", [p5_far, p5_short, *core, p7_short], label="INFERRED representative ligated strand")
    bottom = complement_segments([p5_short, *core, p7_short, p7_far])
    land = core[1].name
    scene.anneal("bottom", bottom, to="top", pair=(land+"'",land),
                 label="INFERRED opposing ligated strand")
    scene.junction("top", core[0].name, land, "P5-side adapter join")
    scene.junction("bottom", land+"'", core[2].name+"'", "P7-side adapter join")
    return scene


def barcode_adapter_geometry():
    scene = Scene()
    for side, arm, barcode, tag in (("P5", P5_ARM, P5_BARCODE, "r1"),
                                    ("P7", P7_ARM, P7_BARCODE, "r2")):
        long_name = f"{side} adapter long oligo"
        contact = seg(f"{side} paired arm end", arm[-SHORT_ARM_NT:], tag, inferred=True)
        end = seg(f"{side} 7-nt barcode", barcode, "cbc")
        scene.strand(long_name, [seg(f"{side} single-stranded arm", arm[:-SHORT_ARM_NT], tag,
                                     inferred=True), contact, end],
                     label=f"INFERRED — barcoded {side}-side adapter (long oligo)")
        short = complement_segments([contact, end])[::-1]
        scene.anneal(f"{side} short oligo", short, to=long_name,
                     pair=(f"{side} 7-nt barcode'", f"{side} 7-nt barcode"),
                     label=f"{side} short oligo")
        scene.ligation_end(long_name, end.name, kind="blunt")
    return AdapterLigationGeometry.known(
        "blunt", scene, statement="The published Methods hybridize a long oligo with a truncated "
                                "Illumina adapter site to a short complementary oligo, both ending "
                                "in the seven-base barcode, and ligate them to blunted DNA. The arm "
                                "bases are standard TruSeq-compatible sites (inferred); Table S1 "
                                "with the exact orders was not retrievable.")



def sections():
    survivor=PartialUDGProduct("U","ACGTCG","U")
    lig=short_adapter_precursor(filled=False)
    return [
        ("Partial USER treatment", partial_user_rows(survivor),
         "UDG and Endonuclease VIII act before T4 polymerase and kinase; terminal uracils remain inefficiently removed."),
        ("End repair and barcode-adapter ligation", barcode_adapter_geometry().rows()+lig.rows(),
         "T4 polymerase/PNK blunt the surviving fragments; distinct P5- and P7-side 7-mers are ligated. ** marks both ligations."),
        ("INFERRED — fill in and indexed PCR", [Row(chunks=[("short barcoded library → fill-in → i5/i7 PCR → sequencing library",None,False)])],
         "The paper explicitly describes this order; unavailable supplementary oligo bases are not presented as source-transcribed."),
    ]

def workflow():
    s=sections();w=Workflow(MolecularState(s[0][0],tuple(s[0][1])))
    g=barcode_adapter_geometry()
    w.ligate_adapter(s[1][0],g,s[1][1],note=s[1][2]);w.react(s[2][0],s[2][1],note=s[2][2]);return w


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("ancient_dna","double-stranded ancient DNA",
                    MaterialKind.MOLECULAR,primary=True)
    udg=graph.input("udg","limited uracil-DNA glycosylase",MaterialKind.CATALYST)
    endoviii=graph.input("endonuclease_viii","Endonuclease VIII",MaterialKind.CATALYST)
    treated=graph.product("treated","partial-UDG-treated terminal-damage-retaining DNA",
                          MaterialKind.MOLECULAR,
                          state=tuple(partial_user_rows(PartialUDGProduct("U","ACGTCG","U"))))
    cleaved=graph.product("cleaved_internal","other internally uracil-cleaved fragments",
                          MaterialKind.MOLECULAR)
    graph.react("partial_user","Remove internal uracils while retaining terminal damage",
                StepKind.DIGESTION,
                ((dna,InputRole.TEMPLATE),(udg,InputRole.CATALYST),
                 (endoviii,InputRole.CATALYST)),(treated,cleaved))
    graph.mark_terminal(Terminal(cleaved.id, Disposition.UNRESOLVED, "Internal cleavage creates separate fragments; their library retention depends on subsequent end repair and recovery, not cleavage alone."))
    ugi=graph.input("ugi","UDG inhibitor (UGI), 30 min at 37°C",MaterialKind.CONDITION)
    inhibited=graph.product("inhibited","UDG-inhibited treated DNA",MaterialKind.MOLECULAR,state=treated.state)
    graph.react("inhibit_udg","Inhibit UDG with UGI before end repair",StepKind.QUENCHING,
                ((treated,InputRole.TEMPLATE),(ugi,InputRole.CONDITION)),(inhibited,),changes_molecule=False)
    repair_enzymes=graph.input("repair_enzymes","T4 DNA polymerase and polynucleotide kinase",
                               MaterialKind.CATALYST)
    repaired=graph.product("repaired","blunt end-repaired partial-UDG DNA",
                           MaterialKind.MOLECULAR,state=treated.state)
    graph.react("end_repair","Blunt surviving fragments and phosphorylate their ends",
                StepKind.END_REPAIR,
                ((inhibited,InputRole.TEMPLATE),(repair_enzymes,InputRole.CATALYST)),
                (repaired,))
    adapters=graph.input("barcoded_adapters","paired seven-base molecular-barcode adapters",
                         MaterialKind.ADAPTER,inferred=True,
                         source=SOURCE+" (supplementary adapter-end bases unavailable)")
    ligase=graph.input("adapter_ligase","blunt-end adapter ligase",MaterialKind.CATALYST)
    ligated=graph.product("ligated","dual molecular-barcode ancient-DNA library precursor",
                          MaterialKind.MOLECULAR,state=short_adapter_precursor(filled=False),inferred=True,
                          source=SOURCE+" (regional short-adapter precursor inferred)")
    geometry=barcode_adapter_geometry()
    graph.react("ligate_adapters","Ligate the two molecular-barcode adapters",
                StepKind.LIGATION,
                ((repaired,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(ligated,),geometry=geometry)
    fill_polymerase=graph.input("fill_polymerase","Bst polymerase, large fragment",
                                MaterialKind.CATALYST)
    filled=graph.product("filled","filled-in short-adapter library",
                         MaterialKind.MOLECULAR,state=short_adapter_precursor(filled=True),inferred=True,
                         source=ligated.source)
    graph.react("fill_in","Fill in the ligated short adapters",StepKind.EXTENSION,
                ((ligated,InputRole.TEMPLATE),
                 (fill_polymerase,InputRole.CATALYST)),(filled,))
    transfer_source = "Published partial-UDG Methods §§2e–2f"
    heat = graph.input("fill_heat", "80 °C for 20 min", MaterialKind.CONDITION,
                       source=transfer_source)
    inactivated = graph.product("fill_inactivated", "Entire heat-inactivated 40 µL fill-in mixture",
                                MaterialKind.MOLECULAR, state=filled.state, inferred=True)
    graph.react("inactivate_fill", "Heat-inactivate Bst before PreHyb PCR",
                StepKind.THERMAL_TREATMENT,
                ((filled, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (inactivated,), changes_molecule=False, source=transfer_source)
    graph.declare_reviewed_scope((heat.id, "inactivate_fill"), transfer_source)
    prehyb_forward=graph.input("prehyb_forward","PreHyb-F",
                               MaterialKind.OLIGO,inferred=True,
                               source=SOURCE+" (supplementary sequence unavailable)")
    prehyb_reverse=graph.input("prehyb_reverse","PreHyb-R",
                               MaterialKind.OLIGO,inferred=True,
                               source=SOURCE+" (supplementary sequence unavailable)")
    polymerase=graph.input("pcr_polymerase","Pfu Turbo Cx Hotstart DNA Polymerase for PreHyb PCR",
                          MaterialKind.CATALYST)
    prehyb_buffer=graph.input("prehyb_buffer","Pfu Turbo Cx reaction buffer",MaterialKind.CONDITION)
    prehyb_dntps=graph.input("prehyb_dntps","dNTPs for PreHyb PCR",MaterialKind.MOLECULAR)
    prehyb_program = graph.input(
        "prehyb_program",
        "Activate at 95 °C for 2 min; 30 cycles of 95 °C for 30 s, 55 °C for 30 s "
        "and 72 °C for 1 min; final extension at 72 °C for 5 min",
        MaterialKind.CONDITION, source="Published partial-UDG Methods §2e")
    prehyb=graph.product("prehyb","Short-adapter PCR products across four to eight aliquots",
                         MaterialKind.MOLECULAR,state=short_adapter_precursor(filled=True),inferred=True,
                         source=ligated.source)
    graph.react("prehyb_pcr","Amplify the short-adapter library in four to eight independent PCR aliquots",
                StepKind.PCR,
                ((inactivated,InputRole.TEMPLATE),(prehyb_forward,InputRole.STRUCTURAL),
                 (prehyb_reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
                 (prehyb_buffer,InputRole.CONDITION),(prehyb_dntps,InputRole.STRUCTURAL),
                 (prehyb_program,InputRole.CONDITION)),
                (prehyb,),geometry=PCRGeometry.unavailable(
                    inactivated.state,
                    reason="Sections 2e–2f pass the entire heat-inactivated fill-in mixture to "
                           "four to eight PreHyb reactions per sample. Table S1 is required to "
                           "locate the two named primer contacts."), source=transfer_source)
    cleanup=graph.input("prehyb_cleanup","Two MinElute columns and pooled eluates from PreHyb PCR",
                        MaterialKind.SELECTION)
    short_library=graph.product("prehyb_clean","Purified short-adapter library",
                                MaterialKind.MOLECULAR,state=prehyb.state,inferred=True)
    waste=graph.product("prehyb_cleanup_waste","Removed PreHyb PCR and column workup fraction",
                        MaterialKind.WASTE)
    graph.react("clean_prehyb","Purify the PreHyb products and retain the short library",
                StepKind.CLEANUP,((prehyb,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),
                (short_library,waste),changes_molecule=False)
    graph.discard(waste,"Material outside the retained column eluates.")
    dilution=graph.input("index_dilution","One microlitre of a 20-fold dilution for indexing",
                         MaterialKind.CONDITION)
    index_template=graph.product("index_template","Diluted short-library aliquot for indexing",
                                 MaterialKind.MOLECULAR,state=short_library.state,inferred=True,
                                 chemical_state=Construct(list(short_library.state.strands["top"].segs),
                                                          name="Filled short-adapter library"))
    remainder=graph.product("prehyb_library_remainder","Short-library stock outside the indexing aliquot",
                             MaterialKind.MOLECULAR,state=short_library.state,inferred=True)
    graph.react("allocate_index_pcr","Take a diluted aliquot of the purified short library",
                StepKind.SPLIT,((short_library,InputRole.TEMPLATE),(dilution,InputRole.CONDITION)),
                (index_template,remainder),changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                                 "This view follows the aliquot used for long adapter preparation."))
    index_forward=graph.input("index_forward","i5 indexing PCR primer (TruSeq-compatible, inferred)",MaterialKind.OLIGO,
                              inferred=True,source=SOURCE+" (selected index varies)",
                              state=Construct([seg("P5", il.P5, "p5", inferred=True),
                                               seg("7-nt i5", "J"*INDEX_NT, "cbc", placeholder=True, inferred=True,
                                                   feature=feature("sample_i5", "sample_index", "unknown")),
                                               seg("Read 1 arm start", I5_ARM, "r1", inferred=True)]))
    index_reverse=graph.input("index_reverse","i7 indexing PCR primer (TruSeq-compatible, inferred)",MaterialKind.OLIGO,
                              inferred=True,source=SOURCE+" (selected index varies)",
                              state=Construct([seg("P7", il.P7, "p7", inferred=True),
                                               seg("7-nt i7", "I"*INDEX_NT, "cbc", placeholder=True, inferred=True,
                                                   feature=feature("sample_i7", "sample_index", "unknown")),
                                               seg("P7-side arm start", I7_ARM, "r2", inferred=True)]))
    index_polymerase=graph.input("index_polymerase","Agilent Herculase II Fusion DNA Polymerase",
                                MaterialKind.CATALYST)
    index_buffer=graph.input("index_buffer","Herculase II reaction buffer",MaterialKind.CONDITION)
    index_dntps=graph.input("index_dntps","dNTPs for indexing PCR",MaterialKind.MOLECULAR)
    index_program = graph.input(
        "index_program",
        "Initial denaturation at 95 °C for 2 min; 20 cycles of 95 °C for 30 s, "
        "58 °C for 30 s and 72 °C for 30 s; final extension at 72 °C for 10 min",
        MaterialKind.CONDITION, source="Published partial-UDG Methods §2i, long-adapter comparison")
    indexed=graph.product("indexed_products","Amplified dual-index library and reaction companions",
                          MaterialKind.MOLECULAR,state=FINAL_LIBRARY,inferred=True,source=ligated.source)
    graph.react("index_pcr","Complete i5 and i7 arms by 20-cycle indexing PCR",StepKind.PCR,
                ((index_template,InputRole.TEMPLATE),(index_forward,InputRole.STRUCTURAL),
                 (index_reverse,InputRole.STRUCTURAL),(index_polymerase,InputRole.CATALYST),
                 (index_buffer,InputRole.CONDITION),(index_dntps,InputRole.STRUCTURAL),
                 (index_program,InputRole.CONDITION)),
                (indexed,),geometry=PCRGeometry.exact(
                    index_template.chemical_state,
                    PCRPrimer("i5 indexing primer", il.P5 + "N"*INDEX_NT + I5_ARM, len(I5_ARM), inferred=True),
                    PCRPrimer("i7 indexing primer", il.P7 + "N"*INDEX_NT + I7_ARM, len(I7_ARM), inferred=True),
                    statement="INFERRED — standard TruSeq-compatible indexing primers pair with the "
                              "first 20 and 21 bases of the two adapter arms and add P5, P7 and the "
                              "seven-base indexes. The paper does not list the index pair per library."))
    index_cleanup=graph.input("index_cleanup","MinElute purification after indexing",MaterialKind.SELECTION)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                          state=indexed.state,inferred=True,source=ligated.source)
    index_waste=graph.product("index_cleanup_waste","Removed indexing reaction and workup fraction",
                              MaterialKind.WASTE)
    graph.react("clean_indexed_library","Purify the indexing PCR products",
                StepKind.CLEANUP,((indexed,InputRole.TEMPLATE),(index_cleanup,InputRole.SELECTION)),
                (library,index_waste),changes_molecule=False)
    graph.discard(index_waste,"Material outside the retained indexing-PCR column eluate.")
    run_source = SOURCE + " Methods (k), Sequencing and analysis for the samples analysed in this study."
    other = graph.input("other_indexed_libraries", "Independent indexed libraries in the study pool",
                        MaterialKind.LIBRARY, primary=True, source=run_source)
    pool = graph.product("sequencing_pool", "Pool containing the selected indexed library",
                         MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("pool_for_miseq", "Combine independently indexed libraries for MiSeq",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (other, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=run_source)
    instrument = graph.input("miseq", "MiSeq v2 or v3 cartridge acquisition",
                             MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("miseq_library", "Library pool submitted for acquisition",
                              MaterialKind.LIBRARY, state=pool.state, inferred=True)
    graph.react("submit_miseq", "Submit the indexed pool for MiSeq acquisition",
                StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((other.id, "pool_for_miseq", instrument.id, "submit_miseq", submitted.id), run_source)
    graph.sequence(submitted,SequencingPlan(
        library=submitted.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_uses={"Read 1": "extract_then_include", "Read 2": "extract_then_include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
        limitation="The study acquired MiSeq paired-end reads of 75 or 150 cycles per mate depending on chemistry, "
                   "with both index reads. Adapter trimming, overlap merging and checking inline barcodes are downstream."))
    graph.declare_reviewed_scope((
        "ancient_dna","udg","endonuclease_viii","partial_user","repair_enzymes",
        "ugi","inhibit_udg","end_repair","barcoded_adapters","adapter_ligase","ligate_adapters",
        "fill_polymerase","fill_in","prehyb_forward","prehyb_reverse",
        "pcr_polymerase","prehyb_buffer","prehyb_dntps","prehyb_program","prehyb_pcr","prehyb_cleanup",
        "clean_prehyb","index_dilution","allocate_index_pcr","index_forward","index_reverse",
        "index_polymerase","index_buffer","index_dntps","index_program","index_pcr","index_cleanup","clean_indexed_library",
        "library"),SOURCE)
    return graph.require_publishable()
