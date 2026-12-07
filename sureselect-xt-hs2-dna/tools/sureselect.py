"""SureSelect XT HS2 target-capture model."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import reported_adapter_end
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Row, Scene, Workflow
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from batch_ngs import index_window, seg
import illumina as il
import seqprimers as sp
from chemdraw import complement_segments, feature

def hybrid_capture_scene(library) -> Scene:
    """Keep the incoming library ends around a conditional RNA–DNA capture interval."""
    target = next(part for part in library if part.name == "captured target insert")
    bait, = complement_segments((target,))
    sc = Scene()
    sc.strand("library", library, label="Representative indexed DNA strand")
    sc.anneal("bait", (bait,), to="library", pair=(bait.name, target.name),
              label="5'-biotin RNA bait")
    sc.mark("bait", bait.name, "streptavidin capture")
    sc.note("bait", "Regional pairing only. The native bait sequence and its occupied span remain unassigned.")
    return sc


G9957 = "Agilent G9957-90000 Version B0 (May 2026)"
MBC_NOTE = (G9957 + " Step 4 'Process and analyze the reads', MBC-tagged libraries: inline MBCs "
            "are added to both insert ends; one approach trims 5 bases at the start of each "
            "read, takes the first 3 as MBC and discards the remaining 2.")


def _mbc_segments(side: str) -> list:
    """The five read-start bases at one insert end: 3-nt MBC and 2 discarded bases.

    Written as they appear on the top strand, so the right end is mirrored: Read 2 meets
    the MBC first, then the two discarded bases, then the insert.
    """
    mbc = seg(f"{side} MBC", ("U" if side == "left" else "V") * 3, "umi", placeholder=True,
              inferred=True,
              feature=feature(f"molecular_barcode_{side}", "umi", "random",
                              group="molecular_barcode", part=side, note=MBC_NOTE))
    spacer = seg(f"{side} non-MBC read-start bases", "SS", placeholder=True, inferred=True, length_bp=2)
    return [mbc, spacer] if side == "left" else [spacer, mbc]


def sureselect_library():
    """HS2 MBC-tagged form: Read 1 and Read 2 each start with 5 adaptor bases (3 MBC + 2).

    The adaptor arms are not published; canonical TruSeq arms are inferred for orientation.
    The insert's dA/T ligation junction is not drawn at the insert edge because the manual
    assigns the first five read bases to the adaptor tag region before the insert.
    """
    lib = Construct([
        seg("P5", il.P5, "p5", inferred=True),
        index_window("i5", "J", 8, "sample_index_i5", inferred=True),
        seg("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
        *_mbc_segments("left"),
        seg("captured target insert", "N" * 34, placeholder=True),
        *_mbc_segments("right"),
        # Last base of the canonical TruSeq Read 2 primer site; here an inferred adaptor-arm
        # base, not the insert dA tail (the manual puts five tag bases before the insert).
        seg("Read 2 site terminal base", "A", "r2", inferred=True),
        seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True),
        index_window("i7 reverse complement", "I", 8, "sample_index_i7", inferred=True),
        seg("P7 reverse complement", il.P7_RC, "p7", inferred=True),
    ], name="SureSelect XT HS2 captured library (MBC-tagged)")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("; ".join(problems))
    return lib, primers


TITLE = "SureSelect XT HS2 DNA target enrichment"
NOTES = "01_sureselect-xt-hs2.html"
SOURCE = 'Agilent <a href="https://www.agilent.com/cs/library/usermanuals/public/G9957-90000.pdf">SureSelect XT HS2 DNA Kits, G9957-90000 B0 (2026)</a>.'
SUMMARY = "A dual-indexed, optionally duplex-MBC-tagged Illumina library is pooled, hybridized to biotinylated RNA baits, recovered on streptavidin beads and amplified after capture."
CAVEAT = "The B0 guide (G9957-90000) publishes the MBC read layout (five read-start bases at each end, of which one suggested approach keeps the first three as MBC and discards two) and 384 paired eight-base indexes, but not the HS2 adaptor, indexing-primer or post-capture primer bases. Canonical TruSeq arms in the final construct are inferred for orientation and primer landing, not established kit oligos; the selected index pair is unknown. The ligation panel infers a 3′ dT end from direct ligation to the 3′ dA tail. The terminal bases and their relation to the five reported read-start bases remain unverified. The MBC-free adaptor branch is not drawn."
FINAL_LIBRARY, SEQ_PRIMERS = sureselect_library()
FINAL_CAPTION = "INFERRED — canonical TruSeq arms place the manual's five read-start bases at each insert end (3-nt MBC + 2 discarded bases) and the eight-base index windows for orientation only; Agilent's exact arm sequences are unresolved."
SEQUENCING_INTRO = "The manual specifies standard Illumina paired-end and dual-index primers with no custom sequencing primers, and 8-bp i7 and i5 index reads. Read 1/Read 2 length is user-chosen: Table 46 lists 2 × 100 or 2 × 150 bp runs and Table 47 gives 151 + 8 + 8 + 151 cycles as an example (one extra cycle per read)."

SHEARED_INSERT = Construct([seg("sheared genomic insert", "X" * 40, placeholder=True)])
TAILED = dA_tailed_scene(
    EndPreparedDuplex(SHEARED_INSERT, five_prime_phosphate=None, three_prime_overhang="A"),
    label="genomic DNA with opposed 3′ dA overhangs; 5′ phosphorylation unassigned")
LIGATION_GEOMETRY = reported_adapter_end(
    "XT HS2 MBC-tagged adaptor", kind="cohesive", polarity="3-prime", terminal_sequence="T",
    inferred=True, substrate_scenes=(TAILED,),
    statement=("Agilent G9957-90000 B0 Chapter 3 Steps 2–3 directly ligates "
               "the white-capped XT HS2 Adaptor Oligo Mix to the dA-tailed "
               "substrate. A compatible cohesive 3′ dT adaptor end is inferred. "
               "Its exact strand structure and overlap with read-start bases are open."))


def sealed_junction():
    """Represent both nick seals at one adaptor–insert end before index PCR."""
    sc = Scene()
    sc.strand("top", [
        *SHEARED_INSERT.segments,
        seg("insert 3′ dA", "A"),
        seg("adaptor 5′ side", "X" * 6, placeholder=True, inferred=True),
    ], label="genomic DNA joined to XT HS2 adaptor")
    sc.anneal("bottom", [
        seg("adaptor 3′ side", "X" * 6, placeholder=True, inferred=True),
        seg("inferred adaptor 3′ dT", "T", inferred=True),
        *complement_segments(SHEARED_INSERT.segments),
    ], to="top", pair=("inferred adaptor 3′ dT", "insert 3′ dA"),
        label="XT HS2 adaptor joined to opposite genomic strand")
    sc.junction("top", "insert 3′ dA", "adaptor 5′ side", "inferred seal")
    sc.junction("bottom", "inferred adaptor 3′ dT", "sheared genomic insert'", "inferred seal")
    sc.note("top", "Adaptor arms are symbolic. Read-start MBC and spacer placement "
                   "relative to these covalent boundaries remains open.")
    return sc


def workflow():
    w=Workflow(MolecularState("sheared genomic DNA",tuple(Scene.duplex(list(SHEARED_INSERT)).rows())))
    w.react("End-repair and add 3′ dA", TAILED.rows(), name="dA-tailed genomic DNA",
            note="The manual explicitly specifies the end-repair/dA-tailing step.")
    w.ligate_adapter("INFERRED — ligate the HS2 adaptor", LIGATION_GEOMETRY,
                     sealed_junction().rows(), name="HS2 adapter-ligated DNA")
    indexed = Scene.duplex(list(FINAL_LIBRARY), label="indexed HS2 library")
    w.react("INFERRED library arms — index by PCR", indexed.rows(),
            name="indexed HS2 library")
    w.react("Hybridize the target interval to a biotinylated bait",hybrid_capture_scene(FINAL_LIBRARY.segments).rows(),name="bait-bound target library",note="Libraries are pooled (8 or 16 indexes, 4 µg) and pre-incubated with the XT HS2 Blocker Mix before the probe is added.")
    w.react("Capture, wash and amplify",[
            Row(chunks=[("bait—library duplex + streptavidin bead → retained", None, False)]),
            Row(chunks=[("unbound library → stringent wash → discarded", None, False)]),
            Row(chunks=[("bead-bound target library → post-capture PCR", None, False)])],name="captured HS2 library",note="Affinity selection changes abundance, not adapter orientation.")
    return w


def protocol_graph():
    src = lambda where: f"{G9957}, {where}"
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("genomic_dna","10–200 ng genomic DNA (intact or FFPE)",MaterialKind.MOLECULAR,primary=True)
    fragmentation=graph.input("fragmentation_condition",
                              "Covaris shearing (duration by read length) or SureSelect enzymatic fragmentation, 50 µL",
                              MaterialKind.CONDITION,source=src("Chapter 2 Step 2"))
    fragmented=graph.product("fragmented","fragmented genomic DNA",MaterialKind.MOLECULAR)
    graph.react("fragment","Fragment genomic DNA",StepKind.FRAGMENTATION,
                ((dna,InputRole.TEMPLATE),(fragmentation,InputRole.CONDITION)),
                (fragmented,))
    endprep=graph.input("endprep_mix","End Repair-A Tailing Buffer and Enzyme Mix",
                        MaterialKind.CATALYST,source=src("Chapter 3 Step 2, Table 19"))
    tailed=graph.product("tailed","end-repaired 3-prime-dA-tailed DNA",
                         MaterialKind.MOLECULAR,state=TAILED)
    graph.react("endprep","Repair fragment ends and add 3-prime dA (20 °C 15 min, 72 °C 15 min)",
                StepKind.END_REPAIR,
                ((fragmented,InputRole.TEMPLATE),(endprep,InputRole.CATALYST)),
                (tailed,))
    adapter=graph.input("hs2_adapter","XT HS2 Adaptor Oligo Mix (MBC-tagged; the MBC-Free Adaptor Oligo Mix branch is not drawn)",
                        MaterialKind.ADAPTER,inferred=True,
                        source=SOURCE+" (complete oligo bases undisclosed)")
    ligase=graph.input("adapter_ligase","T4 DNA Ligase in Ligation Buffer",MaterialKind.CATALYST,
                       source=src("Chapter 3 Steps 1 and 3"))
    ligated=graph.product("ligated","HS2 adapter-ligated molecules",
                          MaterialKind.MOLECULAR,state=sealed_junction(),inferred=True,
                          source=SOURCE+" (hidden adapter sequence)")
    graph.react("ligate_adapter", "INFERRED — Seal cohesive HS2 adaptor junctions (20 °C 30 min)",
                StepKind.LIGATION,
                ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(ligated,),geometry=LIGATION_GEOMETRY)
    ampure=graph.input("ampure_xp","AMPure XP beads",MaterialKind.SELECTION,
                       source=src("Tables 22, 26 and 42"))
    ligated_clean=graph.product("ligated_clean","purified adapter-ligated molecules",
                                MaterialKind.MOLECULAR,state=ligated.state,inferred=True)
    lig_waste=graph.product("ligation_cleanup_waste","AMPure supernatant (unligated adaptor, reaction components)",
                            MaterialKind.WASTE)
    graph.react("ligation_cleanup","AMPure XP clean-up (80 µL beads, elute 35 µL)",StepKind.CLEANUP,
                ((ligated,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),
                (ligated_clean,lig_waste))
    graph.discard(lig_waste,"bead supernatant removed")
    precapture_source=src("Chapter 3 Steps 5–6 and Tables 61–68")
    index_pair=graph.input("index_primer_pair","Assigned SureSelect XT HS2 Index Primer Pair",
                           MaterialKind.MOLECULAR,source=precapture_source)
    i5=graph.product("i5_primer","Supplied P5 member (8-nt i5)",MaterialKind.OLIGO)
    i7=graph.product("i7_primer","Supplied P7 member (8-nt i7)",MaterialKind.OLIGO)
    graph.react("index_primer_components","Identify the two members of the assigned Index Primer Pair",
                StepKind.GENERIC,((index_pair,InputRole.TEMPLATE),),(i5,i7),
                changes_molecule=False,source=precapture_source)
    polymerase=graph.input("pcr_polymerase","Herculase II Fusion DNA Polymerase",MaterialKind.CATALYST,
                           source=src("Chapter 3 Step 5 and Chapter 4 Step 5"))
    herculase_buffer = graph.input(
        "herculase_buffer", "10 µL of 5× Herculase II buffer with dNTPs per PCR",
        MaterialKind.MOLECULAR, source=src("Chapter 3 Table 25 and Chapter 4 Table 41"),
    )
    graph.declare_reviewed_scope((herculase_buffer.id,), src("Chapter 3 Table 25 and Chapter 4 Table 41"))
    indexed_mixture=graph.product("indexed_mixture","PCR mixture containing indexed pre-capture HS2 library",
                                  MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    graph.react("precapture_pcr","Index the library by PCR (98 °C 2 min; 8–14 cycles by input amount and quality; 72 °C 5 min)",StepKind.PCR,
                ((ligated_clean,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),
                 (i7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
                 (herculase_buffer,InputRole.STRUCTURAL)),
                (indexed_mixture,),source=precapture_source,geometry=PCRGeometry.unavailable(
                    ligated_clean.state,reason="Published index bases identify the barcode windows. The complete adapter and kit primer orders are needed to verify the contacts."))
    precapture=graph.product("precapture","Purified indexed pre-capture HS2 library",
                             MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    precapture_waste=graph.product("precapture_cleanup_waste","Removed pre-capture PCR cleanup fractions",
                                   MaterialKind.WASTE)
    graph.react("precapture_cleanup","Purify the indexed pre-capture library with AMPure XP",
                StepKind.CLEANUP,((indexed_mixture,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),
                (precapture,precapture_waste),changes_molecule=False,source=precapture_source)
    graph.discard(precapture_waste,"The removed supernatant and washes do not proceed to pooling.")
    graph.declare_reviewed_scope(("index_primer_pair","index_primer_components",
                                  "precapture_cleanup","precapture_cleanup_waste"),precapture_source)
    others=graph.input("other_indexed_libraries","other uniquely dual-indexed HS2 libraries",
                       MaterialKind.MOLECULAR,source=src("Chapter 4 Step 1, Table 30"))
    pool_state = Scene()
    pool_state.strand("selected", precapture.state.segments, label="Selected indexed library class")
    pool_state.strand("peers", [seg("independently indexed library products", "X" * 20,
                                    placeholder=True, inferred=True)],
                     label="Other uniquely indexed libraries added to capture")
    pool=graph.product("capture_pool","pre-capture pool of 8 or 16 indexed libraries (4 µg total, dried to 4 µL)",
                       MaterialKind.MOLECULAR,state=pool_state)
    graph.react("pool","Pool indexed libraries before capture",StepKind.POOL,
                ((precapture,InputRole.TEMPLATE),(others,InputRole.TEMPLATE)),(pool,),
                changes_molecule=False)
    blocker=graph.input("blocker_mix","SureSelect XT HS2 Blocker Mix (95 °C 5 min, then held at the hybridization temperature)",
                        MaterialKind.MOLECULAR,source=src("Chapter 4 Step 2"))
    bait=graph.input("rna_baits","target-specific SureSelect probe (biotinylated RNA baits) with RNase Block in hybridization buffer",
                     MaterialKind.MOLECULAR)
    hybridized=graph.product("hybridized","bait-bound target library molecules",
                             MaterialKind.MOLECULAR,
                             state=hybrid_capture_scene(pool.state.strands["selected"].segs))
    graph.react("hybridize","Hybridize target intervals to the probe, 65 °C or 67.5 °C for 16–24 h",
                StepKind.HYBRIDIZATION,
                ((pool,InputRole.TEMPLATE),(blocker,InputRole.STRUCTURAL),
                 (bait,InputRole.STRUCTURAL)),
                (hybridized,))
    beads=graph.input("streptavidin","SureSelect Streptavidin Beads; Wash Buffer 1, then 6 × Wash Buffer 2 at 70 °C",
                      MaterialKind.SELECTION,source=src("Chapter 4 Steps 3–4"))
    capture_source = src("Chapter 4 Steps 4–5")
    captured = graph.product("captured", "Bead-bound target-enriched library",
                            MaterialKind.MOLECULAR, state=hybridized.state, source=capture_source)
    unbound=graph.product("unbound","unbound off-target library molecules",
                          MaterialKind.WASTE)
    graph.react("capture","Capture bait-bound molecules (30 min, room temperature)",
                StepKind.AFFINITY_CAPTURE,
                ((hybridized,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (captured,unbound))
    graph.discard(unbound,"The capture supernatant is removed on the magnet.")
    bead_stock = captured
    wash_targets = []
    for key, label in (
        ("capture_wash1", "Wash captured beads with SureSelect Wash Buffer 1"),
        ("capture_wash2", "Wash captured beads six times with prewarmed SureSelect Wash Buffer 2"),
    ):
        wash_buffer = graph.input(key+"_buffer", label, MaterialKind.CONDITION)
        washed = graph.product(key+"_retained", "Bead-associated target preparation after washing",
                               MaterialKind.MOLECULAR,state=bead_stock.state)
        wash_waste = graph.product(key+"_discarded", "Removed wash supernatant", MaterialKind.WASTE)
        graph.react(key,label,StepKind.CLEANUP,
                    ((bead_stock,InputRole.TEMPLATE),(wash_buffer,InputRole.CONDITION)),
                    (washed,wash_waste),changes_molecule=False)
        graph.discard(wash_waste,"The washed magnetic beads proceed to the next step.")
        wash_targets.extend((wash_buffer.id,key))
        bead_stock = washed
    water = graph.input("capture_resuspension_water", "Nuclease-free water for bead resuspension",
                        MaterialKind.CONDITION)
    capture_pcr_input = graph.product("capture_pcr_input", "Washed target-bearing beads resuspended for PCR",
                                      MaterialKind.MOLECULAR,state=bead_stock.state)
    graph.react("resuspend_capture_beads","Resuspend the washed beads for post-capture PCR",
                StepKind.GENERIC,((bead_stock,InputRole.TEMPLATE),(water,InputRole.CONDITION)),
                (capture_pcr_input,),changes_molecule=False)
    graph.declare_reviewed_scope((*wash_targets,water.id,"resuspend_capture_beads"),capture_source)
    # The kit supplies one "Post-Capture Primer Mix"; its two end-specific members are
    # implied by exponential amplification of both library ends, not listed by Agilent.
    post_mix = graph.input("post_capture_primer_mix", "SureSelect Post-Capture Primer Mix",
                           MaterialKind.MOLECULAR, source=capture_source)
    post_f = graph.product("post_forward", "P5-side primer function of the supplied mix",
                           MaterialKind.OLIGO)
    post_r = graph.product("post_reverse", "P7-side primer function of the supplied mix",
                           MaterialKind.OLIGO)
    graph.react("post_capture_primer_components", "Identify the two primer functions of the same supply",
                StepKind.GENERIC, ((post_mix, InputRole.TEMPLATE),), (post_f, post_r),
                changes_molecule=False, source=capture_source)
    post_water = graph.input(
        "postcapture_pcr_water", "13 µL of nuclease-free water in the 25 µL PCR mix",
        MaterialKind.CONDITION, source=src("Chapter 4 Table 41"),
    )
    graph.declare_reviewed_scope((post_water.id,), src("Chapter 4 Table 41"))
    pcr_mixture = graph.product("postcapture_pcr_mixture",
                                "Amplified library and streptavidin beads in the PCR tube",
                                MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    amplified=graph.product("amplified","post-capture PCR product in supernatant",
                            MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    spent_beads=graph.product("spent_streptavidin_beads","streptavidin beads with bound probe",
                              MaterialKind.WASTE)
    graph.react("postcapture_pcr","Amplify the captured library on the beads (98 °C 2 min; 10–16 cycles by probe size; 72 °C 5 min)",StepKind.PCR,
                ((capture_pcr_input,InputRole.TEMPLATE),(post_f,InputRole.STRUCTURAL),
                 (post_r,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST),(herculase_buffer,InputRole.STRUCTURAL),
                 (post_water,InputRole.CONDITION)),
                (pcr_mixture,),geometry=PCRGeometry.unavailable(
                    capture_pcr_input.state, reason="The 25 µL PCR mix is added directly to 25 µL bead-bound target DNA "
                    "without prior elution. The manual identifies the primer mix without "
                    "disclosing its oligo sequences."))
    graph.react("remove_postcapture_beads", "Separate on a magnet and transfer the supernatant to a fresh tube",
                StepKind.CLEANUP, ((pcr_mixture, InputRole.TEMPLATE),),
                (amplified, spent_beads), changes_molecule=False, source=capture_source)
    graph.discard(spent_beads,"beads removed on the magnetic stand; the supernatant is kept")
    cleaned = graph.product("cleaned_postcapture_pool", "Purified post-capture pool",
                            MaterialKind.MOLECULAR, state=amplified.state)
    final_waste = graph.product("final_cleanup_waste", "Removed AMPure supernatant, washes and beads",
                                MaterialKind.WASTE)
    graph.react("final_cleanup", "Recover the final pool from AMPure XP beads", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (cleaned, final_waste), changes_molecule=False)
    graph.discard(final_waste, "The cleared Low TE eluate is the retained pool.")
    qc_source = src("Chapter 4 Steps 6–7, Table 43")
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=cleaned.state, source=qc_source)
    qc_sample = graph.product("postcapture_qc_aliquot", "Library aliquot for size and concentration QC",
                              MaterialKind.QC, state=cleaned.state, source=qc_source)
    graph.react("allocate_postcapture_qc", "Take a QC aliquot from the purified library pool",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (library, qc_sample),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(qc_sample.id, Disposition.QC, "Separate analytical sample."))
    graph.declare_reviewed_scope(("allocate_postcapture_qc", qc_sample.id), qc_source)
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_lengths={"Index 1 (i7)": 8, "Index 2 (i5)": 8},
        read_uses={"Read 1": "extract_then_include", "Read 2": "extract_then_include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
        limitation="The manual specifies paired ends and two eight-cycle index reads for this layout. "
                   "Insert read lengths are user-selected, and molecular barcodes are extracted from the insert reads."))
    graph.declare_reviewed_scope((
        "genomic_dna","fragmentation_condition","fragment","endprep_mix","endprep",
        "hs2_adapter","adapter_ligase","ligate_adapter","ampure_xp","ligation_cleanup",
        "ligation_cleanup_waste","i5_primer","i7_primer","pcr_polymerase","precapture_pcr",
        "other_indexed_libraries","pool","blocker_mix","rna_baits","hybridize","streptavidin",
        "capture","post_capture_primer_mix","post_capture_primer_components","postcapture_pcr","remove_postcapture_beads","spent_streptavidin_beads",
        "final_cleanup","final_cleanup_waste","library"),SOURCE)
    return graph.require_publishable()
