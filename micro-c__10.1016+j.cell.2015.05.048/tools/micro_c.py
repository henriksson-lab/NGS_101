"""Molecular model for the original Hsieh et al. Micro-C protocol."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from end_repair import fill_five_prime_overhang
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
import illumina as il
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import role

TITLE = "Micro-C — nucleosome-resolution proximity ligation"
SOURCE = 'Defining source: <a href="https://doi.org/10.1016/j.cell.2015.05.048">Hsieh et al., <i>Cell</i> (2015)</a>.'
SUPPLEMENT_URL = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415006388-mmc1.pdf"
SUPPLEMENT = f'<a href="{SUPPLEMENT_URL}">Supplemental Experimental Procedures</a>'
PRIMER_GUIDE = "https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf"
PE1_SEQUENCE = il.P5 + il.TRUSEQ_READ1[4:]
PE2_SEQUENCE = il.P7 + "CGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT"
BARCODE_LENGTH = 3
# Illumina PE Adapters (obsolete), Adapter Sequences 1000000002694 v22 p. 100.
PE_ADAPTER_A = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
PE_ADAPTER_B = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"   # printed with a 5′ phosphate
# INFERRED barcoded Y adapter: the three-base barcode and its complement sit between
# the complete PE arms and the 3′ dT. Both PE primers then pair to their full arms
# (their 3′ ends are ...CCGATCT), which requires one extra A before PE_ADAPTER_B.
# SRR1980064 (GSE68016 BY4741_rep11, PE-50 run deposited as 47-nt mates) starts
# both mates with T in 95% of reads, the adapter dT after a removed three-base barcode.
A_STEM = PE_ADAPTER_A[-13:]
B_STEM = "A" + PE_ADAPTER_B[:12]
B_DISTAL = PE_ADAPTER_B[12:]
READ_LENGTHS = {"Read 1": 50, "Read 2": 50}


def seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


# A representative MNase-generated end, not a recognition sequence.  Both the repair
# strand and positions at which biotin-dA/dC are incorporated are computed from it.
REPAIR = fill_five_prime_overhang("TAGC", substituted_bases=("A", "C"))
SIZE_SELECTION_BP = (250, 350)
PCR_CYCLES = (12, 15)


def mnase_scene():
    top = [seg("left linker", "X" * 10, placeholder=True),
           seg("nucleosomal DNA", "N" * 34, "insert", placeholder=True),
           seg("right linker", "X" * 10, placeholder=True)]
    sc = Scene.duplex(top, label="crosslinked chromatin")
    sc.junction("top", "left linker", "nucleosomal DNA", "MNase", ch="^")
    sc.junction("top", "nucleosomal DNA", "right linker", "MNase", ch="^")
    sc.mark("top", "nucleosomal DNA", "protected mononucleosome")
    return sc


def resected_end_scene():
    top = [seg(f"overhang {i + 1}", b, "me", inferred=True)
           for i, b in enumerate(REPAIR.overhang_5p)]
    body = seg("nucleosomal DNA", "X" * 28, placeholder=True)
    sc = Scene()
    sc.strand("top", [*top, body], label="Representative resected end", mod5="p")
    sc.anneal("bottom", complement_segments([body]), to="top",
              pair=("nucleosomal DNA'", "nucleosomal DNA"), label="resected end")
    sc.mark("top", "overhang 1", "5′ single-stranded end", through="overhang 4")
    return sc


def repaired_end_scene():
    top = [seg(f"overhang {i + 1}", b, "me", inferred=True)
           for i, b in enumerate(REPAIR.overhang_5p)]
    body = seg("nucleosomal DNA", "X" * 28, placeholder=True)
    fill = [seg(f"fill {i + 1}", b, "w1" if b in REPAIR.substituted_bases else "me", inferred=True)
            for i, b in enumerate(REPAIR.fill_5p)]
    bottom = [*complement_segments([body]), *fill]
    sc = Scene()
    sc.strand("top", [*top, body], label="Representative blunt repaired end", mod5="p")
    sc.anneal("bottom", bottom, to="top", pair=("fill 1", "overhang 4"),
              label="blunt repaired end")
    for i in REPAIR.substituted_positions:
        sc.mark("bottom", f"fill {i + 1}", f"new biotin-d{REPAIR.fill_5p[i]}")
    return sc


def contact_junction():
    """Representative blunt ligation; unlike restriction Hi-C it has no fixed motif."""
    return Construct([
        seg("nucleosome A", "X" * 28, placeholder=True),
        seg("repaired end A", REPAIR.overhang_5p, "w1", inferred=True),
        seg("repaired end B", "ACGT", "w1", inferred=True),
        seg("nucleosome B", "X" * 28, placeholder=True),
    ], name="Micro-C proximity-ligation product")


def selected_insert():
    return Construct([
        seg("nucleosome A read end", "XXX...XXX", placeholder=True),
        *list(contact_junction().slice("repaired end A", "repaired end B")),
        seg("nucleosome B read end", "XXX...XXX", placeholder=True),
    ], name="biotin-selected Micro-C insert")


def mark_contact_region(scene):
    scene.mark("top", "repaired end A", "Internal biotin-bearing contact region",
               through="repaired end B")
    scene.note("top", "The mark locates the retained contact region. "
                      "Native biotin positions vary with the two repaired ends.")
    return scene


def adapter_a():
    return [seg("PE adapter A distal arm", PE_ADAPTER_A[:-13], "r1", inferred=True),
            seg("PE adapter A stem", A_STEM, "r1", inferred=True),
            inline_barcode(),
            seg("adapter-derived dT", "T", inferred=True)]


def adapter_b():
    return [*complement_segments([inline_barcode()]),
            seg("PE adapter B stem", B_STEM, "r2", inferred=True),
            seg("PE adapter B distal arm", B_DISTAL, "r2", inferred=True)]


def adapter_scene():
    """INFERRED barcoded PE Y adapter with a 3′ dT; see the constants above."""
    a, b = adapter_a(), adapter_b()
    sc = Scene()
    sc.strand("adapter A", a, label="INFERRED — barcoded PE adapter A")
    sc.anneal("adapter B", b, to="adapter A", pair=("PE adapter B stem", "PE adapter A stem"),
              unpaired=("PE adapter B distal arm",), label="INFERRED — barcoded PE adapter B",
              mod5="p")
    sc.ligation_end("adapter A", "adapter-derived dT", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="inferred 3′ dT")
    return sc


def adapted_contact_scene(tailed):
    insert = list(Construct(tailed.strands["top"].segs).slice(
        "nucleosome A read end", "nucleosome B read end"))
    tail = seg("insert dA", "A")
    a, b = adapter_a(), adapter_b()
    top = [*a, *insert, tail, *b]
    bottom = [*a, *complement_segments(insert), tail, *b]
    sc = Scene()
    sc.strand("top", top, label="INFERRED — barcoded PE adapters on the Micro-C contact")
    sc.anneal("bottom", bottom, to="top", pair=(insert[0].name + "'", insert[0].name),
              label="", unpaired=(a[0].name, b[-1].name))
    sc.junction("top", a[-1].name, insert[0].name, "ligation")
    sc.junction("top", tail.name, b[0].name, "ligation")
    sc.junction("bottom", a[-1].name, insert[-1].name + "'", "ligation")
    sc.junction("bottom", tail.name, b[0].name, "ligation")
    return mark_contact_region(sc)


def final_library(insert: Construct | None = None) -> Construct:
    if insert is None:
        insert = selected_insert()
    return Construct([
        seg("PE1.0-derived end", PE1_SEQUENCE, "p5", inferred=True),
        inline_barcode(),
        seg("adapter-derived dT", "T", inferred=True),
        *insert,
        seg("insert dA", "A"),
        *complement_segments([inline_barcode()]),
        seg("PE2.0-derived end", revcomp(PE2_SEQUENCE), "p7", inferred=True),
    ], name="Micro-C sequencing library")


def inline_barcode():
    return seg("Three-base inline sample barcode", "N" * BARCODE_LENGTH, "cbc", placeholder=True,
               feature=feature("micro_c_inline_barcode", "sample_index", "unknown"))


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    chromatin_view = mnase_scene()
    chromatin=graph.input("crosslinked_chromatin","crosslinked chromatin",
                          MaterialKind.BIOLOGICAL,state=chromatin_view,primary=True)
    mnase=graph.input("mnase","micrococcal nuclease",MaterialKind.CATALYST)
    protected_dna = chromatin_view.strands["top"].segs[1]
    fragment_view = Scene.duplex((protected_dna,), label="Nucleosome-protected DNA interval")
    fragment_view.note("top", "Internal paired interval; physical MNase termini remain unresolved.")
    mononucleosomes=graph.product("mononucleosomes","mononucleosome-protected chromatin fragments",
                                  MaterialKind.MOLECULAR,state=fragment_view)
    linker_waste=graph.product("linker_waste","MNase linker-digestion products; recovery unassigned",MaterialKind.MOLECULAR)
    graph.react("mnase_digest","Digest linker DNA to mononucleosomes",StepKind.DIGESTION,
                ((chromatin,InputRole.TEMPLATE),(mnase,InputRole.CATALYST)),
                (mononucleosomes,linker_waste))
    graph.mark_terminal(Terminal(linker_waste.id,Disposition.UNRESOLVED,"MNase digestion is source-described; individual digestion products and their recovery through concentration/purification are unassigned."))
    phosphatase=graph.input("phosphatase","Antarctic phosphatase after concentration",MaterialKind.CATALYST)
    dephosphorylated=graph.product("dephosphorylated","dephosphorylated chromatin ends",MaterialKind.MOLECULAR,state=mononucleosomes.state)
    graph.react("dephosphorylate","Dephosphorylate before T4 polymerase end processing",StepKind.DEPHOSPHORYLATION,
                ((mononucleosomes,InputRole.TEMPLATE),(phosphatase,InputRole.CATALYST)),(dephosphorylated,))
    t4pol=graph.input("t4_polymerase","T4 DNA polymerase",MaterialKind.CATALYST)
    resected=graph.product("resected_ends","resected heterogeneous MNase ends",
                           MaterialKind.MOLECULAR,state=resected_end_scene())
    atp = graph.input("resection_atp", "ATP present during T4 DNA polymerase end processing",
                      MaterialKind.CONDITION)
    kinase = graph.input("resection_pnk", "T4 polynucleotide kinase",
                         MaterialKind.CATALYST, source=SUPPLEMENT + " §3B")
    graph.react("resect_ends","End processing exposes and phosphorylates 5′ termini",StepKind.END_REPAIR,
                ((dephosphorylated,InputRole.TEMPLATE),(t4pol,InputRole.CATALYST),
                 (kinase,InputRole.CATALYST),(atp,InputRole.CONDITION)),(resected,),
                source=SUPPLEMENT + " §3B")
    nucleotides = graph.input("biotin_fill_nucleotides", "biotin-dATP, biotin-dCTP, dTTP and dGTP",
                              MaterialKind.MOLECULAR)
    labelled=graph.product("labelled_blunt_ends","biotin-filled blunt nucleosomal ends",
                           MaterialKind.MOLECULAR,state=repaired_end_scene())
    graph.react("fill_label","Fill-in embeds biotin in the blunt end",StepKind.EXTENSION,
                ((resected,InputRole.TEMPLATE),(t4pol,InputRole.CATALYST),
                 (nucleotides,InputRole.STRUCTURAL)),(labelled,))
    ligase=graph.input("dna_ligase","T4 DNA ligase",MaterialKind.CATALYST)
    contacts=graph.product("contact_products","blunt proximity-ligation products",
                           MaterialKind.MOLECULAR,state=contact_junction())
    graph.react("proximity_ligate","Proximity ligation puts the labelled ends inside one duplex",
                StepKind.PROXIMITY_LIGATION,
                ((labelled,InputRole.TEMPLATE),(ligase,InputRole.CATALYST)),(contacts,))
    exo3=graph.input("exonuclease_iii","Exonuclease III",MaterialKind.CATALYST)
    protected=graph.product("protected_contacts","contacts with internal biotin junctions",
                            MaterialKind.MOLECULAR,state=selected_insert())
    free_ends=graph.product("free_end_waste","exonuclease products from terminally labelled ends",MaterialKind.MOLECULAR)
    graph.react("remove_free_ends","Exonuclease III removes exposed terminal labels",StepKind.DIGESTION,
                ((contacts,InputRole.TEMPLATE),(exo3,InputRole.CATALYST)),(protected,free_ends))
    graph.mark_terminal(Terminal(free_ends.id,Disposition.UNRESOLVED,"The source uses exonucleaseIII to eliminate biotinylated unligated termini, not a demonstrated physical discard of every entire unligated molecule; product recovery remains unassigned."))
    reversal=graph.input("crosslink_reversal","crosslink-reversal and proteinase condition",
                         MaterialKind.CONDITION)
    deproteinized=graph.product("deproteinized_contacts","Deproteinized contact DNA mixture",
                               MaterialKind.MOLECULAR,state=selected_insert())
    graph.react("reverse_crosslinks","Treat the contact preparation with proteinase K",
                StepKind.DEPROTEINIZATION,
                ((protected,InputRole.TEMPLATE),(reversal,InputRole.CONDITION)),(deproteinized,))
    extraction = graph.input("contact_extraction", "PCI solvent extraction",
                             MaterialKind.SELECTION)
    aqueous = graph.product("extracted_contacts", "Contact DNA in the recovered aqueous phase",
                            MaterialKind.MOLECULAR, state=deproteinized.state)
    separated = graph.product("contact_workup_waste", "Fractions left behind during extraction",
                              MaterialKind.WASTE)
    graph.react("extract_contacts", "Extract the contact DNA into the aqueous phase",
                StepKind.CLEANUP, ((deproteinized, InputRole.TEMPLATE), (extraction, InputRole.SELECTION)),
                (aqueous, separated), changes_molecule=False)
    graph.discard(separated, "Excluded during solvent extraction.")
    ethanol = graph.input("contact_precipitant", "Ethanol precipitation",
                          MaterialKind.SELECTION)
    purified = graph.product("purified_contacts", "Contact DNA recovered by precipitation",
                             MaterialKind.MOLECULAR, state=aqueous.state)
    supernatant = graph.product("contact_precipitation_waste", "Unrecovered precipitation fraction",
                                MaterialKind.WASTE)
    graph.react("recover_contacts", "Recover contact DNA by ethanol precipitation",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (purified, supernatant), changes_molecule=False)
    graph.discard(supernatant, "Separated from the recovered contact DNA.")
    rnase = graph.input("contact_rnase", "RNase A", MaterialKind.CATALYST)
    treated = graph.product("rnase_treated_contacts", "Contact DNA in the RNase-treated mixture",
                            MaterialKind.MOLECULAR, state=purified.state)
    graph.react("digest_contact_rna", "Treat recovered contact DNA with RNase A",
                StepKind.DIGESTION, ((purified, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (treated,))
    gel=graph.input("gel_selection","250–350-bp gel selection",MaterialKind.SELECTION)
    selected=graph.product("selected_contacts","250–350-bp Micro-C contact inserts",
                           MaterialKind.MOLECULAR,state=selected_insert())
    offsize=graph.product("offsize_contacts","off-size contact molecules",MaterialKind.WASTE)
    graph.react("size_select","Select 250–350-bp contact products",StepKind.SELECTION,
                ((treated,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(selected,offsize))
    graph.discard(offsize,"molecules outside the reported gel interval are excluded")
    gel_source = "Hsieh et al., published Micro-C Methods, PMC4509605 lines 124–128"
    gel_recovery = graph.input("contact_gel_recovery","Gel recovery supplies, exact recipe unassigned",
                               MaterialKind.CONDITION,source=gel_source)
    recovered = graph.product("recovered_selected_contacts","Purified 250–350-bp contact DNA for End-It",
                              MaterialKind.MOLECULAR,state=selected.state)
    residual_gel = graph.product("residual_contact_gel","Residual material outside the recovered DNA",
                                 MaterialKind.WASTE)
    graph.react("recover_selected_contacts","Recover the selected DNA from the gel",
                StepKind.CLEANUP,((selected,InputRole.TEMPLATE),(gel_recovery,InputRole.CONDITION)),
                (recovered,residual_gel),changes_molecule=False,source=gel_source)
    graph.discard(residual_gel,"Only recovered DNA is treated with End-It.")
    graph.declare_reviewed_scope((gel_recovery.id,"recover_selected_contacts"),gel_source)
    endprep = graph.input("library_endprep", "End-It end-repair reagents",
                          MaterialKind.CATALYST)
    repaired = graph.product("library_repaired", "End-It repaired contact duplex",
                             MaterialKind.MOLECULAR,
                             state=mark_contact_region(blunt_duplex_scene(
                                 recovered.state, label="Representative blunt contact duplex")))
    graph.react("library_endprep_step", "End-repair the selected contacts with End-It",
                StepKind.END_REPAIR,
                ((recovered, InputRole.TEMPLATE), (endprep, InputRole.CATALYST)), (repaired,))
    klenow = graph.input("library_tail_enzyme", "Exonuclease-minus Klenow",
                         MaterialKind.CATALYST)
    tailed = graph.product("tailed_contacts", "dA-tailed contact inserts", MaterialKind.MOLECULAR,
                           state=mark_contact_region(dA_tailed_scene(
                               EndPreparedDuplex(recovered.state, five_prime_phosphate=None))))
    graph.react("library_a_tail", "Add dA to the repaired contact duplex",
                StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (klenow, InputRole.CATALYST)), (tailed,))
    adapter = graph.input("illumina_adapter", "Illumina PE adapter with a three-base inline barcode",
                          MaterialKind.ADAPTER, state=adapter_scene(),
                          inferred=True, source=SUPPLEMENT + " §6C; arms from Illumina PE Adapters, "
                          "Adapter Sequences 1000000002694 v22 p. 100")
    adapter_geometry = AdapterLigationGeometry.known(
        "cohesive", tailed.state, adapter.state,
        statement="The source dA-tails the insert before ligating a 3-bp in-line barcoded adapter "
                  "and amplifies with PE1.0/PE2.0. INFERRED: Illumina PE adapter arms with the "
                  "barcode and a 3′ dT between the full arms and the insert; deposited PE-50 "
                  "mates start with T after a removed three-base barcode. Barcode sequences "
                  "are not printed.")
    adapted=graph.product("adapted_contacts","Illumina-adapter-ligated contacts",
                          MaterialKind.MOLECULAR,state=adapted_contact_scene(tailed.state),inferred=True,
                          source=SOURCE+" (local dT join inferred from the source dA-tail route)")
    lib_ligase = graph.input("library_adapter_ligase", "Fast-link DNA ligase",
                             MaterialKind.CATALYST, source=SUPPLEMENT + " §6C")
    graph.react("adapter_ligation","INFERRED — barcoded adapters join the dA-tailed contact",StepKind.LIGATION,
                ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (lib_ligase,InputRole.CATALYST)),(adapted,),
                geometry=adapter_geometry)
    streptavidin=graph.input("streptavidin","streptavidin beads",MaterialKind.SELECTION)
    captured=graph.product("captured_contacts","Adapter-ligated Micro-C molecules retained on streptavidin beads",
                            MaterialKind.MOLECULAR,state=adapted.state)
    uncaptured=graph.product("uncaptured_contacts","Unretained streptavidin capture fraction",
                             MaterialKind.WASTE)
    graph.react("capture","Streptavidin retains molecules with internal biotin",StepKind.AFFINITY_CAPTURE,
                ((adapted,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),
                (captured,uncaptured))
    graph.discard(uncaptured,"Unretained capture fraction. The source aims to separate ligated contacts from undigested dinucleosomal DNA.")
    primer_source = SUPPLEMENT + " §6E and Illumina Adapter Sequences 1000000002694 v22 p. 100"
    fwd=graph.input("pcr_forward","PE PCR Primer 1.0", MaterialKind.OLIGO,
                    state=Construct([seg("PE1.0 order", PE1_SEQUENCE, inferred=True)]),
                    source=primer_source,inferred=True)
    rev=graph.input("pcr_reverse","PE PCR Primer 2.0", MaterialKind.OLIGO,
                    state=Construct([seg("PE2.0 order", PE2_SEQUENCE, inferred=True)]),
                    source=primer_source,inferred=True)
    pol=graph.input("pcr_polymerase","Phusion polymerase",MaterialKind.CATALYST,
                    source=SUPPLEMENT + " §6E")
    captured_strand = Construct(captured.state.strands["top"].segs)
    copied_insert = captured_strand.slice("nucleosome A read end", "nucleosome B read end")
    final=final_library(copied_insert)
    amplified=graph.product("amplified_library",final.name + " before final purification",
                            MaterialKind.MOLECULAR,state=final,inferred=True,
                            chemical_state={"internal contact": "copied from the selected template",
                                            "capture biotin": "belongs to the parent DNA; not copied"},
                            source=SOURCE+" (adapter architecture inferred from Illumina PE orders)")
    pcr_companions = graph.product("pcr_parent_and_beads", "Original captured DNA, beads and other PCR companions",
                                   MaterialKind.MOLECULAR,state=captured.state)
    graph.react("library_pcr","INFERRED — PCR copies the captured contact into the sequencing library",StepKind.PCR,
                ((captured,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                 (rev,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amplified,pcr_companions),
                geometry=PCRGeometry.exact(
                    captured_strand,
                    PCRPrimer("PE PCR Primer 1.0", PE1_SEQUENCE, anneal_nt=len(PE_ADAPTER_A), inferred=True),
                    PCRPrimer("PE PCR Primer 2.0", PE2_SEQUENCE, anneal_nt=len(B_STEM + B_DISTAL), inferred=True),
                    statement="INFERRED — PE1.0 and PE2.0 vendor orders pair over the full arms of the "
                              "inferred barcoded PE adapter on the bead-bound contact."),
                source=primer_source)
    purification=graph.input("final_purification", "Post-PCR purification reagent; identity unassigned",
                             MaterialKind.SELECTION)
    library=graph.product("library", final.name, MaterialKind.LIBRARY, state=amplified.state,
                          inferred=True, source=SOURCE)
    rejected=graph.product("pcr_cleanup_rejects", "Material excluded during PCR purification",
                           MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify amplified Micro-C libraries before sequencing", StepKind.CLEANUP,
                ((amplified,InputRole.TEMPLATE),(pcr_companions,InputRole.TEMPLATE),
                 (purification,InputRole.SELECTION)),
                (library,rejected), changes_molecule=False)
    graph.discard(rejected, "The original Methods report purification; the exact excluded fractions are unassigned.")
    graph.declare_reviewed_scope((purification.id, "final_cleanup"), SOURCE + " Library preparation and sequencing")
    graph.sequence(library,SequencingPlan(
        acquired_roles=("Read 1","Read 2"),
        read_lengths=READ_LENGTHS,
        read_uses={"Read 1": "Use the extracted 50-base first mate for mapping.",
                   "Read 2": "Use the extracted 50-base second mate for mapping."},
        limitation="Supplemental Experimental Procedures §7 gives an Illumina PE-50 recipe. "
                   "The article describes extracting 50 bases from each mate for mapping. "
                   "INFERRED: each mate starts with the three-base inline barcode and the adapter dT "
                   "before the contact; barcode sequences and separate index acquisition are not reported."))
    graph.annotate(SourceDiscrepancy(
        "crosslinked_chromatin", "Glycine concentration differs across the Micro-C sources",
        (SourceClaim("Article, Chromatin digestion and end repair", "125 mM glycine"),
         SourceClaim("Supplemental Experimental Procedures §1", "250 mM stated final glycine")),
        "The schematic begins with already crosslinked yeast chromatin.",
        "The two texts report different quench values. The supplement's listed stock value also gives a different dilution.",
        "The intended stock and final concentration remain unassigned.", slot=AnnotationSlot.AFTER_WORKFLOW))
    graph.declare_reviewed_scope(("crosslinked_chromatin","mnase","mnase_digest",
      "phosphatase","dephosphorylate","t4_polymerase","resection_pnk","resection_atp","resect_ends","biotin_fill_nucleotides","fill_label","dna_ligase","proximity_ligate",
      "exonuclease_iii","remove_free_ends","crosslink_reversal","reverse_crosslinks",
      "contact_extraction","extract_contacts","contact_precipitant","recover_contacts","contact_rnase","digest_contact_rna",
      "gel_selection","size_select","library_endprep","library_endprep_step",
      "library_tail_enzyme","library_a_tail","library_adapter_ligase",
      "illumina_adapter","adapter_ligation","streptavidin","capture","pcr_forward",
      "pcr_reverse","pcr_polymerase","library_pcr","library"),SOURCE)
    return graph.require_publishable()
