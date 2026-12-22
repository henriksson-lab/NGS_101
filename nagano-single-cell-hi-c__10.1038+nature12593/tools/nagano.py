"""Nagano et al. 2013 single-cell Hi-C chemistry."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from restriction import BGLII
import illumina as il
import seqprimers as sp
from chemdraw import Construct, MolecularState, Scene, Segment, bases_pair, revcomp, complement_segments, feature
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene, dA_tailed_scene, EndPreparedDuplex
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

from restriction import Digest
HISTORICAL_PE_READ2=il.PE_READ2_PRIMER
DIGEST=Digest(BGLII,"X"*16,"X"*16)
FILLED=DIGEST.fill_in(biotin_base="A")
TITLE = "Nagano single-cell Hi-C — ligate first, isolate nuclei second"
NOTES = "01_nagano-single-cell-hi-c.html"
CITATION = 'Defining source: <a href="https://doi.org/10.1038/nature12593">Nagano et al., <i>Nature</i> (2013)</a>; <a href="https://www.nature.com/nature/journal/v502/n7469/extref/nature12593-s1.pdf">original supplementary methods</a>; detailed protocol: <a href="https://doi.org/10.1038/nprot.2015.127">Nagano et al. (2015)</a>.'
SUMMARY = ("Each 40-base mate starts with a three-base inline cell tag, followed by "
           "sequence from one side of the captured genomic contact. The amplification "
           "primers carry no index; cells are separated by the inline tags.")
STEPS = (("Crosslink and digest", "Digest fixed chromatin in intact nuclei with BglII."),
         ("Fill and ligate", "Fill the 5′ overhang with biotin-14-dATP, then proximity-ligate."),
         ("Isolate one nucleus", "Pick individual ligated nuclei under a microscope with mouth-controlled glass capillaries before reversal of crosslinks."),
         ("Capture and amplify", "Capture biotin-bearing junctions, cut with AluI, add a 3′ dA, ligate the printed Y-adapter, and PCR-amplify."))
READOUT = "Each paired read starts with a 3-bp inline identification tag, then reads one genomic fragment flanking the captured contact junction."
JUNCTION_CAPTION = "BglII-compatible ends form the contact boundary; the experimental junction is selected through the biotin-bearing fill-in. ** marks ligation."
LIBRARY_CAPTION = "PCR-completed paired-end library with the paper's 3-bp identification tag at each read end. The CAA member of the twelve-adapter set is shown."
JUNCTIONS = (("locus A genomic sequence", "contact junction", "proximity ligation"),)
SEQ_PRIMERS = (
    sp.custom("Read 1", "historical Illumina Read 1", il.TRUSEQ_READ1,
              "Nagano et al. 2013 Supplementary Methods"),
    sp.custom("Read 2", "historical paired-end Read 2", HISTORICAL_PE_READ2,
              "Nagano et al. 2013 Supplementary Methods"),
)
REQUIRED_ROLES = ("Read 1", "Read 2")
READ_LENGTHS = {"Read 1": 40, "Read 2": 40}
PCR_FORWARD = il.P5 + il.TRUSEQ_READ1[4:]
PCR_REVERSE = il.P7 + HISTORICAL_PE_READ2


def pcr_primer_scene(name, sequence):
    scene = Scene()
    scene.strand(name, [Segment(name, sequence)], mod3="terminal phosphorothioate")
    return scene

# Reuse only the endpoint: original 2013 SI pp3–5 independently establishes these
# CAA-tagged arms and both historical PCR primers; no later reaction settings are inherited.
def final_library():
    lib=Construct([Segment("P5",il.P5,"p5"),Segment("historical Read1 arm",il.TRUSEQ_READ1[4:],"r1",note="Forward daughter strand retains the source PCR primer terminal C*T phosphorothioate bond. Complementary copies do not inherit this backbone modification."),
        Segment("inline identification tag","CAA","cbc",feature=INLINE_A),Segment("source adapter dT junction","T"),
        *contact_product(),Segment("dA junction","A"),Segment("opposite inline tag","TTG","cbc",feature=INLINE_B),
        Segment("historical Read2 site",revcomp(HISTORICAL_PE_READ2),"r2",note="Opposite daughter strand retains the reverse PCR primer terminal phosphorothioate bond; the top-strand sequence copy does not copy that backbone chemistry."),Segment("P7 reverse complement",il.P7_RC,"p7")],name=TITLE+" source-derived adapter-route library")
    problems=sp.verify(lib,SEQ_PRIMERS,required_roles=REQUIRED_ROLES)
    if problems:raise ValueError("; ".join(problems))
    return lib





def adapter_geometry() -> AdapterLigationGeometry:
    """The CAA member of the source-written adapter, before ligation."""
    if not bases_pair("T", ALUI_TAILED.three_prime_overhang):
        raise ValueError("published adapter 3′ dT cannot pair with the prepared contact end")
    sc=source_adapter_scene()
    return AdapterLigationGeometry.known(
        "cohesive", ALUI_TAILED_SCENE, sc,
        statement="2013 Supplementary Information pp. 2–5 prints dA tailing and both CAA adapter strands, including the 3′ T overhang, 5′ phosphate and terminal phosphorothioate.")


INLINE_A=feature("cell_inline_a","cell_barcode","whitelist",whitelist="published12 identification-tag set",group="cell_id",part="Read1 end")
INLINE_B=feature("cell_inline_b","cell_barcode","whitelist",whitelist="published12 identification-tag set",group="cell_id",part="Read2 end")
def restriction_scene():
 sc=Scene()
 for k in ("left","right"):
  body=role(k+" restriction fragment; genomic extent varies by molecule")
  sc.strand(k,[Segment(k+"5′GATC",DIGEST.enzyme.overhang),body],label="source restriction5′cohesive end",mod5="p")
  opp=complement_segments([body]);sc.anneal(k+" opposite",opp,to=k,pair=(opp[0].name,body.name),unpaired=(opp[0].name,),label="recessed3′OH; outer end unspecified")
  sc.overhang(k,k+"5′GATC",polarity="5-prime",owner="substrate",text="source restriction overhang")
 return sc

def filled_scene():
 sc=Scene()
 for key,parts in (("left",[role("left fragment body"),Segment("left filled end",DIGEST.enzyme.site[:DIGEST.enzyme.bottom_cut])]),("right",[Segment("right filled end",DIGEST.enzyme.site[DIGEST.enzyme.top_cut:]),role("right fragment body")])):
  sc.strand(key,parts,label="blunt filled end; biotin-dA in newly synthesized GATC",mod5="p")
  opposite=complement_segments(parts);sc.anneal(key+" opposite",opposite,to=key,pair=(opposite[0].name,parts[-1].name),unpaired=tuple(p.name for p in opposite if p.is_role_token()),label="opposite fragment strand; outer BglII-fragment end not drawn",mod5="p")
 return sc

def contact_product():
 return Construct([role("locus A genomic sequence"),Segment("contact junction",FILLED.junction),role("locus B genomic sequence")],name="source filled-end contact reference")
def contact_scene(*,modified=True):
 sc=Scene();parts=list(contact_product());sc.strand("original top",parts,label="original contact DNA; genomic methylation retained"+("; junction biotin-dA at positions "+str(FILLED.junction_biotin_top) if modified else ""))
 bottom=complement_segments(parts);sc.anneal("original bottom",bottom,to="original top",pair=(bottom[0].name,parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label="opposite strand"+("; junction biotin-dA at drawn positions "+str(FILLED.junction_biotin_bottom) if modified else "; normal daughter DNA; original chemical labels not copied"))
 return sc
ALUI_CONTACT = Construct((Segment(s.name, "XXX...XXX", placeholder=True)
                          if s.is_role_token() else s for s in contact_product()),
                         name="AluI-cut contact duplex with variable flanks")
ALUI_TAILED=EndPreparedDuplex(ALUI_CONTACT,five_prime_phosphate=True,three_prime_overhang="A")
ALUI_TAILED_SCENE = dA_tailed_scene(ALUI_TAILED, label="dA-tailed AluI contact duplex")
def native_ligated_scene():
 # Separate covalent strands with source Y forks; full native contact lengths remain roles.
 sc=Scene();parts=[Segment("left Y arm",il.TRUSEQ_READ1[:19]),Segment("left paired core",il.TRUSEQ_READ1[19:]),Segment("inline tag","CAA",feature=INLINE_A),Segment("left adapter dT","T",note="Original adapter retains the source A*T phosphorothioate linkage upstream of this ligating T. The backbone modification is not copied by polymerase."),*contact_product(),Segment("right insert dA","A"),Segment("right reverse tag","TTG",feature=INLINE_B),Segment("right R core",revcomp(il.TRUSEQ_READ1[19:])),Segment("right Y arm","GTTCAGCAGGAATGCCGAG")]
 sc.strand("ligated strand",parts,label="actual covalent native Y-adapter/contact strand; original biotin/methylation retained")
 # The opposite strand is an independent molecule with the same source fork structure.
 opposite=[*parts[:4],*complement_segments(list(contact_product())),*parts[-4:]]
 sc.strand("opposite ligated strand",opposite,label="opposite native5′→3′ strand; full fork alignment not reconstructed")
 for name, flank in (("ligated strand", "locus A genomic sequence"),
                     ("opposite ligated strand", "locus B genomic sequence'")):
  sc.junction(name, "left adapter dT", flank, "adapter 3′ end joined to insert")
  sc.junction(name, "right insert dA", "right reverse tag", "insert 3′ end joined to adapter")
 return sc

def amplified_scene():
 sc=Scene.duplex(list(final_library()),label="source-primer-derived daughter library",unpaired=tuple(p.name+"'" for p in final_library() if p.is_role_token()))
 sc.strand("residual originals",[role("biotinylated original contact templates and other products on the beads")],label="independent original-template lineage; labels not copied")
 return sc

def physical_wash(g,key,x,label):
 reagent=g.input(key+"_selection",label,MaterialKind.SELECTION);out=g.product(key+"_out",label+" retained fraction",MaterialKind.MOLECULAR,state=x.state,chemical_state=x.chemical_state);w=g.product(key+"_waste",label+" removed fraction",MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(out,w));g.discard(w,"source physical wash; depletion of each class not measured");return out

def source_adapter_scene():
 sc=Scene();stem=il.TRUSEQ_READ1[19:]
 sc.strand('F',[Segment('F Y arm',il.TRUSEQ_READ1[:19]),Segment('paired stem',stem),Segment('adapter identification tag','CAA',feature=INLINE_A),Segment('source3′dT','T')],label='source CAA adapter F',mod3='terminal phosphorothioate')
 sc.anneal('R',[Segment('opposite identification tag','TTG',feature=INLINE_B),Segment('opposite paired stem',revcomp(stem)),Segment('R Y arm','GTTCAGCAGGAATGCCGAG')],to='F',pair=('opposite paired stem','paired stem'),unpaired=('R Y arm',),label='source adapter R',mod5='p')
 sc.ligation_end('F','source3′dT',kind='cohesive',polarity='3-prime',owner='adapter',text='source3′dT pairs with insert3′dA')
 return sc

LIBRARY_ADAPTER_GEOMETRY = adapter_geometry()
LIBRARY_ADAPTER_CAPTION = ("Source-printed CAA Y-adapter before ligation: the 17-bp core pairs, "
                           "the sequencing arms do not pair, and the terminal 3′ dT meets the fragment's 3′ dA.")


def protocol_graph() -> ProtocolGraph:
    """Bulk contact ligation precedes the single-nucleus sampling boundary."""
    g = ProtocolGraph(TITLE, authority=CITATION)
    sample = g.input("sample", "fixed intact nuclei", MaterialKind.BIOLOGICAL,
                     state=molecule("fixed chromatin", (role("chromosomal DNA"),)),
                     primary=True)
    enzyme = g.input("bgl2", "BglII", MaterialKind.CATALYST)
    cut = g.product("cut", "BglII-cut chromatin", MaterialKind.MOLECULAR,
                    state=restriction_scene(), chemical_state=DIGEST)
    g.react("digest", "Digest fixed chromatin with BglII", StepKind.DIGESTION,
            ((sample, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)), (cut,))
    biotin = g.input("biotin_datp", "biotin-14-dATP", MaterialKind.MOLECULAR)
    polymerase = g.input("fill_polymerase", "DNA Polymerase I Large (Klenow) Fragment",
                         MaterialKind.CATALYST)
    marked = g.product("marked", "biotin-filled BglII ends", MaterialKind.MOLECULAR,
                       state=filled_scene(), chemical_state=FILLED)
    g.react("fill", "Fill BglII overhangs with biotin-dATP", StepKind.EXTENSION,
            ((cut, InputRole.TEMPLATE), (biotin, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (marked,),
            relations=(MolecularRelation.RESTRICTION_FILL,))
    ligase = g.input("contact_ligase", "T4 DNA ligase",
                     MaterialKind.CATALYST)
    contacts = g.product("contacts", "bulk proximity-ligated contacts",
                         MaterialKind.MOLECULAR, state=contact_scene())
    g.react("contact_ligation", "Ligate contacts before isolating individual nuclei",
            StepKind.PROXIMITY_LIGATION,
            ((marked, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)),
            (contacts,), relations=(MolecularRelation.CONTACT_JUNCTION,))
    contacts=physical_wash(g,"post_ligation_wash",contacts,"PBS wash after bulk ligation")
    isolation = g.input("isolation", "microscope picking with mouth-controlled glass capillaries",
                        MaterialKind.CONDITION)
    nucleus = g.product("nucleus", "one ligated nucleus", MaterialKind.MOLECULAR,
                        state=contacts.state)
    excluded = g.product("excluded", "other ligated nuclei", MaterialKind.MOLECULAR)
    g.react("isolate", "Isolate one nucleus after contact ligation", StepKind.SAMPLING,
            ((contacts, InputRole.TEMPLATE), (isolation, InputRole.CONDITION)),
            (nucleus, excluded), changes_molecule=False)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
        "Other nuclei lie outside this picked-nucleus lineage; their experimental fate is not represented."))
    reversal = g.input("reversal", "crosslink reversal at 65 °C", MaterialKind.CONDITION)
    fragments = g.product("fragments", "crosslink-reversed contact DNA",
                          MaterialKind.MOLECULAR, state=nucleus.state)
    g.react("reverse_crosslinks", "Reverse crosslinks after single-nucleus isolation",
            StepKind.DEPROTEINIZATION,
            ((nucleus, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)), (fragments,))
    beads = g.input("streptavidin", "streptavidin beads", MaterialKind.SELECTION)
    captured = g.product("captured", "biotin-selected contacts", MaterialKind.MOLECULAR,
                         state=fragments.state)
    unbound = g.product("unbound", "fragments without a captured biotin contact",
                        MaterialKind.WASTE)
    g.react("capture", "Enrich biotin-bearing contact junctions",
            StepKind.AFFINITY_CAPTURE,
            ((fragments, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (captured, unbound))
    g.discard(unbound, "physically removed binding supernatant; no complete class-specific depletion assumed")
    captured=physical_wash(g,"capture_wash",captured,"Source BW/BWT and reaction-buffer washes after capture")
    alui = g.input("alui", "AluI", MaterialKind.CATALYST)
    cut_contacts = g.product("alui_cut", "Blunt AluI-cut captured contacts",
                             MaterialKind.MOLECULAR, state=blunt_duplex_scene(
                                 ALUI_CONTACT, five_prime_phosphates=(True, True)))
    g.react("alui_digest", "Cut captured contacts with AluI", StepKind.DIGESTION,
            ((captured, InputRole.TEMPLATE), (alui, InputRole.CATALYST)),
            (cut_contacts,))
    cut_contacts=physical_wash(g,"alui_wash",cut_contacts,"Source washes after AluI digestion")
    datp = g.input("datp", "dATP", MaterialKind.MOLECULAR)
    klenow = g.input("klenow_exo", "Klenow fragment (3′→5′ exo−)", MaterialKind.CATALYST)
    tail_source = "Nagano et al. published Supplementary Information, library preparation p. 2"
    tail_buffer = g.input("da_tail_buffer", "NEBuffer 2 for dA tailing",
                          MaterialKind.CONDITION, source=tail_source)
    g.declare_reviewed_scope((tail_buffer.id,), tail_source)
    tailed = g.product("tailed", "3′ dA-tailed contact fragments",
                       MaterialKind.MOLECULAR, state=ALUI_TAILED_SCENE)
    g.react("da_tail", "Add a 3′ dA to AluI-cut contact fragments", StepKind.TAILING,
            ((cut_contacts, InputRole.TEMPLATE), (datp, InputRole.STRUCTURAL),
             (klenow, InputRole.CATALYST), (tail_buffer, InputRole.CONDITION)),
            (tailed,), source=tail_source)
    tailed=physical_wash(g,"tail_wash",tailed,"Source washes after dA tailing")
    adapter = g.input("adapter", "3-bp-tagged historical Illumina Y-adapter",
                      MaterialKind.ADAPTER,state=source_adapter_scene())
    adapter_ligase = g.input("adapter_ligase", "T4 DNA ligase for adapter ligation",
                             MaterialKind.CATALYST)
    native_scene = native_ligated_scene()
    native_strand = Construct(native_scene.strands["ligated strand"].segs,
        name="Representative native strand from the Y-ligated contact product")
    native_mixture = MolecularState("Native Y-ligated strand classes", tuple(native_scene.rows()))
    ligated = g.product("ligated", "adapter-ligated contact fragments",
                        MaterialKind.MOLECULAR, state=native_mixture,
                        chemical_state=native_strand)
    g.react("adapter_ligation", "Install historical paired-end adapters",
            StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (adapter_ligase, InputRole.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", tailed.state, adapter.state,
                statement=LIBRARY_ADAPTER_GEOMETRY.statement))
    ligated=physical_wash(g,"adapter_wash",ligated,"Source washes after adapter ligation and into Pfx buffer")
    forward_view = pcr_primer_scene("PCR forward", PCR_FORWARD)
    forward_body = Construct([Segment(
        "PCR forward", PCR_FORWARD,
        note="Source terminal phosphorothioate bond retained on this primer-derived tract")],
        name="Source forward PCR primer")
    forward = g.input("pcr_forward", "source-printed library PCR forward primer", MaterialKind.OLIGO,
                      state=forward_view, chemical_state=forward_body)
    reverse_body = Construct([Segment("Reverse PCR primer", PCR_REVERSE,
        note="Source primer terminal phosphorothioate retained here on the primer-derived tract")],
        name="Source reverse PCR primer")
    reverse = g.input("pcr_reverse", "source-printed reverse PCR primer stock",
                      MaterialKind.OLIGO,state=reverse_body)
    reverse_first = g.product("reverse_first", "Reverse primer for the first copy",
                              MaterialKind.OLIGO, state=reverse_body)
    reverse_remaining = g.product("reverse_remaining", "Remaining molecules of the same reverse primer",
                                  MaterialKind.OLIGO, state=reverse_body)
    g.react("allocate_pcr_reverse", "Account for primer contributions within the source PCR",
            StepKind.SPLIT, ((reverse, InputRole.TEMPLATE),), (reverse_first, reverse_remaining))
    pcr = g.input("pcr_polymerase", "Platinum Pfx DNA polymerase", MaterialKind.CATALYST)
    first_extension = PrimerExtension(
        native_strand, reverse_body, sum(len(part) for part in native_strand.segments[-2:]),
        "The original reverse primer binds the physical R arm after adapter ligation. "
        "The example retains the source adapter barcode and processed contact junction.")
    first_reference = first_extension.product("Representative Y-template first PCR copy")
    first_scene = Scene()
    first_scene.strand("First PCR copy", list(first_reference), label=first_reference.name)
    copied = g.product("library_first_copy", first_reference.name, MaterialKind.MOLECULAR,
                       state=first_scene, chemical_state=first_reference)
    g.react("library_initial_copy", "Extend the reverse primer within the source Pfx PCR",
            StepKind.EXTENSION, ((ligated, InputRole.TEMPLATE), (reverse_first, InputRole.STRUCTURAL),
            (pcr, InputRole.CATALYST)), (copied,), geometry=first_extension)
    # The source P5 leader projects beyond the first copy. Determine the
    # longest uniquely matching 3′ arm on that copy before extending it.
    from seqprimers import SeqPrimer, locate_all
    forward_hits = [hit for hit in locate_all(
        first_reference, SeqPrimer("PCR", forward_body.name, forward_body.top()))
        if hit.strand == "top"]
    if len(forward_hits) != 1:
        raise ValueError("The source forward oligo needs one contact on the first PCR copy")
    second_extension = PrimerExtension(
        first_reference, forward_body, forward_hits[0].end - forward_hits[0].start,
        "The source forward primer copies the representative reverse-initiated PCR strand.")
    second_reference = second_extension.product("Representative forward-initiated PCR copy")
    copies = Scene()
    copies.strand("First PCR copy", list(first_reference), label=first_reference.name)
    copies.strand("Second PCR copy", list(second_reference), label=second_reference.name)
    second_copy = g.product("library_second_copy", "First and second PCR copies in the same tube",
                            MaterialKind.MOLECULAR, state=copies, chemical_state=second_reference)
    forward_carried = g.product("forward_carried", forward.label, MaterialKind.OLIGO,
                                state=forward_view, chemical_state=forward_body)
    g.react("library_second_extension", "Extend the forward primer on the first PCR copy",
            StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
            (pcr, InputRole.CATALYST)), (second_copy, forward_carried), geometry=second_extension,
            source="Nagano 2013 Supplementary Information pp. 2 and 5, library amplification")
    reverse_contact = first_extension.anneal_nt
    final = final_library()
    library = g.product("amplified", final.name, MaterialKind.MOLECULAR, state=amplified_scene())
    g.react("library_pcr", "Complete amplification with the printed primer pair",
            StepKind.PCR,
            ((second_copy, InputRole.TEMPLATE), (forward_carried, InputRole.STRUCTURAL),
             (reverse_remaining, InputRole.STRUCTURAL), (pcr, InputRole.CATALYST)),
            (library,), geometry=StrandPCRGeometry(
                second_copy.state, (
                    PCRStrandContact("First PCR copy", forward_carried.id, forward_body,
                                     second_extension.anneal_nt),
                    PCRStrandContact("Second PCR copy", reverse_remaining.id, reverse_body,
                                     reverse_contact),
                ),
                "Local primer contacts on the two representative strands from the preceding copies. "
                "Other forked-adapter product classes are not drawn.",
            ), source="Nagano 2013 Supplementary Information pp. 2 and 5, library amplification")
    bead_removal = g.input("streptavidin_removal", "Magnetic separation of carried streptavidin beads",
                           MaterialKind.SELECTION)
    released_pcr = g.product("released_pcr_products", "PCR product liquid after streptavidin removal",
                             MaterialKind.MOLECULAR, state=library.state)
    residual_beads = g.product("streptavidin_residue", "Removed streptavidin bead fraction",
                               MaterialKind.WASTE)
    g.react("remove_capture_beads", "Separate the PCR product liquid from streptavidin beads",
            StepKind.CLEANUP, ((library, InputRole.TEMPLATE),(bead_removal, InputRole.SELECTION)),
            (released_pcr,residual_beads), changes_molecule=False)
    g.discard(residual_beads, "Separated after PCR; the source does not analyse material left on the beads.")
    ampure = g.input("ampure", "AMPure XP magnetic beads", MaterialKind.SELECTION)
    cleaned = g.product("cleaned", "AMPure-purified contact library in 15 µL 10 mM Tris-HCl (pH 8.5)",
                        MaterialKind.MOLECULAR, state=released_pcr.state)
    cleanup_waste = g.product("cleanup_waste", "Excluded AMPure supernatant and washes", MaterialKind.WASTE)
    g.react("post_pcr_cleanup", "Purify separated PCR products with AMPure XP",
            StepKind.CLEANUP, ((released_pcr, InputRole.TEMPLATE),(ampure, InputRole.SELECTION)),
            (cleaned,cleanup_waste), changes_molecule=False)
    g.discard(cleanup_waste, "Excluded during library recovery; molecular composition remains open.")
    gel = g.input("size_gel", "2% agarose gel, 300–700 bp recovery window", MaterialKind.SELECTION)
    gel_elution = g.input("size_gel_elution", "Gel elution in 10–20 µL 10 mM Tris-HCl pH 8.5",
                          MaterialKind.CONDITION)
    selected = g.product("size_selected_library", final.name, MaterialKind.LIBRARY, state=cleaned.state)
    offsize = g.product("offsize", "products outside the recovered gel interval", MaterialKind.WASTE)
    g.react("size_selection", "Recover 300–700 bp libraries from the agarose gel",
            StepKind.SELECTION, ((cleaned, InputRole.TEMPLATE), (gel, InputRole.SELECTION),
                                 (gel_elution, InputRole.CONDITION)),
            (selected, offsize), changes_molecule=False)
    g.discard(offsize, "outside the recovered 300–700 bp gel interval")
    run_source = "Nagano et al. published Supplementary Information, library preparation pp. 2–3"
    qc_aliquot = g.product("bioanalyzer_sample", "Aliquot of the gel-recovered library for sizing",
                           MaterialKind.QC, state=selected.state)
    sequencing_stock = g.product("sequencing_stock", "Retained paired-end library stock",
                                 MaterialKind.LIBRARY, state=selected.state)
    g.react("allocate_final_qc", "Reserve a Bioanalyzer aliquot from the recovered library",
            StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (qc_aliquot, sequencing_stock),
            changes_molecule=False, source=run_source)
    analyzer = g.input("bioanalyzer", "Agilent 2100 Bioanalyzer", MaterialKind.CONDITION,
                       source=run_source)
    measured = g.product("bioanalyzer_result", "Measured sizing aliquot", MaterialKind.QC)
    g.react("measure_final_library", "Assess the separate sizing aliquot", StepKind.GENERIC,
            ((qc_aliquot, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)), (measured,),
            changes_molecule=False, source=run_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical aliquot."))
    instrument = g.input("instrument", "Genome Analyzer IIx or HiSeq 1000",
                         MaterialKind.CONDITION, source=run_source)
    submitted = g.product("library", "Retained Hi-C library submitted for paired acquisition",
                          MaterialKind.LIBRARY, state=sequencing_stock.state)
    g.react("submit_library", "Submit the recovered library for paired-end acquisition",
            StepKind.GENERIC, ((sequencing_stock, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (submitted,), changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(("allocate_final_qc", analyzer.id, "measure_final_library",
                              instrument.id, "submit_library", submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(library=final, primers=SEQ_PRIMERS,
                                        acquired_roles=REQUIRED_ROLES, read_lengths=READ_LENGTHS,
                                        read_uses={role: "extract_then_include" for role in REQUIRED_ROLES},
                                        limitation="The two acquired mates each begin with an inline "
                                                   "three-base cell tag. The printed amplification primers "
                                                   "carry no index sequence; the Supplementary Information "
                                                   "demultiplexes cells by the inline tags alone."))
    g.declare_reviewed_scope(('sample', 'isolation', 'isolate', 'bgl2', 'digest', 'biotin_datp', 'fill_polymerase', 'fill', 'contact_ligase', 'contact_ligation', 'post_ligation_wash', 'post_ligation_wash_selection', 'reversal', 'reverse_crosslinks', 'streptavidin', 'capture', 'capture_wash', 'capture_wash_selection', 'alui', 'alui_digest', 'alui_wash', 'alui_wash_selection', 'datp', 'klenow_exo', 'da_tail', 'tail_wash', 'tail_wash_selection', 'adapter', 'adapter_ligase', 'adapter_ligation', 'adapter_wash', 'adapter_wash_selection', 'pcr_forward', 'pcr_reverse', 'allocate_pcr_reverse', 'pcr_polymerase', 'library_initial_copy', 'library_pcr', 'streptavidin_removal', 'remove_capture_beads', 'ampure', 'post_pcr_cleanup', 'size_gel', 'size_gel_elution', 'size_selection', 'size_selected_library'), CITATION)
    g.declare_reviewed_scope(('library_second_extension',),
                             'Nagano 2013 Supplementary Information pp. 2 and 5, library amplification')
    return g.require_publishable()

SOURCE=CITATION
CAVEAT="Source-owned adapter-ligation route. The CAA member is a source example;3nt inline cell identification tags are not an assigned index-read cycle mask. Original biotin/methylation and adapter backbone modifications are not copied into daughter DNA; physically incorporated PCR primers retain their own source terminal phosphorothioate bonds. Native Y forks and first-cycle PCR alignment remain bounded despite exact source component strands. Cycle 4 includes the adapter dT/A junction before genomic sequence."
FINAL_LIBRARY=final_library()
FINAL_CAPTION=LIBRARY_CAPTION
SEQUENCING_INTRO=READOUT
SEQUENCING_ENDING=READOUT

def oligos():
 return ["CAA adapter F — 5′-"+il.TRUSEQ_READ1+"CAA*T-3′", "CAA adapter R — 5′-pTTGAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG-3′", "PCR forward — 5′-"+PCR_FORWARD[:-1]+"*"+PCR_FORWARD[-1]+"-3′", "PCR reverse — 5′-"+PCR_REVERSE[:-1]+"*"+PCR_REVERSE[-1]+"-3′"]
