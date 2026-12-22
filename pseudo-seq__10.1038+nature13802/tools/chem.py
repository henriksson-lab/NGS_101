"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from adapter_ligation import AdapterLigationGeometry
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from circular import CircularizationGeometry, circularize_ssdna
import illumina as il
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

PSEUDO_ADAPTER = Segment("3′ RNA-ligation adapter", "TGGAATTCTCGGGTGCCAAGG", "r2")
PSEUDO_BLOCK = Segment("adapter terminal dideoxyC", "C", note="/3ddC/: no 3′ OH")

PSEUDO_FWD = Segment("PCR forward", il.P5[:20], "p5")

PSEUDO_REV = Segment("indexed PCR reverse", il.P7 + "XXXXXXGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA", "p7", placeholder=True)

# The printed reverse primer split into its tail, barcode window and 3′ arm.
PSEUDO_REV_STATE = Construct((
    Segment("P7 tail", PSEUDO_REV.top[:24], "p7"),
    Segment("Six-base sample index", "N" * len(PSEUDO_REV.top[24:30]), "cbc", placeholder=True,
            note="The source prints XXXXXX for the six variable bases.",
            feature=feature("sample_index", "sample_index", "unknown")),
    Segment("Indexed PCR 3′ arm", PSEUDO_REV.top[30:], "r2"),
), name="barcoded PCR reverse primer")


TITLE = 'Pseudo-seq — transcriptome-wide pseudouridine mapping'
NOTES = '01_pseudo_seq.html'
SOURCE = 'Carlile et al., Nature (2014); <a href="https://doi.org/10.1038/nature13802">doi:10.1038/nature13802</a>.'
CAVEAT = ("The 2014 Methods describe a preadenylated 3′ adapter and print a 5′-phosphorylated "
          "order. The later author protocol prints the same order and describes adenylation "
          "before ATP-free ligation. The inferred donor shows the activated state. Its exact "
          "historical preparation remains open.")

def oligos():
    return ('3′ adapter — 5′-/5Phos/TGGAATTCTCGGGTGCCAAGG/3ddC/-3′', 'RT primer — 5′-/5Phos/GATCGTCGGACTGTAGAACTCTGAACCTGTCGGTGGTCGCCGTATCATT/iSp18/CACTCA/iSp18/GCCTTGGCACCCGAGAATTCCA-3′', 'PCR forward — 5′-AATGATACGGCGACCACCGA-3′', 'indexed PCR reverse — 5′-CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA-3′')

PSEUDO_SOURCE = "Carlile et al. 2014, Nature version of record, Pseudo-seq library preparation (PDF p. 5)"
AUTHOR_PROTOCOL = 'Carlile et al. 2015, PMC7945874, §§3.5–3.8, 4 and 6.2–6.3.3'
GEO_SOURCE = 'GSE58200 yeast total-RNA sample GSM1403087, SRA experiment SRX566298'
RT_HEAD = "GATCGTCGGACTGTAGAACTCTGAACCTGTCGGTGGTCGCCGTATCATT"
RT_SITE = "GCCTTGGCACCCGAGAATTCCA"
STOP_INSERT = role('Stop-defined cDNA insert')
READ1 = sp.custom('Read 1', 'Inferred Small RNA RA5 footprint', il.TRUSEQ_SMALL_RNA_RA5,
                  PSEUDO_SOURCE + '; ' + AUTHOR_PROTOCOL,
                  'The compatible site precedes the stop-defined insert on the derived library. '
                  'The historical loaded sequencing oligo is unassigned.')


def library_copies(circle, forward, reverse):
    head, _, _, _, binding, *insert = circle.linear.segments
    forward_sequence = forward.top()
    if not head.top.endswith(revcomp(forward_sequence)):
        raise ValueError('The forward primer must land before the circular-template spacer')
    prefix = forward_sequence + revcomp(head.top[:-len(forward_sequence)])
    if not prefix.endswith(READ1.seq):
        raise ValueError('The copied RT head must carry the modeled Read 1 footprint')
    left = (
        Segment('Printed forward PCR end', forward_sequence, 'p5'),
        Segment('Copied RT-head flank', prefix[len(forward_sequence):-len(READ1.seq)], inferred=True),
        Segment('RA5-derived Read 1 site', READ1.seq, 'r1', inferred=True),
    )
    copy = Construct((*left, *complement_segments(insert, suffix=''),
                      Segment('Copied RT binding arm', revcomp(binding.top), inferred=True)),
                     name='Inferred forward PCR copy across the circle junction')
    footprint = binding.top[1:]
    if not reverse.top().endswith(footprint):
        raise ValueError('The indexing primer must match the copied RT binding arm')
    indexed = PrimerExtension(copy, reverse, len(footprint),
                              'The reverse primer contacts the copied RT binding arm and supplies '
                              'the P7 terminus and six-base sample-index window.')
    library = Construct((*copy.segments[:-1], *complement_segments(reverse.segments, suffix=' copy')),
                        name='Inferred stop-defined Pseudo-seq duplex')
    if not PrimerExtension.matches_reference(Construct(complement_segments(indexed.product().segments)), library):
        raise ValueError('The indexed daughter must account for both Pseudo-seq library ends')
    return library, indexed


def rt_primer_parts():
    return [Segment("RT 5′ DNA component", RT_HEAD), role("first /iSp18/ non-nucleotide spacer"),
            Segment("internal DNA", "CACTCA"), role("second /iSp18/ non-nucleotide spacer"),
            Segment("RT 3′ DNA binding component", RT_SITE)]

def rt_primer_state():
    # /iSp18/ are non-nucleotide spacers, not zero-length DNA junctions.
    sc = Scene()
    sc.strand("primer", rt_primer_parts(), label="5′-phosphorylated RT primer", mod5="phosphate")
    return sc


def rt_priming_scene(template, primer):
    insert, adapter, block = template.strands["molecule"].segs
    sc = Scene()
    sc.strand("RNA", [insert, Segment("full printed adapter including ddC base",
                                       adapter.top + block.top)],
              label="reported ligated RNA", mod3="ddC (blocked)")
    sc.anneal("primer", primer.strands["primer"].segs, to="RNA",
              pair=("RT 3′ DNA binding component", "full printed adapter including ddC base"),
              label="spacer-containing RT primer", mod5="phosphate")
    sc.arrow("primer", "AMV-RT extends toward the RNA stop")
    return sc


def _select(graph, identifier, template, label, excluded_label):
    criterion = graph.input(identifier + "_gel", label, MaterialKind.SELECTION, source=PSEUDO_SOURCE)
    selected = graph.product(identifier + "_product", label + " fraction", MaterialKind.MOLECULAR,
                             state=template.state, chemical_state=template.chemical_state)
    excluded = graph.product(identifier + "_excluded", excluded_label, MaterialKind.WASTE)
    graph.react(identifier, label, StepKind.SELECTION,
                ((template, InputRole.TEMPLATE), (criterion, InputRole.SELECTION)), (selected, excluded), changes_molecule=False)
    graph.discard(excluded, "physically excluded during the source gel-band recovery")
    return selected


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=SOURCE)

    def precipitate(identifier, template, title, *, solvent="Precipitation conditions unassigned"):
        condition = graph.input(identifier + "_condition", solvent, MaterialKind.SELECTION)
        recovered = graph.product(identifier + "_recovered", title,
                                  MaterialKind.MOLECULAR, state=template.state,
                                  chemical_state=template.chemical_state)
        outside = graph.product(identifier + "_outside", "Material outside the retained pellet",
                                MaterialKind.WASTE)
        graph.react(identifier, title, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (condition, InputRole.SELECTION)),
                    (recovered, outside), changes_molecule=False, source=PSEUDO_SOURCE)
        graph.discard(outside, "Physically excluded by precipitation. Exact composition remains open.")
        graph.declare_reviewed_scope((condition.id, identifier, recovered.id), PSEUDO_SOURCE)
        return recovered

    rna = graph.input("input", "Isolated S. cerevisiae total RNA (GSM1403087 example)",
                      MaterialKind.BIOLOGICAL, primary=True,
                      state=molecule("source RNA", (role("RNA with U and Ψ"),)),
                      source=PSEUDO_SOURCE + '; ' + GEO_SOURCE)
    zinc = graph.input("fragment_condition", "Yeast total RNA: 10 mM ZnCl₂, 94 °C, 5 min",
                       MaterialKind.CONDITION)
    fragments = graph.product("fragment_product", "zinc-fragmented RNA", MaterialKind.MOLECULAR,
                              state=molecule("RNA fragments", (role("fragmented RNA with U and Ψ"),)))
    graph.react("fragment", "Fragment the yeast RNA with zinc", StepKind.FRAGMENTATION,
                ((rna, InputRole.TEMPLATE), (zinc, InputRole.CONDITION)), (fragments,))
    fragments = precipitate("precipitate_fragmented_rna", fragments, "Recover fragmented RNA")
    cmc = graph.input("cmc_condition", "0.2 M CMC in BEU, 40 °C 30 min",
                      MaterialKind.CONDITION)
    modified = graph.product("cmc_product", "Selected CMC-treated RNA preparation", MaterialKind.MOLECULAR,
                             state=molecule("CMC-treated RNA", (role("RNA with CMC adducts on U/G/Ψ"),)))
    graph.react("cmc", "Derivatize the selected RNA preparation with CMC", StepKind.CHEMICAL_CONVERSION,
                ((fragments, InputRole.TEMPLATE), (cmc, InputRole.CONDITION)), (modified,))
    modified = precipitate("precipitate_after_cmc", modified, "Recover RNA after CMC derivatization",
                            solvent="RNA ethanol precipitation")
    alkali = graph.input("reverse_cmc_condition", "50 mM Na₂CO₃ pH10.4, 2 mM EDTA, 50 °C 2 h",
                         MaterialKind.CONDITION)
    persistent = graph.product("reverse_cmc_product", "RNA retaining persistent Ψ–CMC", MaterialKind.MOLECULAR,
                               state=molecule("reversed CMC RNA", (role("persistent Ψ–CMC with U/G adducts reversed"),)))
    graph.react("reverse_cmc", "Reverse U/G adducts after CMC treatment", StepKind.CHEMICAL_CONVERSION,
                ((modified, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)), (persistent,))
    persistent = precipitate("precipitate_after_alkali", persistent, "Recover RNA after alkaline reversal")
    cip = graph.input("repair_enzyme", "CIP M0290 and T4 PNK M0201", MaterialKind.CATALYST)
    acceptor = Scene()
    acceptor.strand("RNA", [role("repaired RNA fragment")], mod3="OH")
    acceptor.ligation_end("RNA", "repaired RNA fragment", kind="single-strand",
                          polarity="3-prime", owner="substrate")
    repaired = graph.product("repair_product", "dephosphorylated RNA fragments", MaterialKind.MOLECULAR,
                             state=acceptor)
    graph.react("repair", "Dephosphorylate RNA ends with CIP and PNK", StepKind.DEPHOSPHORYLATION,
                ((persistent, InputRole.TEMPLATE), (cip, InputRole.CATALYST)), (repaired,))
    selected = _select(graph, "rna_size", repaired, "8% urea-TBE PAGE: source 80–100, 100–120 or 120–140-nt fraction",
                       "RNA outside the selected size fraction")
    selected = precipitate("precipitate_rna_size", selected, "Recover the eluted RNA gel fraction")
    adapter_state = Scene()
    adapter_state.strand("adapter", [PSEUDO_ADAPTER, PSEUDO_BLOCK], label="printed adapter order",
                         mod5="phosphate", mod3="ddC")
    adapter = graph.input("ligate_adapter", "Printed 5′-phosphorylated, 3′-ddC adapter order",
                          MaterialKind.ADAPTER, state=adapter_state, source=PSEUDO_SOURCE)
    active = Scene()
    active.strand("adapter", adapter.state.strands['adapter'].segs,
                  label="Inferred preadenylated ligation donor", mod5="App", mod3="ddC")
    active.ligation_end("adapter", PSEUDO_ADAPTER.name, kind="single-strand", polarity="5-prime",
                        text="Adenylated 5′ donor in the described ligation")
    activated = graph.product('activated_adapter', 'Inferred preadenylated adapter for ATP-free ligation',
                              MaterialKind.ADAPTER, state=active, inferred=True)
    activation = graph.input('adapter_activation', 'Donor adenylation conditions; historical procedure unassigned',
                             MaterialKind.CONDITION, source=AUTHOR_PROTOCOL, inferred=True)
    graph.react('activate_adapter', 'Prepare the preadenylated donor described in the Methods',
                StepKind.CHEMICAL_CONVERSION,
                ((adapter, InputRole.TEMPLATE), (activation, InputRole.CONDITION)), (activated,),
                source=PSEUDO_SOURCE + '; ' + AUTHOR_PROTOCOL,
                reason='The matching later author protocol distinguishes the 5′-phosphorylated '
                       'oligo order from the adenylated donor. Historical activation procedure unassigned.')
    graph.declare_reviewed_scope((activation.id, 'activate_adapter'), AUTHOR_PROTOCOL)
    ligase = graph.input("ligate_ligase", "T4 RNA ligase M0204; ATP-free buffer; 22 °C 2.5 h", MaterialKind.CATALYST)
    tagged_state = molecule("reported adapter-ligated RNA", (role("CMC-treated RNA fragment"), PSEUDO_ADAPTER, PSEUDO_BLOCK),
                  junctions=(("CMC-treated RNA fragment", PSEUDO_ADAPTER.name, "reported RNA–adapter junction"),))
    tagged_state.strands['molecule'].mod3 = 'ddC'
    tagged = graph.product("ligate_product", "RNA with the sealed 3′ adapter",
                           MaterialKind.MOLECULAR, state=tagged_state)
    ligation = AdapterLigationGeometry.known(
        "single-strand", selected.state, activated.state,
        statement="The reported bond joins the RNA 3′ hydroxyl to the adapter 5′ end. "
                  "The later author protocol reconciles the printed order with the activated donor.")
    graph.react("ligate", "Seal the 3′ adapter in ATP-free ligation buffer", StepKind.LIGATION,
                ((selected, InputRole.TEMPLATE), (activated, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (tagged,), geometry=ligation)
    ligated = precipitate('precipitate_ligated', tagged, 'Recover adapter-ligated RNA before RT')
    primer = graph.input("rt_primer", "5′-phosphorylated RT primer with two internal /iSp18/ spacers", MaterialKind.OLIGO,
                          state=rt_primer_state(), source=PSEUDO_SOURCE)
    primed = graph.product('rt_primed', 'Adapter-ligated RNA with bound RT primer',
                           MaterialKind.MOLECULAR, state=rt_priming_scene(ligated.state, primer.state))
    graph.react('rt_anneal', 'Anneal the phosphorylated RT primer to the 3′ adapter',
                StepKind.HYBRIDIZATION, ((ligated, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL)),
                (primed,), source=PSEUDO_SOURCE)
    graph.declare_reviewed_scope(('rt_anneal',), PSEUDO_SOURCE)
    enzyme = graph.input("rt_enzyme", "AMV-RT M5108, 42 °C 1 h, source RT buffer/dNTP/MgCl₂", MaterialKind.CATALYST)
    linear = Construct((*primed.state.strands['primer'].segs, STOP_INSERT),
                       name="Representative stop-defined single-strand cDNA")
    cdna_state = Scene()
    cdna_state.strand("linear cDNA", list(linear), mod5="phosphate", mod3="OH")
    cdna = graph.product("rt_product", "truncated Pseudo-seq cDNA", MaterialKind.MOLECULAR,
                         state=cdna_state, chemical_state=linear)
    graph.react("rt", "Reverse-transcribe with AMV-RT", StepKind.REVERSE_TRANSCRIPTION,
                ((primed, InputRole.TEMPLATE), (primed, InputRole.SELF_PRIMER), (enzyme, InputRole.CATALYST)), (cdna,))
    short = _select(graph, "cdna_size", cdna, "8% urea-TBE PAGE: recover truncated cDNA",
                    "cDNA and primer outside the recovered band")
    short = precipitate('precipitate_cdna', short, 'Recover the eluted truncated cDNA gel fraction')
    ligase_c = graph.input("circle_enzyme", "CircLigase CL4115K", MaterialKind.CATALYST)
    closure = circularize_ssdna(short.chemical_state, five_prime_phosphate=True)
    circle = graph.product("circle_product", "Representative spacer-containing cDNA circle",
                           MaterialKind.MOLECULAR,
                           state=closure.rows("INFERRED — CircLigase 3′ hydroxyl to 5′ phosphate"),
                           chemical_state=closure, inferred=True)
    graph.react("circle", "Circularize selected single-strand cDNA", StepKind.CIRCULARIZATION,
                ((short, InputRole.TEMPLATE), (ligase_c, InputRole.CATALYST)), (circle,),
                geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The RT primer supplies the 5′ phosphate and the extended cDNA "
                              "supplies the 3′ hydroxyl. Both non-nucleotide spacers stay in the circle."),
                relations=(MolecularRelation.CIRCLE_CLOSURE,))
    forward = graph.input("library_forward", "source PCR forward", MaterialKind.OLIGO,
                           state=Construct((PSEUDO_FWD,)), source=PSEUDO_SOURCE)
    reverse = graph.input("library_reverse", "source indexed PCR reverse (six-base sample index)", MaterialKind.OLIGO,
                           state=PSEUDO_REV_STATE, source=PSEUDO_SOURCE)
    pol = graph.input("library_polymerase", "Phusion M0530", MaterialKind.CATALYST)
    reference, indexed_copy = library_copies(circle.chemical_state, forward.state, reverse.state)
    final = Scene.duplex(reference.segments, label=reference.name, unpaired=(STOP_INSERT.name + "'",))
    amplified = graph.product("library_amplified", "Pseudo-seq PCR products",
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react("library_pcr", "Amplify circularized cDNA with Phusion and printed indexed primers", StepKind.PCR,
                ((circle, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST)), (amplified,),
                geometry=StrandPCRGeometry(
                    closure,
                    (PCRStrandContact('circle', forward.id, forward.state, len(PSEUDO_FWD.top)),),
                    'The forward primer contacts the closed cDNA. Copying continues across the '
                    'closure until an indexed-primer site is copied, using a DNA arc between the '
                    'two spacers. The reverse primer contacts the daughter.'))
    graph.annotate(DetailView('library_pcr', 'Indexed PCR primer on the copied circular DNA arc',
                             indexed_copy.statement, state=indexed_copy))
    purified = _select(graph, "library_size", amplified, "Gel purify PCR products before sequencing",
                        "PCR products outside the selected library band")
    library = graph.product("library_library", "Pseudo-seq Illumina library",
                            MaterialKind.LIBRARY, state=purified.state)
    precip = graph.input("library_recovery_condition", "Precipitation of gel-purified PCR products", MaterialKind.CONDITION)
    graph.react("library_recovery", "Precipitate and recover the gel-purified library", StepKind.EXTRACTION,
                ((purified, InputRole.TEMPLATE), (precip, InputRole.CONDITION)), (library,), changes_molecule=False)
    run_source = PSEUDO_SOURCE + "; " + GEO_SOURCE
    hiseq = graph.input("hiseq_2000", "Illumina HiSeq 2000", MaterialKind.CONDITION, source=run_source)
    loaded = graph.product("loaded_library", "Recovered Pseudo-seq library supplied to the HiSeq",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_library", "Submit the recovered PCR library for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((hiseq.id, "load_library", loaded.id), run_source)
    graph.sequence(loaded, SequencingPlan(library=reference, primers=(READ1,),
                    acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',),
                    read_uses={'Read 1': 'include'},
                    limitation="The matched archive run SRR1327188 is single-end. Its deposited totals "
                               "average 41 bases per read. The RA5-derived Read 1 footprint is inferred "
                               "from the PCR copy and reported 5′ stop readout. The exact loaded oligo, "
                               "instrument cycles and sample-index value remain open."))
    graph.declare_reviewed_scope(("input", "fragment_condition", "fragment", "cmc_condition", "cmc", "reverse_cmc_condition", "reverse_cmc",
        "repair_enzyme", "repair", "rna_size_gel", "rna_size", "ligate_adapter", "ligate_ligase", "ligate", "rt_primer", "rt_enzyme", "rt",
        "cdna_size_gel", "cdna_size", "circle_enzyme", "circle", "library_forward", "library_reverse", "library_polymerase", "library_pcr",
        "library_size_gel", "library_size", "library_recovery_condition", "library_recovery", "library_library"), PSEUDO_SOURCE)
    return graph.require_publishable()
