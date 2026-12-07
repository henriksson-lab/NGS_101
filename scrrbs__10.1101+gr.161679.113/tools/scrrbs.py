"""Guo2013 native scRRBS populations; no borrowed canonical adapter shell."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from restriction import Digest, MSPI
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (DetailView, Disposition, Terminal, InputRole as I, MaterialKind as M, ProtocolGraph,
                            SequencingPlan, StepKind as K)
import seqprimers as sp

TITLE="scRRBS — single-cell reduced-representation bisulfite sequencing"
NOTES="01_scrrbs.html"
AUTHORITY="Guo et al., Genome Research2013, doi:10.1101/gr.161679.113; PMC3847781 Methods103–105 and data processing111–113"
SOURCE='<a href="https://doi.org/10.1101/gr.161679.113">Guo et al., Genome Research (2013)</a>, Figure 1 and Methods: Construction of single-cell RRBS sequencing libraries and data processing. The digest shows an example from <a href="https://www.ncbi.nlm.nih.gov/nuccore/NC_001416.1?report=fasta">lambda RefSeq NC_001416.1</a>, positions 760–786 including both cut sites, before library size selection.'
SUMMARY="Single-cell and unmethylated lambda DNA are MspI-digested, filled and A-tailed, ligated to premethylated indexed Illumina adaptors, bisulfite-converted and amplified with PfuTurbo Cx then Phusion. A 200–500-bp native-PAGE fraction enters paired-end HiSeq2000 sequencing."
CAVEAT="Native adaptor strands, protection positions, index member/width, library primers, first-cycle geometry and transfer between PCR rounds remain unassigned in this bounded scope. Original U-bearing DNA and methylated adaptor molecules are distinct from ordinary PCR daughters. No canonical TruSeq fork or six-base index is substituted; component-specific column and gel recovery remains unresolved."
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_ENDING = ("The 2013 single-cell libraries used paired-end HiSeq 2000 sequencing. "
                     "Adapter and quality trimming shortened the reads before alignment. "
                     "The paired genomic data also include unmethylated lambda conversion controls. "
                     "No-cell controls were prepared as separate sequencing libraries. Native primer sites, "
                     "raw cycle counts and index acquisition remain unassigned.")
READ_SPECS=(sp.read_spec("Read 1",None,"Paired genomic data contain mouse library reads and lambda spike-in reads. Lambda alignments estimate bisulfite conversion.","include"),sp.read_spec("Read 2",None,"Opposite mate from the same library fragment; raw length unassigned","include"))
READ_SPECS_NOTE = ("The paired FASTQ reads were trimmed before alignment. The 2013 source and selected "
                   "mESC sample metadata leave the raw mate cycle counts unassigned. "
                   "The ligated sample index's acquisition, read role and cycle count remain unassigned.")
INDEX=feature("library_sample_index","sample_index","unknown",group="single_cell_library",note="Source indexed adaptor; native coordinate, member, width and acquired read role unassigned")
LAMBDA_MSPI_WINDOW = "CCGGGCTTCGCTCACTGTTCAGGCCGG"  # NC_001416.1, 760–786 inclusive


def later_protocol_contacts():
    """Only the Table 1 windows that support pairing in the 2015 recipe."""
    qp1 = 'AATGATACGGCGACCACCGA'
    qp2 = 'CAAGCAGAAGACGGCATACGA'
    template = Construct([
        Segment('Universal-adapter terminal window', 'AATGATACGGCGACCACCGA', inferred=True),
        Segment('Remaining adapter and insert interval', '[adapter and insert interval]',
                placeholder=True, inferred=True),
        Segment('Index-adapter terminal window', 'TCGTATGCCGTCTTCTGCTTG', inferred=True),
    ], name='Conditional duplex with 2015 protocol adapter windows')
    return PCRGeometry.exact(
        template, PCRPrimer('2015 QP1', qp1, len(qp1)), PCRPrimer('2015 QP2', qp2, len(qp2)),
        statement='The later protocol lists QP1 and QP2 for both rounds. These contacts are '
        'computed on a copy carrying both Table 1 terminal windows. The 2015 protocol '
        'specifies two bead cleanups between PCR rounds and 25 second-round cycles. '
        'The 2013 study reports 22 second-round cycles. Its primer assignment and '
        'inter-round workup remain unresolved.')



def role(name,*,indexed=False):
    return Segment(name,"["+name+"]",placeholder=True,feature=INDEX if indexed else None)


def add_mspi_duplex(scene, species, *, stage, reference_window=None, incoming=None):
    """Illustrate the two cut ends on a reference window or unknown duplex."""
    site_length = len(MSPI.site)
    if reference_window is None:
        middle = Segment("unknown genomic interior", "X" * 16, placeholder=True)
    else:
        if [i for i in range(len(reference_window)) if reference_window.startswith(MSPI.site, i)] != [
            0, len(reference_window) - site_length
        ]:
            raise ValueError("Reference window must be bounded by two adjacent MspI sites")
        middle = Segment("lambda reference fragment interior", reference_window[site_length:-site_length])
    top_key = species + " a"
    bottom_key = species + " b"
    if incoming is None:
        overhang = Segment("MspI 5′ cohesive end", MSPI.overhang)
        left_pair = Segment("retained left genomic base", MSPI.site[MSPI.bottom_cut:])
        right_pair = Segment("retained right genomic base", MSPI.site[:MSPI.top_cut])
        center = [left_pair, middle, right_pair]
        bottom_center = complement_segments(center)
    else:
        overhang, *top_parts = incoming.strands[top_key].segs
        _, *bottom_parts = incoming.strands[bottom_key].segs
        center = top_parts[:3]
        bottom_center = bottom_parts[:3]
        middle = center[1]
    digest = Digest(MSPI, middle.top, middle.top)
    filled = digest.fill_in()
    if stage != "digested":
        addition = Segment("Klenow fill-in (ordinary dCTP)", filled.left_new_top)
        opposite_addition = Segment("Klenow fill-in (ordinary dCTP)", filled.right_new_bottom)
        tail = Segment("new 3′ dA tail", "A")
        if stage == "prepared" and incoming is not None:
            top = list(incoming.strands[top_key].segs)
            bottom = list(incoming.strands[bottom_key].segs)
        else:
            top = [overhang, *center, addition]
            bottom = [overhang, *bottom_center, opposite_addition]
        label = "representative blunt, filled " + species + " duplex"
        if stage == "prepared":
            top.append(tail)
            bottom.append(tail)
            label = "representative filled and dA-tailed " + species + " duplex"
    else:
        top = [overhang, *center]
        bottom = [overhang, *bottom_center]
        label = "representative MspI-cut " + species + " duplex"
    scene.strand(top_key, top, label=label, mod5="p", mod3="OH")
    scene.anneal(bottom_key, bottom, to=top_key,
                 pair=(middle.name + "'", middle.name), label=label, mod5="p", mod3="OH")
    for key in (top_key, bottom_key):
        if stage == "digested":
            scene.overhang(key, overhang.name, polarity="5-prime", owner="substrate",
                           text="MspI cohesive end")
        else:
            scene.mark(key, addition.name, "new fill")
            if stage == "prepared":
                scene.overhang(key, tail.name, polarity="3-prime", owner="substrate", text="new 3′ dA")


def population(stage,*,carrier=False,host_fill=None,incoming=None):
    """Each row is an independent polymer class, not a covalent species mixture."""
    sc=Scene()
    for species in ("mouse genomic","unmethylated lambda spike-in"):
        if stage == "released":
            sc.strand(species, [role(species + " released dsDNA")],
                      label="independent genomic DNA source")
        elif stage in {"digested", "filled", "prepared"}:
            add_mspi_duplex(sc, species, stage=stage,
                            reference_window=LAMBDA_MSPI_WINDOW if species == "unmethylated lambda spike-in" else None,
                            incoming=incoming)
        elif stage in {"ligated","sulfonated","converted"}:
            for strand in ("a","b"):
                text=(species+" "+strand+" native premethylated-indexed-adaptor-ligated DNA; strands/junctions/index coordinate unassigned")
                if stage=="sulfonated":
                    text=(species+" "+strand+" bisulfite-treated original: unmethylatedC deaminated to sulfonated uracil adduct before desulfonation; "+("original genomic5mC and " if species=="mouse genomic" else "")+"protected-adaptorC retained; native junctions unassigned")
                if stage=="converted":
                    text=(species+" "+strand+" converted original: unmethylatedC→U when converted; "+("original genomic5mC and " if species=="mouse genomic" else "")+"protected-adaptorC retained; native junctions unassigned")
                parts = [role(text, indexed=True)]
                if species == "mouse genomic" and strand == "a" and host_fill is not None:
                    if stage == "sulfonated":
                        parts.extend(
                            role("sulfonated uracil from ordinary fill C")
                            if base == "C" else Segment("retained ordinary fill " + base, base)
                            for base in host_fill.top
                        )
                    else:
                        parts.append(host_fill)
                    parts.append(role("remaining terminal junction and adaptor"))
                sc.strand(species+strand,parts,label="independent converted original; former genomic partners need not complement" if stage in {"sulfonated","converted"} else "native adaptor-ligated original strand class")
        elif stage in {"first_pcr","second_pcr"}:
            daughter = species + " daughters"
            insert = Segment(species + " copied insert", "XXXXXXXX", placeholder=True)
            body = [insert]
            if species == "mouse genomic" and host_fill is not None:
                body.append(host_fill)
            sc.strand(daughter, [
                role("Unresolved adapter and index region", indexed=True), *body,
                role("Unresolved opposite adapter region"),
            ], label="Representative ordinary PCR product")
            paired = complement_segments(body)
            sc.anneal(species + " daughter insert complement", paired, to=daughter,
                      pair=(insert.name + "'", insert.name), label="Paired PCR insert interval")
            for orientation in ("a", "b"):
                key = species + orientation
                original = incoming.strands[key]
                sc.strand(key, original.segs,
                          label="Possible original U-bearing strand in the PCR mixture")

        else:
            raise ValueError(stage)
    if carrier:
        sc.strand("trna",[role("10ng tRNA carrier; retained amount and later recovery unassigned")],label="independent RNA polymer population")
    if stage in {"first_pcr","second_pcr"}:
        sc.strand("PCR primer carryover", [role("Possible unincorporated PCR primer species")],
                  label="Separate reaction companions; their recovery and transfer are unassigned")
        sc.note("mouse genomic daughters","Polymerase copying does not reproduce 5mC protection or U chemistry in ordinary DNA daughters. Original modified molecules can remain; their survival and native primer selection are unresolved.")
    if stage in {"filled", "prepared"}:
        sc.note("mouse genomic a", "New fill-in C comes from ordinary dCTP. Native cytosine methylation and exact flank sequence are unassigned.")
    return sc


def protocol_graph():
    g=ProtocolGraph("scRRBS",authority=AUTHORITY)
    cell=g.input("cell","one picked mouse cell",M.BIOLOGICAL,primary=True)
    lysis=g.input("lysis","Tris–EDTA, KCl and Triton X-100 lysis buffer; 50 °C for 3 h",M.CONDITION)
    protease=g.input("lysis_protease","QIAGEN protease in the lysis reaction",M.CATALYST)
    lam = g.input("lambda", "60 fg Fermentas unmethylated lambda DNA, bisulfite conversion control",
                  M.MOLECULAR, source="Guo et al. published Methods, Construction of single-cell "
                  "RRBS sequencing libraries (PMC3847781, line 105).")
    lysate=g.product("cell_lysate","Released mouse DNA and lambda DNA in the protease-treated lysate",
                     M.MOLECULAR,state=population("released"))
    g.react("lyse","Lyse the cell with the lambda spike-in",K.EXTRACTION,
            ((cell,I.TEMPLATE),(lam,I.SPIKE_IN),(lysis,I.CONDITION),(protease,I.CATALYST)),(lysate,))
    protease_heat=g.input("protease_heat","75 °C for 30 min",M.CONDITION)
    dna=g.product("released","released mouse DNA plus independent lambda spike-in",M.MOLECULAR,state=population("released"))
    g.react("inactivate_lysis_protease","Heat-inactivate the protease before MspI digestion",
            K.THERMAL_TREATMENT,((lysate,I.TEMPLATE),(protease_heat,I.CONDITION)),(dna,),
            changes_molecule=False)
    g.declare_reviewed_scope(("lysis_protease","protease_heat","inactivate_lysis_protease"),AUTHORITY)
    mspi=g.input("mspi","9U MspI;18µl reaction;37°C3h",M.CATALYST)
    digested=g.product("mspi_fragments","MspI-digested mouse and lambda fragments",M.MOLECULAR,state=population("digested"))
    g.react("mspi_digest","Digest at source C^CGG sites",K.DIGESTION,((dna,I.TEMPLATE),(mspi,I.CATALYST)),(digested,))
    klenow=g.input("klenow","5U Klenow exo-minus;20µl reaction",M.CATALYST)
    nucleotides=g.input("nucleotides","1mM dATP +0.1mM dGTP +0.1mM unmodified dCTP",M.MOLECULAR)
    filled = g.product("filled", "Representative blunt fragments after MspI end fill-in",
                       M.MOLECULAR, state=population("filled", incoming=digested.state))
    carried_klenow=g.product("carried_klenow","Klenow retained in the same reaction",M.CATALYST)
    carried_nt=g.product("carried_endprep_nt","Nucleotide supply remaining after fill-in",M.MOLECULAR)
    g.react("end_prepare", "Fill the recessed MspI ends in the Klenow reaction", K.END_REPAIR,
            ((digested, I.TEMPLATE), (klenow, I.CATALYST), (nucleotides, I.STRUCTURAL)),
            (filled,carried_klenow,carried_nt))
    prepared = g.product("prepared", "Filled fragments with opposing 3′ dA overhangs",
                         M.MOLECULAR, state=population("prepared", incoming=filled.state))
    g.react("a_tail", "Add dA to the blunt ends in the same Klenow reaction", K.TAILING,
            ((filled, I.TEMPLATE), (carried_klenow, I.CATALYST), (carried_nt, I.STRUCTURAL)),
            (prepared,))
    adapter_view = Scene()
    adapter_view.strand("premethylated adapter", [
        role("source methylated indexed adapter; native strands unresolved", indexed=True),
        Segment("inferred compatible terminal dT", "T", inferred=True),
    ])
    adapter_view.ligation_end("premethylated adapter", "inferred compatible terminal dT",
                              kind="cohesive", polarity="3-prime")
    adapter=g.input("methylated_adapters","Illumina standard premethylated indexed adaptors;native physical strands/index member unassigned",M.ADAPTER,state=adapter_view)
    ligase=g.input("ligase","30U high-concentration T4 DNA ligase;25µl reaction",M.CATALYST)
    ordinary_fill = prepared.state.strands["mouse genomic a"].segs[-2]
    ligated=g.product("ligated","native premethylated-indexed-adaptor ligation population",M.MOLECULAR,state=population("ligated", host_fill=ordinary_fill))
    g.react("adapter_ligation", "INFERRED donor end — ligate the source premethylated indexed adapters",
            K.LIGATION, ((prepared,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)),
            (ligated,), geometry=reported_adapter_end(
                "Premethylated indexed adapter", kind="cohesive", polarity="3-prime",
                terminal_sequence="T", substrate_scenes=(prepared.state,), inferred=True,
                statement="Both native DNA populations carry source dA tails. The complementary "
                          "adapter dT end is inferred; named stock, full strands and sealed "
                          "junctions remain unassigned."))
    bis=g.input("bisulfite","MethyCode/Invitrogen kit,150µl;98°C10min denaturation then64°C2.5h conversion",M.CONDITION)
    converted=g.product("converted","separate bisulfite-treated original strands;sulfonated deaminated sites before desulfonation;protected adaptorC retained",M.MOLECULAR,state=population("sulfonated", host_fill=ordinary_fill))
    g.react("bisulfite_conversion","Denature and bisulfite-convert native ligated populations",K.CHEMICAL_CONVERSION,((ligated,I.TEMPLATE),(bis,I.CONDITION)),(converted,))
    trna=g.input("trna","10ng tRNA carrier",M.MOLECULAR)
    column = g.input("column", "Study Zymo-Spin column and binding supplies", M.SELECTION)
    bound = g.product("column_bound", "Column-bound bisulfite-treated DNA with carrier present",
                      M.MOLECULAR, state=population("sulfonated", carrier=True, host_fill=ordinary_fill))
    flowthrough = g.product("column_binding_waste", "Initial column flow-through", M.WASTE)
    g.react("column_bind", "Bind bisulfite-treated DNA to the column with tRNA carrier", K.CLEANUP,
            ((converted,I.TEMPLATE), (trna,I.STRUCTURAL), (column,I.SELECTION)),
            (bound, flowthrough))
    g.discard(flowthrough, "Excluded during column loading; class-specific recovery remains open.")
    desulfonation = g.input("desulfonation_buffer", "On-column desulfonation reagent",
                            M.CONDITION)
    converted_fill = Segment("representative converted ordinary fill",
                             ordinary_fill.top.replace("C", "U"))
    desulfonated = g.product("column_desulfonated", "Desulfonated U-bearing DNA still on column",
                             M.MOLECULAR, state=population("converted", carrier=True, host_fill=converted_fill))
    g.react("desulfonate", "Desulfonate uracil adducts on the column", K.CHEMICAL_CONVERSION,
            ((bound,I.TEMPLATE), (desulfonation,I.CONDITION)), (desulfonated,))
    elution = g.input("column_elution_buffer", "Study wash and 30 µL elution", M.CONDITION)
    purified = g.product("purified", "30 µL recovered U-bearing DNA plus possible carried tRNA",
                         M.MOLECULAR, state=desulfonated.state)
    waste = g.product("column_waste", "Excluded column wash fractions", M.WASTE)
    g.react("column_recovery", "Wash the column and elute converted DNA", K.CLEANUP,
            ((desulfonated,I.TEMPLATE), (elution,I.CONDITION)), (purified,waste))
    g.discard(waste,"Physical column removal; no class-specific RNA/modified-DNA depletion is assumed.")
    f=g.input("forward","native first-round library forward primer;sequence/modifications unassigned",M.OLIGO)
    r=g.input("reverse","native first-round library reverse primer;sequence/modifications unassigned",M.OLIGO)
    cx=g.input("cx","1U PfuTurbo Cx;50µl firstPCR",M.CATALYST)
    pcr_source = "Published scRRBS Methods, PMC3847781 JATS line 105"
    first_program = g.input(
        "first_pcr_program", "50 µL reaction: 95 °C for 2 min, then 25 cycles of 95 °C for "
        "20 s, 60 °C for 30 s and 72 °C for 1 min", M.CONDITION, source=pcr_source,
    )
    recovered_fill = purified.state.strands["mouse genomica"].segs[-2]
    copied_fill = Segment("representative PCR copy of ordinary fill",
                          recovered_fill.top.replace("U", "T"))
    first=g.product("first_pcr","firstPCR ordinary daughters plus possible originalDNA/tRNA",M.MOLECULAR,state=population("first_pcr", carrier=True, host_fill=copied_fill, incoming=purified.state))
    g.react("library_pcr","First PCR with uracil-tolerant PfuTurbo Cx",K.PCR,((purified,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(cx,I.CATALYST),(first_program,I.CONDITION)),(first,),geometry=PCRGeometry.unavailable(purified.state,reason="Actual recovered U-bearing native ligation population plus possible tRNA. Exact study primer species, first-cycle sites and native adaptor ends remain unassigned. The companion view describes the later protocol only."))
    template = g.product("second_template", "First-round material entering second PCR",
                         M.MOLECULAR, state=first.state)
    g.react("between_rounds", "Carry first-round products into the second PCR",
            K.GENERIC, ((first, I.TEMPLATE),), (template,), changes_molecule=False,
            source=AUTHORITY+" Methods line 105; transfer procedure and carried classes unassigned.")
    sf=g.input("second_forward","native second-round forward primer;identity/relationship to first-round primer unassigned",M.OLIGO)
    sr=g.input("second_reverse","native second-round reverse primer;identity/relationship to first-round primer unassigned",M.OLIGO)
    phusion=g.input("phusion","1U Phusion high-fidelity;50µl secondPCR",M.CATALYST)
    second_program = g.input(
        "second_pcr_program", "50 µL reaction: 98 °C for 2 min, then 22 cycles of 98 °C for "
        "10 s, 60 °C for 30 s and 72 °C for 1 min", M.CONDITION, source=pcr_source,
    )
    g.declare_reviewed_scope((first_program.id, second_program.id), pcr_source)
    first_round_fill = template.state.strands["mouse genomic daughters"].segs[-2]
    second=g.product("amplified","secondPCR ordinary daughters;possible carried originalDNA/tRNA",M.MOLECULAR,state=population("second_pcr", carrier=True, host_fill=first_round_fill, incoming=template.state))
    g.react("second_pcr","Second PCR with Phusion",K.PCR,((template,I.TEMPLATE),(sf,I.STRUCTURAL),(sr,I.STRUCTURAL),(phusion,I.CATALYST),(second_program,I.CONDITION)),(second,),geometry=PCRGeometry.unavailable(template.state,reason="The second PCR consumes first-round material. Methods do not establish separation of newly copied DNA from U-bearing originals and tRNA during the transfer, or identify the second-round primer orders and contacts."))
    later_contacts = later_protocol_contacts()
    g.annotate(DetailView(template.id, 'INFERRED — PCR contacts for the separate 2015 protocol',
                          later_contacts.statement, state=later_contacts.rows()))
    gel=g.input("gel","12%native polyacrylamide TBE gel;recover200–500bp",M.SELECTION)
    gel_source = "Guo et al., published Methods, Single-cell RRBS (PMC3847781, line 105)"
    band = g.product("selected_gel_band", "Selected 200–500 bp gel region",
                     M.MOLECULAR, state=second.state)
    off=g.product("gel_waste","physical material outside recovered gel interval",M.WASTE)
    g.react("size_selection","Select the source 200–500 bp native PAGE region",K.SELECTION,
            ((second,I.TEMPLATE),(gel,I.SELECTION)),(band,off),changes_molecule=False,source=gel_source)
    g.discard(off,"Physically excluded gel fraction; co-migrating original DNA, tRNA and adapter classes remain unresolved.")
    recovery = g.input("gel_recovery_condition", "Recovery from the selected gel region; exact workup unassigned",
                       M.CONDITION, source=gel_source)
    library = g.product("size_selected_library", "Recovered 200–500 bp native indexed scRRBS library",
                        M.LIBRARY, state=band.state)
    spent_gel = g.product("spent_gel_band", "Gel material after library recovery", M.MOLECULAR)
    g.react("recover_selected_library", "Recover DNA from the selected gel region", K.EXTRACTION,
            ((band, I.TEMPLATE), (recovery, I.CONDITION)), (library, spent_gel),
            changes_molecule=False, source=gel_source)
    g.mark_terminal(Terminal(spent_gel.id, Disposition.UNRESOLVED,
                             "DNA remaining in the gel is unassigned."))
    g.declare_reviewed_scope((recovery.id, "recover_selected_library"), gel_source)
    size_qc = g.product("fragment_analyzer_sample", "Fragment Analyzer sizing sample",
                        M.QC, state=library.state)
    quant_qc = g.product("library_qpcr_sample", "Standard-curve qPCR quantification sample",
                         M.QC, state=library.state)
    retained = g.product("library", "Size-selected library retained for sequencing",
                         M.LIBRARY, state=library.state)
    g.react("allocate_final_qc", "Withdraw material for sizing and quantification",
            K.SPLIT, ((library, I.TEMPLATE),), (size_qc, quant_qc, retained),
            changes_molecule=False)
    sizing = g.input("fragment_analyzer", "Fragment Analyzer", M.CONDITION)
    sized = g.product("fragment_analyzer_assayed", "Assayed sizing material", M.QC)
    size_result = g.product("fragment_analyzer_result", "Measured library size distribution", M.CONDITION)
    g.react("measure_library_size", "Measure library size distribution", K.GENERIC,
            ((size_qc, I.TEMPLATE), (sizing, I.CONDITION)), (sized, size_result), changes_molecule=False)
    g.mark_terminal(Terminal(sized.id, Disposition.QC, "Used for Fragment Analyzer sizing."))
    quantification = g.input("library_qpcr_assay", "Agilent standard-curve qPCR assay", M.CONDITION)
    quantified = g.product("library_qpcr_assayed", "Assayed quantification material", M.QC)
    quantity_result = g.product("library_qpcr_result", "Library quantity estimated by qPCR", M.CONDITION)
    g.react("measure_library_quantity", "Quantify the library by standard-curve qPCR", K.GENERIC,
            ((quant_qc, I.TEMPLATE), (quantification, I.CONDITION)), (quantified, quantity_result),
            changes_molecule=False,
            reason="Assay-level boundary only. The qPCR products and reaction chemistry are unassigned.")
    g.mark_terminal(Terminal(quantified.id, Disposition.QC, "Used for standard-curve qPCR."))
    released = g.product("qc_released_library", "Quality-checked library presented for sequencing",
                         M.LIBRARY, state=retained.state)
    qc_source = "Guo et al., published Methods, Single-cell RRBS (PMC3847781, line 105)"
    instrument = g.input("library_sequencer", "Illumina HiSeq 2000", M.CONDITION, source=qc_source)
    g.react("release_library_after_qc", "Present the retained library after size and quantity checks",
            K.GENERIC, ((retained, I.TEMPLATE), (size_result, I.CONDITION),
                        (quantity_result, I.CONDITION), (instrument, I.CONDITION)), (released,), source=qc_source,
            changes_molecule=False, reason="The source sequences quality-checked libraries. Acceptance thresholds and any normalization are unassigned.")
    g.declare_reviewed_scope((instrument.id, "release_library_after_qc", released.id), qc_source)
    g.sequence(released,SequencingPlan(acquired_roles=("Read 1", "Read 2"),
                                      read_uses={"Read 1": "include", "Read 2": "include"}, limitation=SEQUENCING_ENDING+" Lambda reads estimate conversion; sample-index member/width/readrole are unassigned."))
    g.declare_reviewed_scope(("cell","lysis","lambda","lyse","mspi","mspi_digest","klenow","nucleotides","end_prepare","a_tail","methylated_adapters","ligase","adapter_ligation","bisulfite","bisulfite_conversion","trna","column","column_bind","desulfonation_buffer","desulfonate","column_elution_buffer","column_recovery","forward","reverse","cx","library_pcr","between_rounds","second_forward","second_reverse","phusion","second_pcr","gel","size_selection","size_selected_library","allocate_final_qc","fragment_analyzer","measure_library_size","library_qpcr_assay","measure_library_quantity","library"),AUTHORITY)
    return g.require_publishable()
