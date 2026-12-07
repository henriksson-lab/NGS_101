"""Original 2014 Spec-seq, represented by the LacOR2 substrate."""
from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, Scene, Segment, complement_segments, feature,
                      protocol_graph_panels, revcomp, workflow_from_protocol_graph, workflow_panel)
from illumina import PE_PCR_PRIMER_2, TRUSEQ_P5_FULL, TRUSEQ_READ1
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (InputRole as R, MaterialKind as K, ProtocolGraph,
                            SequencingPlan, StepKind as S)
from protocol_views import assemble_page
import seqprimers as sp


PAGE_FILE = "spec-seq.html"
TITLE = "Spec-seq — Lac repressor binding"
DOI = "https://doi.org/10.1534/genetics.114.170100"
METHODS = "Zuo and Stormo (2014), Library design and preparation; Bound and unbound DNA separation for sequencing"
SI = "Zuo and Stormo (2014), File S1 p. 4 SI, Primer sequences and Randomized libraries sequences"
HANDLE = "GATAGTCTCATTTTCACC"
SITE = "AATTGTNANCGNTNACAATT"
END = "AGATCGGAAGAGCGGTT"
FAM_REVERSE = "TGCTGAACCGCTCTTCCGATCT"
ILLUMINA_PE = "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm"
LIMIT = ("The displayed product uses the two-base PE1 design and vendor PE2.0 reference. "
         "The study’s fraction-to-barcode assignments, exact primer stock and actual acquired "
         "cycle count remain open.")
VENDOR = "Illumina Adapter Sequences 1000000002694 v22, Oligonucleotide Sequences for Paired End DNA"
READ_1 = sp.custom("Read 1", "Legacy PE Read 1 primer", TRUSEQ_READ1, ILLUMINA_PE)


def substrate():
    return Construct([
        Segment("PE1 contact", HANDLE),
        Segment("LacOR2 degenerate operator", SITE),
        Segment("PE2 contact", END),
    ], name="LacOR2 synthesized strand")


def copy_geometry(template):
    primer = Construct([
        Segment("FAM primer 5′ tail", FAM_REVERSE[:-len(END)]),
        Segment("FAM primer contact", FAM_REVERSE[-len(END):]),
    ], name="PE2-reversed-FAM")
    return PrimerExtension(template, primer, len(END), SI)


def labeled_duplex(copy):
    scene = Scene()
    scene.strand("template", copy.template, label="LacOR2")
    scene.anneal("reverse", copy.product(), to="template",
                 pair=("FAM primer contact", "PE2 contact"),
                 label="FAM-labeled copied strand", mod5="FAM",
                 unpaired=("FAM primer 5′ tail",))
    return scene


def pe1_design(barcode_length):
    return Construct([
        Segment("P5 and Read 1 arm", TRUSEQ_P5_FULL),
        Segment("Fraction barcode", "N" * barcode_length, "idx", placeholder=True,
                feature=feature(f"spec_seq_fraction_{barcode_length}nt",
                                "sample_index", "unknown")),
        Segment("PE1 contact", HANDLE),
    ], name=f"PE1-Genetics{barcode_length - 1}")


def indexed_library_reference():
    template = substrate()
    pe1 = pe1_design(2)
    pe2 = Construct((Segment("Legacy PE2.0 reference primer", PE_PCR_PRIMER_2, inferred=True),),
                    name="Legacy Illumina PE2.0")
    geometry = PCRGeometry.exact(
        template, PCRPrimer(pe1.name, pe1.top(), len(HANDLE)),
        PCRPrimer(pe2.name, pe2.top(), len(END)),
        statement="The published PE1 design and legacy PE2.0 primer have opposing "
                  "contacts on the representative LacOR2 duplex. The actual fraction "
                  "barcode and PE2.0 stock remain unassigned.")
    product = Construct(
        tuple(replace(part, inferred=True)
              for part in (*pe1, template.segments[1], *complement_segments(pe2.segments))),
        name="INFERRED — representative indexed LacOR2 library")
    expected = (geometry.forward.sequence +
                template.top()[geometry.forward_hit.end:geometry.reverse_hit.start] +
                revcomp(geometry.reverse.sequence))
    if product.top() != expected:
        raise ValueError("The indexed product must preserve both primer contributions and the LacOR2 insert")
    return geometry, product


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=METHODS, representation="published_instance")
    template = substrate()
    copy = copy_geometry(template)
    duplex = labeled_duplex(copy)
    ss = g.input("site_oligo", template.name, K.OLIGO, state=template, primary=True, source=SI)
    fam = g.input("fam_reverse", copy.primer.name, K.OLIGO, state=copy.primer, source=SI)
    taq = g.input("taq", "Taq DNA polymerase", K.CATALYST)
    filled = g.product("filled", "FAM-labeled LacOR2 duplex", K.MOLECULAR,
                       state=duplex, chemical_state=copy.product())
    g.react("fill", "Copy the synthetic LacOR2 strand and retain the fluorescent primer",
            S.EXTENSION, ((ss, R.TEMPLATE), (fam, R.STRUCTURAL), (taq, R.CATALYST)),
            (filled,), geometry=copy)

    exo = g.input("exo_i", "Exonuclease I to remove unextended ssDNA", K.CATALYST)
    purified = g.product("purified", "Column-purified FAM-labeled duplex", K.MOLECULAR, state=duplex)
    waste = g.product("digested", "Unextended single strands and cleanup waste", K.WASTE)
    g.react("clean", "Digest residual single strands and purify the duplex", S.CLEANUP,
            ((filled, R.TEMPLATE), (exo, R.CATALYST)), (purified, waste),
            changes_molecule=False)
    g.discard(waste, "Removed by exonuclease treatment and column cleanup.")

    laci = g.input("laci", "Purified Lac repressor", K.BIOLOGICAL)
    mix = g.product("binding_mix", "Equilibrated DNA and Lac repressor", K.MOLECULAR, state=duplex)
    g.react("bind", "Incubate LacOR2 variants with Lac repressor", S.BINDING,
            ((purified, R.TEMPLATE), (laci, R.ANALYTE)), (mix,), changes_molecule=False)
    gel = g.input("emsa", "Native PAGE, gel excision and separate column cleanup", K.SELECTION)
    fractions = tuple(g.product(fraction, f"DNA recovered from the {fraction} band",
                                K.MOLECULAR, state=duplex, chemical_state=template)
                      for fraction in ("shifted", "unshifted"))
    g.react("separate", "Recover shifted and unshifted bands independently", S.SELECTION,
            ((mix, R.TEMPLATE), (gel, R.SELECTION)), fractions, changes_molecule=False)

    # The source gives both PE1 designs. It does not map a particular design or
    # index value to either traced fraction.
    geometry, product = indexed_library_reference()
    pe1 = g.input("pe1", "Published PE1-Genetics1/2 index primer class", K.OLIGO,
                  source=SI, state=pe1_design(2))
    pe2 = g.input("pe2", "PE2.0 named in Methods, vendor reference sequence", K.OLIGO,
                  source=VENDOR, inferred=True,
                  state=Construct([Segment("Legacy PE2.0", PE_PCR_PRIMER_2, inferred=True)]))
    polymerase = g.input("index_pcr_mix", "Index amplification polymerase", K.CATALYST)
    for fraction in fractions:
        library = g.product(f"{fraction.id}_library", f"Representative indexed {fraction.id} fraction",
                            K.LIBRARY, state=product, inferred=True)
        g.react(f"index_{fraction.id}", f"INFERRED — index and amplify the {fraction.id} band alone", S.PCR,
                ((fraction, R.TEMPLATE), (pe1, R.STRUCTURAL), (pe2, R.STRUCTURAL),
                 (polymerase, R.CATALYST)), (library,), geometry=geometry)
        g.sequence(library, SequencingPlan(
            library=product, primers=(READ_1,), acquired_roles=("Read 1",),
            limitation=LIMIT))
    g.declare_reviewed_scope(("pe2",), VENDOR)

    g.declare_reviewed_scope(("site_oligo", "fam_reverse", "pe1", "fill"), SI)
    g.declare_reviewed_scope(("taq", "exo_i", "clean", "laci", "bind", "emsa", "separate",
                              "shifted", "unshifted", "index_pcr_mix",
                              "index_shifted", "index_unshifted", "shifted_library",
                              "unshifted_library"),
                             METHODS)
    return g


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing["shifted_library"]
    shifted = workflow_from_protocol_graph(graph, "shifted_library", stop_steps={"clean"})
    unshifted = workflow_from_protocol_graph(graph, "unshifted_library", stop_steps={"separate"})
    return assemble_page(graph, (
        head(TITLE), '<div class="wrap" data-protocol-complete="true">', f"<h1>{TITLE}</h1>",
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        info(f'<a href="{DOI}">Zuo and Stormo (2014)</a>. LacOR2 represents a tested operator pool.'),
        '<h2>Readout of the two gel fractions</h2>',
        sp.read_spec_table(
            [sp.read_spec("Read 1", "Unassigned", "Inline fraction barcode, then operator and flanks",
                          "extract_then_include")],
            "Separate the reads by the fraction barcode, then count each operator variant in the two fractions."
        ),
        info('The Methods give a typical MiSeq single-end 75-base setup. The '
             '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1499819">'
             'GSM1499819 sample record</a> describes the inline fraction barcode. ' + LIMIT),
        sp.section(plan.library,
                   (READ_1,),
                   heading="Conditional read start on indexed LacOR2",
                   required_roles=("Read 1",),
                   show_read_content=False,
                   intro="The reference read starts at the inline fraction index, "
                         "before the LacOR2 flank and operator."),
        '<h2>From the labeled pool to the shifted-fraction library</h2>',
        workflow_panel(shifted),
        '<details><summary>Unshifted-fraction indexing</summary>',
        workflow_panel(unshifted), '</details>',
        '<details><summary>Full substrate preparation and fraction workflows</summary>',
        protocol_graph_panels(graph, paths=(("shifted_library", ()), ("unshifted_library", ("separate",)))),
        '</details>',
        "</div>",
    ))



def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    copy = copy_geometry(substrate())
    check("FAM primer matches the complete printed LacOR2 contact",
          revcomp(copy.primer.top()[-len(END):]), END)
    check("the two indexing steps receive separately recovered bands",
          [graph.steps[f"index_{band}"].inputs[0].material for band in ("shifted", "unshifted")],
          ["shifted", "unshifted"])
    check("bounded schematic renders the labeled precursor",
          "FAM-labeled copied strand" in render_page(), True)
    check.report()
