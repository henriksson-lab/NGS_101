"""Protocol-owned, source-scoped molecular graph; unresolved coordinates stay explicit."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Row, Scene, Segment, complement_segments, revcomp
from circular import CircularizationGeometry
from pcr import PCRGeometry
from page import head, info
from protocol_graph import Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, StepKind as S
from protocol_model import Drawing, closed_circle, role
from protocol_views import WorkflowSection, assemble_page


def duplex(label, *names):
    # Role tokens identify molecular regions, not bases or measurable lengths.
    parts = tuple(role(name, inferred=True) for name in names)
    bottom = complement_segments(parts)
    sc = Scene()
    sc.strand("top", parts, label=label)
    sc.anneal("bottom", bottom, to="top", pair=(bottom[-1].name, parts[0].name),
        unpaired=tuple(seg.name for seg in bottom))
    return sc


PAGE_FILE = "rca_gip.html"
TITLE = "RCA-GIP — rolling-circle assisted genome walking"
SOURCE = ("Tsaftaris, Pasentzis and Argiriou, Biotechnol Lett 32:157–161 (2010), "
          "doi:10.1007/s10529-009-0128-9, published Methods and Table 1.")
FORWARD = "GGCGGCCTCCTCAAGAAAGC"
REVERSE = "GCGCTTCGAGAAGGTGACCTG"


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, required_output=Disposition.CONSTRUCT,
                      representation='published_instance')
    dna = g.input("dna", "Crocus sativus leaf genomic DNA", K.MOLECULAR,
                  state=duplex("Genomic region", "unknown left flank", "CsatAP1/FUL region",
                               "unknown right flank"), primary=True)
    enzyme = g.input("ecori", "EcoRI; selected published digestion branch", K.CATALYST)
    digested = g.product("digested", "EcoRI-digested saffron genomic DNA", K.MOLECULAR)
    g.react("digest", "Digest genomic DNA with EcoRI", S.DIGESTION,
            [(dna,R.TEMPLATE),(enzyme,R.CATALYST)],[digested])
    ligase = g.input("ligase", "T4 DNA ligase for dilute circularization", K.CATALYST)
    circles = g.product("circles", "circular genomic DNA fragments", K.MOLECULAR,
        state=closed_circle("Crocus restriction-fragment circle", (
            Segment("restored EcoRI site", "GAATTC", inferred=True),
            role("target-bearing genomic interval", inferred=True),
        ), closure_label="Circular DNA; regional ligation seam"))
    g.react("make_circles", "INFERRED — EcoRI seam upon intramolecular ligation",
            S.CIRCULARIZATION, [(digested,R.TEMPLATE),(ligase,R.CATALYST)],[circles],
            geometry=CircularizationGeometry.known("double-strand intramolecular ligation",
                statement="Figure 1 and Methods report digestion and T4-mediated circularization."))
    polymerase = g.input("phi29", "phi29 DNA polymerase", K.CATALYST)
    primer = g.input("rca_primer", "Random hexamers with two 3′ phosphorothioate linkages", K.OLIGO)
    rca_nt = g.input("rca_nucleotides", "RCA nucleotide contributors", K.MOLECULAR)
    concatemer_state = Drawing((Row(chunks=[("Linear tandem copies of circular genomic DNA; copy count and full sequence unassigned",None,False)]),))
    concatemer = g.product("concatemer", "linear genomic concatemers", K.MOLECULAR,state=concatemer_state)
    g.react("rca", "Rolling-circle amplification of the circular genomic templates", S.EXTENSION,
            [(circles,R.TEMPLATE),(primer,R.STRUCTURAL),(polymerase,R.CATALYST),(rca_nt,R.STRUCTURAL)],[concatemer])
    forward = g.input("forward", "Source Inv2 forward primer", K.OLIGO,
                      state=Construct([Segment("Inv2", FORWARD)]))
    reverse = g.input("reverse", "Source Inv1 reverse primer", K.OLIGO,
                      state=Construct([Segment("Inv1", REVERSE)]))
    pcr_enzyme = g.input("pcr_enzyme", "Phusion DNA polymerase", K.CATALYST)
    pcr_nt = g.input("pcr_nucleotides", "PCR nucleotide contributors", K.MOLECULAR)
    amplicon = g.product("amplicon", "CsatAP1/FUL genome-walking amplicon", K.MOLECULAR,
        state=Construct([Segment("Inv2 primer-derived end", FORWARD),
                        role("unassigned promoter-containing interval", inferred=True),
                        Segment("copied Inv1 end", revcomp(REVERSE), inferred=True)]))
    g.react("ipcr", "INFERRED — primer-derived ends on inverse-PCR product", S.PCR,
            [(concatemer,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(pcr_enzyme,R.CATALYST),(pcr_nt,R.STRUCTURAL)],[amplicon],
            geometry=PCRGeometry.unavailable(concatemer.state,
                reason="The original specifies the Inv2/Inv1 orders. Exact site coordinates and complete amplified repeat traversal remain open."))
    g.constructed(amplicon,"Source CsatAP1/FUL amplicon before purification and direct sequencing.")
    g.declare_reviewed_scope(SOURCE_INVENTORY,SOURCE)
    return g.require_publishable()


SOURCE_INVENTORY=("dna","ecori","digest","ligase","make_circles","circles","phi29","rca_primer","rca_nucleotides","rca","concatemer","forward","reverse","pcr_enzyme","pcr_nucleotides","ipcr","amplicon")


def render_page():
    g=protocol_graph().require_publishable()
    return assemble_page(g,(head(TITLE),'<div class="wrap" data-protocol-complete="true">',
        '<h1>RCA-GIP</h1><p>Rolling-circle-assisted genome walking: amplify circular genomic fragments into concatemers, then use inverse PCR to recover DNA flanking a known region.</p>',
        info('<a href="https://doi.org/10.1007/s10529-009-0128-9">Tsaftaris et al., Biotechnology Letters</a>, online 2009; issue 2010. Published Fig. 1, Methods and Table 1 define the selected Crocus sativus EcoRI route.'),
        info('INFERRED — regional example of the source CsatAP1/FUL EcoRI route. The restriction seam and primer-derived ends are shown. The full promoter sequence and exact original primer landings remain open.'),
        '<h2>How the template changes</h2><p>Circular genomic fragments are amplified with phi29 DNA polymerase. The resulting linear concatemers provide templates for inverse PCR, allowing recovery of unknown 5′ and 3′ flanks without attaching anchor sequences. EcoRI fragmentation and T4 ligation precede RCA initiated with phosphorothioate-protected random hexamers.</p>',
        '<h2>Constructed output</h2><p>The declared endpoint is the genome-walking amplicon. The paper describes subsequent direct sequencing with gene-specific nested primers. The exact nested primer orders and readout remain open.</p>',
        WorkflowSection('Circle assembly, RCA and inverse PCR'),
        '<p><a class="research-notes" href="01_rca_gip.html">Source notes and remaining questions</a></p></div>'))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    from chemistry_validation import Status, check_graph
    check=Check()
    check("no contradictory molecular claims",[c for c in check_graph(protocol_graph()) if c.status is Status.CONTRADICTORY],[])
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/"19760115.html.txt","https://pubmed.ncbi.nlm.nih.gov/19760115/; full original doi10.1007/s10529-009-0128-9")
    if have(check,source,label="defining author abstract"):
        text=' '.join(source.path.read_text().split())
        check("original abstract independently identifies phi29", "29 DNA polymerase" in text, True)
        check("original abstract independently identifies linear concatemers", "linear concatemers" in text,True)
    g=protocol_graph()
    check("construct gate passes",g.publication_problems(),[])
    check("published route is explicit",g.representation,"published_instance")
    check("no invented sequencing endpoint",bool(g.sequencing),False)
    check("PCR consumes nucleotide contributors",any(p.material=="pcr_nucleotides" and p.role==R.STRUCTURAL for p in g.steps["ipcr"].inputs),True)
    check("RCA consumes nucleotide contributors",any(p.material=="rca_nucleotides" and p.role==R.STRUCTURAL for p in g.steps["rca"].inputs),True)
    check.report()
