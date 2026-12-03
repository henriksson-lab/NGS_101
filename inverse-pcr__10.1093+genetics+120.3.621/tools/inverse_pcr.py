"""Protocol-owned, source-scoped molecular graph; unresolved coordinates stay explicit."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Scene, Segment, complement_segments
from restriction import ECORI
from circular import CircularizationGeometry
from pcr import PCRGeometry
from page import head, info
from protocol_graph import Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, StepKind as S
from protocol_model import closed_circle, role
from protocol_views import WorkflowSection, assemble_page


def duplex(label, *regions):
    parts = tuple(role(region, inferred=True) if isinstance(region, str) else region
                  for region in regions)
    bottom = complement_segments(parts)
    sc = Scene()
    sc.strand("top", parts, label=label)
    sc.anneal("bottom", bottom, to="top", pair=(bottom[-1].name, parts[0].name),
        unpaired=tuple(seg.name for seg in bottom if seg.is_role_token()))
    return sc


def restriction_fragment():
    body = [Segment("left duplex end", ECORI.site[ECORI.bottom_cut:]),
            role("left flank"), role("known region"), role("right flank"),
            Segment("right duplex end", ECORI.site[:ECORI.top_cut])]
    bottom = complement_segments(body)
    sc = Scene()
    sc.strand("top", [Segment("left EcoRI overhang", ECORI.overhang), *body],
              label="EcoRI-cut DNA fragment", mod5="P", mod3="OH")
    sc.anneal("bottom", [Segment("right EcoRI overhang", ECORI.overhang), *bottom],
              to="top", pair=(bottom[-1].name, body[0].name),
              unpaired=tuple(seg.name for seg in bottom if seg.is_role_token()),
              mod5="P", mod3="OH")
    sc.overhang("top", "left EcoRI overhang", polarity=ECORI.end)
    sc.overhang("bottom", "right EcoRI overhang", polarity=ECORI.end)
    return sc


def circle():
    return closed_circle("Circular EcoRI fragment, reference strand", (
        Segment("site bases after top-strand cut", ECORI.site[ECORI.top_cut:]),
        role("left flank"), role("known region"), role("right flank"),
        Segment("site bases before top-strand cut", ECORI.site[:ECORI.top_cut]),
    ), closure_label="ligation rejoins the EcoRI site")


CLOSURE = Segment("rejoined EcoRI site", ECORI.site)

PAGE_FILE = "inverse_pcr.html"
TITLE = "Inverse PCR — flanking-sequence recovery"
SOURCE = "Ochman, Gerber and Hartl, Genetics120:621–623 (1988), doi10.1093/genetics/120.3.621. Materials and Methods, Figures 1–2 and Results."


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, required_output=Disposition.CONSTRUCT, representation='illustrative_example', example_description='Generic locus/circle/amplicon layout illustrates the paper’s EcoRI junction and flanking-arc geometry. The locus and its primer orders remain generic.')
    dna = g.input("dna", "genomic DNA containing a known region", K.MOLECULAR,
        state=duplex("INFERRED schematic locus",
                     Segment("left EcoRI site", ECORI.site), "left flank", "known region",
                     "right flank", Segment("right EcoRI site", ECORI.site)), primary=True)
    nuclease = g.input("nuclease", "EcoRI", K.CATALYST)
    fragment = g.product("fragment", "restriction fragment with known sequence and flanks", K.MOLECULAR,
        state=restriction_fragment())
    g.react("digest", "INFERRED fragment layout — restrict genomic DNA", S.DIGESTION,
        [(dna,R.TEMPLATE),(nuclease,R.CATALYST)], [fragment])
    ligase = g.input("ligase", "T4 DNA ligase", K.CATALYST)
    circular = g.product("circular", "self-ligated restriction-fragment circle", K.MOLECULAR,
        state=circle())
    g.react("circularize", "INFERRED circle layout — self-ligate the restriction fragment", S.CIRCULARIZATION,
        [(fragment,R.TEMPLATE),(ligase,R.CATALYST)], [circular],
        geometry=CircularizationGeometry.known("double-strand intramolecular ligation",
            statement="EcoRI produces opposed cohesive 5′ AATT ends. Joining the compatible ends reconstitutes GAATTC."))
    forward = g.input("forward", "known-region outward primer A; sequence deferred", K.OLIGO)
    reverse = g.input("reverse", "known-region outward primer B; sequence deferred", K.OLIGO)
    polymerase = g.input("polymerase", "Taq DNA polymerase", K.CATALYST)
    pcr_nt = g.input("pcr_nucleotides", "Functional PCR nucleotide contributors; formulation/dose/stock packaging unassigned", K.MOLECULAR)
    product = g.product("amplicon", "linear flanking-sequence amplicon", K.MOLECULAR,
        state=duplex("INFERRED flanking amplicon",
                     "known-region boundary B", "right flank", CLOSURE, "left flank",
                     "known-region boundary A"))
    g.react("ipcr", "INFERRED amplicon layout — inverse PCR across the circularized flanks", S.PCR,
        [(circular,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(polymerase,R.CATALYST),(pcr_nt,R.STRUCTURAL)], [product],
        geometry=PCRGeometry.unavailable(duplex("PCR-facing arc of the circular precursor",
            "known-region boundary B", "right flank", CLOSURE, "left flank", "known-region boundary A"),
            reason="The duplex shown represents the arc copied around the circular precursor. "
                   "The primer sequences and positions depend on the illustrative target locus."))
    g.constructed(product, "Constructed flanking DNA sharing the EcoRI junction with its circular template.")
    g.declare_reviewed_scope(SOURCE_INVENTORY,SOURCE)
    return g.require_publishable()


SOURCE_INVENTORY = ("dna","nuclease","digest","ligase","circularize","forward","reverse","polymerase","pcr_nucleotides","ipcr","amplicon")


def render_page():
    g=protocol_graph().require_publishable()
    return assemble_page(g,(head(TITLE),'<div class="wrap" data-protocol-complete="true">',
        '<h1>Inverse PCR</h1><p>Recover DNA flanking a known region by circularizing a restriction fragment and amplifying around its flanking arc with outward-facing primers.</p>',
        info('<a href="https://doi.org/10.1093/genetics/120.3.621">Ochman, Gerber and Hartl, Genetics 120:621–623 (1988)</a>. Materials and Methods and Figures 1–2 establish the EcoRI/T4 DNA ligase route shown.'),
        info('ILLUSTRATIVE EXAMPLE — generic known and flanking regions with the paper’s EcoRI junction. Primer sequences, positions and fragment lengths depend on the chosen locus.'),
        '<h2>Why outward primers work</h2><p>A genomic restriction fragment is ligated into a circle. Primers that face away from each other on the original linear locus become convergent around the circularized flanking arc. PCR therefore recovers adjacent unknown DNA. The EcoRI site between the flanks marks the junction made during circularization.</p>',
        '<h2>Constructed output</h2><p>The endpoint is a linear flanking-sequence amplicon class, not a sequencing-ready library. No downstream cloning vector, sequencing adapter, barcode or run layout is assigned. The graph checks its stated molecular declarations; it does not establish recovery efficiency or a complete experimental recipe.</p>',
        '<details open><summary>Inferred preparation graph and unresolved chemistry</summary>',WorkflowSection('Restriction fragment → circle → flanking amplicon'),'</details>',
        '<p><a class="research-notes" href="01_inverse_pcr.html">Source notes and remaining questions</a></p></div>'))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    from chemistry_validation import Status, check_graph
    check=Check()
    check("no contradictory molecular claims", [c for c in check_graph(protocol_graph()) if c.status is Status.CONTRADICTORY], [])
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/"genetics_120.3.621_PMC1203539.html.txt", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1203539/")
    if have(check,source,label="defining abstract"):
        text=' '.join(source.path.read_text().split())
        check("original abstract establishes self-ligated restriction-fragment template", "restriction fragment that has been ligated upon itself to form a circle" in text, True)
        check("original abstract establishes reverse primer orientation", "primers oriented in the reverse direction" in text, True)
    g=protocol_graph()
    check("construct gate passes",g.publication_problems(),[])
    check("illustrative representation is explicit",g.representation,"illustrative_example")
    check("no invented sequencing endpoint",bool(g.sequencing),False)
    check("PCR consumes nucleotide contributors",any(p.material=="pcr_nucleotides" and p.role==R.STRUCTURAL for p in g.steps["ipcr"].inputs),True)
    check.report()
