"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from restriction import Digest, RestrictionEnzyme
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def end_boundary(label):
    sc = molecule('unassembled ligation-ready geometry', (role(label),))
    return AdapterLigationGeometry('unavailable', 'unavailable', (sc,), label + '; no source-absence claim.')

def render_page():
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             info('Private incomplete model. ' + CAVEAT)]
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend([info(READOUT), '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Library finishing obligation stays uncovered','pending_assembly' in g.source_coverage,False)
    c("Computed HindIII fill-in junction contains the Figure 1A NheI site",
      "GCTAGC" in HINDIII_FILL.junction, True)
    c("One recessed end acquires the derived HindIII complement",
      "".join(seg.top for seg in g.materials["fill_product"].state.strands["bottom"].segs[2:]),
      HINDIII_FILL.right_new_bottom)
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every physical DNA output has a declared downstream operation or terminal', not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c.report()

PAGE_FILE='hi-c-original.html'
TITLE='Hi-C (original2009)'
NOTES='01_hi-c-original.html'
SOURCE='<a href="https://doi.org/10.1126/science.1181369">Defining article</a>; Associated author manuscript PMC2858594, main112–118 and Fig1caption320; <a href="https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf">Original Supporting Online Material</a>, Hi-C methods pp. 2–5'
CAVEAT='Selected HindIII branch. The local restriction and junction drawings derive from Figure 1A and the HindIII cut site. The original Supporting Online Material identifies biotin-14-dCTP and its removal at unligated ends. Final adapter and primer strands remain open. The NcoI replication uses a separate route.'
READOUT='Illumina Genome Analyzer paired-end contact-pair sequencing; full adapter/run/index geometry unassembled.'
PREVIEWS=(("Source-qualified partial molecular route","output"),)

HINDIII = RestrictionEnzyme("HindIII", "AAGCTT", 1, 5)
HINDIII_FILL = Digest(HINDIII, "N", "N").fill_in(biotin_base="C")


def hindiii_end(*, filled=False):
    """One representative right-end duplex, with unknown genomic flanking DNA."""
    cut = HINDIII_FILL.digest.enzyme
    flank = Segment("genomic flank", "N", placeholder=True)
    paired = Segment("paired restriction-site base", cut.site[cut.bottom_cut:])
    overhang = Segment("HindIII overhang", cut.overhang)
    top = [overhang, paired, flank]
    bottom = [
        Segment("genomic flank'", "N", placeholder=True),
        Segment("paired restriction-site base'", revcomp(paired.top)),
    ]
    if filled:
        bottom.extend(
            Segment(f"fill-in base {i + 1}", base)
            for i, base in enumerate(HINDIII_FILL.right_new_bottom)
        )
    scene = Scene()
    scene.strand("top", top, label="HindIII fragment")
    scene.anneal("bottom", bottom, to="top",
                 pair=("paired restriction-site base'", paired.name),
                 label="filled strand" if filled else "recessed 3′ end")
    if filled:
        for i in HINDIII_FILL.biotin_right_bottom:
            scene.mark("bottom", f"fill-in base {i + 1}", "Incorporated biotin-14-dC")
    return scene


def hindiii_junction():
    cut = HINDIII_FILL.digest.enzyme
    sequence = HINDIII_FILL.junction
    left = Segment("filled left end", sequence[:cut.bottom_cut])
    right = Segment("filled right end", sequence[cut.bottom_cut:])
    scene = Scene.duplex([Segment("first genomic flank", "N", placeholder=True),
                         left, right, Segment("second genomic flank", "N", placeholder=True)])
    scene.junction("top", left.name, right.name, text="blunt-end ligation")
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    current=g.input('dna','source genomic DNA/chromatin; genomic bases unassigned',K.MOLECULAR,state=molecule('source DNA',(role('genomic DNA; coordinates and sequence unassigned'),)),primary=True)
    reagent=g.input('fix_reagent','Formaldehyde crosslink spatially adjacent chromatin: actual molecular reagent',K.MOLECULAR)
    product=g.product('fix_product','Formaldehyde crosslink spatially adjacent chromatin',K.MOLECULAR,state=molecule('source product classes',(role('crosslinked DNA and associated protein complexes; no fixed genomic coordinates'),)))
    fix_conditions=g.input('fix_conditions','Formaldehyde fixation under the original supplementary methods',K.CONDITION)
    g.react('fix','Formaldehyde crosslink spatially adjacent chromatin',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(reagent,R.STRUCTURAL),(fix_conditions,R.CONDITION)),(product,))
    current=product
    reagent=g.input('digest_reagent','HindIII digestion; source five-prime-overhang class',K.CATALYST)
    product=g.product('digest_product','HindIII digestion; source five-prime-overhang class',K.MOLECULAR,state=hindiii_end())
    g.react('digest','HindIII digestion; source five-prime-overhang class',S.DIGESTION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    reagent=g.input('fill_reagent','dATP, dGTP, dTTP and biotin-14-dCTP',K.MOLECULAR)
    product=g.product('fill_product','Fill overhangs with biotin-14-dC at the newly copied cytosines',K.MOLECULAR,state=hindiii_end(filled=True))
    polymerase = g.input('fill_polymerase', 'Klenow fragment (NEB)', K.CATALYST)
    g.react('fill','Fill recessed 3′ ends with biotin-containing nucleotides',S.EXTENSION,
            ((current,R.TEMPLATE),(reagent,R.STRUCTURAL),(polymerase,R.CATALYST)),(product,))
    current=product
    reagent=g.input('join_reagent','Source dilute blunt-end ligation',K.CATALYST)
    product=g.product('join_product','Source dilute blunt-end ligation',K.MOLECULAR,state=hindiii_junction())
    g.react('join','Source dilute blunt-end ligation',S.PROXIMITY_LIGATION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'purify_product','Reverse crosslinks and purify DNA with the source proteinase K, organic extraction and precipitation workup',current,molecule('recovered DNA',(role('purified ligation-product population; exact partition unquantified'),)))
    strip_enzyme = g.input('strip_enzyme', 'T4 DNA polymerase exonuclease activity', K.CATALYST)
    strip_nts = g.input('strip_nts', 'dATP and dGTP in the terminal biotin removal reaction', K.MOLECULAR)
    stripped = g.product('stripped', 'Hi-C DNA after terminal-biotin removal', K.MOLECULAR,
                         state=mixture(
                             ('Ligated population', (role('DNA with internal biotinylated contact junctions'),)),
                             ('Unligated population', (role('DNA after removal of terminal biotin-14-dC'),))))
    g.react('strip_terminal_biotin', 'Remove biotin-14-dC at unligated DNA ends', S.DIGESTION,
            ((current, R.TEMPLATE), (strip_enzyme, R.CATALYST), (strip_nts, R.STRUCTURAL)),
            (stripped,))
    current = cleanup(g, 'strip_cleanup', 'Phenol–chloroform extraction and ethanol precipitation',
                      stripped, stripped.state)
    reagent=g.input('shear_reagent','Shear purified DNA',K.CONDITION)
    product=g.product('shear_product','Shear purified DNA',K.MOLECULAR,state=molecule('source product classes',(role('sheared junction-containing and nonjunction DNA fragments'),)))
    g.react('shear','Shear purified DNA',S.FRAGMENTATION,((current,R.TEMPLATE),(reagent,R.CONDITION)),(product,))
    current=product
    repair = g.input('repair_enzymes', 'T4 DNA polymerase, T4 polynucleotide kinase and Klenow', K.CATALYST)
    repair_nts = g.input('repair_nts', 'Source end-repair dNTP mix', K.MOLECULAR)
    insert = Construct([Segment('Sheared Hi-C DNA, possibly containing an internal biotinylated junction', 'XXX...XXX', placeholder=True)])
    blunt = g.product('blunt', 'Blunt end-repaired Hi-C DNA', K.MOLECULAR,
                     state=Scene.duplex(list(insert), mod5='p'))
    g.react('repair', 'Repair and phosphorylate the sheared fragment ends', S.END_REPAIR,
            ((current, R.TEMPLATE), (repair, R.CATALYST), (repair_nts, R.STRUCTURAL)), (blunt,))
    current = cleanup(g, 'repair_cleanup', 'MinElute cleanup after end repair', blunt, blunt.state)
    tail_polymerase = g.input('tail_polymerase', 'Klenow exo-minus', K.CATALYST)
    datp = g.input('datp', 'dATP for 3′ end tailing', K.MOLECULAR)
    duplex = EndPreparedDuplex(insert)
    tailed = g.product('tailed', 'Hi-C DNA with opposed 3′ dA overhangs', K.MOLECULAR,
                       state=dA_tailed_scene(duplex), chemical_state=duplex)
    g.react('tail', 'Add a 3′ dA to each end of the end-repaired duplex', S.TAILING,
            ((current, R.TEMPLATE), (tail_polymerase, R.CATALYST), (datp, R.STRUCTURAL)), (tailed,))
    current = cleanup(g, 'gel_selection', 'Recover 300–500 bp Hi-C DNA from agarose',
                      tailed, tailed.state)
    reagent=g.input('capture_reagent','Source streptavidin selection',K.SELECTION)
    product=g.product('output','Source streptavidin selection',K.MOLECULAR,state=molecule('source product classes',(role('streptavidin-selected biotin-containing DNA; no perfect contact-product specificity assumed'),)))
    other=g.product('capture_other','physically separated source flowthrough/washes; partition unquantified',K.WASTE)
    g.react('capture','Source streptavidin selection',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(reagent,R.SELECTION)),(product,other))
    g.discard(other,'Actual source isolation/washes; no perfect specificity asserted.')
    current=product
    g.mark_terminal(Terminal(current.id,Disposition.UNRESOLVED,'Supporting Online Material specifies adapter ligation, trial and production PCR and final cleanup. Historical adapter and primer strands and full producer assembly remain open.'))
    # Reviewed original methods inventory for the represented portion of the route.
    g.declare_reviewed_scope(('dna','fix_reagent','fix_conditions','fix','digest_reagent','digest','fill_reagent','fill_polymerase','fill','join_reagent','join','purify_product_condition','purify_product_step','strip_enzyme','strip_nts','strip_terminal_biotin','strip_cleanup_condition','strip_cleanup_step','shear_reagent','shear','repair_enzymes','repair_nts','repair','repair_cleanup_condition','repair_cleanup_step','tail_polymerase','datp','tail','gel_selection_condition','gel_selection_step','capture_reagent','capture'),g.authority)
    g.add_source_item(SourceItem('pending_assembly','Unreviewed source/assembly boundary','Supporting Online Material specifies adapter ligation, trial and production PCR and final cleanup. Historical adapter and primer strands and full producer assembly remain open.'))
    return g
