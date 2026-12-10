"""Source-owned bounded model; no inherited historical library recipe."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, complement_segments, panel, oligo, revcomp
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                            ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, SourceItem, Terminal)
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
import illumina as il
from pcr import PCRGeometry, PrimerExtension
from restriction import Digest, MSPI
import seqprimers as sp

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('species_' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, x, state, *, library=False):
    condition = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident + '_dna', 'recovered DNA', K.LIBRARY if library else K.MOLECULAR,
                    state=state, chemical_state=x.chemical_state)
    waste = g.product(ident + '_waste', 'physically removed fractions', K.WASTE)
    g.react(ident, source, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source-described physical separation; no complete-purity assumption.')
    return out

def selected_stock(g,ident,stock,label,*,kind=None):
    selected=g.product(ident+'_selected',label,kind or stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    remaining=g.product(ident+'_remaining','Untransferred stock, if any; source amount/fate unassigned',stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    g.react(ident,label,S.SPLIT,((stock,R.TEMPLATE),),(selected,remaining))
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Source selection does not establish total stock or fate/amount of any remainder.'))
    return selected

def qc_stock(g,ident,stock,label):
    measured=g.product(ident+'_qc',label,K.QC,state=stock.state)
    remaining=g.product(ident+'_remaining','Remaining actual source stock after QC aliquot',stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    g.react(ident,label,S.SPLIT,((stock,R.TEMPLATE),),(measured,remaining))
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Actual source assay aliquot; quantity unassigned, not sequencing material.'))
    return remaining

def render_page():
    from protocol_views import assemble_page, deposited_read_layouts
    from page import head,info
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    import html
    g=protocol_graph()
    # Intentionally private: the original required source item remains unmet.
    assert not g.publishable
    states = g.materials
    submitted = states['submitted_library']
    library = submitted.chemical_state
    library_view = Scene.duplex(list(library), label='Conditional legacy-primer duplex')
    route = Workflow(MolecularState('Mouse genomic DNA with representative MspI sites',
                                    tuple(states['dna'].state.rows())), track_graph=False)
    route.react('MspI cleavage exposes 5′ CG overhangs on the selected fragments',
                states['select_dna'].state.rows(), name='Size-selected restriction fragment')
    route.react('Fill the MspI overhangs with methylated C and add 3′ dA',
                states['end_cleanup_dna'].state.rows(), name='Protected fill-in cytosines')
    route.react('Attach methylated Illumina adapters to the genomic duplex',
                states['ligation_cleanup_dna'].state.rows(), name='Adapter-bearing DNA duplex')
    route.react('Bisulfite conversion and desulfonation turn unmodified C into U',
                states['epitect_elute_dna'].state.rows(), name='Eluted single-stranded DNA with physical U',
                note='These are two representative starting-base classes. The filled-site sequence '
                     'in the conditional library follows the methylated nucleotide mix.')
    route.react('Copy uracil as T in the amplified library and recover one selected size class',
                library_view.rows(), name='Conditional recovered RRBS library')
    return assemble_page(g,(head(TITLE),'<main class="wrap"><h1>'+html.escape(TITLE)+'</h1>',
        '<p><a href="'+NOTES+'">Research notes</a></p>', info(SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2><p>Illumina 1G reads 36 bases from an MspI fragment end. '
        'The C/T call at an original genomic cytosine supplies the methylation signal. '
        'The methylated bases supplied by end fill-in or adapters are library features. '
        'Exact occupied strands, study stock revisions and physical run-primer sites remain open.</p>',
        sp.read_spec_table(READ_SPECS, SEQUENCING_ENDING),
        sp.diagram(library, (GENOME_ANALYZER_REFERENCE_PRIMER,),
                   caption='INFERRED — historical reference primer and Read 1 direction at the copied MspI boundary'),
        info(CAVEAT), AnnotationSlot.INTRO,
        '<h2>From MspI fragments to the bisulfite library</h2>',
        workflow_panel(route),
        '<details><summary>Archived mouse fibroblast runs</summary>',
        deposited_read_layouts(g.sequencing['submitted_library']), '</details>',
        '<details><summary>Full reaction graph</summary>',
        workflow_panel(workflow_from_protocol_graph(g,next(iter(g.sequencing)))),
        '</details>',
        '<details><summary>Fill-in, primer contacts and gel-size comparisons</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Analytical PCR and selection of preparative cycles</summary>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'assessed_titration_products', stop_steps={'pcr_allocation'}), reference=True),
        '</details>',
        '<details><summary>Historical kit documents</summary>',
        info(f'<a href="{EPITECT_GUIDE}">QIAGEN EpiTect Bisulfite Handbook, April 2006</a>.'),
        info(f'<a href="{ILLUMINA_GUIDE}">Illumina genomic DNA prep Rev. A</a> and '
             f'<a href="{ILLUMINA_2008_OLIGOS}">Illumina December 2008 oligonucleotide letter, p. 1</a>. '
             'Oligonucleotide sequences © 2007-2012 Illumina, Inc. All rights reserved.'),
        '</details>',
        '<p><a href="'+NOTES+'">Research notes and remaining sources</a></p></main>'))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();page=render_page();ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
    c('Specific source obligations remain unmet', g.publication_problems(), [
        "authoritative source item 'historical_adapter_revision' is not accounted for",
        "authoritative source item 'native_preparative_pcr' is not accounted for",
        "authoritative source item 'native_ga_run_priming' is not accounted for",
    ])
    c('no complete marker emitted','data-protocol-complete=' in page,False)
    c('end processing has molecular nucleotide supply','repair_nucleotides' in ports('end_processing'),True)
    c('ligation catalyst supply explicit','ligation_catalysts' in ports('ligate'),True)
    c('bisulfite is actual molecular reagent','bisulfite_reactive' in ports('conversion'),True)
    c('PCR structural nucleotide supply','pcr_nucleotides' in ports('pcr'),True)
    reference = g.materials['submitted_library'].chemical_state
    c('Conditional read-facing MspI end preserves the copied TGG signature',
      reference.top()[len(PCR_FORWARD):][:3], 'TGG')
    c('The protected fill-in C remains C in the conditional copied opposite boundary',
      reference.top().endswith('TCG' + 'A' + ADAPTER_PHOSPHORYLATED), True)
    prep_templates = tuple(g.producer_of(product).inputs[0].material
                           for product in ports('pool_preparative_pcr'))
    c('preparative PCR products trace to eight separate aliquots',
      (len(set(prep_templates)), prep_templates), (8, g.steps['allocate_preparative_pcr'].outputs))
    c('actual source final stain contributes','sybr_green' in ports('stain_final_gel'),True)
    c('the stained-gel observation determines the excised slice before recovery',
      ('stained_library' in ports('locate_final_size_window'),
       'final_observed_gel' in ports('excise_final_gel_slice'),
       'final_band_location' in ports('excise_final_gel_slice'),
       'final_gel_slice' in ports('final')),
      (True, True, True, True))
    source=Source(sources_root()/HERE.parent.name/'nature07107_PMC2896277.xml.txt','AssociatedAMMethodsSummary116')
    if have(c,source,label='RRBS selected source'):
        text=' '.join(source.path.read_text().split())
        c('source A extension before adapter ligation','3′-terminal-A extended' in text,True)
        c('source final SYBR stain','SYBR-green-stained gel slices' in text,True)
    c.report()

PAGE_FILE = 'rrbs-illumina.html'
TITLE = 'RRBS — 2008 Illumina reduced representation bisulfite sequencing'
NOTES = '01_rrbs-illumina.html'
PUBLISHED_PDF = "https://www.whba1990.org/uploads/4/0/1/1/4011882/dna_methylation_4.pdf#page=6"
ILLUMINA_GUIDE = (
    "https://ptacts.uspto.gov/ptacts/public-informations/petitions/1544165/download-documents"
    "?artifactId=xAxzG-Eq3GfNs340ETBkt_4JG-fmPAv0ufu-eqEPYKMLyX3uI1gIBjM"
)
ILLUMINA_2008_OLIGOS = "https://www.seqanswers.com/filedata/fetch?id=303216#page=1"
ILLUMINA_OLIGOS = "https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=10"
EPITECT_GUIDE = "https://www.yumpu.com/en/document/view/4644642/epitect-bisulfite-handbook"
EPITECT_SOURCE = "QIAGEN EpiTect Bisulfite Handbook, April 2006, kit 59104, cleanup steps 6–14"
SOURCE = f'<a href="{PUBLISHED_PDF}">Meissner et al. (2008), final published Online Methods</a>; Supplementary Figure S2.'
SUMMARY = 'MspI size selection precedes methylated Illumina adapter ligation, bisulfite conversion and PCR. Physical U is distinguished from the T subsequently copied and reported.'
CAVEAT = ('INFERRED — the methylated adapter view combines the study’s 5mC substitution with the historical '
          'Illumina genomic-DNA kit-family sequences. The EpiTect workup follows the period handbook. '
          'Actual study kit revisions and the full occupied library remain open. The genomic base paths are schematic.')
PCR_FORWARD = il.TRUSEQ_P5_FULL  # Exact match to the historical genomic-DNA primer in the 2012 letter.
PCR_REVERSE = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"
ADAPTER_LONG = il.TRUSEQ_READ1  # Same sequence printed for the historic adapter in the 2012 letter.
ADAPTER_PHOSPHORYLATED = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"



def methylated_adapter_reference():
    """Conditional genomic kit adapter with the 2008 paper's 5mC substitution."""
    core = ADAPTER_LONG[-13:-1]
    if revcomp(core) != ADAPTER_PHOSPHORYLATED[:len(core)]:
        raise ValueError("the historical adapter's ligating core does not pair")
    arm_a = Segment("unpaired arm A", ADAPTER_LONG[:-len(core)-1], inferred=True)
    arm_b = Segment("unpaired arm B", ADAPTER_PHOSPHORYLATED[len(core):], inferred=True)
    paired_a = Segment("paired adaptor core", core, inferred=True)
    paired_b = Segment("complementary adaptor core", revcomp(core), inferred=True)
    d_t = Segment("terminal dT", ADAPTER_LONG[-1], inferred=True)
    scene = Scene()
    scene.strand("long", (arm_a, paired_a, d_t), label="INFERRED — methylated genomic adapter")
    scene.anneal("phosphorylated", (paired_b, arm_b), to="long", pair=(paired_b.name, paired_a.name),
                 unpaired=(arm_b.name,), mod5="p", label="5′-phosphorylated strand")
    scene.overhang("long", d_t.name, polarity="3-prime", owner="adapter", text="3′ dT")
    scene.note("phosphorylated", "The 2008 study substitutes 5mC at every adapter C shown.")
    return scene


@dataclass(frozen=True)
class BisulfiteState:
    stage: str
    adapters: bool = False
    debris: bool = False
    pooled_tubes: tuple[str, ...] = ()
    def __post_init__(self):
        if self.stage not in {'input', 'sulfonated', 'converted', 'copied'}:
            raise ValueError('unknown RRBS molecular stage')
    def rows(self):
        sc = Scene()
        classes = [('unmodified C', 'C'), ('5mC', 'C')]
        for n, (label, base) in enumerate(classes):
            value = 'U' if self.stage in {'sulfonated', 'converted'} and n == 0 else 'T' if self.stage == 'copied' and n == 0 else base
            flanks = (Segment('Genomic flank before base', 'NNNN', placeholder=True),
                      Segment('Genomic flank after base', 'NNNN', placeholder=True))
            parts = [flanks[0], Segment('physical base ' + value, value), flanks[1]]
            if self.adapters:
                parts = [role('copied source adapter-derived end; chemistry unassembled' if self.stage == 'copied' else 'source methylated adapter; exact polymer unassembled')] + parts + [role('opposite source adapter-derived end')]
            name = str(n)
            sc.strand(name, parts, label=label + ' starting class')
            if self.stage == 'input':
                core = parts[1:-1] if self.adapters else parts
                complement = complement_segments(core)
                sc.anneal(name + ' complement', complement, to=name,
                          pair=(complement[1].name, core[1].name),
                          label='Complementary genomic strand')
                if self.adapters:
                    sc.note(name + ' complement', 'Adapter structures and junctions are unresolved.')
            chemical = '5mC' if n == 1 and self.stage != 'copied' else value
            if self.stage == 'sulfonated' and n == 0:
                chemical = 'sulfonated uracil before column desulfonation'
            sc.note(str(n), 'Physical product: ' + chemical + '; representative base path')
        if self.pooled_tubes:
            sc.note('0', f'Representative copy class contributed by {len(self.pooled_tubes)} '
                         'independent PCR tubes. The contributions remain separate molecules.')
        if self.debris:
            sc.strand('carryover', [role('reaction components; not covalently joined to DNA')], label='same tube until cleanup')
        return sc.rows()
FINAL_LIBRARY = Construct((role('unassembled source Illumina PCR end'), role('RRBS genomic copy; U-derived T, retained-C-derived C'), role('opposite source PCR end')), name='RRBS library roles')
FINAL_CAPTION = 'Source-positive library components; exact original polymer assembly and run primer landing sites remain unassigned.'
SEQ_PRIMERS = ()
SEQUENCING_UNAVAILABLE = (
    'The five Genome Analyzer runs for the mouse embryonic fibroblast example GSM278888 '
    'record a single deposited 36-base read with zero length standard deviation, consistent with the '
    'published Methods. The exact adapter, loaded primer and index architecture remain open.'
)
MEF_ARCHIVE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX000295&rettype=full&retmode=xml'
MEF_RUNS = ('SRR001307', 'SRR001671', 'SRR001672', 'SRR001673', 'SRR001674')
SEQUENCING_ENDING = 'Residual C is replaced by T in the alignment copy, which maps against similarly converted 36-base MspI fragment ends. The original C/T calls supply methylation estimates. The model does not establish perfect conversion or distinguish every modified cytosine.'
READ_SPECS = (sp.read_spec('Read 1', 36,
                         'C-poor bisulfite-derived strand from an MspI fragment end',
                         'include'),)
GENOME_ANALYZER_REFERENCE_PRIMER = sp.custom(
    'Read 1', 'Genome Analyzer genomic DNA sequencing primer', il.TRUSEQ_READ1,
    'Illumina December 2008 Genome Analyzer oligonucleotide letter, p. 1',
    min_anneal=len(il.TRUSEQ_READ1),
)


def mspi_views():
    """Track a representative fragment bracketed by two MspI sites."""
    digest = Digest(MSPI, "N", "N")
    site = Segment("MspI recognition site", digest.enzyme.site)
    unknown = Segment("Unknown mouse insert", "XXX...XXX", placeholder=True)
    intact = Scene.duplex([site, unknown, Segment("Opposite MspI site", site.top)],
                          on=site.name, label="Representative genomic duplex with two MspI sites")

    first_overhang = Segment("Top 5′ overhang", digest.enzyme.overhang)
    opposite_overhang = Segment("Bottom 5′ overhang", revcomp(first_overhang.top))
    left_base = Segment("Left paired base", digest.right_top[-2])
    right_base = Segment("Right paired base", digest.left_top[-1])
    paired_core = [left_base, unknown, right_base]
    cut = Scene()
    cut.strand("top", [first_overhang, *paired_core], mod5="p")
    bottom_core = complement_segments(paired_core)
    cut.anneal("bottom", [opposite_overhang, *bottom_core], to="top",
               pair=(bottom_core[-1].name, left_base.name), mod5="p")
    for strand, overhang in (("top", first_overhang), ("bottom", opposite_overhang)):
        cut.overhang(strand, overhang.name, polarity="5-prime", owner="substrate", text="5′ CG")

    filled = digest.fill_in()
    if filled.left_new_top != 'CG':
        raise ValueError('The selected MspI fill must produce CG')
    original_c, original_g = first_overhang.top
    filled_duplex = Construct((
        Segment('Original 5′ C in MspI overhang', original_c),
        Segment('Original G in MspI overhang', original_g),
        *paired_core,
        Segment('Klenow fill-in 5mC on top', filled.left_new_top[0]),
        Segment('Klenow fill-in G on top', filled.left_new_top[1]),
    ))
    filled_end = blunt_duplex_scene(filled_duplex, label="Blunted fragment during the same Klenow reaction",
                                    five_prime_phosphates=(True, True))
    tailed = dA_tailed_scene(EndPreparedDuplex(filled_duplex), label="Filled and 3′ dA-tailed fragment")
    for view in (filled_end, tailed):
        view.mark('top', 'Klenow fill-in 5mC on top', 'New 5mC from the Klenow mix')
        view.mark('bottom', "Original G in MspI overhang'", 'New 5mC on the opposite strand')
    return intact, cut, filled_end, tailed


def protocol_graph():
    g = ProtocolGraph(TITLE, representation='published_instance', authority='Meissner 2008 final published Online Methods and Supplementary Figure S2')
    intact, cut_end, filled_end, tailed_end = mspi_views()
    dna = g.input('dna', '1–10 µg purified mouse genomic DNA', K.MOLECULAR, state=intact, primary=True)
    enzyme = g.input('mspi', '10–100 U MspI', K.CATALYST)
    cut = g.product('cut', 'MspI digested genomic DNA; all fragments still present', K.MOLECULAR, state=cut_end)
    g.react('digest', 'MspI digestion', S.DIGESTION, ((dna, R.TEMPLATE), (enzyme, R.CATALYST)), (cut,))
    digest_aqueous = cleanup(g, 'digest_extract', 'Recover digested DNA after phenol extraction',
                             cut, cut_end)
    digest_pellet = cleanup(g, 'digest_precipitate', 'Recover digested DNA by ethanol precipitation',
                            digest_aqueous, cut_end)
    fraction_source = 'Meissner et al., published Online Methods, MspI RRBS library construction'
    preparative_gel = g.input('preparative_gel', 'Unstained preparative size selection',
                              K.SELECTION, source=fraction_source)
    ladder = g.input('preparative_marker_ladder', 'DNA size markers in a separate lane',
                     K.MOLECULAR, source=fraction_source)
    resolved_prep = g.product('resolved_preparative_dna', 'Unstained preparative DNA lane',
                              K.MOLECULAR, state=cut_end)
    marker_lane = g.product('preparative_marker_lane', 'Excised DNA marker lane', K.MOLECULAR)
    g.react('resolve_preparative_lanes', 'Resolve sample DNA and the separate DNA marker lane',
            S.GENERIC, ((digest_pellet, R.TEMPLATE), (preparative_gel, R.SELECTION),
                        (ladder, R.STRUCTURAL)), (resolved_prep, marker_lane),
            changes_molecule=False, source=fraction_source)
    marker_stain = g.input('preparative_marker_stain', 'SYBR Green for the excised marker lane',
                           K.CONDITION, source=fraction_source)
    marker_signal = g.product('preparative_marker_signal', 'Stained marker lane', K.QC)
    marker_positions = g.product('preparative_marker_positions', 'Reference positions for size excision',
                                 K.CONDITION)
    g.react('stain_preparative_markers', 'Stain only the excised marker lane',
            S.GENERIC, ((marker_lane, R.TEMPLATE), (marker_stain, R.CONDITION)),
            (marker_signal, marker_positions), changes_molecule=False, source=fraction_source)
    g.mark_terminal(Terminal(marker_signal.id, Disposition.QC, 'Marker lane outside the production fraction.'))
    excised = g.product('preparative_slice', 'One selected slice: 40–120 bp or 120–220 bp',
                        K.MOLECULAR, state=cut_end)
    outside = g.product('preparative_gel_excluded', 'Material outside the illustrated slice',
                         K.WASTE)
    g.react('excise_preparative_slice', 'Excise one size fraction before spin-filter recovery',
            S.SELECTION, ((resolved_prep, R.TEMPLATE), (preparative_gel, R.SELECTION),
                          (marker_positions, R.CONDITION)),
            (excised, outside), changes_molecule=False, source=fraction_source)
    g.discard(outside, 'Outside the illustrated preparation; the two size classes remain separate.')
    selected = cleanup(g, 'select', 'Recover the selected DNA with Easy Clean spin filters',
                       excised, cut_end)
    g.declare_reviewed_scope((preparative_gel.id, ladder.id, marker_stain.id,
                              'resolve_preparative_lanes', 'stain_preparative_markers',
                              'excise_preparative_slice'), fraction_source)
    slice_aqueous = cleanup(g, 'slice_extract', 'Recover spin-filtered DNA after phenol extraction',
                            selected, cut_end)
    selected = cleanup(g, 'slice_precipitate', 'Recover the isolated size fraction by ethanol precipitation',
                       slice_aqueous, cut_end)
    repair = g.input('repair', 'Klenow exo-minus', K.CATALYST)
    repair_buffer = g.input('repair_buffer', 'NEB Buffer 2 for fill-in and dA extension', K.CONDITION)
    repair_nt=g.input('repair_nucleotides','0.4 mM dATP, 0.04 mM dGTP, and 0.04 mM 5-methyl-dCTP',K.MOLECULAR)
    ended = g.product('ended', 'filled and 3-prime-A-extended DNA', K.MOLECULAR, state=tailed_end)
    g.react('end_processing', 'Fill in and add terminal 3-prime A (15 min at 25 °C, 15 min at 37 °C)',
            S.END_REPAIR, ((selected, R.TEMPLATE), (repair, R.CATALYST), (repair_nt, R.STRUCTURAL),
                           (repair_buffer, R.CONDITION)), (ended,))
    g.annotate(DetailView(
        "end_processing", "Blunt fill-in intermediate before terminal dA addition",
        "The original Methods give one Klenow reagent mixture for both parts of this step. "
        "The view isolates the paired end after filling in the MspI overhang.",
        filled_end))
    g.annotate(SourceDiscrepancy(
        "end_processing", "Methylation of fill-in cytosines",
        (SourceClaim("Meissner et al., published Methods, MspI RRBS library construction",
                     "The only supplied cytosine nucleotide in the Klenow fill-in is 5-methyl-dCTP."),
         SourceClaim("Supplementary Figure S2, p. 11, end repair and subsequent bisulfite schematic",
                     "The CCG/GCC filled ends are followed by UUG/GUU examples with both cytosines converted.")),
        "The fill-in view labels the newly incorporated C as 5mC, following the stated nucleotide mix.",
        "The schematic figure gives an illustrative bisulfite path and does not specify the reagent mix.",
        "The difference between the reagent description and the illustrated base paths is unresolved."))
    aqueous = cleanup(g, 'end_extract', 'Recover the DNA-containing phase after phenol extraction',
                      ended, ended.state)
    ready = cleanup(g, 'end_cleanup', 'Precipitate and recover DNA with ethanol',
                    aqueous, aqueous.state)
    adapter = g.input('adapter', 'pre-annealed Illumina adapter with 5mC instead of C; original polymer unresolved', K.OLIGO, state=methylated_adapter_reference(), inferred=True)
    kit = g.input('ligation_kit', 'source Illumina DNA preparation kit and protocol', K.CONDITION)
    ligase=g.input('ligation_catalysts','Illumina DNA ligase supplied with kit-family procedure; exact study revision remains open',K.CATALYST)
    ligated = g.product('ligated', 'methylated adapter-bearing genomic DNA', K.MOLECULAR, state=BisulfiteState('input', adapters=True, debris=True))
    contact = deepcopy(ready.state)
    donor_end = adapter.state.strands['long'].segs[-1]
    contact.anneal(
        'conditional adapter tip', [donor_end], to='top',
        pair=(donor_end.name, 'top 3-prime dA'),
        label='INFERRED — conditional 3′ dT contact only')
    contact.note('conditional adapter tip', 'The complete donor view is separate. This pair does not establish a covalent junction.')
    geometry = AdapterLigationGeometry.known(
        "cohesive", ready.state, adapter.state, contact,
        statement="Historical Illumina Rev. A specifies 3′ dT overhangs. The paired DNA core "
                  "and terminal T match the historical genomic-DNA adapter family. "
                  "The actual 2008 reagent revision and completed junction are unassigned.")
    g.react('ligate', 'INFERRED adapter configuration — ligate methylated Illumina adapters', S.LIGATION, ((ready, R.TEMPLATE), (adapter, R.STRUCTURAL), (kit, R.CONDITION),(ligase,R.CATALYST)), (ligated,), geometry=geometry)
    clean = cleanup(g, 'ligation_cleanup', 'QIAquick cleanup', ligated, BisulfiteState('input', adapters=True))
    bis = g.input('bisulfite', 'Qiagen EpiTect Bisulphite kit; study extends conversion to approximately 14 h', K.CONDITION)
    reactive=g.input('bisulfite_reactive','Actual named bisulfite-containing reactive molecular supply; kit formulation/dose/stock count unassigned',K.MOLECULAR)
    converted = g.product('converted', 'bisulfite-treated DNA with sulfonated uracil sites',
                          K.MOLECULAR, state=BisulfiteState('sulfonated', adapters=True, debris=True))
    g.react('conversion', 'Deaminate unprotected C during the source bisulfite treatment',
            S.CHEMICAL_CONVERSION, ((clean, R.TEMPLATE), (bis, R.CONDITION),
            (reactive, R.STRUCTURAL)), (converted,))
    bound = cleanup(g, 'epitect_bind', 'Bind DNA to the EpiTect column in Buffer BL and wash with BW',
                    converted, BisulfiteState('sulfonated', adapters=True))
    desulfonation = g.input('epitect_bd', 'QIAGEN Buffer BD desulfonation reagent',
                            K.MOLECULAR, source=EPITECT_SOURCE)
    incubation = g.input('epitect_bd_incubation', 'On-column incubation at room temperature',
                         K.CONDITION, source=EPITECT_SOURCE)
    desulfonated = g.product('epitect_desulfonated', 'column-bound desulfonated U-bearing DNA',
                             K.MOLECULAR, state=BisulfiteState('converted', adapters=True, debris=True))
    g.react('epitect_desulfonate', 'Desulfonate DNA on the spin column', S.CHEMICAL_CONVERSION,
            ((bound, R.TEMPLATE), (desulfonation, R.STRUCTURAL), (incubation, R.CONDITION)),
            (desulfonated,),
            source=EPITECT_SOURCE)
    washed_column = cleanup(g, 'epitect_wash', 'Wash the desulfonated DNA on the EpiTect column with BW',
                            desulfonated, BisulfiteState('converted', adapters=True))
    elution_source = 'Meissner et al., final Online Methods, MspI RRBS library construction; ' + EPITECT_SOURCE
    eluent = g.input('epitect_elute_condition', '20 µL EpiTect elution buffer',
                     K.CONDITION, source=elution_source)
    pcr_ready = g.product('epitect_elute_dna', 'Recovered single-stranded uracil-containing DNA',
                          K.MOLECULAR,state=washed_column.state)
    residual_column = g.product('epitect_elute_waste', 'Column and any material outside the recovered eluate',
                                K.WASTE)
    g.react('epitect_elute', 'Elute the single-stranded converted DNA for both PCR allocations',
            S.EXTRACTION, ((washed_column,R.TEMPLATE),(eluent,R.CONDITION)),
            (pcr_ready,residual_column),changes_molecule=False,source=elution_source)
    g.discard(residual_column, 'Outside the recovered PCR input stock.')
    forward = g.input('forward', 'Illumina genomic PCR primer 1.1', K.OLIGO, inferred=True,
                      state=Construct((Segment('kit-family primer 1.1',PCR_FORWARD,inferred=True),)))
    reverse = g.input('reverse', 'Illumina genomic PCR primer 2.1', K.OLIGO, inferred=True,
                      state=Construct((Segment('kit-family primer 2.1',PCR_REVERSE,inferred=True),)))
    pcr = g.input('pcr_condition', 'Shared PCR temperature program: 95 °C 5 min; '
                  'cycles of 95 °C 30 s, 65 °C 20 s, 72 °C 30 s; final 72 °C 7 min',
                  K.CONDITION)
    pfu_source = ('Meissner et al. final Online Methods; Stratagene/Agilent '
                  '600410-12 Rev. A.01 kit-family instructions')
    pcr_enzyme = g.input('pcr_catalysts',
                         'PfuTurbo Cx Hotstart DNA polymerase; analytical assay uses 2.5 U per 25 µL',
                         K.CATALYST, source=pfu_source)
    pcr_nt = g.input('pcr_nucleotides', 'Separate PCR nucleotide supply; study formulation unresolved',
                     K.MOLECULAR, source=pfu_source)
    pcr_buffer = g.input('pcr_buffer', 'Reference PfuTurbo Cx reaction buffer; study amount unresolved',
                         K.CONDITION, source=pfu_source, inferred=True)
    g.declare_reviewed_scope((pcr_buffer.id,), pfu_source)
    analytical = g.product('analytical_template', '0.5 µl bisulfite-treated DNA for analytical PCR',
                           K.MOLECULAR, state=pcr_ready.state)
    production = g.product('production_template', 'Converted DNA retained for preparative PCR',
                           K.MOLECULAR, state=pcr_ready.state)
    g.react('pcr_allocation', 'Reserve a separate analytical PCR aliquot', S.SPLIT,
            ((pcr_ready, R.TEMPLATE),), (analytical, production))
    qc_conditions = g.input('pcr_titration_conditions', '25 µL analytical PCR with 5 pmol each of primers 1.1 and 2.1, and 2.5 U PfuTurbo Cx',
                            K.CONDITION)
    qc_products = g.product('pcr_titration_products', 'PCR products for determining the minimum cycle count',
                            K.QC)
    g.react('pcr_titration', 'Run analytical PCR to choose the preparative cycle count',
            S.PCR, ((analytical, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (qc_conditions, R.CONDITION), (pcr, R.CONDITION), (pcr_enzyme, R.CATALYST),
                    (pcr_nt, R.STRUCTURAL), (pcr_buffer, R.CONDITION)),
            (qc_products,), geometry=PCRGeometry.unavailable(
                analytical.state, reason='The source names primers 1.1 and 2.1 for cycle selection '
                                         'on the separate converted aliquot. Their occupied registers on '
                                         'the protected adapter strands remain open.'))
    selected_cycles = g.product('selected_pcr_cycles', 'Preparative cycle count selected by the assay; reported range 18–24',
                                K.CONDITION)
    measured = g.product('assessed_titration_products', 'Analyzed PCR products from the analytical aliquot',
                         K.QC)
    g.react('choose_pcr_cycles', 'Use analytical PCR to choose the preparative cycle count',
            S.GENERIC, ((qc_products, R.TEMPLATE),), (measured, selected_cycles),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Cycle selection only.'))
    g.declare_reviewed_scope(('pcr_allocation', 'pcr_titration_conditions', 'pcr_titration', 'choose_pcr_cycles'),
                             'Meissner et al., final Online Methods, MspI RRBS library construction.')
    prep_source = 'Meissner et al., final Online Methods, MspI RRBS library construction.'
    aliquots = tuple(
        g.product(f'preparative_aliquot_{tube}', f'Converted DNA allocated to PCR tube {tube}',
                  K.MOLECULAR, state=production.state)
        for tube in range(1, 9)
    )
    g.react('allocate_preparative_pcr', 'Divide the selected size fraction among eight PCR tubes',
            S.SPLIT, ((production, R.TEMPLATE),), aliquots, changes_molecule=False,
            source=prep_source)
    reference_template = Construct([
        Segment('Candidate methylated long adapter arm', ADAPTER_LONG, inferred=True),
        Segment('Converted native 5′ MspI boundary', 'U' + MSPI.overhang[1:] + MSPI.site[-1], inferred=True,
                note='Representative native C converted to U; retained 5mC is another class'),
        Segment('Unknown genomic flank', 'XXXX', placeholder=True),
        Segment('Representative bisulfite-derived genomic U', 'U'),
        Segment('Unknown adjacent genomic bases', 'XXX', placeholder=True),
        Segment('Converted native base at the opposite MspI boundary', 'U', inferred=True),
        Segment('Protected Klenow fill-in at opposite boundary', MSPI.overhang, inferred=True,
                note='The fill-in C is 5mC and remains C in this representative product'),
        Segment('Selected dA and protected adapter donor', 'A' + ADAPTER_PHOSPHORYLATED,
                inferred=True, note='C in this adapter denotes source 5mC'),
    ], name='Conditional converted strand with the two candidate adapter arms')
    reverse_copy = PrimerExtension(
        reference_template, Construct([Segment('Kit-family PCR Primer 2.1', PCR_REVERSE,
                                              inferred=True)]),
        len(PCR_REVERSE),
        'If the exact vendor arms were retained, primer 2.1 pairs across the donor and dA junction.',
    )
    daughter = reverse_copy.product('Conditional full primer 2.1 copy')
    forward_copy = PrimerExtension(
        daughter, Construct([Segment('Kit-family PCR Primer 1.1', PCR_FORWARD, inferred=True)]),
        len(ADAPTER_LONG),
        'A complete copy of the opposite long arm creates the 33-base contact for primer 1.1.',
    )
    full_copy = forward_copy.product('Conditional RRBS PCR strand with both primer-derived regions')
    copied_state = BisulfiteState('copied', adapters=True, debris=True)
    preparative_volume = g.input(
        'preparative_pcr_volume', '25 µL per preparative tube, eight separate reactions',
        K.CONDITION, source=prep_source,
    )
    g.declare_reviewed_scope((preparative_volume.id,), prep_source)
    amplified_tubes = []
    for tube, aliquot in enumerate(aliquots, start=1):
        reaction = 'pcr' if tube == 1 else f'pcr_tube_{tube}'
        amplified = g.product(f'amplified_tube_{tube}', f'Copied RRBS library in tube {tube}',
                              K.MOLECULAR, state=copied_state, chemical_state=full_copy)
        g.react(reaction, f'Preparative PCR tube {tube} copies U-derived sequence as T', S.PCR,
                ((aliquot, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (pcr, R.CONDITION), (selected_cycles, R.CONDITION), (preparative_volume, R.CONDITION),
                 (pcr_enzyme, R.CATALYST),
                 (pcr_nt, R.STRUCTURAL), (pcr_buffer, R.CONDITION)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    aliquot.state, reason='Each preparative tube receives selected converted material from the production stock. '
                                          'Historical kit-family primers provide a comparison. The actual protected adapter '
                                          'configuration, occupied contacts and first product remain open.'),
                source=prep_source)
        g.declare_reviewed_scope((reaction,), prep_source)
        amplified_tubes.append(amplified)
    retained_view = replace(amplified_tubes[0].state,
                            pooled_tubes=tuple(product.id for product in amplified_tubes))
    amplified = g.product('amplified', 'Combined preparative PCR products of one selected size fraction',
                          K.MOLECULAR, state=retained_view,
                          chemical_state=amplified_tubes[0].chemical_state, inferred=True, source=prep_source)
    g.react('pool_preparative_pcr', 'INFERRED — collect the eight preparative PCR products for purification',
            S.POOL, tuple((product, R.TEMPLATE) for product in amplified_tubes), (amplified,),
            changes_molecule=False, source=prep_source,
            reason='The defining source describes preparative PCR and subsequent purification. '
                   'Gu et al. 2009, Bisulfite Conversion and Scaling, describes eight products combined '
                   'before cleanup in the later related RRBS protocol. Its pooling order is a comparison.')
    g.declare_reviewed_scope(('allocate_preparative_pcr', 'pool_preparative_pcr'), prep_source)
    g.annotate(DetailView(
        'pcr', 'INFERRED — primer 2.1 on a retained methylated adapter junction',
        reverse_copy.statement + ' The representative genomic U lies outside the contact.',
        reverse_copy.rows(),
    ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — primer 1.1 on the conditional full PCR copy',
        forward_copy.statement + ' The continuous daughter follows from the same reference '
        'template. The study stock and native copy extent remain unassigned.',
        forward_copy.rows(),
    ))
    read1_landing = sp.locate(full_copy, GENOME_ANALYZER_REFERENCE_PRIMER)
    if read1_landing is None or 'Converted native 5′ MspI boundary' not in read1_landing.reads_from:
        raise ValueError('The Genome Analyzer reference primer must start at the copied MspI boundary')
    purified = cleanup(g, 'pcr_cleanup', 'QIAquick purification of PCR products', amplified, replace(amplified.state, debris=False))
    final_gel = g.input('final_nusieve_gel', '4% NuSieve 3:1 agarose preparative gel', K.SELECTION)
    resolved = g.product('final_resolved_library', 'Amplified RRBS DNA separated on the preparative gel',
                         K.MOLECULAR, state=purified.state, chemical_state=purified.chemical_state)
    g.react('run_final_preparative_gel', 'Resolve the purified PCR products on preparative agarose',
            S.GENERIC, ((purified, R.TEMPLATE), (final_gel, R.SELECTION)), (resolved,),
            changes_molecule=False, source='Published Online Methods, MspI RRBS library construction')
    g.declare_reviewed_scope((final_gel.id, 'run_final_preparative_gel'), g.authority)
    dye=g.input('sybr_green','Actual source SYBR-green stain for final selected agarose gel; amount/carryover unassigned',K.MOLECULAR)
    stained=g.product('stained_library','Source PCR products in SYBR-green-stained gel; dye carryover unquantified',K.MOLECULAR,state=replace(resolved.state, debris=True), chemical_state=resolved.chemical_state)
    g.react('stain_final_gel','Source SYBR-green staining before band excision/recovery',S.BINDING,((resolved,R.TEMPLATE),(dye,R.STRUCTURAL)),(stained,),changes_molecule=False)
    observed = g.product('final_observed_gel', 'SYBR-green-stained library gel with size windows located',
                         K.MOLECULAR, state=stained.state, chemical_state=stained.chemical_state)
    band_location = g.product('final_band_location', 'Location of the selected size window on the stained gel',
                              K.CONDITION)
    g.react('locate_final_size_window', 'Locate the selected size interval in the stained gel',
            S.GENERIC, ((stained, R.TEMPLATE),), (observed, band_location),
            changes_molecule=False, source=fraction_source)
    g.declare_reviewed_scope(('locate_final_size_window',), fraction_source)
    gel_slice = g.product('final_gel_slice', 'Excised slice from one reported size class',
                          K.MOLECULAR, state=stained.state, chemical_state=stained.chemical_state)
    rest_of_gel = g.product('other_final_gel', 'Gel outside the selected slice', K.WASTE)
    bands = g.input('final_bands', 'One of the separately excised 130–210 bp or 210–310 bp windows',
                    K.SELECTION, source='Published Online Methods, MspI RRBS library construction')
    g.react('excise_final_gel_slice', 'Excise one size window and recover it separately', S.SELECTION,
            ((observed, R.TEMPLATE), (bands, R.SELECTION), (band_location, R.CONDITION)),
            (gel_slice, rest_of_gel),
            changes_molecule=False, source='Published Online Methods, MspI RRBS library construction')
    g.discard(rest_of_gel, 'Gel outside the represented lane and excision window. The other study size class has its own recovery.')
    g.annotate(DetailView(
        'excise_final_gel_slice', 'RRBS size windows apply to the adapter-bearing library',
        'The initial MspI fragment windows are 40–120 bp and 120–220 bp. The final gel '
        'selects 130–210 bp or 210–310 bp after ligation and PCR. These are size-selection '
        'windows on different materials. They do not measure an exact adapter length.',
        stained.state))
    library = cleanup(g, 'final', 'Recover library DNA from the excised slice with QIAquick',
                      gel_slice, FINAL_LIBRARY, library=True)
    g.annotate(DetailView(
        'final', 'INFERRED — reference duplex carried into the recovered size class',
        'The two successive primer copies establish the depicted adapter-arm order. '
        f'The Genome Analyzer comparator primer has a full {len(GENOME_ANALYZER_REFERENCE_PRIMER.seq)}-base '
        'contact and starts reading the adjacent genomic flank. The library gel selects the '
        'study size class. Actual historical adapter stock and instrument primer remain open.',
        Scene.duplex(list(library.chemical_state),
                     label='INFERRED — full legacy-primer reference duplex'),
    ))
    acquisition_source = "Study sample GSM278888; matched SRA experiment SRX000295"
    analyzer = g.input('genome_analyzer', 'Illumina Genome Analyzer for the selected MEF runs',
                       K.CONDITION, source=acquisition_source)
    submitted = g.product('submitted_library', 'Selected MEF library at single-end acquisition',
                          K.LIBRARY, state=library.state, chemical_state=library.chemical_state)
    g.react('submit_library', 'Send the recovered library to Genome Analyzer acquisition',
            S.GENERIC, ((library, R.TEMPLATE), (analyzer, R.CONDITION)),
            (submitted,), changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope(('genome_analyzer', 'submit_library', 'submitted_library'),
                             acquisition_source)
    g.sequence(submitted, SequencingPlan(
        library=FINAL_LIBRARY, limitation=SEQUENCING_UNAVAILABLE +
        ' Supplementary Figure S1 describes 36-base reads from MspI fragment 5′ ends. '
        'Supplementary Table S2 uses that width for theoretical coverage. The analysis '
        'compares them to an MspI-derived reduced-representation reference for the selected '
        'fragment window. The mapped genomic strand does not identify a physical run primer.',
        read_lengths={'Read 1': 36}, acquired_roles=('Read 1',),
        deposited_reads=tuple(DepositedReadLayout(run, (('Read 1', 36),), MEF_ARCHIVE)
                              for run in MEF_RUNS),
        read_uses={'Read 1': 'include'}))
    g.declare_reviewed_scope(('dna','mspi','cut','digest','select_condition','select_dna','select_waste','select','repair','repair_buffer','ended','end_processing','end_cleanup_condition','end_cleanup_dna','end_cleanup_waste','end_cleanup','adapter','ligation_kit','ligated','ligate','ligation_cleanup_condition','ligation_cleanup_dna','ligation_cleanup_waste','ligation_cleanup','bisulfite','converted','conversion','forward','reverse','pcr_condition','amplified','pcr_cleanup_condition','pcr_cleanup_dna','pcr_cleanup_waste','pcr_cleanup','final_condition','final_dna','final_waste','final'), g.authority)
    g.declare_reviewed_scope(
        ('end_extract_condition', 'end_extract_dna', 'end_extract_waste', 'end_extract'),
        'Published RRBS library preparation; associated manuscript PMC2896277 Methods line 116')
    g.declare_reviewed_scope(('epitect_bind_condition', 'epitect_bind_dna', 'epitect_bind_waste',
                              'epitect_bind', 'epitect_bd', 'epitect_bd_incubation',
                              'epitect_desulfonated', 'epitect_desulfonate',
                              'epitect_wash_condition', 'epitect_wash',
                              'epitect_elute_condition', 'epitect_elute_dna', 'epitect_elute_waste',
                              'epitect_elute'), EPITECT_SOURCE + "; Meissner et al. final Online Methods")
    g.declare_reviewed_scope(
        ('digest_extract_condition', 'digest_extract', 'digest_precipitate_condition', 'digest_precipitate',
         'slice_extract_condition', 'slice_extract', 'slice_precipitate_condition', 'slice_precipitate'),
        'Meissner et al., final Online Methods, MspI RRBS library construction')
    g.declare_reviewed_scope(('final_gel_slice', 'other_final_gel', 'final_bands',
                              'excise_final_gel_slice'), g.authority)
    g.declare_reviewed_scope(ADDITIONAL_SOURCE_INVENTORY,g.authority)
    g.add_source_item(SourceItem(
        'historical_adapter_revision', 'Exact historical kit applicability',
        'Published Online Methods name the historical Illumina family. The period guide '
        'supports a compatible methylated donor geometry. The February 2009 Illumina catalogue '
        'lists the genomic adapter mix and primers 1.1 and 2.1 in the full FC-102-1001 kit '
        'and the oligo-only FC-102-1003 kit. Those names do not distinguish the source stock '
        'revision or establish native ligation junctions.'))
    g.add_source_item(SourceItem(
        'native_preparative_pcr', 'Native preparative PCR primer occupancy',
        'The study distinguishes analytical PfuTurbo Cx cycle selection from production '
        'PCR. Kit-family comparison gives two conditional contacts on a candidate product. '
        'Actual primer stock and complete converted template contacts remain open.'))
    g.add_source_item(SourceItem(
        'native_ga_run_priming', 'Native Genome Analyzer run primer and acquisition geometry',
        'The final Online Methods describe 36-base MspI reference ends and sequence the '
        'C-poor strand. GEO supports single-end deposition. The vendor primer comparison '
        'does not establish native loading.'))
    return g

ADDITIONAL_SOURCE_INVENTORY=('repair_nucleotides','ligation_catalysts','bisulfite_reactive','pcr_catalysts','pcr_nucleotides','sybr_green','stain_final_gel')
