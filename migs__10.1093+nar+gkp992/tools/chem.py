"""Source-owned MiGS capture and historical kit workflow."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, complement_segments, panel, oligo, revcomp
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, SourceClaim, SourceDiscrepancy, InputRole as R, MaterialKind as K, StepKind as S, SequencingPlan, SourceItem, SourceCoverage, Terminal, Disposition
from protocol_model import role, molecule
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1
import seqprimers as sp

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('species_' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, x, state, *, library=False, label=None):
    condition = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident + '_dna', 'recovered DNA', K.LIBRARY if library else K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically removed fractions', K.WASTE)
    g.react(ident, label or source, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source-described physical separation; no complete-purity assumption.')
    return out

def selected_stock(g,ident,stock,label,*,kind=None,title=None):
    selected=g.product(ident+'_selected',label,kind or stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    remaining=g.product(ident+'_remaining','Untransferred stock, if any; source amount/fate unassigned',stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    g.react(ident,title or label,S.SPLIT,((stock,R.TEMPLATE),),(selected,remaining))
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Source selection does not establish total stock or fate/amount of any remainder.'))
    return selected

def qc_stock(g,ident,stock,label,title=None):
    measured=g.product(ident+'_qc',label,K.QC,state=stock.state)
    remaining=g.product(ident+'_remaining','Remaining actual source stock after QC aliquot',stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    g.react(ident,title or label,S.SPLIT,((stock,R.TEMPLATE),),(measured,remaining))
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Actual source assay aliquot; quantity unassigned, not sequencing material.'))
    return remaining

def render_page():
    from protocol_views import SequencingReadout, assemble_page
    from page import head,info
    from chemdraw import MolecularState,Workflow,workflow_from_protocol_graph,workflow_panel
    import html
    g=protocol_graph().require_publishable()
    start = g.materials['capture_dna_aliquot_selected'].state
    route = Workflow(MolecularState('Fragmented HCT116 genomic DNA', tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('captured', 'MBD2 affinity retains methyl-CpG-enriched fragments',
         'Affinity changes which genomic fragments enter the library. Individual methylation positions vary.'),
        ('elution_cleanup_dna', 'The captured DNA is released and recovered',
         'The genomic fragments proceed to library preparation. Independently co-recovered blocking DNA remains possible.'),
        ('blunt_library_input', 'INFERRED — end repair creates blunt phosphorylated termini',
         'The ChIP-Seq kit supplies the representative end geometry.'),
        ('tailed_library_input', 'INFERRED — both fragment ends gain a 3′ dA',
         'The opposing dA overhangs prepare the fragment for dT adapter attachment.'),
        ('adapter_ligated', 'INFERRED — the kit adapter attaches at the fragment end',
         'The matched adapter stock supports the local ligated junction.'),
        ('selected_gel_band', 'INFERRED — the gel retains a fraction of adapter-bearing DNA',
         'The kit guide places size selection before the library PCR.'),
        ('submitted_library', 'INFERRED — PCR yields two-ended libraries for sequencing',
         'Primers 1.1 and 2.1 complete the P5 and P7 ends. Fragment enrichment is retained across the HCT116 lanes.'),
    ):
        route.react(title, g.materials[key].state.rows(), name=title, note=caption)
    readout = SequencingReadout(
        'submitted_library',
        caption='INFERRED — standard ChIP-Seq kit library with the Genomic DNA Sequencing Primer',
        note='Read 1 reads 36 bases of an MBD-enriched genomic fragment from the P5-side adapter. '
             + SEQUENCING_ENDING)
    return assemble_page(g, (head(TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>'+html.escape(TITLE)+'</h1>',
        '<p><a href="'+NOTES+'">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(SOURCE),'<p>'+SUMMARY+'</p>',
        info(CAVEAT),
        AnnotationSlot.INTRO,
        '<h2>From MBD2 capture to the GAII library</h2>', workflow_panel(route),
        '<details><summary>Full HCT116 capture and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g,'submitted_library')),
        '</details>',
        '<details><summary>Kit PCR and sequencing-primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        readout.render_library(g),
        info('SRA experiment <a href="https://www.ncbi.nlm.nih.gov/sra/SRX012945">SRX012945</a> '
             'identifies HCT116 MBD isolation and stores one fixed 36-base read per spot in '
             'SRR030224 and SRR030225. The original XML identifies an Illumina Genome Analyzer.'),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '</main>'), collapse_detail_views=True)

def selftest():
    from checks import Check
    g = protocol_graph(); page = render_page()
    c = Check()
    c('Reviewed source holds are accounted for', g.publication_problems(), [])
    c('Finished page advertises completion', 'data-protocol-complete="true"' in page, True)
    c('Genomic capture receives physically washed conjugates',
      [port.material for port in g.steps['capture'].inputs if port.role is R.SELECTION],
      ['capture_bead_aliquot_selected'])
    c('Conjugate wash has a physical discard terminal',
      g.terminals['conjugate_wash_waste'].disposition, Disposition.DISCARD)
    for material in ('captured', 'released', 'elution_cleanup_dna', 'library'):
        state = g.materials[material].state
        blocker_rows = [strand for strand in state.strands.values()
                        if any(seg.name == BLOCKER.name for seg in strand.segs)]
        c(material + ' retains possible blocker as a separate molecular species',
          len(blocker_rows) == 1 and len(blocker_rows[0].segs) == 1)
    ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
    c('kit sequences are covered as inferred standard kit chemistry',
      g.source_coverage['kit_sequences'].target, 'kit_pcr')
    c('capture selected actual DNA stock','capture_dna_aliquot_selected' in ports('capture'),True)
    c('kit receives selected actual10ng contribution','kit_dna_aliquot_selected' in ports('kit_end_repair'),True)
    c('kit adapter mix is a physical ligation input','kit_adapter_mix' in ports('kit_ligation'),True)
    c('source fragment QC typed',g.materials['fragment_gel_qc_qc'].kind,K.QC)
    c('source library BioAnalyzer QC typed',g.materials['bioanalyzer_qc_qc'].kind,K.QC)
    c('historical kit guide covered by modeled steps',g.source_coverage['kit_guide'].target,'kit_end_repair')
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/HERE.parent.name/'nar_gkp992_PMC2811030.xml.txt','PublishedMethods44/48')
    if have(c,source,label='MiGS published source'):
        text=' '.join(source.path.read_text().split())
        c('literal published Tris unit retained','20 ml Tris (pH 8)' in text,True)
        c('parallel lysis buffer prints mM Tris','20 mM Tris (pH 8), 20 mM EDTA' in text,True)
        c('source actual10ng kit input','Ten nanograms of MBD-isolated DNA' in text,True)
        c('source uses the unmodified ChIP-Seq kit protocol',
          'ChIP-Seq Sample Prep Kit (Illumina) following manufacturer’s protocol' in text,True)
    c.report()

PAGE_FILE = 'migs.html'
TITLE = 'MiGS — MBD2 affinity isolation of methylated genomic fragments'
NOTES = '01_migs.html'
SOURCE = '<a href="https://doi.org/10.1093/nar/gkp992">Serre et al. (online 2009; issue 2010)</a>; published PMC2811030 Materials and Methods and gkp992_1.pdf.'
SUMMARY = 'Sonicated genomic DNA is captured by His-MBD2 domain on anti-His/protein-G beads, washed and released by SDS/Proteinase K, then prepared with the original Illumina ChIP-Seq kit for GAII 36 bp reads.'
CAVEAT = 'INFERRED — the study states only that it followed the Illumina ChIP-Seq Sample Prep Kit protocol. The kit guide (11257047 Rev. A) supplies end repair, A-tailing, ligation, size selection and PCR, and the vendor oligo document supplies the adapter, PCR primers and Genomic DNA Sequencing Primer. The study kit revision and lot are not stated. Supplemental bisulfite-validation primers serve a separate assay. Possible blocking-vector DNA carryover is retained separately through release and DNA recovery; its recovery and eventual kit/read contribution are unassigned. Captured-fragment enrichment is measured over genomic fragments.'
BLOCKER = role('possible pCR4-TOPO blocking DNA; recovery and eventual kit fate unassigned')
FINAL_LIBRARY = Construct((role('unassembled original ChIP-Seq kit end'), role('MBD-enriched genomic sequence; ordinary DNA letters'), role('opposite source kit end')), name='MiGS GAII library roles')
FINAL_CAPTION = 'Representative source-positive genomic library roles; this panel does not establish removal of blocking DNA or exclude blocker-derived material. No other Illumina library recipe or validation primer is imported.'
SEQ_PRIMERS = ()
SEQUENCING_UNAVAILABLE = ('GAII 36 bp single reads. INFERRED — adapter, PCR primers and Read 1 primer follow the '
                          'standard Illumina ChIP-Seq kit oligos; the study reports no sample index.')
SEQUENCING_ENDING = 'Unique Bowtie alignments to human build 36.1 are retained. Reads with identical genomic coordinates and orientation are counted once. Enrichment is interpreted over genomic fragments and windows. This deduplication uses mapping coordinates without a declared UMI, and a read C does not directly call methylation.'
READ_SPECS = (sp.read_spec('Read 1', 36, 'genomic sequence from MBD-enriched fragments', 'include'),)
LEGACY_OLIGOS = (
    'Illumina Adapter Sequences 1000000002694 v00, p. 29; '
    '1000521/1000537/1000538 matching part numbers in Genomic DNA Sample Prep Oligo Only kit inventory'
)
GENOMIC_PRIMER_2 = 'CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT'
GENOMIC_ADAPTER_P = 'GATCGGAAGAGC' + P7_RC[3:]

KIT_SOURCE = ('Illumina Preparing Samples for ChIP Sequencing of DNA, '
              'document 11257047 Rev. A (2007), pp. 5–13.')
KIT_SCOPE = (
    'repair_enzyme', 'repair_nucleotides', 'repair_buffer', 'kit_end_repair',
    'repair_cleanup_condition', 'repair_cleanup',
    'tail_enzyme', 'tail_datp', 'kit_tail_buffer', 'kit_a_tail', 'tail_cleanup_condition', 'tail_cleanup',
    'kit_adapter_mix', 'kit_ligase', 'kit_ligation_buffer', 'kit_ligation',
    'ligation_cleanup_condition', 'ligation_cleanup', 'gel_selection_condition', 'gel_selection', 'gel_recovery_condition', 'gel_recovery',
    'kit_pcr_primer_1', 'kit_pcr_primer_2', 'kit_pcr_enzyme', 'kit_pcr_nucleotides', 'kit_pcr_buffer',
    'kit_pcr', 'pcr_cleanup_condition', 'pcr_cleanup',
)


def genomic_adapter_view(*, joined_insert=None):
    """Matched legacy Y adapter and one possible dA-to-adapter junction."""
    donor_core = Segment('phosphorylated adapter stem', GENOMIC_ADAPTER_P[:12])
    donor_arm = Segment('adapter unpaired arm', GENOMIC_ADAPTER_P[12:])
    partner_arm = Segment('opposite adapter unpaired arm', TRUSEQ_READ1[:-13])
    partner_core = Segment('opposite adapter stem', TRUSEQ_READ1[-13:-1])
    dt = Segment('adapter 3′ dT', TRUSEQ_READ1[-1:])
    joined = joined_insert is not None
    ends = []
    if joined:
        ends = [joined_insert,
                Segment('ligated fragment dA', 'A', inferred=True)]
    scene = Scene()
    scene.strand('adapter donor', [*ends, donor_core, donor_arm],
                 mod5='' if joined else 'phosphate',
                 label='INFERRED — one sealed fragment end' if joined else 'Phosphorylated adapter strand')
    scene.anneal('adapter partner', [partner_arm, partner_core, dt], to='adapter donor',
                 pair=(partner_core.name, donor_core.name), unpaired=(partner_arm.name,))
    if joined:
        scene.junction('adapter donor', ends[-1].name, donor_core.name)
        scene.anneal('opposite genomic strand', complement_segments([ends[0]]),
                     to='adapter donor', pair=(ends[0].name + "'", ends[0].name))
        scene.note('adapter donor', 'This local seal retains the genomic duplex. '
                   'The opposite bond and full PCR precursor remain unresolved.')
        scene.strand('possible independent carryover', [BLOCKER])
    else:
        scene.ligation_end('adapter partner', dt.name, kind='cohesive', polarity='3-prime')
    return scene


def historical_kit(g, recovered):

    repair_enzyme = g.input('repair_enzyme', 'End repair T4 DNA polymerase, Klenow and T4 PNK', K.CATALYST)
    repair_nt = g.input('repair_nucleotides', 'Kit dNTP mix', K.MOLECULAR)
    repair_buffer = g.input('repair_buffer', 'Reference T4 DNA Ligase Buffer with 10 mM ATP',
                            K.CONDITION, source=KIT_SOURCE)
    body = Construct((Segment('genomic fragment', 'XXXX', placeholder=True),))
    repair_view = Scene.duplex(list(body), label='Representative blunt repaired duplex')
    repair_view.strands['top'].mod5 = 'p'
    repair_view.strands['bottom'].mod5 = 'p'
    blunt = g.product('blunt_library_input', 'blunt phosphorylated DNA fragments',
                      K.MOLECULAR,state=repair_view)
    g.react('kit_end_repair', 'Fill or trim overhangs and phosphorylate the blunt ends', S.END_REPAIR,
            ((recovered, R.TEMPLATE), (repair_enzyme, R.CATALYST), (repair_nt, R.STRUCTURAL), (repair_buffer, R.CONDITION)),
            (blunt,), source=KIT_SOURCE)
    ready = cleanup(g, 'repair_cleanup', 'QIAquick after end repair', blunt, blunt.state)

    tail_enzyme = g.input('tail_enzyme', 'Klenow exo-minus fragment', K.CATALYST)
    datp = g.input('tail_datp', 'Kit dATP', K.MOLECULAR)
    tail_buffer = g.input('kit_tail_buffer', 'Reference Klenow Buffer', K.CONDITION, source=KIT_SOURCE)
    tailed = g.product('tailed_library_input', 'A-tailed genomic fragments', K.MOLECULAR,
                       state=dA_tailed_scene(EndPreparedDuplex(body)))
    g.react('kit_a_tail', 'Add terminal 3′ dA', S.TAILING,
            ((ready, R.TEMPLATE), (tail_enzyme, R.CATALYST), (datp, R.STRUCTURAL), (tail_buffer, R.CONDITION)),
            (tailed,), source=KIT_SOURCE)
    ready = cleanup(g, 'tail_cleanup', 'MinElute after A-tailing', tailed, tailed.state)

    adapter_state = genomic_adapter_view()
    geometry = AdapterLigationGeometry.known(
        'cohesive', adapter_state, ready.state,
        statement='The ChIP guide names part 1000521. The legacy Genomic DNA kit lists '
                  'the same part and its published pair forms a 3′ dT overhang.')
    adapters = g.input('kit_adapter_mix', 'Illumina Adapter Oligo Mix 1000521', K.ADAPTER,
                       state=adapter_state, source=LEGACY_OLIGOS)
    ligase = g.input('kit_ligase', 'Illumina DNA Ligase', K.CATALYST)
    ligation_buffer = g.input('kit_ligation_buffer', 'Reference Illumina DNA Ligase Buffer',
                              K.CONDITION, source=KIT_SOURCE)
    ligated = g.product('adapter_ligated', 'representative adapter-modified fragment', K.MOLECULAR,
                        state=genomic_adapter_view(joined_insert=ready.state.strands['top'].segs[0]), inferred=True)
    g.react('kit_ligation', 'Ligate the 3′ dT-overhang adapters to 3′ dA-tailed DNA', S.LIGATION,
            ((ready, R.TEMPLATE), (adapters, R.STRUCTURAL), (ligase, R.CATALYST), (ligation_buffer, R.CONDITION)),
            (ligated,), geometry=geometry, source=KIT_SOURCE)
    ready = cleanup(g, 'ligation_cleanup', 'MinElute after ligation', ligated, ligated.state)
    gel = g.input('gel_selection_condition', 'Rev. A preparative agarose size selection',
                  K.SELECTION, source=KIT_SOURCE)
    band = g.product('selected_gel_band', 'Excised gel containing selected adapter-ligated DNA',
                     K.MOLECULAR, state=ready.state)
    rest = g.product('unselected_gel', 'Gel outside the excised interval', K.WASTE)
    g.react('gel_selection', 'INFERRED — excise the selected adapter-ligated DNA band',
            S.SELECTION, ((ready, R.TEMPLATE), (gel, R.SELECTION)), (band, rest),
            source=KIT_SOURCE,
            reason='Rev. A recommends 200 ± 25 bp for the entire fragment. '
                   'The study reports an insert-size distribution rather than its cut limits.')
    g.discard(rest, 'Gel regions outside the preparative band.')
    ready = cleanup(g, 'gel_recovery', 'INFERRED — recover the excised DNA by QIAquick gel extraction',
                    band, band.state)

    primer_1 = g.input('kit_pcr_primer_1', 'Illumina PCR Primer 1.1, part 1000537', K.OLIGO,
                       state=Construct((Segment('genomic PCR primer 1.1', TRUSEQ_P5_FULL),)),source=LEGACY_OLIGOS)
    primer_2 = g.input('kit_pcr_primer_2', 'Illumina PCR Primer 2.1, part 1000538', K.OLIGO,
                       state=Construct((Segment('genomic PCR primer 2.1', GENOMIC_PRIMER_2),)),source=LEGACY_OLIGOS)
    phusion = g.input('kit_pcr_enzyme', 'Kit Phusion polymerase; Rev. A specifies 18 cycles', K.CATALYST)
    pcr_nt = g.input('kit_pcr_nucleotides', 'Kit dNTP mix for PCR', K.MOLECULAR)
    pcr_buffer = g.input('kit_pcr_buffer', 'Separate Phusion PCR buffer in the Rev. A reference',
                         K.CONDITION, source=KIT_SOURCE, inferred=True)
    donor = ready.state.strands['adapter donor'].segs
    left = Segment('Opposite adapter partner joined at the 5′ end', TRUSEQ_READ1, inferred=True)
    genomic = donor[0]
    template = Construct([left, genomic, *donor[1:]], name='Selected denatured genomic library strand')
    first = PrimerExtension(template, primer_2.state, len(GENOMIC_PRIMER_2),
                            'Primer 2.1 pairs across the local donor junction and insert-derived dA '
                            'on the selected double-ligated product.')
    first_copy = first.product('Conditional 2.1-initiated strand')
    second = PrimerExtension(first_copy, primer_1.state, len(TRUSEQ_READ1),
                             'Primer 1.1 extends on a complete first copy across the complementary '
                             'interval supplied by the opposite adapter partner.')
    product = second.product('Conditional complete legacy amplicon strand')
    amplified_state = Scene.duplex(list(product), label=product.name)
    amplified_state.strand('possible independent blocker carryover', [BLOCKER])
    amplified_state.blank('possible independent blocker carryover')
    amplified_state.strand('unassigned PCR components',
                           [role('Unused primers and other amplification components before workup')])
    amplified = g.product('library', 'MiGS library after kit enrichment PCR', K.LIBRARY,
                          state=amplified_state, inferred=True)
    g.react('kit_pcr', 'Enrich adapter-modified fragments by Phusion PCR', S.PCR,
            ((ready, R.TEMPLATE), (primer_1, R.STRUCTURAL), (primer_2, R.STRUCTURAL),
             (phusion, R.CATALYST), (pcr_nt, R.STRUCTURAL), (pcr_buffer, R.CONDITION)),
            (amplified,),
            geometry=StrandPCRGeometry(
                ready.state, (PCRStrandContact(
                    'adapter donor', primer_2.id, primer_2.state, len(GENOMIC_PRIMER_2),
                ),),
                'The legacy Rev. A Primer 2.1 matches the source-qualified donor/insert junction '
                'on a retained candidate. Primer 1.1 uses a conditional complete daughter. '
                'Native occupancy, the full opposite end and the loaded sequencing primer remain open.',
            ),
            source=KIT_SOURCE)
    read_primer = Construct([Segment('Legacy Genomic DNA Sequencing Primer', TRUSEQ_READ1,
                                     inferred=True)])
    read = PrimerExtension(first_copy, read_primer, len(TRUSEQ_READ1),
                           'The vendor Genomic DNA Sequencing Primer starts adjacent to the '
                           'unknown genomic insert on the selected amplified product.')
    for title, extension in (('primer 1.1 after complete copying', second),
                             ('Genomic DNA Sequencing Primer on the selected product', read)):
        g.annotate(DetailView('kit_pcr', 'INFERRED — ' + title, extension.statement,
                              extension.rows()))
    g.annotate(DetailView('kit_pcr', 'INFERRED — conditional legacy amplicon',
                          'The paired example assumes complete two-end ligation and extension. '
                          'Native fragment ends and the GAII primer actually used remain open.',
                          amplified.state))
    recovered_view = Scene.duplex(list(product), label='Conditional amplicon in the MinElute eluate')
    recovered_view.strand('possible independent co-recovered blocker', [BLOCKER])
    recovered_view.blank('possible independent co-recovered blocker')
    return cleanup(g, 'pcr_cleanup', 'INFERRED — MinElute after kit PCR; recover the EB eluate',
                   amplified, recovered_view, library=True)


def protocol_graph():
    g = ProtocolGraph(TITLE, representation='published_instance', authority='Serre et al. published PMC2811030 Materials and Methods38–52; supplement branch classification')
    dna = g.input('dna', 'HCT116 genomic DNA after source Proteinase K/phenol/chloroform/ethanol extraction', K.MOLECULAR, state=molecule('genomic DNA', (role('genomic DNA with heterogeneous methyl-CpG pattern'),)), primary=True)
    sonic = g.input('sonication', 'source sonication in BW buffer to approximately 150–600 bp', K.CONDITION)
    fragmented = g.product('fragmented', 'sonicated genomic fragments and reaction components', K.MOLECULAR, state=mixture(('genomic DNA', (role('sonicated genomic DNA'),)), ('buffer components', (role('independent sonication-buffer components'),))))
    g.react('shear', 'Sonicate genomic DNA', S.FRAGMENTATION, ((dna, R.TEMPLATE), (sonic, R.CONDITION)), (fragmented,))
    fragmented=qc_stock(g,'fragment_gel_qc',fragmented,'Source1percentagarose fragment-size QC; actual assay aliquot unassigned',
                       'Check fragment sizes on an agarose gel')
    clean = cleanup(g, 'fragment_cleanup', 'QIAquick cleanup, source excludes fragments smaller than 100 bp; 5 µg per capture', fragmented, mixture(('genomic DNA', fragmented.state.strands['species_0'].segs)),
                    label='Remove short fragments on a QIAquick column')
    clean=selected_stock(g,'capture_dna_aliquot',clean,'Source5µg purified genomicDNA selected per capture; transfer volume unassigned',
                      title='Take the genomic DNA for one capture')
    beads = g.input('protein_g_beads', '41.7 µl/ml protein G magnetic bead slurry', K.SELECTION)
    antibody = g.input('antibody', '10 µg/ml anti-His RGS antibody', K.SELECTION)
    mbd = g.input('mbd', '160 nM purified His-tagged MBD2 methyl-CpG-binding domain; COMPARE-MS reagent provenance', K.SELECTION)
    blocker = g.input('blocker', '1 µg/ml self-ligated pCR4-TOPO blocking DNA', K.MOLECULAR, state=molecule('blocking vector DNA', (role('self-ligated pCR4-TOPO; not a genomic insert or index'),)))
    conjugation = g.input('conjugation_condition', 'BW buffer, overnight rotation at 4C', K.CONDITION)
    conjugates = g.product('conjugates', 'source antibody/proteinG/MBD bead preparation with blocker', K.MOLECULAR)
    g.react('prepare_capture', 'Prepare the source MBD-domain bead affinity reagent', S.BINDING, ((blocker, R.TEMPLATE), (beads, R.SELECTION), (antibody, R.SELECTION), (mbd, R.SELECTION), (conjugation, R.CONDITION)), (conjugates,), changes_molecule=False)
    conjugate_wash = g.input('conjugate_wash_condition', 'Wash conjugates with one volume cold 1x BW buffer; resuspend in one volume fresh 1x BW buffer', K.CONDITION)
    washed_conjugates = g.product('washed_conjugates', 'Physical washed/resuspended MBD-conjugate stock; residual blocker unquantified', K.MOLECULAR)
    conjugate_waste = g.product('conjugate_wash_waste', 'physically removed conjugate wash; reagent/blocker partition unquantified', K.WASTE)
    g.react('conjugate_wash', 'Wash and resuspend bead conjugates before genomic capture', S.CLEANUP,
            ((conjugates, R.TEMPLATE), (conjugate_wash, R.CONDITION)), (washed_conjugates, conjugate_waste))
    g.discard(conjugate_waste, 'Source physical conjugate wash before DNA addition; no complete blocker removal or quantitative partition asserted.')
    washed_conjugates=selected_stock(g,'capture_bead_aliquot',washed_conjugates,'Source5ml physically washed/resuspended conjugate mixture per capture; source stock total unassigned',kind=K.SELECTION,
                                    title='Take the conjugate mixture for one capture')
    capture_condition = g.input('capture_condition', '5 ml source conjugates per 5 µg fragmented DNA; overnight rotation at 4 °C', K.CONDITION)
    capture_view = mixture(
        ('retained genomic DNA', clean.state.strands['species_0'].segs),
        ('possible blocking DNA carryover', (BLOCKER,)),
        ('source reagent species', (role('independent reagent-associated material; no complete-purity claim'),)),
    )
    capture_view.note('species_0', 'The recovered sonicated input supplies this class. '
                      'Affinity selection changes representation in the fraction without fixing a methylation pattern.')
    captured = g.product('captured', 'bead-retained enriched DNA population', K.MOLECULAR,
                         state=capture_view)
    flowthrough = g.product('flowthrough', 'Material outside the retained capture complex', K.WASTE)
    g.react('capture', 'Capture sheared genomic DNA by MBD affinity', S.AFFINITY_CAPTURE,
            ((clean, R.TEMPLATE), (washed_conjugates, R.SELECTION), (capture_condition, R.CONDITION)),
            (captured, flowthrough))
    g.discard(flowthrough, 'Physical capture reject; methylation status is unassigned.')
    wash = g.input('capture_bw', 'Five washes, each with one volume of 1× BW buffer', K.CONDITION)
    washed_capture = g.product('washed_capture', 'Washed bead-retained capture complex',
                               K.MOLECULAR, state=captured.state)
    wash_waste = g.product('capture_wash_waste', 'Removed BW wash fractions', K.WASTE)
    g.react('wash_captured_dna', 'Wash the captured DNA before SDS and proteinase K treatment',
            S.CLEANUP, ((captured, R.TEMPLATE), (wash, R.CONDITION)), (washed_capture, wash_waste))
    g.discard(wash_waste, 'Removed wash fractions; exact composition remains open.')
    pk = g.input('elution', 'SDS/Proteinase K buffer, 60C 2h; printed “20 ml Tris (pH8)” remains unresolved', K.CATALYST)
    released = g.product('released', 'eluted DNA and digestion/reagent products', K.MOLECULAR, state=mixture(('DNA', (role('MBD-enriched genomic DNA'),)), ('possible blocking DNA carryover', (BLOCKER,)), ('reagent debris', (role('Proteinase K digestion products and SDS; present until workup'),))))
    g.react('elute', 'SDS/Proteinase K release without treating digestion as purification', S.DEPROTEINIZATION, ((washed_capture, R.TEMPLATE), (pk, R.CATALYST)), (released,))
    g.annotate(SourceDiscrepancy(
        'elute', 'Elution buffer Tris unit',
        (SourceClaim('MiGS Methods, MBD isolation (PMC2811030)',
                     'Elution Buffer [20 ml Tris (pH 8), 10 mM EDTA, 0.5% SDS and 500 µg/ml Proteinase K]'),
         SourceClaim('MiGS Methods, genomic DNA extraction (PMC2811030)',
                     'cell lysis buffer [20 mM Tris (pH 8), 20 mM EDTA, 2% SDS and 0.5 mg/ml Proteinase K]')),
        'The model keeps the printed buffer text and uses no Tris amount in any molecular claim.',
        'Every other component of the elution buffer is a concentration, and the parallel lysis '
        'buffer in the same Methods prints 20 mM Tris.',
        'A 20 mM Tris concentration is the likely intended value but is not stated by the source.'))
    aqueous = cleanup(g, 'aqueous_recovery', 'Recover the aqueous phase after phenol/chloroform extraction',
                      released, mixture(('aqueous DNA', (role('MBD-enriched genomic DNA'),)),
                                        ('possible co-recovered blocking DNA', (BLOCKER,))))
    isolated = cleanup(g, 'elution_cleanup', 'Precipitate extracted DNA with isopropanol and resuspend in 45 µL water',
                       aqueous, aqueous.state, label='Precipitate and resuspend the extracted DNA')
    isolated=selected_stock(g,'kit_dna_aliquot',isolated,'Source10ng from45µl recovered DNA stock; transfer volume unassigned',
                          title='Take the captured DNA for library preparation')
    library = historical_kit(g, isolated)
    sizing_source = 'Published MiGS Methods, library preparation and sequencing, line 48'
    sizing_aliquot = g.product('bioanalyzer_qc_qc', 'BioAnalyzer sizing aliquot',
                              K.QC, state=library.state, source=sizing_source)
    remaining = g.product('bioanalyzer_qc_remaining', 'Production stock after sizing allocation',
                          library.kind, state=library.state, chemical_state=library.chemical_state)
    g.react('bioanalyzer_qc', 'Separate the sizing aliquot from the production library',
            S.SPLIT, ((library, R.TEMPLATE),), (sizing_aliquot, remaining),
            changes_molecule=False, source=sizing_source)
    library = remaining
    sizing_instrument = g.input('bioanalyzer_instrument', 'Agilent BioAnalyzer',
                                K.CONDITION, source=sizing_source)
    sized = g.product('bioanalyzer_profile', 'Measured insert distribution around 120 bp',
                      K.QC, source=sizing_source)
    g.react('measure_library_size', 'Measure the library insert-size distribution',
            S.GENERIC, ((sizing_aliquot, R.TEMPLATE),
                        (sizing_instrument, R.CONDITION)), (sized,),
            changes_molecule=False, source=sizing_source)
    g.mark_terminal(Terminal(sized.id, Disposition.QC, 'Separate analytical sizing result.'))
    g.declare_reviewed_scope((sizing_instrument.id, 'measure_library_size', sized.id), sizing_source)
    acquisition_source = 'Published MiGS Methods, library preparation and sequencing, lines 46–48'
    instrument = g.input('sequencing_ga2', 'Illumina Genome Analyzer II', K.CONDITION,
                         source=acquisition_source)
    lane_source = 'Published MiGS Results, PMC2811030 line 180, HCT116 two-lane acquisition'
    lanes = tuple(g.product(
        f'hct116_lane_{i}', f'Production library contribution to HCT116 lane {i}',
        K.LIBRARY, state=library.state, chemical_state=library.chemical_state)
        for i in (1, 2))
    g.react('allocate_hct116_lanes', 'Allocate the selected HCT116 library across the two reported lanes',
            S.SPLIT, ((library, R.TEMPLATE),), lanes, changes_molecule=False, source=lane_source)
    submitted = g.product('submitted_library', 'Selected HCT116 lane at GAII acquisition',
                          K.LIBRARY, state=lanes[0].state, chemical_state=lanes[0].chemical_state)
    second_lane = g.product('submitted_second_lane', 'Second HCT116 lane at GAII acquisition',
                            K.LIBRARY, state=lanes[1].state, chemical_state=lanes[1].chemical_state)
    g.react('submit_library', 'Submit the recovered library for GAII sequencing', S.GENERIC,
            ((lanes[0], R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.react('submit_second_lane', 'Submit the second HCT116 lane for GAII sequencing', S.GENERIC,
            ((lanes[1], R.TEMPLATE), (instrument, R.CONDITION)), (second_lane,),
            changes_molecule=False, source=lane_source)
    g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), acquisition_source)
    g.declare_reviewed_scope(('allocate_hct116_lanes', 'submit_second_lane', second_lane.id), lane_source)
    for step, lane_library in (('submit_library', submitted), ('submit_second_lane', second_lane)):
        acquired_reference = Construct(lane_library.state.strands["bottom"].segs,
                                       name="Retained complementary library strand")
        read_contact = PrimerExtension(
            acquired_reference,
            Construct([Segment("Legacy Genomic DNA Sequencing Primer", TRUSEQ_READ1, inferred=True)]),
            len(TRUSEQ_READ1),
            "The legacy sequencing oligo lands directly on the retained complementary strand "
            "and faces the genomic insert. The vendor reference has no sample-index segment. "
            "The study-selected GAII primer and indexing status remain unassigned.",
        )
        g.annotate(DetailView(step, "INFERRED — sequencing contact on the retained MiGS library",
                              read_contact.statement, read_contact.rows()))
    read_primer = sp.custom('Read 1', 'Genomic DNA Sequencing Primer', TRUSEQ_READ1, LEGACY_OLIGOS,
                            note='INFERRED — standard ChIP-Seq kit sequencing primer; study primer not stated.')
    for lane, accession in ((submitted, 'SRR030224'), (second_lane, 'SRR030225')):
        g.sequence(lane, SequencingPlan(
            library=Construct(lane.state.strands['top'].segs, name='MiGS GAII library'),
            primers=(read_primer,),
            limitation=SEQUENCING_UNAVAILABLE + ' The mapping analysis extends unique 36-base alignments '
                       'to 120 bases computationally. This describes assignment to genomic windows.',
            read_lengths={'Read 1': 36}, acquired_roles=('Read 1',),
            read_uses={'Read 1': 'include'},
            deposited_reads=(DepositedReadLayout(accession, (('Read 1', 36),),
                                                 'https://www.ncbi.nlm.nih.gov/sra/SRX012945'),)))
    g.declare_reviewed_scope(('dna','sonication','fragmented','shear','fragment_cleanup_condition','fragment_cleanup_dna','fragment_cleanup_waste','fragment_cleanup','protein_g_beads','antibody','mbd','blocker','conjugation_condition','conjugates','prepare_capture','conjugate_wash_condition','washed_conjugates','conjugate_wash_waste','conjugate_wash','capture_condition','captured','flowthrough','capture','capture_bw','wash_captured_dna','elution','released','elute','aqueous_recovery_condition','aqueous_recovery','elution_cleanup_condition','elution_cleanup_dna','elution_cleanup_waste','elution_cleanup','library'), g.authority)
    g.declare_reviewed_scope(ADDITIONAL_SOURCE_INVENTORY,g.authority)
    g.declare_reviewed_scope(KIT_SCOPE, KIT_SOURCE)
    g.add_source_item(SourceItem('kit_guide', 'Historical Illumina ChIP-Seq kit operations', KIT_SOURCE))
    g.cover_source_item(SourceCoverage('kit_guide', 'modelled', 'kit_end_repair'))
    g.add_source_item(SourceItem('kit_sequences', 'Study-specific library geometry and occupied primer sites',
                                 KIT_SOURCE + '; ' + LEGACY_OLIGOS))
    # 2026-12-21 review: Methods line 48 says the unmodified ChIP-Seq Sample Prep Kit protocol was
    # followed. Standard Illumina adapter, PCR primer and sequencing-primer chemistry needs no exact
    # revision (user decision 2026-12-20); the kit oligos are drawn as inferred.
    g.cover_source_item(SourceCoverage('kit_sequences', 'modelled', 'kit_pcr'))
    g.add_source_item(SourceItem('mbd_expression', 'Lee et al. 2005 MBD2-MBD protein expression (ref. 26)',
                                 'https://doi.org/10.1074/jbc.M505593200; PMC1989680'))
    g.cover_source_item(SourceCoverage(
        'mbd_expression', 'not applicable',
        reason='Cited for producing the His-tagged MBD2-MBD protein reagent. Protein expression and '
               'purification do not set any DNA sequence, end or product in the library; the capture '
               'reagent and its use are taken from the MiGS Methods and COMPARE-MS.'))
    return g

ADDITIONAL_SOURCE_INVENTORY=('fragment_gel_qc','capture_dna_aliquot','capture_bead_aliquot','kit_dna_aliquot','bioanalyzer_qc')
