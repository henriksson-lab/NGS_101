"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import MolecularState, Scene, Segment, Workflow, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import AnnotationSlot, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceClaim, SourceDiscrepancy, SourceItem, SequencingPlan
from protocol_views import render_annotations
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from pcr import PCRGeometry
from page import head, info
from seqprimers import read_spec, read_spec_table

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.LIBRARY if template.kind is K.LIBRARY else K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    g = protocol_graph()
    genomic = g.materials['workup_precipitate']
    route = Workflow(MolecularState('Recovered genomic duplex', tuple(genomic.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('repair_product', 'Prepare the ends of the intact genomic duplex',
         'The representative repair state preserves the native insert and marks.'),
        ('ligated', 'Add the 1D library adapter to the repaired DNA',
         'The shown genomic insert carries through ligation. The exact adapter and motor contacts remain open.'),
        ('minion_library', 'Recover the native library for nanopore measurement',
         'The selected library retains genomic DNA. Current events and its sequence alignment support the BrdU calls.'),
    ):
        output = g.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>D-NAscent</h1>',
        f'<p><a href="{NOTES}">Research notes</a></p>',
        '<p>The selected genomic library tracks replication on individual yeast DNA molecules.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 'Variable', 'Genomic sequence for alignment; linked current '
                      'events provide evidence for incorporated BrdU.', 'include'),
        ), 'Run SRR8992077 stores one MinION strand read per spot. The assay maps base calls '
           'to the yeast sacCer3 reference, assigns the linked current events to reference '
           'positions, and tests distinguishable six-base contexts for BrdU. GEO labels the 130-minute HU '
           'sample t4. The supplementary workbook also uses t5 for that time point.'),
        '<h2>From the recovered DNA to the native nanopore library</h2>', workflow_panel(route),
        '<details><summary>Matched genomic archive, current interpretation and time point</summary>',
        info(g.sequencing['minion_library'].limitation),
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3450329">GEO GSM3450329</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR8992077">SRA SRR8992077</a></p>',
        render_annotations(g, AnnotationSlot.INTRO), '</details>',
        '<details><summary>Full native DNA preparation and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'minion_library')), '</details></main>',
    ))

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())

    x=BrdUDNA('ATTC',frozenset({1}))
    c('IncorporatedBrdU remains a physical analogue',x.physical,('A','BrdU','T','C'))
    c('ReferenceTcall does not erasephysicalanalogue',x.reference_calls(),'ATTC')
    bad=False
    try:BrdUDNA('ATTC',frozenset({0}))
    except ValueError:bad=True
    c('Analogue cannot silentlylabelreferenceadenine',bad)
    c('Thymidinechase still permits physicalreplication',g.steps['chase'].changes_molecule,True)
    c('Actual BrdU/HU/pronase derive from grouped source supplies',all(g.producer_of(k).id=='label_components' for k in ('brdu','hu','pronase')),True)
    c('Thymidine chase contributes actual molecules',g.materials['chase_stock'].kind,K.MOLECULAR)
    c('Native cleanup preserves DNA library kind',g.materials['library'].kind,K.LIBRARY)
    c('Selected genomicbranch remains unsheared',all(s.kind is not S.FRAGMENTATION for s in g.steps.values()),True)
    c.report()
def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,additional=()):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role))+tuple(additional),(product,),**kw)
    return product


PAGE_FILE='d-nascent.html'
TITLE='D-NAscent'
NOTES='01_d-nascent.html'
SOURCE='Associated manuscript EMS82269 Methods106/118/124; published SI MOESM1 selected genomic branch scope; 10.1038/s41592-019-0394-y.'
CAVEAT='This preview follows unsheared yeast genomic DNA from the HU experiment. The synthetic and training libraries, BrdU-depletion comparison, and short-read BrdU-IP validation are separate. Historical end and adapter assembly remain open.'
from dataclasses import dataclass
@dataclass(frozen=True)
class BrdUDNA:
    sequence:str
    positions:frozenset[int]
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('explicit DNA sequence required')
        if not isinstance(self.positions,frozenset) or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='T' for i in self.positions):raise ValueError('BrdU replaces only actual reference thymidine positions')
    @property
    def physical(self):return tuple('BrdU' if i in self.positions else b for i,b in enumerate(self.sequence))
    def reference_calls(self):return self.sequence

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    x=g.input('yeast','source E3087 yeast population',K.MOLECULAR,state=pop('source yeastDNA with no caller-assigned BrdU positions'),primary=True)
    x=op(g,'arrest','Source alpha-factorG1 arrest',S.MAGIC,x,x.state,'source culture/arrest conditions')
    label_supplies=g.input('label_supplies','Actual HU/BrdU/pronase supply inventory; packaging and stock count unassigned',K.MOLECULAR)
    brdu=g.product('brdu','Actual40ug/ml BrdU molecular contribution',K.MOLECULAR)
    hu=g.product('hu','Actual200mM HU molecular contribution',K.MOLECULAR)
    pronase=g.product('pronase','Actual pronase-mediated release catalyst; dose unassembled',K.CATALYST)
    g.react('label_components','Expose actual source contributor classes; not a documented premix',S.GENERIC,((label_supplies,R.STRUCTURAL),),(brdu,hu,pronase),changes_molecule=False)
    x=op(g,'label','SelectedHU branch:40µg/mlBrdU plus200mMHU25min before pronaseS-release, then45minS-phase',S.MAGIC,x,pop('physical BrdU-bearing newly replicatedDNA plus unlabelledDNA/cellular components; incorporation positions/fractions unassigned'),'Source cell-replication/incubation environment; actual contributors supplied separately',additional=((brdu,R.STRUCTURAL),(hu,R.STRUCTURAL),(pronase,R.CATALYST)))
    x = op(g, 'chase', 'Begin the thymidine chase in the existing culture for 15 minutes',
           S.MAGIC, x, x.state, 'Actual 400 µg/mL thymidine chase contribution',
           K.MOLECULAR, R.STRUCTURAL)
    chase_source = 'Published D-NAscent Methods, PMC7617212 Cell cycle experiments line 106'
    fresh_medium = g.input('fresh_chase_medium', 'Fresh YPD containing 400 µg/mL thymidine',
                           K.MOLECULAR, source=chase_source)
    continued = g.product('continued_chase', 'Transferred cells continuing the thymidine chase',
                          K.MOLECULAR, state=x.state)
    g.react('transfer_chase', 'Transfer the chased cells into fresh thymidine-containing YPD',
            S.GENERIC, ((x, R.TEMPLATE), (fresh_medium, R.STRUCTURAL)),
            (continued,), changes_molecule=False, source=chase_source)
    g.declare_reviewed_scope(
        ('yeast', 'arrest_stock', 'arrest', 'label_supplies', 'label_components',
         'label_stock', 'label', 'chase_stock', 'chase', fresh_medium.id, 'transfer_chase'),
        chase_source)
    x = continued
    sample_source = 'GEO GSM3450329, Extraction protocol for the selected HU nanopore sample'
    x = cleanup(g, 'harvest', 'Pellet the cells and wash with water', x, x.state)
    x = op(g, 'resuspend', 'Resuspend the recovered cells', S.GENERIC, x, x.state,
           'Source sorbitol resuspension medium')
    x = op(g, 'spheroplast', 'Digest the cell wall with Zymolyase', S.DIGESTION, x, x.state,
           'Zymolyase', K.CATALYST, R.CATALYST)
    sds = g.input('workup_sds', 'Source SDS treatment', K.CONDITION, source=sample_source)
    rnase = g.input('workup_rnase', 'Source RNase A; timing within the treatment unassigned',
                    K.CATALYST, source=sample_source)
    pk = g.input('workup_pk', 'Source proteinase K; timing within the treatment unassigned',
                 K.CATALYST, source=sample_source)
    digested = g.product('workup_digested', 'DNA and RNA/protein digestion products before precipitation',
                         K.MOLECULAR, state=pop('Genomic DNA plus RNA/protein digest products and possible remnants'))
    g.react('workup_digest', 'Treat the spheroplast preparation with SDS, RNase A and proteinase K',
            S.DIGESTION, ((x, R.TEMPLATE), (sds, R.CONDITION), (rnase, R.CATALYST),
                          (pk, R.CATALYST)), (digested,), source=sample_source,
            reason='The deposited sample does not assign how the individual treatments overlapped.')
    x = cleanup(g, 'extract', 'Recover genomic DNA by phenol–chloroform extraction',
                digested, pop('Recovered genomic DNA containing BrdU and possible carryover'))
    g.declare_reviewed_scope(
        ('harvest_condition', 'harvest_step', 'resuspend_stock', 'resuspend',
         'spheroplast_stock', 'spheroplast', sds.id, rnase.id, pk.id, 'workup_digest',
         'extract_condition', 'extract_step'), sample_source)
    workup_source = 'Associated D-NAscent manuscript PMC7617212, Yeast cell cycle experiments, line 106'
    body = Segment('BrdU-bearing genomic duplex', 'N' * 24, placeholder=True)
    native_dna = Scene.duplex([body], label='Selected native genomic insert with unassigned BrdU sites')
    x = cleanup(g, 'workup_precipitate', 'Recover DNA by ethanol precipitation', x,
                native_dna)
    g.declare_reviewed_scope(('workup_precipitate_condition',
                              'workup_precipitate_step'), workup_source)
    end_repair=g.input('repair_stock','NEBNext End Repair Module E6050',K.CATALYST)
    nick_repair=g.input('nick_repair_stock','NEBNext FFPE Repair Mix M6630 for the genomic input',K.CATALYST)
    body, = x.state.strands['top'].segs
    polished = Scene()
    polished.strand('DNA', [body], mod5='p', mod3='OH',
                    label='Representative E6050-polished blunt end')
    complementary = Segment('Opposite genomic strand', 'n' * 24, placeholder=True)
    polished.anneal('DNA complement', [complementary], to='DNA',
                    pair=(complementary.name, body.name), mod5='p', mod3='OH')
    repaired=g.product('repair_product','Repaired high-molecular-weight genomic DNA and co-carried species',
                       K.MOLECULAR,state=polished,inferred=True,
                       source='NEB E6050 product information, representative intended end state.')
    g.react('repair','INFERRED — end-repaired duplex after the named repair treatments',S.END_REPAIR,
            ((x,R.TEMPLATE),(end_repair,R.CATALYST),(nick_repair,R.CATALYST)),(repaired,),
            source='Associated Methods line 118 names both modules without fixing their internal order.')
    x=repaired
    x=cleanup(g,'repair_cleanup','SelectedHU/depletion source0.4xAMPureXP cleanup',x,x.state)
    ds=mixture(('source1D adaptor',(role('originalLSK109 adaptor polymer and motor association; exact geometry unreviewed'),)))
    donor=g.input('adapter','source1DLSK109 adaptor',K.ADAPTER,state=ds);enzyme=g.input('ligase','source QuickT4DNA ligaseE6065',K.CATALYST)
    selected_insert = Scene.duplex(x.state.strands['DNA'].segs,
                                  label='Genomic duplex interval in the adapter-bearing library')
    selected_insert.note('top', 'Adapter and motor contacts remain outside this view. '
                                'The native BrdU-bearing genomic interval continues into bead recovery.')
    out=g.product('ligated','source1D adaptor-linked genomicDNA preparation',K.LIBRARY,state=selected_insert)
    g.react('ligate','Source selected1D adaptor ligation',S.LIGATION,((x,R.TEMPLATE),(donor,R.STRUCTURAL),(enzyme,R.CATALYST)),(out,),geometry=AdapterLigationGeometry.unavailable(
        'The E6050 reference supplies a representative blunt substrate. The historical LSK109 adaptor contact and sealed junction remain open.',
        x.state, donor.state))
    g.declare_reviewed_scope(
        (end_repair.id, nick_repair.id, 'repair', 'repair_cleanup_condition',
         'repair_cleanup_step', donor.id, enzyme.id, 'ligate'),
        'Associated D-NAscent manuscript PMC7617212, Nanopore sequencing, line 118. '
        'This covers named modules and operations while the historical adapter contacts remain open.')
    beads = g.input('library_beads', '0.4× AMPure XP beads', K.SELECTION)
    binding_view = Scene.duplex(x.state.strands['DNA'].segs,
                                label='Genomic interval in the bead-binding mixture')
    binding_view.strand('binding companions', [
        role('free DNA, adapter and reaction components before removal'),
    ], label='Other physical material in the binding mixture')
    bound = g.product('library_bead_mix', 'Bead-bound library and free reaction material',
                      K.LIBRARY, state=binding_view)
    g.react('library_bind', 'Bind the ligated preparation to AMPure XP beads',
            S.BINDING, ((out, R.TEMPLATE), (beads, R.SELECTION)), (bound,),
            source='Associated manuscript, Nanopore sequencing Methods.')
    x = cleanup(g, 'library', 'Recover library after the ONT long-molecule enrichment wash',
                bound, out.state)
    run_source = 'Associated manuscript PMC7617212, Nanopore sequencing Methods, lines 511–512'
    device = g.input('minion_r94', 'MinION Mk1 with R9.4 flow cell for the 1D ligation library',
                     K.CONDITION, source=run_source)
    submitted = g.product('minion_library', 'Recovered 1D library submitted for nanopore sequencing',
                          K.LIBRARY, state=x.state)
    g.react('submit_minion_library', 'Submit the recovered 1D library to MinION',
            S.GENERIC, ((x, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'submit_minion_library', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Align the genomic strand and associate measured current events with candidate BrdU positions.'},
        limitation='Reported 1D MinION Mk1/R9.4 translocation. The yeast reads were '
                   'basecalled with Albacore 2.1.10 and aligned to sacCer3. The BrdU detection '
                   'Methods use the corresponding reference subsequence to interpret current '
                   'events in sequence contexts the model can distinguish, because BrdU affects '
                   'basecalling accuracy. The matched t4 HU '
                   'sample GSM3450329 includes MinION run SRR8992077, with one stored read '
                   'per spot averaging 16,866.56 bases. The archive reports no read statistics '
                   'for the other experiment run, SRR8131444. Historical '
                   'adapter and motor contacts remain open.'))
    g.annotate(SourceDiscrepancy(
        submitted.id, 'Two time-point labels for the HU nanopore preparation',
        (SourceClaim('Published supplementary workbook, sample_info and file download; GEO GSM3450329',
                     'The sequenced 130-minute HU sample is labelled t4.'),
         SourceClaim('Published supplementary workbook, Nanopore and Mass_spec sheets',
                     'The 130-minute sample is labelled t5. The Mass_spec sheet separately labels 60 minutes as t4.')),
        'Use the matched 130-minute GEO accession for the displayed sequencing readout.',
        'The deposited sample description, the workbook Nanopore row, and the Results identify the HU chase acquisition.',
        'The exact correspondence between each workbook label and the separately sampled time series remains open.'))
    g.declare_reviewed_scope(
        ('library_beads', 'library_bind', 'library_condition', 'library_step', 'library'),
        'Associated manuscript PMC7617212, Nanopore sequencing Methods, lines 498–501 of the PDF text.')
    g.add_source_item(SourceItem(
        'unreviewed_assembly', 'Historical SQK-LSK109, E6050 and M6630 preparation and final article',
        'The published workbook specifies SQK-LSK109 for the selected HU acquisition. '
        'The applied historical repair and ligation protocols, adapter and motor contacts, '
        'and final version-of-record protocol identity remain open.'))
    return g
