"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import AnnotationSlot, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, DetailView, SourceItem, SequencingPlan
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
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

def render_page():
    import html
    import seqprimers as sp
    from protocol_views import render_annotations

    g = protocol_graph()
    start = g.materials['nuclei'].state
    route = Workflow(MolecularState('Human EJ30 nuclei before the cell-free labeling reaction',
                                     tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('labelled', 'Nascent DNA incorporates DIG-labeled deoxyuridine',
         'One illustrative labeled position shows the affinity handle in newly synthesized DNA.'),
        ('shear_product', 'Fragmentation releases intervals of chromosomal DNA',
         'A separate input aliquot samples this bulk fragmented stock before affinity capture.'),
        ('capture_product', 'Anti-DIG beads enrich the labeled fragment class',
         'The antibody recognizes DIG carried by the DNA. The captured interval remains genomic DNA.'),
        ('ip_ethanol', 'Elution and recovery release the enriched DNA for library preparation',
         'The recovered duplex supplies the IP library input. Its genomic coordinates and native termini vary.'),
        ('ip_polished', 'Polish the recovered IP fragment ends',
         'The compatible historical guide yields a blunt duplex with 5′ phosphates.'),
        ('ip_tailed', 'Add opposite 3′ dA overhangs',
         'The guide specifies an adapter with a complementary 3′ dT.'),
        ('library', 'The adapted IP fragments supply the genomic reads',
         'The actual study adapter and first copying contacts remain open.'),
    ):
        route.react(title, g.materials[key].state.rows(), name=title, note=caption)
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>',
             sp.read_spec_table((sp.read_spec('Read 1', 'Unassigned',
                                             'Genomic DNA aligned to GRCh37. IP-A and IP-B coverage marks '
                                             'candidate initiation sites. The matched input supplies the comparison.',
                                             'include'),), 'All three deposited runs report single-end acquisition. '
                                            'The DIG label supplies affinity selection before sequencing.'),
             info(READOUT),
             info('Private incomplete model. ' + CAVEAT)]
    parts.extend(['<h2>From labeled nascent DNA to the IP sequencing library</h2>',
                  workflow_panel(route)])
    for label, terminal in PREVIEWS:
        parts.extend(['<details><summary>' + html.escape(label) + ' preparation</summary>',
                      workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>'])
    parts.extend([render_annotations(g, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
                  '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Original nuclei assay and historical kit obligation stays uncovered','pending_originals' in g.source_coverage,False)
    c('Replication uses the catalytic activity of the same original cytosolic input',
      g.producer_of('extract_activity').inputs[0].material, 'hela_extract')
    c('Other cytosolic material remains a physical contribution',
      next(p.role for p in g.steps['initiate'].inputs if p.material == 'extract_components'),
      R.STRUCTURAL)
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues to an operation or explicit terminal',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('Source input and IP remain separate downstream libraries',{'library','input_library'}<=set(g.terminals))
    c('Second elution uses the retained beads from the first', g.steps['elute_2'].inputs[0].material, 'ip_beads_1')
    c('IP organic workup consumes the recovered eluates', g.steps['ip_organic_step'].inputs[0].material, 'ip_eluate')
    c('RNase products remain molecular until source organic extraction',all(g.materials[mid].kind is not K.WASTE for mid in g.steps['rnase'].outputs))
    c.report()

def operation(g,ident,label,kind,x,state,reagent,*,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    stock=g.input(ident+'_stock',reagent,reagent_kind)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular geometry/mixture relation not computed.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((x,R.TEMPLATE),(stock,reagent_role)),(out,),**kw)
    return out

PAGE_FILE='ini-seq.html'
TITLE='ini-seq'
NOTES='01_ini-seq.html'
SOURCE='<a href="https://doi.org/10.1093/nar/gkw760">Defining article</a>; Published PMC5137433 Fig1/main54 and Methods62–80; published File010SI FigS1–S8 and TableS1(qPCR) scope'
CAVEAT = (
    'Selected DIG-labelled human cell-free origin initiation. The cited standard assay '
    'supplies the buffered nucleotide and extract context. Exact EJ30 nuclei preparation, '
    'historical ChIP-seq kit revision and full library geometry remain open.'
)
READOUT = (
    'The paper reports HiSeq 2000 for the study. PRJEB12207 identifies the '
    '<a href="https://www.ncbi.nlm.nih.gov/sra/ERX1268792">matched input ERR1195479</a> and '
    '<a href="https://www.ncbi.nlm.nih.gov/sra/ERX1268793">IP-A ERR1195480</a> as Genome Analyzer IIx. '
    '<a href="https://www.ncbi.nlm.nih.gov/sra/ERX1268794">IP-B ERR1195481</a> is HiSeq 2000. '
    'Cycle counts, occupied primers and index acquisition remain open.'
)
PREVIEWS=(("Immunoprecipitated DNA","library"), ("Matched input DNA","input_library"))

def dig_fragment(label):
    tagged = Segment('Illustrative DIG-labeled deoxyuridine', 'U', inferred=True)
    left = Segment('Unknown genomic interval before tag', 'X' * 12, placeholder=True)
    right = Segment('Unknown genomic interval after tag', 'X' * 12, placeholder=True)
    sc = Scene.duplex((left, tagged, right), on=tagged.name, label=label)
    sc.mark('top', tagged.name, 'DIG on dU')
    return sc


@dataclass(frozen=True)
class DigPopulation:
    stage:str
    def __post_init__(self):
        if self.stage not in {'nuclei','replicated','proteolyzed','rna_processed','sheared','captured'}:raise ValueError('unsupported selected ini-seq population')
    def rows(self):
        label = ('DIG-bearing duplex selected for bead capture' if self.stage == 'captured'
                 else 'Nascent DIG-bearing duplex interval')
        sc = Scene() if self.stage == 'nuclei' else dig_fragment(label)
        sc.strand('parent',[role('original chromosomal DNA templates; sequence/coordinates unassigned')],label='parental genomic DNA')
        sc.strand('rna',[role('RNA-derived digestion products and possible residual RNA' if self.stage in {'rna_processed','sheared','captured'} else 'source RNA and other material; no nonsource removal asserted')],label='other physical nucleic acids')
        sc.strand('protein',[role('proteinase-generated peptides/carryover' if self.stage in {'proteolyzed','rna_processed','sheared','captured'} else 'source nuclear proteins and replication factors')],label='protein-associated material')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    current = g.input(
        'nuclei', 'Human EJ30 nuclei from the source late-G1 preparation',
        K.MOLECULAR, state=DigPopulation('nuclei'), primary=True,
    )
    extract = g.input(
        'hela_extract', 'Soluble cytosolic extract from asynchronously proliferating HeLa cells',
        K.MOLECULAR,
    )
    activity = g.product('extract_activity', 'DNA-synthesis activity in the same cytosolic extract',
                         K.CATALYST)
    retained_extract = g.product('extract_components', 'Other co-present cytosolic material',
                                 K.MOLECULAR)
    g.react('describe_extract', 'Identify co-present roles of the cytosolic extract', S.GENERIC,
            ((extract, R.TEMPLATE),), (activity, retained_extract), changes_molecule=False)
    tracer = g.input('dig_dutp', 'ini-seq digoxigenin-11-dUTP tracer', K.MOLECULAR)
    assay = ('Krude (2000), Materials and Methods, p. 13700, standard DNA synthesis assay, '
             'as invoked in ini-seq Methods; local nuclei, tracer and incubation take precedence')
    nucleotide_pool = g.input('assay_nucleotides', 'Other replication-assay rNTPs and dNTPs',
                              K.MOLECULAR, source=assay)
    conditions = g.input('replication_conditions', 'Buffered cell-free replication assay',
                         K.CONDITION, source=assay)
    labelled = g.product('labelled', 'Nascent DIG-labelled DNA with original nuclei and cytosolic material',
                         K.MOLECULAR, state=DigPopulation('replicated'))
    g.react('initiate', 'Synthesize nascent DNA with the DIG-dUTP tracer', S.EXTENSION,
            ((current, R.TEMPLATE), (activity, R.CATALYST),
             (retained_extract, R.STRUCTURAL), (tracer, R.STRUCTURAL),
             (nucleotide_pool, R.STRUCTURAL), (conditions, R.CONDITION)), (labelled,),
            reason='The source selected a 15-minute incubation. Actual initiation sites, '
                   'nucleotide occupancies and exact extract composition remain open.')
    g.declare_reviewed_scope((nucleotide_pool.id, conditions.id), assay)
    current=operation(g,'stop','Source stop by ice-coldPBS',S.QUENCHING,labelled,labelled.state,'ice-coldPBS')
    current=cleanup(g,'nuclei_recovery','Source centrifugation recovery of nuclei',current,current.state)
    current=operation(g,'proteolyze','Source sarcosinate/proteinaseK2mg/ml55C18h',S.DEPROTEINIZATION,current,DigPopulation('proteolyzed'),'source proteinaseK inDNApurificationbuffer',reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
    current=cleanup(g,'organic_first','Source phenol/chloroform extraction after proteinaseK',current,current.state)
    current=operation(g,'rnase','Source RNaseA200µg/ml37C1h; no physical discard at digestion',S.DIGESTION,current,DigPopulation('rna_processed'),'source RNaseA',reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
    current=cleanup(g,'organic_second','Source subsequent phenol/chloroform extraction',current,current.state)
    current=operation(g,'shear','Source sonication100–1000bp',S.FRAGMENTATION,current,DigPopulation('sheared'),'source sonication conditions; exact sequence/end classes unassembled')
    current=cleanup(g,'debris_spin','Source centrifugation removes physical debris after sonication',current,current.state)
    ip=g.product('ip_input','DNA allocated to source antiDIGIP',K.MOLECULAR,state=current.state)
    control=g.product('input_control','source inputDNA for sequencing control',K.MOLECULAR,state=current.state)
    g.react('allocate_input','Represent source input and IP aliquots separately; amounts unassigned',S.SPLIT,((current,R.TEMPLATE),),(ip,control))
    current=operation(g,'capture','Source antiDIG-coupledProteinGDynabeads2hRT; uncoupled beads separate negativecontrol',S.BINDING,ip,DigPopulation('captured'),'source antiDIG-coupledProteinGDynabeads',reagent_kind=K.SELECTION,reagent_role=R.SELECTION)
    current=cleanup(g,'ip_wash','Source sixLiCl/Igepal/deoxycholate washes then twoTrisNaCl washes; transfer beads',current,current.state)
    elution_buffer = g.input('elute_stock', 'Source SDS elution buffer', K.CONDITION)
    eluates = []
    for number in (1, 2):
        eluate = g.product(f'ip_eluate_{number}', f'IP DNA eluate {number}',
                           K.MOLECULAR, state=dig_fragment('Representative released DIG-bearing DNA'))
        beads = g.product(f'ip_beads_{number}', f'IP bead fraction after elution {number}',
                          K.MOLECULAR, state=current.state)
        g.react(f'elute_{number}', f'Elute captured DNA from the beads, round {number}',
                S.EXTRACTION, ((current, R.TEMPLATE), (elution_buffer, R.CONDITION)),
                (eluate, beads), changes_molecule=False)
        eluates.append(eluate)
        current = beads
    g.mark_terminal(Terminal(current.id, Disposition.UNRESOLVED,
                             'Residual bead material after the second elution remains unassigned.'))
    current = g.product('ip_eluate', 'Recovered IP eluate preparation', K.MOLECULAR,
                        state=eluates[0].state)
    g.react('recover_eluates', 'Carry both elutions into the IP DNA workup', S.POOL,
            tuple((eluate, R.TEMPLATE) for eluate in eluates), (current,),
            changes_molecule=False)
    guide = 'Illumina ChIP-Seq Sample Prep Guide 11257047 Rev. A, pp. 5–12'
    kit_insert = Construct((Segment('Unknown insert bases', 'X' * 24, placeholder=True),))
    reference_end = dA_tailed_scene(
        EndPreparedDuplex(kit_insert, overhang_inferred=True),
        label='INFERRED — legacy kit dA-tailed duplex reference',
    )
    # Recovery includes the actual source aqueous extraction and precipitation, not assumed molecular disappearance.
    for ident,branch in (('ip',current),('input',control)):
        core = Segment('Selected ' + ident + ' genomic DNA interval', 'X' * 24, placeholder=True)
        recovered_view = (dig_fragment('Representative recovered DIG-bearing DNA') if ident == 'ip'
                          else Scene.duplex((core,), label='Representative recovered input duplex interior'))
        recovered_view.note('top', 'Fragment ends and sequences remain unassigned.')
        recovered=cleanup(g,ident+'_organic','Source phenol/chloroform extraction of '+ident+'DNA',
                          branch,recovered_view)
        recovered=cleanup(g,ident+'_ethanol','Source ethanol precipitation of '+ident+'DNA',recovered,recovered.state)
        kit=g.input(ident+'_kit','Aggregate historical Illumina ChIP-seq sample-prep reagents; stock choice open',
                    K.MOLECULAR)
        end_repair = g.product(ident + '_end_mix', 'Guide end-polishing reaction contribution',
                               K.CATALYST, inferred=True, source=guide)
        tailing = g.product(ident + '_tail_mix', 'Guide dA-tailing reaction contribution',
                            K.CATALYST, inferred=True, source=guide)
        finishing = g.product(ident + '_finishing_supplies', 'Guide adapter and amplification contributions',
                              K.MOLECULAR, inferred=True, source=guide)
        g.react(ident + '_kit_components', 'Identify the distinct guide reagent contributions',
                S.GENERIC, ((kit, R.STRUCTURAL),), (end_repair, tailing, finishing),
                changes_molecule=False, source=guide)
        insert = Construct((core,))
        polished_view = blunt_duplex_scene(insert, five_prime_phosphates=(True, True),
                                           label='INFERRED — guide blunt, phosphorylated fragment')
        polished = g.product(ident + '_polished', 'Guide polished genomic DNA', K.MOLECULAR,
                             state=polished_view, source=guide, inferred=True)
        g.react(ident + '_end_repair', 'INFERRED — end polish the recovered genomic fragment',
                S.END_REPAIR, ((recovered, R.TEMPLATE), (end_repair, R.CATALYST)),
                (polished,), source=guide)
        tailed_view = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=True,
                                                        overhang_inferred=True),
                                    label='INFERRED — opposing 3′ dA ends from the historical guide')
        tailed = g.product(ident + '_tailed', 'Guide dA-tailed genomic DNA', K.MOLECULAR,
                           state=tailed_view, source=guide, inferred=True)
        g.react(ident + '_a_tail', 'INFERRED — adenylate both 3′ ends',
                S.TAILING, ((polished, R.TEMPLATE), (tailing, R.CATALYST)), (tailed,),
                source=guide)
        g.declare_reviewed_scope((ident + '_kit_components', ident + '_end_repair',
                                  ident + '_a_tail'), guide)
        library_view = Scene.duplex((core,), label='Selected ' + ident + ' library duplex interior')
        library_view.note('top', 'Study-specific adapters and library primer sites remain open.')
        library=g.product('library' if ident=='ip' else 'input_library','Library for the selected '+ident+' acquisitions',
                          K.LIBRARY,state=library_view)
        g.react(ident+'_library_boundary','Prepare a separate library from the recovered '+ident+' DNA stock',S.MAGIC,((tailed,R.TEMPLATE),(finishing,R.STRUCTURAL)),(library,),source='Ini-seq published Methods, Next-generation sequencing (PMC5137433)',reason='The defining Methods name the historical Illumina ChIP-seq sample-prep family. The guide supports the conditional end preparation. The actual study adapter ligation, oligo bodies and occupied PCR and sequencing contacts remain open.')
        if ident == 'input':
            g.sequence(library, SequencingPlan(
                acquired_roles=('Read 1',),
                read_uses={'Read 1': 'Strip potential adapter sequence and align the matched input '
                                    'to GRCh37 with Novoalign for comparison with the IP libraries'},
                limitation='ERX1268792 identifies the matched input from its submitter sample '
                           'name EJ30_ini-seq_Input_A1_1. It reports Genome Analyzer IIx, '
                           'while the published general Methods name HiSeq 2000. '
                           'Read length, index mask and occupied primers remain open.',
            ))
        else:
            g.sequence(library, SequencingPlan(
                acquired_roles=('Read 1',),
                read_uses={'Read 1': 'Align the nascent DNA to GRCh37 to identify candidate initiation sites.'},
                limitation='The published Methods report HiSeq 2000 for sequencing overall. '
                           'Submitter XML sample names EJ30_ini-seq_IP_A1_1 and EJ30_ini-seq_IP_B1_1 '
                           'identify ERR1195480/ERX1268793 as IP-A on a Genome Analyzer IIx '
                           'and ERR1195481/ERX1268794 as IP-B on a HiSeq 2000. Both are single-end. '
                           'The physical library ends and occupied primers remain open.',
            ))
    g.annotate(DetailView(
        'ip_library_boundary', 'Historical ChIP-seq kit component identifiers',
        guide + ' describes blunt phosphorylation and opposed 3′ dA tails before ligation '
        'to a 3′ dT adapter. The kit lists Adapter Oligo Mix 1000521 and separate PCR Primer '
        '1.1 and 2.1 stocks 1000537 and 1000538. The actual study kit edition, gel cut, '
        'adapter strands and occupied contacts remain unassigned.',
        state=reference_end,
    ))
    # Literal independently reviewed source inventory. The two branch labels are
    # the actual matched input/IP source scopes, not graph-discovered targets.
    g.declare_reviewed_scope(('nuclei','hela_extract','describe_extract','dig_dutp','initiate','stop_stock','stop','nuclei_recovery_condition','nuclei_recovery_step','proteolyze_stock','proteolyze','organic_first_condition','organic_first_step','rnase_stock','rnase','organic_second_condition','organic_second_step','shear_stock','shear','debris_spin_condition','debris_spin_step','allocate_input','capture_stock','capture','ip_wash_condition','ip_wash_step','elute_stock','elute_1','elute_2','recover_eluates'),g.authority)
    for k in ('ip','input'):
        g.declare_reviewed_scope(tuple(k+t for t in ('_organic_condition','_organic_step','_ethanol_condition','_ethanol_step','_kit','_library_boundary')),g.authority)
    g.declare_reviewed_scope(('library', 'input_library'),
                             'Published ini-seq Methods, Illumina library preparation and sequencing.')
    g.add_source_item(SourceItem('pending_originals','Full nuclei preparation and historical Illumina ChIP-seq kit applicability','Main Methods cite Krude for the cell-free assay. The matched input and IP DNA each need '
        'the actual ChIP-seq sample-prep edition used for library construction. Guide 11257047 A '
        'is a historical comparison. Supplemental Table S1 locus primers belong to validation.'))
    return g
