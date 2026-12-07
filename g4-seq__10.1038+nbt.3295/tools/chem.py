"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import Drawing, role, molecule
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from pcr import PCRGeometry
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
    from page import table
    g = protocol_graph()
    plan = g.sequencing['library']
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>',
             table(('Read', 'Role'), [(read, plan.read_uses[read]) for read in plan.acquired_roles]),
             info(READOUT),
             info('Private incomplete model. ' + CAVEAT),
             '<h2>Two reads of the retained DNA template</h2>',
             workflow_panel(workflow_from_protocol_graph(g, 'library', stop_steps={'denature_library'})),
             '<details><summary>Full preparation and source oligos</summary>']
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend(['</details>', '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues or has explicit terminal fate',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    before=G4Observation('ACGGGT','Na+','ACGGGT');after=before.under('Na++PDS','ACNNNN')
    c('Condition-dependent observed calls cannot overwrite original DNA sequence',(after.template_dna,before.template_dna),('ACGGGT','ACGGGT'))
    c('Changed read calls remain separate measured values',after.reported_calls,'ACNNNN')
    c('Both source stabilized-condition graphs remain incomplete',all(graph_for_condition(v).publication_problems() for v in ('K+','Na++PDS')),True)
    c.report()

def population(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other template strands, RNA/protein or reaction fragments; actual molecular recovery unquantified'),)))

def op(g,ident,label,kind,current,new_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(ident+'_reagent',reagent_label,reagent_kind)
    product=g.product(ident+'_product',label,K.MOLECULAR,state=new_state)
    kw={'reason':'Source operation established; exact molecular reaction geometry and population fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((current,R.TEMPLATE),(reagent,reagent_role)),(product,),**kw)
    return product

PAGE_FILE='g4-seq.html'
TITLE='G4-seq'
NOTES='01_g4-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nbt.3295">Defining article</a>; Cambridge author manuscript, Online Methods pp. 12–14; published SI MOESM27Fig1–7/captions,MOESM28Tables1–3 and experimental-result scope'
CAVEAT='Selected original2015 DNA-sequencing interference assay; not RNA reverse transcription or2019G4-seq2. The Online Methods identify the genomic TruSeq kit and the reset to the original template before HP10 reprimes for the second read. The period TruSeq guide supports the depicted shearing and end preparation. Study kit revision, exact native adapter/PCR geometry, and HP10 coordinates remain unassigned. Conditions change DNA conformation and sequencing observations, not the original DNA base identity.'
ACQUIRED_READ_LENGTHS = {'MiSeq': 250, 'HiSeq 2500 Rapid Run': 150}
READOUT = (
    'Online Methods specify two reads of the same original template: '
    f'{ACQUIRED_READ_LENGTHS["MiSeq"]} bases per read on MiSeq or '
    f'{ACQUIRED_READ_LENGTHS["HiSeq 2500 Rapid Run"]} bases per read on HiSeq 2500 Rapid Run. '
    'Read 1 uses sodium conditions. After its '
    'extension strand is removed, Read 2 uses the selected stabilizing condition. Exact HP10 '
    'landing coordinates and index acquisition remain open.'
)
PREVIEWS=(("Source-qualified molecular operation route","library"),)

@dataclass(frozen=True)
class G4Observation:
    template_dna:str
    condition:str
    reported_calls:str
    def __post_init__(self):
        if not self.template_dna or set(self.template_dna)-set('ACGT') or self.condition not in {'Na+','K+','Na++PDS'} or set(self.reported_calls)-set('ACGTN'):raise ValueError('explicit DNA, source condition and caller-supplied observed calls required')
    def under(self,condition,calls):
        return G4Observation(self.template_dna,condition,calls)

@dataclass(frozen=True)
class SequencingPopulation:
    stage:str
    observed_interval: str = ''
    def rows(self):
        if self.stage not in {'input','library','denatured','cluster','primed','baseline','reset','reprimed','ready','stabilized'}:raise ValueError('unsupported G4-seq source stage')
        sc=Scene()
        if self.observed_interval:
            sc.strand('template', [
                role('Unspecified upstream genomic context'),
                Segment('Reported MYL9 interval excerpt', self.observed_interval, inferred=True),
                role('Unspecified downstream genomic context'),
            ], label='INFERRED — PDS branch template example, shown in source interval orientation')
        else:
            sc.strand('template', [
                role('Original genomic DNA-derived template sequence'),
            ], label='DNA template, unassigned sequence/ends')
        if self.stage == 'primed':
            sc.strand('primer', [role('First-read primer mixture; sequence and landing site open')],
                      label='First-read primed original template')
        if self.stage in {'reprimed','ready'}:sc.strand('primer',[role('annealed HP10 sequencing primer; exact coordinates unassigned')],label='HP10 on original template')
        if self.stage in {'baseline','stabilized'}:sc.strand('copies',[role('nascent sequencing-extension strands; exact orientation/length and stall classes unassembled')],label='sequencing products, not altered original template')
        sc.strand('other',[role('other library strands, reagents and possible unextended/stalled DNA; exact population unassigned')],label='other physical molecules')
        return sc.rows()

def graph_for_condition(condition='Na++PDS'):
    if condition not in {'K+','Na++PDS'}:raise ValueError('two selected original stabilized-condition branches only')
    g=ProtocolGraph(TITLE+' — '+condition,authority=SOURCE,representation='published_instance')
    current=g.input('genomic_dna','Human genomic DNA source NA18507',K.MOLECULAR,state=SequencingPopulation('input'),primary=True)
    guide = ("Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev C, Low- and High-Throughput protocols; "
             "period kit-family workflow, study revision unassigned.")
    insert = Construct([Segment("Human genomic interval; fragmentation coordinates and sequence unassigned", "X" * 24, placeholder=True)])
    current = op(g, "genomic_shear", "Shear human genomic DNA", S.FRAGMENTATION, current,
                 SequencingPopulation("input"), "TruSeq guide physical shearing")
    blunt = Drawing(tuple(blunt_duplex_scene(insert, label="Guide end-repaired genomic duplex").rows()))
    current = op(g, "genomic_repair", "Repair the sheared fragment ends", S.END_REPAIR,
                 current, blunt, "TruSeq guide end-repair mix", K.CATALYST, R.CATALYST)
    tailed = Drawing(tuple(dA_tailed_scene(dA_tail_only(
        insert, top_five_prime_phosphate=None, bottom_five_prime_phosphate=None),
        "Guide genomic duplex with opposed 3′ dA overhangs").rows()))
    current = op(g, "genomic_tail", "Adenylate the repaired 3′ ends", S.TAILING,
                 current, tailed, "TruSeq guide A-tailing mix", K.CATALYST, R.CATALYST)
    current = op(g, "library_boundary", "Finish the adaptor-bearing genomic TruSeq library", S.MAGIC,
                 current, SequencingPopulation("library"),
                 "Study adapter identities, preparation variant and occupied PCR sites unassigned")
    load_condition = g.input("library_denaturant", "Standard Illumina library denaturation",
                             K.CONDITION)
    denatured = g.product("denatured_library", "Denatured genomic library for loading",
                           K.MOLECULAR, state=SequencingPopulation("denatured"))
    other_strands = g.product("complementary_library_strands", "Complementary genomic library strand population",
                              K.MOLECULAR, state=SequencingPopulation("denatured"))
    g.react("denature_library", "Denature the genomic template DNA before sequencing", S.STRAND_SEPARATION,
            ((current, R.TEMPLATE), (load_condition, R.CONDITION)), (denatured, other_strands))
    g.mark_terminal(Terminal(other_strands.id, Disposition.UNRESOLVED,
                             "The Methods do not assign separate downstream strand fates."))
    current = op(g, "flowcell_boundary", "Establish genomic template clusters on the flow cell",
                 S.MAGIC, denatured, SequencingPopulation("cluster"),
                 "Source Illumina array-sequencing workflow; cluster chemistry unresolved")
    g.declare_reviewed_scope(("genomic_shear", "genomic_shear_reagent", "genomic_repair",
                              "genomic_repair_reagent", "genomic_tail", "genomic_tail_reagent"), guide)
    current=op(g,'first_prime','Hybridize the recipe’s first-read primer to the original template',
               S.HYBRIDIZATION,current,SequencingPopulation('primed'),
               'Published scripts deliver HP10 or the MOESM31 HP102 channel before Read 1',
               K.OLIGO,R.STRUCTURAL)
    current=op(g,'first_read','Read 1 under sodium sequencing conditions',S.EXTENSION,current,SequencingPopulation('baseline'),'source sequencing polymerase and sodium system',K.CATALYST,R.CATALYST)
    reset=g.product('reset_template','Original immobilized template after first-read copy removal',K.MOLECULAR,state=SequencingPopulation('reset'))
    removed=g.product('removed_first_read','Removed first-read extension strand',K.WASTE)
    denaturant=g.input('reset_condition','Formamide; recipe aliases FDR or LDR',K.CONDITION,
                       source='Published scripts MOESM31–33, turnaround or second-read preparation')
    g.react('reset_read','Remove the first-read extension by denaturation',S.STRAND_SEPARATION,((current,R.TEMPLATE),(denaturant,R.CONDITION)),(reset,removed))
    g.discard(removed,'Online Methods state that denaturation removes the newly synthesized DNA strand from the template.')
    current=op(g,'reprime','Hybridize HP10 to the original template',S.HYBRIDIZATION,reset,SequencingPopulation('reprimed'),'Illumina HP10; exact physical bases and landing coordinates unassigned',K.OLIGO,R.STRUCTURAL)
    myl9 = ('AAAATCAAGTCCAATTCTCTACTGCAGATGGGGAAACACAGGCCC'
            if condition == 'Na++PDS' else '')
    current=op(g,'stabilize','Change to '+condition+' G4-stabilizing conditions',S.GENERIC,current,SequencingPopulation('ready', myl9),'source buffer or ligand condition; fold occupancy unassigned')
    final=g.product('library','Source second-read sequencing population; original genomic DNA template retained',K.LIBRARY,state=SequencingPopulation('stabilized', myl9))
    system=g.input('second_read_system','Source second-read sequencing polymerase',K.CATALYST)
    if myl9:
        example_scope = (' Published Supplementary Table 5, MYL9 chr20:35174528–35174722 '
                         'under PDS, provides a genomic excerpt for the pictured second-read substrate. '
                         'It does not specify the occupied sequencing site or the full sample haplotype.')
    else:
        example_scope = ''
    g.react('second_read','Source stabilized second-read DNApolymerase interference; mismatch/quality is measured data, not a template mutation',S.EXTENSION,((current,R.TEMPLATE),(system,R.CATALYST)),(final,))
    run_scope = (' Published Supplementary Table 1 reports two technical replicates per '
                 'K⁺ or PDS condition on the Illumina HiSeq 2500 in Rapid Run mode.')
    g.sequence(final, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                    read_uses={
                                        'Read 1': 'Sequence the retained template under sodium conditions',
                                        'Read 2': 'Sequence the same template again after the reset, under the selected stabilizing condition',
                                    },
                                    limitation=READOUT + run_scope + example_scope))
    g.declare_reviewed_scope((
        'genomic_dna', 'library_boundary_reagent', 'library_boundary', 'flowcell_boundary_reagent',
        'flowcell_boundary', 'denature_library', 'library_denaturant', 'first_read_reagent', 'first_read', 'stabilize_reagent', 'stabilize',
        'second_read_system', 'second_read', 'library',
    ), 'Cambridge author manuscript, Online Methods pp. 12–14, genomic library and G4-seq protocol.')
    g.declare_reviewed_scope((
        'first_prime_reagent', 'first_prime', 'reset_condition', 'reset_read',
        'reprime_reagent', 'reprime',
    ), 'Published MOESM31–33 scripts and Online Methods, first-read preparation and turnaround.')
    g.add_source_item(SourceItem('kit_geometry','Study-specific TruSeq revision and complete genomic library geometry','Cambridge author manuscript, Online Methods p. 13, Genomic library preparation.'))
    g.add_source_item(SourceItem('unreviewed_scripts','Physical primer geometry underlying inspected MOESM31–33 scripts',
        'MOESM31–33 acquisition and primer actions inspected. The exact sequences, relation of the HP102 '
        'channel designation to its contents, and physical primer coordinates remain open. '
        'A study-specific TruSeq revision or loading record is needed for those assignments.'))
    return g

def protocol_graph():return graph_for_condition()
