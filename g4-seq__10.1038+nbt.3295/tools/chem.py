"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import Drawing, role, molecule
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from protocol_graph import (DepositedReadLayout, ProtocolGraph, InputRole as R, MaterialKind as K,
                            StepKind as S, Terminal, Disposition, SourceCoverage, SourceItem,
                            SequencingPlan)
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
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table
    g = protocol_graph()
    plan = g.sequencing['library']
    states = g.materials
    route = Workflow(MolecularState('Immobilized template and first-read primer',
                                    tuple(states['first_prime_product'].state.rows())), track_graph=False)
    route.react('Extend the first read under sodium conditions',
                states['first_read_product'].state.rows(), name='Reference observation')
    route.react('Remove the first extension strand and retain the original template',
                states['reset_template'].state.rows(), name='The same original template after formamide')
    route.react('Reprime and read the same template under stabilizing conditions',
                states['library'].state.rows(), name='Structure-sensitive observation',
                note='The measured mismatch and quality signals belong to the sequencing data. '
                     'The original DNA sequence remains the same.')
    cycles = ACQUIRED_READ_LENGTHS['HiSeq 2500 Rapid Run']
    return '\n'.join((head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             read_spec_table((read_spec(read, cycles, plan.read_uses[read], 'include')
                              for read in plan.acquired_roles), plan.limitation),
             panel(states['library'].state.rows(), caption='Representative immobilized template at the '
                   'second observation. The MYL9 interval is shared with the first observation.'),
             info('Private incomplete model. ' + CAVEAT),
             '<h2>Two reads of the retained DNA template</h2>',
             workflow_panel(route),
             '<details><summary>Matched archives and sequencing recipe scope</summary>',
             deposited_read_layouts(plan),
             info('The HiSeq MOESM31 recipe lists HP10 in cluster preparation before Read 1 '
                  'and an HP102-labelled channel during turnaround. Both HiSeq read definitions '
                  'are genomic. The Online Methods name HP10 after the reset. '
                  'The actual MOESM31 channel contents remain open.'),
             '</details>',
             '<details><summary>Full genomic library preparation and sequencing recipe</summary>',
             workflow_panel(workflow_from_protocol_graph(g, 'library')),
             '</details>', '</main>'))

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
    for condition in ('K+', 'Na++PDS'):
        graph = graph_for_condition(condition)
        c('MYL9 region persists through both observations and the reset in ' + condition,
          tuple(graph.materials[key].state.template_interval for key in (
              'genomic_dna', 'denatured_library', 'first_read_product', 'reset_template',
              'reprime_product', 'library')), (MYL9_INTERVAL,) * 6)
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
CAVEAT = ('Original 2015 genomic G4-seq. The period TruSeq guide supports the represented '
          'end preparation. The study kit revision, native adapter geometry and HP10 coordinates '
          'remain open.')
ACQUIRED_READ_LENGTHS = {'MiSeq': 250, 'HiSeq 2500 Rapid Run': 150}
READOUT = (
    'Online Methods specify two reads of the same original template. '
    f'The selected HiSeq preparation reports {ACQUIRED_READ_LENGTHS["HiSeq 2500 Rapid Run"]} '
    f'bases per read. The separate MiSeq series reports {ACQUIRED_READ_LENGTHS["MiSeq"]}. '
    'Read 1 uses sodium conditions. After its '
    'extension strand is removed, Read 2 uses the selected stabilizing condition. Exact HP10 '
    'landing coordinates and index acquisition remain open.'
)
# This exact common excerpt occurs in both native MYL9 rows of Supplementary Table 5.
MYL9_INTERVAL = 'AAAATCAAGTCCAATTCTCTACTGCAGATGGGGAAACACAGGCCC'
ARCHIVE_GROUPS = {
    'K+': ('GSM1558754', 'SRX796469', ('SRR1693707', 'SRR1693708')),
    'Na++PDS': ('GSM1558755', 'SRX796470', ('SRR1693709', 'SRR1693710')),
}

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
    template_interval: str = MYL9_INTERVAL
    def rows(self):
        if self.stage not in {'input','library','denatured','cluster','primed','baseline','reset','reprimed','ready','stabilized'}:raise ValueError('unsupported G4-seq source stage')
        sc=Scene()
        if self.template_interval:
            sc.strand('template', [
                role('Unspecified upstream genomic context'),
                Segment('Reported MYL9 interval excerpt', self.template_interval, inferred=True),
                role('Unspecified downstream genomic context'),
            ], label='INFERRED — example native MYL9 template in source interval orientation')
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
    insert = Construct([
        Segment('Unknown genomic flank', 'XXXXXX', placeholder=True),
        Segment('Reported MYL9 interval excerpt', MYL9_INTERVAL, inferred=True),
        Segment('Unknown opposite genomic flank', 'XXXXXX', placeholder=True),
    ], name='Representative fragment containing the MYL9 interval')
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
                              K.MOLECULAR, state=molecule('Separate complementary library strand example', (
                                  Segment('Reverse complement of the same MYL9 interval',
                                          revcomp(MYL9_INTERVAL), inferred=True),
                              )))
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
               'Published sequencing recipe HP10 in first-read preparation',
               K.OLIGO,R.STRUCTURAL)
    current=op(g,'first_read','Read 1 under sodium sequencing conditions',S.EXTENSION,current,SequencingPopulation('baseline'),'source sequencing polymerase and sodium system',K.CATALYST,R.CATALYST)
    reset=g.product('reset_template','Original immobilized template after first-read copy removal',K.MOLECULAR,state=SequencingPopulation('reset'))
    removed=g.product('removed_first_read','Removed first-read extension strand',K.WASTE)
    denaturant=g.input('reset_condition','Formamide; recipe aliases FDR or LDR',K.CONDITION,
                       source='Published scripts MOESM31–33, turnaround or second-read preparation')
    g.react('reset_read','Remove the first-read extension by denaturation',S.STRAND_SEPARATION,((current,R.TEMPLATE),(denaturant,R.CONDITION)),(reset,removed))
    g.discard(removed,'Online Methods state that denaturation removes the newly synthesized DNA strand from the template.')
    current=op(g,'reprime','Hybridize HP10 to the original template',S.HYBRIDIZATION,reset,SequencingPopulation('reprimed'),'Illumina HP10; exact physical bases and landing coordinates unassigned',K.OLIGO,R.STRUCTURAL)
    current=op(g,'stabilize','Change to '+condition+' G4-stabilizing conditions',S.GENERIC,current,SequencingPopulation('ready'),'source buffer or ligand condition; fold occupancy unassigned')
    final=g.product('library','Source second-read sequencing population; original genomic DNA template retained',K.LIBRARY,state=SequencingPopulation('stabilized'))
    system=g.input('second_read_system','Source second-read sequencing polymerase',K.CATALYST)
    example_scope = (' Published Supplementary Table 5 gives an overlapping MYL9 interval in both '
                     'stabilizing conditions. The representative excerpt is carried through both '
                     'reads. Exact template and occupied primer boundaries remain open.')
    g.react('second_read','Source stabilized second-read DNApolymerase interference; mismatch/quality is measured data, not a template mutation',S.EXTENSION,((current,R.TEMPLATE),(system,R.CATALYST)),(final,))
    run_scope = (' Published Supplementary Table 1 reports two technical replicates per '
                 'K⁺ or PDS condition on the Illumina HiSeq 2500 in Rapid Run mode.')
    sample, experiment, runs = ARCHIVE_GROUPS[condition]
    archive = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra'
               f'&id={experiment}&rettype=full&retmode=xml')
    deposited = tuple(DepositedReadLayout(run, (('Read 1', 151), ('Read 2', 151)), archive)
                      for run in runs)
    g.sequence(final, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                    deposited_reads=deposited,
                                    read_uses={
                                        'Read 1': 'Sequence the retained template under sodium conditions',
                                        'Read 2': 'Sequence the same template again after the reset, under the selected stabilizing condition',
                                    },
                                    limitation=READOUT + run_scope + example_scope +
                                    f' GEO sample {sample} gives two sequential single-end observations. '
                                    'Both SRA runs for the sample store 151 bases per observation.'))
    g.declare_reviewed_scope((
        'genomic_dna', 'library_boundary_reagent', 'library_boundary', 'flowcell_boundary_reagent',
        'flowcell_boundary', 'denature_library', 'library_denaturant', 'first_read_reagent', 'first_read', 'stabilize_reagent', 'stabilize',
        'second_read_system', 'second_read', 'library',
    ), 'Cambridge author manuscript, Online Methods pp. 12–14, genomic library and G4-seq protocol.')
    g.declare_reviewed_scope((
        'first_prime_reagent', 'first_prime', 'reset_condition', 'reset_read',
        'reprime_reagent', 'reprime',
    ), 'Published MOESM31–33 scripts and Online Methods, first-read preparation and turnaround.')
    g.add_source_item(SourceItem('sequencing_recipes', 'Published genomic read and turnaround recipes',
        'MOESM31 ClusterGeneration, PETurnaround and ReadDefinitions, MOESM33 first and '
        'second-read preparation and Online Methods pp. 13–14 establish the two observations '
        'and template reset.'))
    g.cover_source_item(SourceCoverage('sequencing_recipes', 'modelled', 'library'))
    g.add_source_item(SourceItem('kit_geometry', 'Native genomic library and primer geometry',
        'Cambridge author manuscript, Online Methods pp. 13–14. The study-specific TruSeq '
        'revision, occupied primer sites, actual contents of the MOESM31 HP102 turnaround '
        'channel and a matching native loading record remain open.'))
    return g

def protocol_graph():return graph_for_condition()
