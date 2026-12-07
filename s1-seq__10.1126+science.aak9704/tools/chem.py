"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,molecular=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state,inferred=x.inferred)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

SOURCE='AssociatedacceptedmanuscriptNIHMS841208/PMC5234563 main30–38/Fig1A440; DOI10.1126/science.aak9704. ActualchemistrySIgated; no2018detailedprotocolsubstitution.'
@dataclass(frozen=True)
class SelectedResectedEnd:
    duplex_part:str
    tail:str
    def __post_init__(self):
        if not self.duplex_part or not self.tail or set(self.duplex_part+self.tail)-set('ACGT'):raise ValueError('explicitduplex-associatedstrandand3primeDNAtailexpected')
    def conditional_tail_removal(self):
        # A declared boundary class, not a prediction of exactS1cleavagesites/ends.
        return self.duplex_part,self.tail

STUDY_SAMPLE = ('Author-deposited S1-seq wt2.1 (GSM2263206), Extraction protocol.')

def adapter_stock(seq, *, biotin):
    sc = Scene()
    sc.strand('adapter sense', [Segment('ordered sense', seq)],
              mod5='biotin' if biotin else '')
    sc.anneal('adapter antisense', [Segment('ordered antisense', revcomp(seq))],
              to='adapter sense', pair=('ordered antisense', 'ordered sense'),
              mod5='P', mod3='inverted dT')
    return sc


def pcr_substrate():
    """Regional diagram of the two-adapter fragment in Figure 1A."""
    sc = Scene()
    sc.strand('fragment', [
        Segment('first adapter region', TRUSEQ_READ1),
        Segment('genomic duplex', 'N' * 24, placeholder=True),
        Segment('second adapter region', '[second adapter]', placeholder=True),
    ], mod5='biotin', label='Representative adapter-bearing fragment')
    sc.anneal('genomic complement', [Segment('genomic complement', 'n' * 24, placeholder=True)],
              to='fragment', pair=('genomic complement', 'genomic duplex'),
              label='Genomic duplex portion')
    return sc

def first_tagged_fragment(label='Representative first-adapter-bearing fragment'):
    """Regional first-adapter view for the retained DNA before or after shearing."""
    sc = Scene()
    adapter = Segment('first adapter region', TRUSEQ_READ1)
    genomic = Segment('paired genomic region', 'N' * 24, placeholder=True)
    complement = Segment('paired genomic complement', 'n' * 24, placeholder=True)
    sc.strand('tagged fragment', [adapter, genomic], mod5='biotin',
              label=label)
    sc.anneal('genomic complement', [complement], to='tagged fragment',
              pair=(complement.name, genomic.name), label='Paired genomic interval')
    sc.note('genomic complement', 'The deposited adapter order identifies the marked strand. The '
            'exact junction and distal sheared end remain unresolved.')
    return sc


def protocol_graph():
    g=ProtocolGraph('S1-seq — sourcecoarseoperationalroute',authority=SOURCE,representation='published_instance')
    cells = g.input('meiotic_dna', 'Meiotic yeast cells containing genomic DNA', K.MOLECULAR, primary=True)
    agarose = g.input('plug_agarose', 'Low-melting-point agarose in the later S1-seq protocol', K.CONDITION)
    embedded = g.product('embedded_cells', 'Yeast cells immobilized in the agarose plug', K.MOLECULAR,
                         inferred=True)
    plug_source = 'Mimitou and Keeney 2018, S1-seq assay, Isolation of genomic DNA in agarose plugs'
    g.react('embed', 'INFERRED — immobilize yeast cells in low-melting-point agarose', S.GENERIC,
            ((cells, R.TEMPLATE), (agarose, R.CONDITION)), (embedded,), changes_molecule=False,
            source=plug_source)
    lysis = g.input('plug_lysis_conditions', 'Yeast cell lysis conditions in the later S1-seq protocol',
                   K.CONDITION, inferred=True)
    x = g.product('in_plug_dna', 'High-molecular-weight DNA retained in the plug', K.MOLECULAR,
                  inferred=True)
    outside = g.product('plug_lysis_remainder', 'Material outside the retained DNA plug', K.MOLECULAR,
                        inferred=True)
    g.react('plug_lysis', 'INFERRED — release and retain high-molecular-weight DNA inside the plug',
            S.EXTRACTION, ((embedded, R.TEMPLATE), (lysis, R.CONDITION)), (x, outside), source=plug_source)
    g.mark_terminal(Terminal(outside.id, Disposition.UNRESOLVED, 'Composition and fate unassigned.'))
    g.declare_reviewed_scope(('meiotic_dna', agarose.id, 'embed', lysis.id, 'plug_lysis'), plug_source)
    processed = Scene.duplex(
        [Segment('retained genomic duplex interval', 'N' * 24, placeholder=True)],
        label='Paired genomic interior after processing the single-stranded tails',
    )
    processed.note('top', 'The drawn interval omits the cleavage register and native ligatable ends.')
    x = op(g, 'digest', x, 'Process the 3′ single-stranded tails in the plug', S.DIGESTION,
           reagent='S1 nuclease class from the author method; historical polishing conditions open',
           catalyst=True, state=processed,
           product='Processed genomic DNA and remaining cleavage products in the plug')
    g.declare_reviewed_scope(
        ('digest', 'digest_stock'),
        '2017 Science Fig. 1A caption reports in-plug ssDNA digestion. Mimitou and '
        'Keeney 2018 Fig. 1 identifies S1 nuclease and later T4 DNA polymerase polishing. '
        'The exact 2017 native end and polishing recipe remain open.')
    donor = adapter_stock(TRUSEQ_READ1, biotin=True)
    a = g.input('first_adapter', 'Published wt2.1 P5 adapter duplex', K.ADAPTER,
                state=donor, source=STUDY_SAMPLE)
    lig = g.input('first_ligase', 'Source first-adapter ligation reagents', K.CATALYST)
    y = g.product('first_ligated', 'First-adapter-bearing DNA and ligation companions',
                  K.MOLECULAR, state=first_tagged_fragment('Labeled genomic DNA before shearing'))
    g.react('first_ligation', 'Ligate the first adapter in the plug before sonication', S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (lig, R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.unavailable(
                'The deposit provides the ordered adapter duplex. The selected genomic '
                'end and its exact sealed junction remain unresolved.', x.state, a.state))
    extraction = g.input('plug_extraction_conditions', 'Source plug extraction procedure; '
                         'reagents and conditions unassigned', K.CONDITION)
    x = g.product('extract_product', 'Recovered DNA preparation before sonication',
                  K.MOLECULAR, state=y.state)
    nonretained = g.product('plug_nonretained', 'Material outside the recovered DNA preparation; '
                            'composition and physical form unassigned', K.MOLECULAR)
    g.react('extract', 'Extract DNA from the agarose plugs before shearing', S.EXTRACTION,
            ((y, R.TEMPLATE), (extraction, R.CONDITION)), (x, nonretained),
            source='Published Figure 1A caption.')
    g.mark_terminal(Terminal(nonretained.id, Disposition.UNRESOLVED,
                             'Nonretained material outside the sequenced route'))
    x=op(g,'sonicate',x,'Shear the DNA after first-adapter ligation',S.FRAGMENTATION,
         product='First-adapter-bearing fragments plus unlabelled DNA and other material',
         state=first_tagged_fragment())
    reference = 'Mimitou and Keeney 2018, S1-seq, §5.3 (on-bead reference)'
    selection = g.input('biotin_select_stock', 'Streptavidin magnetic beads in the author reference',
                        K.SELECTION, inferred=True, source=reference)
    enriched = g.product('biotin_recover_product', 'Biotin-enriched fragments for second-adapter ligation',
                         K.MOLECULAR, state=x.state)
    other = g.product('biotin_nonselected', 'Source nonselected material; exact composition unresolved',
                      K.MOLECULAR)
    g.react('biotin_recover', 'Purify biotin-labelled fragments from the sheared material', S.SELECTION,
            ((x, R.TEMPLATE), (selection, R.SELECTION)), (enriched, other),
            source='Associated manuscript PMC5234563, Figure 1A caption, line 440')
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Nonselected fraction; original workup and disposal remain unreviewed.'))
    # The author companion retains marked DNA on beads through second-end repair.
    repair_mix = g.input('second_end_repair_mix', 'Reference End-It DNA End-Repair enzyme mix',
                         K.CATALYST, inferred=True, source=reference)
    repair_buffer = g.input('second_end_repair_buffer', 'Reference End-It reaction buffer',
                            K.CONDITION, inferred=True, source=reference)
    nts = g.input('second_end_repair_nts', 'Reference ATP and dNTP contributions',
                  K.MOLECULAR, inferred=True, source=reference)
    repaired = g.product('second_repair_product', 'Reference bead-bound DNA with repaired sheared ends',
                         K.MOLECULAR, state=enriched.state, inferred=True)
    g.react('repair_captured_end', 'INFERRED reference — repair the second end while DNA remains captured',
            S.END_REPAIR, ((enriched, R.TEMPLATE), (repair_mix, R.CATALYST),
                           (repair_buffer, R.CONDITION), (nts, R.STRUCTURAL)),
            (repaired,), source=reference)
    x = cleanup(g, 'repair_bead_wash', repaired,
                'INFERRED reference — wash the retained DNA before second-adapter ligation')
    g.declare_reviewed_scope(
        (selection.id, repair_mix.id, repair_buffer.id, nts.id, 'repair_captured_end',
         'repair_bead_wash_condition', 'repair_bead_wash'), reference)
    # P7 has its phosphate and inverted dT on the antisense oligo in this view.
    second_donor = adapter_stock(TRUSEQ_READ2[:-1], biotin=False)
    a = g.input('second_adapter', 'Published wt2.1 P7 adapter duplex', K.ADAPTER,
                state=second_donor, source=STUDY_SAMPLE)
    lig = g.input('second_ligase', 'Source second-adapter ligation reagents', K.CATALYST)
    y = g.product('second_ligated', 'Two-adapter DNA classes and ligation companions',
                  K.MOLECULAR, state=pcr_substrate())
    g.react('second_ligation','SourceoppositeendadapterligationAFTERfragmentpurification',S.LIGATION,((x,R.TEMPLATE),(a,R.STRUCTURAL),(lig,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.unavailable(
                'The deposit provides the ordered donor duplex. The retained fragment junction '
                'at the sheared end remains unresolved.', x.state, second_donor))
    f=g.input('forward','ActualsourceforwardPCRprimerclass,wholebodyunreviewed',K.OLIGO);r=g.input('reverse','ActualsourcereversePCRprimerclass,wholebodyunreviewed',K.OLIGO)
    supplies=g.input('pcr_supplies','ActualsourcePCRsupplyinventory; identities/doses/stockpackaging behindgatedSI, notnamedfreshmastermix',K.MOLECULAR)
    poly=g.product('polymerase','ActualsourcePCRcatalyticfunction, identityunreviewed',K.CATALYST);nt=g.product('pcr_nt','ActualPCRnucleotidefunction, identities/doses/provenanceunassembled',K.MOLECULAR);other=g.product('pcr_other','OtheractualsourcePCRsupplies',K.MOLECULAR)
    g.react('pcr_components','ActualPCRsupplyfunctions, notcommercialpremixorindividualfreshdoseclaim',S.GENERIC,((supplies,R.TEMPLATE),),(poly,nt,other),changes_molecule=False)
    _, genomic_interval, _ = y.state.strands['fragment'].segs
    amplified = Scene.duplex([genomic_interval],
                             label='INFERRED — copied genomic interval within a low-cycle PCR product')
    amplified.note('top', 'The source does not establish the primer-derived ends of this selected copy.')
    amplified.strand('PCR companions', [Segment('Remaining material',
                        '[original templates, primers and other reaction material]', placeholder=True)])
    out = g.product('amp', 'Low-cycle PCR copies and reaction companions',
                    K.MOLECULAR, state=amplified, inferred=True)
    g.react('pcr','SourcelowcyclelibraryPCR',S.PCR,((y,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST),(nt,R.STRUCTURAL),(other,R.STRUCTURAL)),(out,),geometry=PCRGeometry.unavailable(y.state, reason='Figure 1A places the first biotin adapter and the second adapter at opposite ends. The 2017 supplementary methods remain inaccessible, so exact adapter junctions and primer sites remain open.'))
    loaded=g.product('loading_selected','ActualselectedlibraryDNAsequencing contribution; sourceamountunassigned',K.LIBRARY,state=out.state);rest=g.product('loading_remainder','UntransferredsourcePCRDNAstock; laterfateunassigned',K.MOLECULAR)
    g.react('loading','SourceactualselectedDNA-librarycontribution, noentirestockconsumptionassumption',S.SPLIT,((out,R.TEMPLATE),),(loaded,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actualuntransferredstock.'))
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'Trim the library adapter and map the processed endpoint to SacCer2.'},
        limitation='GSM2263206 reports 50-base single-end Illumina HiSeq 2000 acquisition. '
                   'Occupied sequencing and index contacts remain open.'))
    g.declare_reviewed_scope(('first_adapter', 'second_adapter'), STUDY_SAMPLE)
    g.declare_reviewed_scope(('first_ligation', 'extract', 'sonicate', 'biotin_recover',
                              'second_ligation', 'pcr', loaded.id),
                             'Associated Science manuscript PMC5234563 Figure 1A caption, line 440')
    g.add_source_item(SourceItem(
        'gated_si', '2017 Supplemental_material.pdf (NIHMS841208)',
        'The original supplementary Materials and Methods and Tables S1–2 could not be retrieved. '
        'The 2018 chapter Fig. 1 identifies S1 nuclease and T4 DNA polymerase polishing. Its full chemistry has not been established for the 2017 run.'))
    return g

PAGE_FILE = 's1-seq.html'


def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head('S1-seq'), '<main class="wrap"><h1>S1-seq</h1>',
        '<p><a href="01_s1_seq.html">Research notes</a></p>',
        info('Private schematic. ' + 'The selected meiotic yeast library view follows Figure 1A. The original methods supplement remains open, with both junctions and primer contacts still open. GSM2263206 supplies the ordered adapter duplexes. Inferred workup steps are identified in the workflow.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'loading_selected')),
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();r=SelectedResectedEnd('ACGT','GGA');retained,debris=r.conditional_tail_removal()
    c('selectedtailremovalretainsexplicitreleasednucleotides',retained+debris,r.duplex_part+r.tail)
    c('selectedreleasedtailisnotapredictednativeDSBcoordinate',debris,'GGA')
    try:SelectedResectedEnd('ACGT','');bad=False
    except ValueError:bad=True
    c('tailclassrequiresactualtail',bad,True)
    g=protocol_graph();c('Cell embedding precedes lysis', g.steps['plug_lysis'].inputs[0].material, 'embedded_cells')
    c('PCR consumes source supply nucleotidefunction',g.steps['pcr'].inputs[4].material,'pcr_nt')
    c('FinalDNAstockremainder retained',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('firstadapterprecedessonication',g.steps['sonicate'].inputs[0].material,'extract_product')
    c('Biotin selection retains an explicit nonselected fraction',
      g.terminals['biotin_nonselected'].disposition,Disposition.UNRESOLVED)
    c('Opposite adapter follows the retained repaired material',
      g.steps['second_ligation'].inputs[0].material,'repair_bead_wash_kept')
    c('actualgatedoriginalpreventscompletepublication',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
