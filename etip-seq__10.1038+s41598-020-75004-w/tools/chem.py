"""Private eTIP source-positive partial graph; no complete molecular/absence claim."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene, repair_and_dA_tail
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from protocol_model import role
from pcr import PCRGeometry
from illumina import P7_RC, TRIM_SEEN_IN_READ1, TRUSEQ_P5_FULL, TRUSEQ_READ2
import seqprimers as sp
from protocol_graph import DepositedReadLayout, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem
AUTHORITY='PublishedPMC7596052 Methods164–176/Introduction/Results/Fig3actualPDFp5 and modifiedordersPDFp11; publishedMOESM6notesmethodologyp1/FigS1p2. SelectedCGNday2eTIPb default; complementaryeTIPa separate actual preparation, one method.'
TRUSEQ_LT_GUIDE = (
    'Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev. C, July 2012, '
    'pp. 37–40, 63–81 and 99–117, LT index stock and workflow'
)
PCR_PRIMER_EXCEPTIONS = {
    'b_pcr': 'Published eTIPb Methods line 176 name the Illumina PCR Primer Cocktail and PCR Master Mix. '
             'Illumina documents that the cocktail anneals to the ligated TruSeq adapter ends but does not '
             'print the cocktail oligo orders; the library ends are drawn from the TruSeq adapter sequences.',
}
SOURCE_ORDERS={'top':'GTTGGATCCGATA[Bio-dT]CGC','bottom':'GGCCGCGATATCGGATCCAACT'}
TOP=SOURCE_ORDERS['top'].replace('[Bio-dT]','T')
BOTTOM=SOURCE_ORDERS['bottom']
ADAPTOR_CHEMICAL_STATE={'source_whole_orders':SOURCE_ORDERS.copy(),'backbone':'DNA','top_internal_biotin_dT_zero_based':13,'ordered_terminal_phosphates':'unassigned','local_duplex':'17bp core/bottom3T/bottom5GGCC','physical_identity':'same annealed adaptor stock; aliquoting does not alter ordering'}
SOURCE_OLIGO_EXCEPTIONS={'adaptor_top':'Published main174/actualPDFp11 prints GTTGGATCCGATA[Bio-dT]CGC: internal Bio-dT is ONE physical thymidine at zero-based13, not a missing linker/base. Generic source parser truncates at bracketed Bio-dT. Whole modified original fixture and exact physical-polymer restoration checked locally; narrow transcription-format exception only, not source absence or shared parser migration.'}

def strand_scene(which):
    sc=Scene()
    if which=='top':
        sc.strand('top',[Segment('before_biotin',TOP[:13]),Segment('physical_biotin_dT',TOP[13:14],note='Physical thymidine nucleotide with biotin, not an extra/linker-only base'),Segment('after_biotin',TOP[14:])])
    elif which=='bottom':sc.strand('bottom',[Segment('joining_5GGCC',BOTTOM[:4]),Segment('core_rc',BOTTOM[4:-1]),Segment('insert_3T',BOTTOM[-1:])])
    else:raise ValueError('Select source top or bottom')
    return sc

def adaptor_scene(end='insert', *, phosphorylated=None):
    if end not in ('insert','joining'):raise ValueError('Select insert or joining end')
    if BOTTOM[4:-1]!=revcomp(TOP) or BOTTOM[:4]!=revcomp(BOTTOM[:4]):raise ValueError('Source whole orders must pair with17bp core/self-complementaryGGCC')
    if phosphorylated is None:
        phosphorylated = end == 'joining'
    sc=Scene();sc.strand('top',[Segment('core',TOP,note='Source Bio-dT at zero-based13; exact phosphate state of ordered oligo unassigned')])
    sc.anneal('bottom',[Segment('joining_5GGCC',BOTTOM[:4]),Segment('core_rc',BOTTOM[4:-1]),Segment('insert_3T',BOTTOM[-1:])],to='top',pair=('core_rc','core'),mod5='P' if phosphorylated else '')
    sc.ligation_end('bottom','insert_3T' if end=='insert' else 'joining_5GGCC',kind='cohesive',polarity='3-prime' if end=='insert' else '5-prime',owner='adapter',text='Known source local3T/sourceDNA3A class; fullsealedmoleculesunassembled' if end=='insert' else 'Known source 5′ GGCC joining overhang; phosphate state follows the displayed stage.')
    return sc

def joined_adaptor_parts():
    return (
        Segment('first adaptor core', TOP, inferred=True),
        Segment('joined GGCC interval', BOTTOM[:4], inferred=True),
        Segment('opposite adaptor core', BOTTOM[4:-1], inferred=True),
    )


def joined_adaptor_reference():
    parts = joined_adaptor_parts()
    scene = Scene.duplex(parts, label='INFERRED — fully sealed local joining adaptor')
    scene.junction('top', parts[0].name, parts[1].name)
    scene.note('top', 'The opposite-strand seal is at the other edge of the GGCC interval. '
               'The two source biotin-dT residues are in the adaptor cores.')
    return scene


def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[unassembled]',placeholder=True)]);return sc

def adapter_bearing_fragment(label, insert, *, read1_interval=False):
    """Regional library duplex with unassigned sequencing adapters."""
    scene = Scene()
    captured = tuple(insert)
    if read1_interval:
        captured += (Segment('Read-backed TruSeq-compatible Read 1 read-through interval',
                             TRIM_SEEN_IN_READ1, inferred=True),)
    scene.strand('fragment', (
        Segment('left sequencing adaptor region', '[adaptor]', placeholder=True),
        *captured,
        Segment('right sequencing adaptor region', '[adaptor]', placeholder=True),
    ), label=label)
    opposite = complement_segments(captured)
    scene.anneal('DNA complement', opposite, to='fragment',
                 pair=(opposite[-1].name, captured[0].name), label='Captured DNA duplex portion')
    return scene

class Builder:
    def __init__(self,g,x):self.g=g;self.x=x
    def inp(self,key,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.inp(key,label,K.CATALYST,R.CATALYST)
    def op(self,key,label,ports=(),kind=S.MAGIC,product=None,state=None,**kw):
        y=self.g.product(key+'_product',product or 'Actual source preparation; whole heterogeneous molecules/end distributions/conversion/byproduct fates unassembled',K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Source positive operation; exact occupied substrates/full molecular products, conversion and off-products remain unassembled, not an absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y;return y
    def cleanup(self,key,label,ports=(),state=None):
        y=self.g.product(key+'_kept','Actual retained workup fraction; recovery/carryover unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_excluded','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(ports)+(self.inp(key+'_conditions',label),),(y,w));self.g.discard(w,'Source workup fraction excluded, not quantitative molecular purity.');self.x=y
    def allocate(self, key, label, selected, rest):
        used = self.g.product(key + '_selected', selected, K.MOLECULAR, state=self.x.state)
        remainder = self.g.product(key + '_remainder', rest, K.MOLECULAR, state=self.x.state)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), (used, remainder),
                     changes_molecule=False)
        self.g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, rest))
        self.x = used
        return used
    def components(self,key,label,items):
        stock=self.g.input(key,label,K.MOLECULAR);out=[];ports=[]
        for suffix,kind,role,text in items:
            y=self.g.product(key+'_'+suffix,text,kind);out.append(y);ports.append((y,role))
        self.g.react(key+'_components','Inventory decomposition of source supplies; not physical separation or extra fresh additions',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False)
        return tuple(ports)

def protocol_graph():
    return preparation_graph('b')

def preparation_graph(branch='b'):
    if branch not in ('a','b'):raise ValueError('Select eTIPa or eTIPb, not a synthetic combined-IP split')
    g=ProtocolGraph('eTIP'+branch+'-seq selectedCGNday2 preparation',authority=AUTHORITY,representation='published_instance')
    x=g.input('cgn','Actual sourceprepared day2CGN culture100mm dish; upstreamanimal/culture outside graph',K.BIOLOGICAL,primary=True);b=Builder(g,x)
    g.add_source_item(SourceItem('fraction_identity', 'P1 and P2 physical fractions',
                                 'Published Results, Fig. 1 and Supplementary Fig. S1.'))
    g.add_source_item(SourceItem('modification', 'Internal biotin-dT in the joining adaptor',
                                 'Published Methods, eTIPb adaptor orders, p. 11.'))
    g.add_source_item(SourceItem(
        'native_library_geometry', 'Native sequencing adapters and occupied primers',
        'Published sequencing Methods and the conditional TruSeq reference support '
        'the library class. The exact ordered study adapters, occupied PCR and '
        'run primers, and physical index acquisition remain open.'))
    b.op('etoposide','Source0.5mMetoposide15minserumfreemedium',ports=(b.inp('etoposide_reagent','Actual0.5mMetoposide',K.MOLECULAR,R.STRUCTURAL),b.inp('etoposide_conditions','Actual15minsourceprogramme')),product='Sourceetoposide-trappedtopoIIbeta/DNAmixedcomplexclasses; occupancy/unreactedmaterialunassembled')
    b.op('lysis','Source1percentsarkosyl/23Gneedle/CsClfinal.5M',ports=(b.inp('lysis_conditions','Actualsarkosyl/CsCl sourceconditions'),))
    b.op('sonicate','Sourcemicroprobesonication/dilute3volTEST100',ports=(b.inp('sonication_conditions','ActualTEST100Tris7.5/EDTA100mMNaCl/Triton/PIC; no inventedsonicationdose'),))
    sup=g.product('ip_supernatant','SourceactualsupernatantforIP',K.MOLECULAR);other=g.product('nonselected_lysate','NonselectedmaterialbeforeIP; sourceyield/exactseparationunassigned',K.MOLECULAR)
    g.react('select_supernatant','Source selects actual supernatant; separating operation parameters unassigned',S.SPLIT,((b.x,R.TEMPLATE),),(sup,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'No sourcequantityorfateassigned'));b.x=sup
    beads=g.input('ip_beads','Actualanti-topoIIbeta3B6coatedProteinGmagneticbeads; preparedselectioncomplex/factoryunassembled',K.SELECTION)
    bound=g.product('ip_bound','ActualselectedtopoIIbeta-DNAbeadassociatedpreparation',K.MOLECULAR);waste=g.product('ip_unbound','ActualunboundIPfraction',K.WASTE)
    g.react('ip','Sourceovernight4Canti-topoIIbetaProteinGIP',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(beads,R.SELECTION)),(bound,waste));g.discard(waste,'Excludedsourceunboundfraction, not complete recovery');b.x=bound;b.cleanup('ip_wash','Source3xTEST200wash')
    def recover(prefix):
        b.op(prefix+'_digest','SourceRNaseA/proteinaseK recovery; exactdosesunassigned',ports=(b.cat(prefix+'_rnase_a','ActualRNaseA'),b.cat(prefix+'_pk','ActualproteinaseK')),kind=S.DEPROTEINIZATION,state=b.x.state)
        b.cleanup(prefix+'_organic','Sourcephenol/chloroformextraction',state=b.x.state)
        b.cleanup(prefix+'_ethanol','Sourceethanolprecipitationwithglycogencarrier',ports=(b.inp(prefix+'_glycogen','Actualsourceglycogen molecularcarrier',K.MOLECULAR,R.STRUCTURAL),),state=b.x.state)
    def finish(prefix,cycles,is_a=False):
        if is_a:
            insert = Construct(b.x.state.strands['top'].segs,
                               name='Interior inherited from the selected sheared fraction')
            blunt = Scene.duplex(insert.segments, label='Representative end-repaired TruSeq LT duplex')
            blunt.note('top', 'The same sheared interior is retained. The kit reference supplies blunt end geometry.')
            b.op(prefix+'_library_repair', 'INFERRED — end-repair the sheared fragment',
                 ports=(b.cat(prefix+'_end_repair_mix', 'TruSeq LT End Repair Mix'),),
                 kind=S.END_REPAIR, state=blunt, source=TRUSEQ_LT_GUIDE)
            b.cleanup(prefix+'_repair_cleanup', 'INFERRED — clean up the end-repaired DNA',
                      state=blunt)
            tailed = dA_tailed_scene(repair_and_dA_tail(insert, inferred=True),
                                     label='TruSeq LT duplex with opposing 3′ dA tails')
            b.op(prefix+'_library_tail', 'INFERRED — add 3′ dA overhangs',
                 ports=(b.cat(prefix+'_tail_mix', 'TruSeq LT A-Tailing Mix'),),
                 kind=S.TAILING, state=tailed, source=TRUSEQ_LT_GUIDE)
            geometry = reported_adapter_end(
                'TruSeq LT compatible adapter terminus', kind='cohesive', polarity='3-prime',
                terminal_sequence='T', inferred=True, substrate_scenes=(tailed,),
                statement='Illumina guide 15026486 Rev. C, pp. 67 and 103, specifies a single '
                          '3′ T on the adapter. The study index, lot and full strands remain open.')
            adapter = b.inp(prefix+'_sequencing_adaptor', 'TruSeq LT indexed adapter contribution',
                            K.ADAPTER, R.STRUCTURAL, state=geometry.scenes[0],
                            inferred=True, source=TRUSEQ_LT_GUIDE)
            lt_index = role(
                'TruSeq LT single P7 index', length_bp=6,
                molecular_feature=feature(
                    f'etipa.{prefix}.p7_index', 'sample_index', 'whitelist',
                    whitelist='Illumina 15026486 Rev. C, Table 14, pp. 37–40'))
            adapter[0].state.strand('kit index region', [lt_index],
                                    label='TruSeq LT index family; member unassigned')
            right_tail = tailed.strands['top'].segs[-1]
            left_tail = tailed.strands['bottom'].segs[-1]
            boundary = Construct([
                Segment('Left junction adapter dT', revcomp(left_tail.top),
                        inferred=True),
                *insert,
                right_tail,
            ], name='Regional eTIPa ligated interval')
            adapted_state = adapter_bearing_fragment(
                'INFERRED — adapter-bearing eTIPa duplex with both junction-base pairs', boundary)
            adapted_state.strand('kit index region', [lt_index],
                                 label='TruSeq LT P7 index; occupied site unassigned')
            b.op(prefix+'_library_adapter', 'INFERRED — ligate the indexed sequencing adapters',
                 ports=(adapter, b.cat(prefix+'_ligase_mix', 'TruSeq LT Ligation Mix')),
                 kind=S.LIGATION, state=adapted_state, geometry=geometry, source=TRUSEQ_LT_GUIDE)
            b.cleanup(prefix+'_ligation_cleanup', 'INFERRED — retain adapter-ligated DNA after cleanup',
                      state=adapted_state)
            primers = b.components(prefix+'_primer_mix', 'TruSeq LT PCR Primer Cocktail',
                                   [('forward', K.OLIGO, R.STRUCTURAL, 'Forward primer, order unassigned'),
                                    ('reverse', K.OLIGO, R.STRUCTURAL, 'Reverse primer, order unassigned')])
            master = b.cat(prefix+'_pcr_master', 'TruSeq LT PCR Master Mix')
            copied_interval = Construct(b.x.state.strands['fragment'].segs[1:-1],
                                        name='Copied eTIPa insert and dA/dT junction-base pairs')
            amplified = adapter_bearing_fragment(
                'INFERRED — eTIPa PCR copy through both ligation boundaries', copied_interval)
            amplified.strand('kit index region', b.x.state.strands['kit index region'].segs,
                             label='Copied LT P7 identifier role; member unassigned')
            b.op(prefix+'_library_pcr', f'Amplify the cleaned adapter-bearing fragments for {cycles} cycles',
                 ports=primers+(master,), kind=S.PCR, source=AUTHORITY + ' ' + TRUSEQ_LT_GUIDE,
                 state=amplified,
                 geometry=PCRGeometry.unavailable(
                     b.x.state, reason='The study reports ten cycles. Exact adapter members, '
                                       'primer orders and native contacts remain unresolved.'))
            b.cleanup(prefix+'_pcr_cleanup',
                      'INFERRED — retain the amplified TruSeq LT library after AMPure XP cleanup',
                      ports=(b.inp(prefix+'_pcr_cleanup_beads', 'TruSeq LT guide AMPure XP beads'),),
                      state=b.x.state)
        else:
            retained_junction = b.x.state.strands['top'].segs
            insert = Construct((
                Segment('first captured DNA arm', 'N' * 12, placeholder=True),
                *retained_junction,
                Segment('second captured DNA arm', 'N' * 12, placeholder=True),
            ), name='Selected captured eTIPb chimera')
            blunt = Scene.duplex(insert.segments, label='INFERRED — blunt end-repaired chimera')
            b.op(prefix+'_library_repair', 'End-repair the bead-bound fragments',
                 ports=(b.cat(prefix+'_repair_enzymes', 'End-repair enzymes, identities unassigned'),),
                 kind=S.END_REPAIR, state=blunt)
            tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphates=(None, None)),
                                     label='Bead-bound DNA with opposing 3′ dA overhangs')
            b.op(prefix+'_library_tail', 'dA-tail the end-repaired bead-bound fragments',
                 ports=(b.cat(prefix+'_tail_enzymes', 'dA-tailing enzyme, identity unassigned'),),
                 kind=S.TAILING, state=tailed)
            library_source = 'Published PMC7596052, eTIPb-seq Methods line 176'
            geometry = reported_adapter_end(
                'TruSeq indexed adapter terminus', kind='cohesive', polarity='3-prime',
                terminal_sequence='T', inferred=True, substrate_scenes=(tailed,),
                statement='INFERRED — standard TruSeq chemistry: the Methods name a paired-end '
                          'adaptor with the Illumina PCR Primer Cocktail and PCR Master Mix, and '
                          'DRR155003 read-through matches the TruSeq index adapter. The single 3′ T '
                          'follows Illumina guide 15026486 Rev. C, pp. 67 and 103. The index member is unassigned.')
            adaptor = b.inp(prefix+'_sequencing_adaptor', 'INFERRED — TruSeq indexed paired-end adaptor',
                            K.ADAPTER, R.STRUCTURAL, state=geometry.scenes[0], inferred=True,
                            source=library_source + '; ' + TRUSEQ_LT_GUIDE)
            terminal_t = Segment('Adapter-derived dT', 'T', inferred=True)
            terminal_a = tailed.strands['top'].segs[-1]
            joined = Construct((
                Segment('TruSeq adapter paired stem', TRUSEQ_P5_FULL[-13:-1], inferred=True),
                terminal_t, *insert, terminal_a,
                Segment('TruSeq adapter paired stem (opposite end)', revcomp(TRUSEQ_READ2)[1:13],
                        inferred=True),
            ), name='INFERRED — TruSeq adapter-ligated eTIPb chimera')
            ligated_view = ligation_product_scene(
                joined, insert.segments[0].name, terminal_a.name,
                label='INFERRED — TruSeq adapter stems sealed to both chimera ends')
            ligated_view.note('top', 'Window on the paired adapter stems; the forked arms and index lie outside.')
            b.op(prefix+'_library_adapter', 'INFERRED — ligate the TruSeq paired-end adaptor',
                 ports=(adaptor, b.cat(prefix+'_library_ligase', 'Sequencing-adaptor ligase, identity unassigned')),
                 kind=S.LIGATION, state=ligated_view, source=library_source, geometry=geometry)
            master=b.components(prefix+'_pcr_master','ONEactualIlluminaPCRmastermix; sourcevolumeunassigned',[
                ('enzyme',K.CATALYST,R.CATALYST,'PCRenzymecomponentofsameactualmaster'),('nts',K.MOLECULAR,R.STRUCTURAL,'PCRnucleotidecomponentofsameactualmaster'),('buffer',K.CONDITION,R.CONDITION,'PCRbuffercomponentofsameactualmaster')])
            primers=b.components(prefix+'_primer_cocktail','ONEactualIlluminaPCRprimercocktail; volumeunassigned',[
                ('forward',K.OLIGO,R.STRUCTURAL,'Actualcocktailforwardprimerclass, exactwholebodyunassembled'),('reverse',K.OLIGO,R.STRUCTURAL,'Actualcocktailreverseprimerclass, exactwholebody/indexunassembled')])
            index = Segment('TruSeq sample index, member unassigned', 'N' * 6, placeholder=True,
                            inferred=True, feature=feature('etipb.i7', 'sample_index', 'unknown'))
            library = Construct((
                Segment('TruSeq universal adapter arm', TRUSEQ_P5_FULL[:-1], inferred=True),
                terminal_t, *insert, terminal_a,
                Segment('TruSeq index adapter arm before the index', revcomp(TRUSEQ_READ2)[1:],
                        inferred=True),
                index,
                Segment('P7 complement', P7_RC, inferred=True),
            ), name='INFERRED — amplified TruSeq eTIPb library')
            amplified = Scene.duplex(list(library), label=library.name)
            amplified.junction('top', terminal_t.name, insert.segments[0].name, 'Copied adapter-to-chimera boundary')
            amplified.junction('top', terminal_a.name, library.segments[-3].name, 'Copied chimera-to-adapter boundary')
            amplified.note('top', 'Read 1 read-through in DRR155003 matches the index-side adapter interval.')
            b.op(prefix+'_pcr', f'Amplify the adapter-bearing eTIPb fragments for {cycles} cycles',
                 ports=master+primers, kind=S.PCR, source=library_source,
                 product='Amplified copies of the retained joining-adaptor interval; parent biotin is not copied.',
                 state=amplified,
                 geometry=PCRGeometry.unavailable(
                     b.x.state, reason='The Illumina PCR Primer Cocktail anneals to the ligated adapter '
                                       'ends; Illumina does not print its oligo orders.'))
            b.cleanup(prefix+'_ampure', 'Purify the PCR products with AMPure XP; ratio and elution volume unassigned',
                      state=b.x.state)
            g.declare_reviewed_scope((
                prefix+'_library_repair', prefix+'_library_tail', adaptor[0].id,
                prefix+'_library_adapter', prefix+'_pcr', prefix+'_ampure',
                prefix+'_ampure_conditions',
            ), library_source)
        run_source = 'Published PMC7596052 Methods, eTIPa/eTIPb sequencing, lines 170 and 176'
        assay = prefix + '_bioanalyzer'
        aliquot = g.product(assay + '_selected', 'Library aliquot for Bioanalyzer', K.QC,
                            state=b.x.state)
        stock = g.product(assay + '_remainder', 'Library stock retained for sequencing',
                          K.MOLECULAR, state=b.x.state)
        g.react(assay, 'Withdraw a separate aliquot for library QC', S.SPLIT,
                ((b.x, R.TEMPLATE),), (aliquot, stock), changes_molecule=False,
                source=run_source)
        bioanalyzer = g.input(assay + '_instrument', 'Agilent 2100 Bioanalyzer', K.CONDITION,
                              source=run_source)
        measured = g.product(assay + '_measured', 'Assayed library QC aliquot', K.QC)
        g.react(assay + '_measure', 'Assess the aliquot on the Agilent 2100 Bioanalyzer',
                S.GENERIC, ((aliquot, R.TEMPLATE), (bioanalyzer, R.CONDITION)), (measured,),
                changes_molecule=False, source=run_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independent analytical material.'))
        g.declare_reviewed_scope((assay, bioanalyzer.id, assay + '_measure'), run_source)
        b.x = stock
        lib = g.product(prefix + '_library', 'Selected eTIP library at HiSeq acquisition',
                        K.LIBRARY, state=b.x.state)
        instrument = g.input(prefix + '_hiseq_2000', 'Illumina HiSeq 2000',
                             K.CONDITION, source=run_source)
        submit = prefix + '_load'
        g.react(submit, 'Submit library for paired-end sequencing', S.GENERIC,
                ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, submit, lib.id), run_source)
        deposit = ()
        limitation = ('The paper describes paired 100-base HiSeq 2000 reads. Exact '
                      'stock, index acquisition and full sequencing-primer placement remain open.')
        if branch == 'b':
            deposit = (DepositedReadLayout(
                'DRR155003', (('Read 1', 101), ('Read 2', 101)),
                'https://www.ebi.ac.uk/ena/browser/view/DRR155003',
            ),)
        exact = {}
        if branch == 'b':
            exact = dict(library=Construct(lib.state.strands['top'].segs, 'INFERRED — eTIPb TruSeq library'),
                         primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1']),
                         unassigned_roles=('Index 1 (i7)',))
            limitation = ('The paper describes paired 100-base HiSeq 2000 reads. Read primer contacts '
                          'follow the inferred TruSeq adapter arms. The index member and index-read '
                          'acquisition are not reported.')
        g.sequence(lib, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                      read_lengths={'Read 1': 100, 'Read 2': 100},
                                      read_uses={'Read 1': 'include', 'Read 2': 'include'},
                                      deposited_reads=deposit, limitation=limitation, **exact))
    if branch=='a':
        p1=g.product('p1','ActualTEST500-retainedbeadP1; mostlycovalentG, notpure',K.MOLECULAR);p2=g.product('p2','ActualTEST500releasedP2 includingTandresealedG, notpure',K.MOLECULAR)
        g.react('salt_fractionate','SourceTEST5004CphysicalP1/P2fractionation',S.CLEANUP,((b.x,R.TEMPLATE),b.inp('test500','ActualTEST500.5MNaCl')),(p1,p2))
        g.declare_reviewed_scope(
            ('test500', 'salt_fractionate'),
            'Published PMC7596052 JATS line 168 and Supplementary Fig. S1, physical P1/P2 separation.')
        for prefix,fraction in [('p1',p1),('p2',p2)]:
            b.x=fraction;recover(prefix)
            sheared = Scene.duplex(
                [Segment('Sheared genomic duplex interior', 'N' * 24, placeholder=True,
                         note='Schematic span from this fraction')],
                label='Representative interior of the sheared fragment')
            sheared.note('top', 'Before end repair the source does not assign individual terminal structures.')
            b.op(prefix + '_covaris', 'Shear this DNA fraction to approximately 200 bp with Covaris S2',
                 ports=(b.inp(prefix + '_shear', 'Covaris S2 conditions; exact dose unassigned'),),
                 kind=S.FRAGMENTATION, state=sheared,
                 source='Published PMC7596052 JATS line 170, eTIPa-seq library preparation')
            b.allocate(prefix+'_library_input','SI6FigS1p2 reports485ng DNAusedforsequencing; actualkitinputdilution/allocationunassembled','Actualsource485ngsequencingpreparationclass; not a new reagent dose','UntransferredDNAstock/fateunassigned')
            finish(prefix,10,True)
            g.declare_reviewed_scope(
                tuple(prefix + suffix for suffix in (
                    '_digest', '_rnase_a', '_pk', '_organic', '_organic_conditions',
                    '_ethanol', '_ethanol_conditions', '_glycogen', '_covaris', '_shear',
                    '_library_pcr')),
                'Published PMC7596052 JATS lines 168–170, separate P1 and P2 recovery, '
                'Covaris shearing and ten-cycle TruSeq LT PCR. Exact stock orders remain open.')
    else:
        wash_source = 'Published PMC7596052 JATS line 174 and Figure 3A, eTIPb pre-blunting wash'
        b.cleanup('test200_wash', 'Wash the immunocaptured bead fraction with TEST-200',
                  state=b.x.state)
        g.declare_reviewed_scope(('test200_wash', 'test200_wash_conditions'), wash_source)
        insert = Construct([Segment('Topo II-associated DNA interior', 'X' * 24, placeholder=True)])
        blunt = Scene.duplex(list(insert), label='Representative blunt on-bead DNA fragment')
        b.op('blunt','SourceT4DNApolymerasebluntingofshearedends',ports=(b.cat('blunt_t4pol','ActualT4DNApolymerase'),b.inp('blunt_conditions','Sourcebluntingconditions/dosesunassembled')),kind=S.END_REPAIR,state=blunt)
        tail=b.components('tail_module','ActualNEBNextdA-tailingmodule; quantity/formulationunassigned',[
            ('klenow',K.CATALYST,R.CATALYST,'SourceKlenowfragment inactualmodule'),('nucleotide',K.MOLECULAR,R.STRUCTURAL,'dA-tailingnucleotideclass ofactualsourceoperation; stock/doseunassigned'),('buffer',K.CONDITION,R.CONDITION,'SourceNEBreactionbuffer/PICactualco-components')])
        tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None),
                                 label='Representative on-bead dA-tailed duplex')
        b.op('tail','Source3dA-tailingonbeads',ports=tail,kind=S.TAILING,state=tailed)
        at=g.input('adaptor_top','Sourcewholemodifiedtopoligo, terminalorderedphosphateunassigned',K.OLIGO,state=strand_scene('top'),chemical_state={'source_ordering':SOURCE_ORDERS['top'],'backbone':'DNA','internal_biotin_dT_zero_based':13,'five_prime_ordered_modification':'unassigned'})
        ab=g.input('adaptor_bottom','Sourcewholebottomoligo; notabarcodeorUMI',K.OLIGO,state=strand_scene('bottom'),chemical_state={'source_ordering':SOURCE_ORDERS['bottom'],'backbone':'DNA','five_prime_ordered_modification':'unassigned'})
        ad=g.product('adaptor_duplex','Actualequimolarboil5min/slowcoolDNAadaptorstock; nucleotidelocalgeometryknown',K.OLIGO,state=adaptor_scene(),chemical_state=ADAPTOR_CHEMICAL_STATE.copy())
        g.react('adaptor_anneal','Sourceequimolaroligosboilingwater5min/slowcoolRT',S.BINDING,((at,R.TEMPLATE),(ab,R.STRUCTURAL),b.inp('anneal_conditions','Actualsourceannealprogramme')),(ad,))
        aq = g.product('adaptor_qc', 'Analytical PAGE aliquot of the annealed adapter stock',
                       K.QC, state=ad.state, chemical_state=ADAPTOR_CHEMICAL_STATE.copy())
        used=g.product('adaptor_ligation_stock','Source1.5uMadaptorligationallocation; amountunassigned',K.OLIGO,state=ad.state,chemical_state=ADAPTOR_CHEMICAL_STATE.copy());rest=g.product('adaptor_remainder','Actualuntransferredadaptorstock; amountunassigned',K.OLIGO,state=ad.state,chemical_state=ADAPTOR_CHEMICAL_STATE.copy())
        g.react('adaptor_allocations','ActualPAGEQC/adaptorligationallocation/remainder, amountsunassigned',S.SPLIT,((ad,R.TEMPLATE),),(aq,used,rest));g.mark_terminal(Terminal(aq.id,Disposition.QC,'ActualsourcePAGEannealingcheck'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Noinventedadaptorstockvolume'))
        joined_insert = Scene()
        stock_top = used.state.strands['top'].segs
        joining_end, paired_core, _ = used.state.strands['bottom'].segs
        joined_insert.strand('top', stock_top, label='Retained adaptor interval on the first ligation product')
        joined_insert.anneal('bottom', (joining_end, paired_core), to='top',
                             pair=('core_rc', 'core'))
        joined_insert.ligation_end('bottom', joining_end.name, kind='cohesive',
                                   polarity='5-prime', owner='adapter')
        joined_insert.note('bottom',
                           'The DNA-facing dT and seal are outside this crop. The distal GGCC '
                           'overhang remains exposed for PNK and the second ligation.')
        # Only the later PNK product has an assigned 5′ phosphate.
        b.op('first_ligation','Source1.5uMadaptor/12000UT4ligase/5percentPEG/22C6h',ports=((used,R.STRUCTURAL),b.cat('first_t4ligase','Actual12000UT4DNAligasefirstreaction'),b.inp('first_ligation_conditions','Source5percentPEG8000/NEBbuffer/PIC')),kind=S.LIGATION,state=joined_insert,geometry=AdapterLigationGeometry.known('cohesive',b.x.state,used.state,statement='SourceDNA3A/sourceadapterbottom3T class known; actualgenomicends/Poccupancy/sealedwholejunctionunassembled'))
        phosphorylated_end = deepcopy(b.x.state)
        phosphorylated_end.strands['bottom'].mod5 = 'P'
        phosphorylated_end.note('bottom', 'Selected GGCC-bearing end after the reported 5′ phosphorylation.')
        pnk_product=g.product('pnk_product','Sourceintended5P-adaptorendclasseswithinbeadcomplex; fulloccupancy/unreactedendsunassembled',K.MOLECULAR,state=phosphorylated_end)
        joining_ends=g.product('copresent_joining_ends','SAMEsourceadaptorendinventorycopresentinPNKproduct; nofreshadditionorphysicalseparation',K.OLIGO,state=phosphorylated_end,chemical_state={'copresent_with':'pnk_product','source_class':'intended5P/GGCCadaptorends','occupancy':'unassembled'})
        g.react('pnk','SourceT4PNKphosphorylatesadaptor5endsAFTERfirstligation',S.PHOSPHORYLATION,((b.x,R.TEMPLATE),b.cat('pnk_enzyme','ActualT4PNK'),b.inp('pnk_conditions','ActualsourcePNKconditions/doseunassigned')),(pnk_product,joining_ends));b.x=pnk_product
        joined = joined_adaptor_reference()
        b.op('second_ligation','SourcefreshT4DNAligase16Covernightrotating adaptorjoining',ports=((joining_ends,R.STRUCTURAL),b.cat('second_t4ligase','ActualsecondT4DNAligasereaction; doseunassigned'),b.inp('second_ligation_conditions','Actual16Covernightcontinuousrotation')),kind=S.LIGATION,state=joined,geometry=AdapterLigationGeometry.known('cohesive',joining_ends.state,statement='KnownselfcompatibleGGCC5overhang/sourcePNKintended5P; wholeoccupiedsame/intercomplexsealedproductsunassembled'))
        g.annotate(DetailView(
            'second_ligation', 'INFERRED — local product of sealing the GGCC joining ends',
            'The printed adaptor orders predict this local duplex when both phosphodiester bonds seal. '
            'The genomic junctions and actual product occupancy remain unassigned.',
            joined,
        ))
        b.op('stop','Sourceice10mMEDTAstop',ports=(b.inp('stop_conditions','Actual10mMEDTAonice'),),kind=S.QUENCHING,state=b.x.state)
        recover('b_recover')
        retained_junction = b.x.state
        terminal_source = 'Published PMC7596052 JATS line 176, terminal adaptor processing'
        b.op('terminal_biotin_removal', 'Remove terminal adaptor biotinylated nucleotides',
             ports=(b.cat('terminal_t4pol', 'Fresh T4 DNA polymerase'),
                    b.inp('terminal_dntp', 'Supplied dATP and dTTP', K.MOLECULAR, R.STRUCTURAL),
                    b.inp('terminal_conditions', 'Source incubation dose and time unassigned')),
             kind=S.CHEMICAL_CONVERSION, source=terminal_source,
             product='DNA after terminal adaptor processing; internal biotin-bearing junction class retained. '
                     'Exact terminal products and off-products remain open.',
             state=retained_junction)
        b.cleanup('terminal_biotin_workup', 'Recover purified DNA after terminal-adaptor processing',
                  state=b.x.state)
        b.op('b_covaris', 'Shear DNA while retaining a selected internal joining junction',
             ports=(b.inp('b_shear_conditions', 'Source Covaris shearing to roughly 200 bp'),),
             kind=S.FRAGMENTATION, state=b.x.state,
             product='Sheared genomic population with a conditional retained internal biotin-bearing junction')
        sb=g.input('streptavidin_beads','ActualDynabeadsMyOneStreptavidinC1',K.SELECTION);yes=g.product('biotin_captured','Actualstreptavidinbead-associatedDNA; notpurejunction-only',K.MOLECULAR,state=b.x.state);no=g.product('biotin_unbound','ActualexcludedunboundDNAfraction',K.WASTE)
        g.react('biotin_capture','SourcebiotinylatedfragmentcaptureAFTERterminalprocessing/Covaris',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(sb,R.SELECTION)),(yes,no));g.discard(no,'Actualsourceunboundfractionexcluded; recoveryunassigned');b.x=yes;b.cleanup('biotin_wash','Source3xTweenwash',state=b.x.state)
        g.declare_reviewed_scope(('b_covaris', sb.id, 'biotin_capture', 'biotin_wash_conditions',
                                  'biotin_wash'), 'Published PMC7596052, eTIPb-seq Methods line 176')
        finish('b',15)
        g.declare_reviewed_scope(
            ('blunt', 'blunt_t4pol', 'blunt_conditions', 'tail_module',
             'tail_module_components', 'tail', 'adaptor_top', 'adaptor_bottom',
             'adaptor_anneal', 'anneal_conditions', 'adaptor_allocations',
             'first_ligation', 'first_t4ligase', 'first_ligation_conditions',
             'pnk', 'pnk_enzyme', 'pnk_conditions', 'second_ligation',
             'second_t4ligase', 'second_ligation_conditions', 'stop', 'stop_conditions',
             'b_recover_digest', 'b_recover_pk', 'b_recover_rnase_a', 'b_recover_organic',
             'b_recover_organic_conditions', 'b_recover_ethanol',
             'b_recover_ethanol_conditions', 'b_recover_glycogen'),
            'Published PMC7596052 JATS line 174 and Figure 3A, on-bead end processing '
            'through adaptor joining and DNA recovery; no site-occupancy claim')
        g.declare_reviewed_scope(
            ('terminal_biotin_removal', 'terminal_t4pol', 'terminal_dntp',
             'terminal_conditions', 'terminal_biotin_workup', 'terminal_biotin_workup_conditions',
             'b_shear_conditions', 'b_repair_enzymes', 'b_tail_enzymes', 'b_library_ligase',
             'b_pcr_master', 'b_pcr_master_components', 'b_primer_cocktail',
             'b_primer_cocktail_components'),
            'Published PMC7596052 JATS line 176, terminal processing, Covaris and '
            'library reaction stock classes; no precise stock composition claim')
    g.declare_reviewed_scope(
        ('cgn', 'etoposide', 'etoposide_reagent', 'etoposide_conditions',
         'lysis', 'lysis_conditions', 'sonicate', 'sonication_conditions',
         'select_supernatant', 'ip_beads', 'ip', 'ip_wash', 'ip_wash_conditions'),
        'Published PMC7596052 JATS lines 162 and 166, prepared rat neurons and immunocapture')
    if branch == 'a':
        g.cover_source_item(SourceCoverage('fraction_identity', 'modelled', 'salt_fractionate'))
        g.cover_source_item(SourceCoverage('modification', 'not applicable',
                                           reason='The joining adaptor belongs to eTIPb.'))
    else:
        g.cover_source_item(SourceCoverage('fraction_identity', 'not applicable',
                                           reason='P1/P2 separation belongs to eTIPa.'))
        g.cover_source_item(SourceCoverage('modification', 'modelled', 'adaptor_anneal'))
        g.cover_source_item(SourceCoverage(
            'native_library_geometry', 'modelled', 'b_pcr',
            reason='Reviewed 2026-12-21 under the standard-vendor-chemistry rule: the eTIPb Methods '
                   '(line 176) name a paired-end adaptor, PCR Primer Cocktail and PCR Master Mix from '
                   'Illumina; the same study uses the TruSeq DNA LT kit for eTIPa, and DRR155003 Read 1 '
                   'read-through matches the TruSeq index adapter. The TruSeq adapter arms, 3′ T and '
                   'read primers are drawn as inferred from Illumina guide 15026486 Rev. C; the index '
                   'member stays a placeholder and the cocktail oligo orders are not printed by Illumina.'))
    return g

PAGE_FILE = 'etip-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    title = 'eTIPb-seq endogenous rat chromatin DNA'
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>Etoposide traps topoisomerase IIβ on DNA in rat cerebellar granule neurons. '
        'A biotinylated adaptor joins DNA ends held together in the immunocaptured complex, '
        'and paired reads identify the joined genomic intervals. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the sequencing adaptor, PCR primer cocktail and read primers are standard '
             'Illumina TruSeq chemistry, drawn from Illumina guide 15026486 Rev. C. The Methods name '
             'an Illumina paired-end adaptor and PCR reagents; the index member is unassigned.'),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>Join internal adaptors and finish the sequencing library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'b_pcr_product',
                                                    stop_steps={'first_ligation'})),
        '<details><summary>Full eTIPb preparation and separate quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'b_library')), '</details>',
        SequencingReadout(
            'b_library',
            caption='INFERRED — eTIPb TruSeq library with read and index primer contacts.',
            note='The two mates identify the genomic intervals brought together by the internal '
                 'joining adaptor. The study maps each mate independently, excludes reads that start '
                 'with the joining adaptor and retains pairs with two unique alignments. The archive '
                 'stores 101 bases per mate in DRR155003; the Methods report 100.',
            reads=(SourceRead('Read 1', 100, 'One end of the adaptor-joined chromatin fragment', 'include'),
                   SourceRead('Read 2', 100, 'Opposite end of the same fragment', 'include'))),
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '<p class="research-notes"><a href="01_etip-seq.html">Research notes</a></p></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();a=preparation_graph('a')
    c('ModifiedTisONEphysicalbase',len(TOP),17)
    c('Bio-dTsitephysicalT',TOP[13],'T')
    c('Wholemodifiedsourcepolymer',SOURCE_ORDERS['top'].replace('[Bio-dT]','T'),TOP)
    c('Wholebottomsource',len(BOTTOM),22)
    c('Literalcorepairs',revcomp(TOP),BOTTOM[4:-1]);adaptor_scene();adaptor_scene('joining')
    c('SourceGGCCjoiningoverhang',BOTTOM[:4],revcomp(BOTTOM[:4]))
    c('Sourcebottom3T',BOTTOM[-1],'T')
    c.raises('Rejectunknownroute',lambda:preparation_graph('synthetic'))
    c('Firstligusesactualadaptorallocation',g.steps['first_ligation'].inputs[1].material,'adaptor_ligation_stock')
    c('PNKAFTERfirstligation',g.steps['pnk'].inputs[0].material,'first_ligation_product')
    c('Secondligfreshenzyme',g.steps['second_ligation'].inputs[2].material,'second_t4ligase')
    c('Secondligusescopresentadaptorendsnotfreshstock',g.steps['second_ligation'].inputs[1].material,'copresent_joining_ends')
    c('JoiningendinventoryproducedinactualPNK','copresent_joining_ends' in g.steps['pnk'].outputs,True)
    c('NoTEST500inselectedB','salt_fractionate'in g.steps,False)
    c('Terminal processing feeds the reported purification',g.steps['terminal_biotin_workup'].inputs[0].material,'terminal_biotin_removal_product')
    c('Purified DNA feeds Covaris',g.steps['b_covaris'].inputs[0].material,'terminal_biotin_workup_kept')
    c('CaptureactualCovarisproduct',g.steps['biotin_capture'].inputs[0].material,'b_covaris_product')
    c('Aphysicalfractionoutputs',tuple(a.steps['salt_fractionate'].outputs),('p1','p2'))
    c('P2recoveryusesactualeluate',a.steps['p2_digest'].inputs[0].material,'p2')
    c('P1andP2notinventedpool',any(s.kind==S.POOL for s in a.steps.values()),False)
    c('BsourcePCRtyped',g.steps['b_pcr'].kind,S.PCR)
    c('ActualPCRmastercomponents',g.steps['b_pcr_master_components'].inputs[0].material,'b_pcr_master')
    c('Actualprimercocktailcomponents',g.steps['b_primer_cocktail_components'].inputs[0].material,'b_primer_cocktail')
    c('PAGEQCnotproduction',g.terminals['adaptor_qc'].disposition,Disposition.QC)
    p=sources_root()/HERE.parent.name/'s41598-020-75004-w_PMC7596052.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41598-020-75004-w')):
        text=p.read_text()
        for key,raw in SOURCE_ORDERS.items():c('Wholeoriginalmodifiedorder '+key,raw in text,True)
    c('Publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
