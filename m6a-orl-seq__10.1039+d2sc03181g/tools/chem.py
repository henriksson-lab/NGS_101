"""Source-qualified, private partial m6A-ORL-Seq preparation.

Residue markers are qualitative source states, not an atom map or yield model.
"""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, revcomp, feature,
                     panel, workflow_from_protocol_graph, workflow_panel)
from illumina import INDEX2_PRIMER_RC, INDEX1_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ2, P7, P7_RC
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
    StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem,
    AnnotationSlot, DetailView, SourceClaim, SourceCoverage, SourceDiscrepancy)

PAGE_FILE = 'm6a-orl-seq.html'
TITLE = 'm6A-ORL-seq'
NOTES = '01_m6a-orl-seq.html'
AUTHORITY = 'Published Chemical Science PMC9600483, Figure 1 and Methods; published ESI section 10 and Table S1.'
REVIEWED_SCOPE = (
    'polya_rna', 'fragment', 'fragmentation_reagent', 'nitrosate', 'no_reactant',
    'nitrosation_conditions', 'nitrosation_rcc', 'nitrosation_rcc_conditions',
    'tdo_reduce', 'tdo', 'tdo_conditions', 'tdo_rcc', 'tdo_rcc_conditions',
    'ba_label', 'ba_probe', 'ba_conditions', 'ba_rcc', 'ba_rcc_conditions',
    'carrier', 'yeast_trna', 'c1_beads', 'binding_conditions', 'capture',
    'bead_wash', 'bead_wash_conditions', 'dtt1', 'dtt1_conditions', 'dtt_release1',
    'dtt2', 'dtt2_conditions', 'dtt_release2', 'eluate_pool', 'enriched_rcc',
    'enriched_rcc_conditions', 'rna_qc_split', 'rna_library_transfer',
    'pnk', 'pnk_enzyme', 'pnk_conditions', 'rna3_linker', 'rna3_ligate',
    'rnl2', 'rna3_conditions', 'deadenylase', 'deadenylase_enzyme', 'recjf',
    'recjf_enzyme', 'rna3_occ', 'rna3_occ_conditions', 'rt_transfer', 'rt_primer',
    'rt_preheat', 'rt_preheat_conditions', 'rt_components', 'rt', 'ssiii', 'rt_nts', 'rt_conditions', 'exoi', 'exoi_enzyme', 'exoi_conditions',
    'rna_hydrolysis', 'hydroxide', 'hydrolysis_conditions', 'cdna_occ',
    'cdna_occ_conditions', 'dna5_transfer', 'dna5_adapter', 'dna5_ligate',
    'rnl1', 'dna5_atp', 'dna5_conditions', 'dna5_occ', 'dna5_occ_conditions',
    'qpcr_forward', 'qpcr_reverse', 'qpcr_master', 'qpcr_components',
    'cycle_qc_split', 'cycle_qc_measure', 'cycle_qc_decision', 'production_cycle_choice', 'pcr_transfer', 'q5_master',
    'q5_components', 'neb_universal', 'neb_index', 'pcr',
    'final_transfer',
)
RNA_LINKER = INDEX2_PRIMER_RC[:19]
RNA_LINKER_LENGTH = len(RNA_LINKER)
RT_PRIMER = 'A' + revcomp(RNA_LINKER)
DNA_ADAPTER_BODY = 'A' + INDEX1_PRIMER[:21]
DNA_ADAPTER_LENGTH = 10 + len(DNA_ADAPTER_BODY)
QPCR_FORWARD = TRUSEQ_READ2[-22:]

@dataclass(frozen=True)
class ResidueMarker:
    name: str = 'm6A'
    def __post_init__(self):
        if self.name not in ('m6A', 'Nm6A', 'Am6A', 'Bm6A', 'Tm6A'):
            raise ValueError('Only source-named qualitative residue states are declared')
    @property
    def biotin_on_rna(self): return self.name == 'Bm6A'
    @property
    def retained_thiolated_adduct(self): return self.name == 'Tm6A'
    def undergo(self, operation):
        transition = {('m6A','nitrosate'): 'Nm6A', ('Nm6A','reduce'): 'Am6A',
                      ('Am6A','label_BA'): 'Bm6A', ('Bm6A','cleave_disulfide'): 'Tm6A'}
        if (self.name, operation) not in transition:
            raise ValueError('Operation does not match the selected source marker pathway')
        return ResidueMarker(transition[self.name, operation])

def marker_pathway():
    states = [ResidueMarker()]
    for operation in ('nitrosate', 'reduce', 'label_BA', 'cleave_disulfide'):
        states.append(states[-1].undergo(operation))
    return states

def released_rna_descriptor():
    marker=marker_pathway()[-1]
    return {'selected_marker':marker.name,
            'retained_thiolated_rna_adduct':marker.retained_thiolated_adduct,
            'biotin_on_selected_released_rna':marker.biotin_on_rna,
            'scope':'Selected source released class only; whole RNA/atom map and other classes unassembled'}

def rna_linker_scene():
    sc=Scene(); sc.strand('linker', [Segment('RNA3 linker DNA body', RNA_LINKER)],
                         mod5='rApp activation', mod3='SpC3 non-nucleotide blocker'); return sc

def dna_adapter_scene():
    sc=Scene(); sc.strand('adapter', [Segment('source random N10', 'NNNNNNNNNN', placeholder=True,
        feature=feature('m6aorl.fragment_barcode', 'inline_barcode', 'random', note='Source fragment barcode; no UMI/deduplication/cell/sample meaning assigned')),
        Segment('DNA5 adaptor body', DNA_ADAPTER_BODY)], mod5='P', mod3='SpC3 non-nucleotide blocker'); return sc

def rt_primer_scene():
    sc=Scene(); sc.strand('RT', [Segment('source unpaired5A', 'A'), Segment('RT complement', revcomp(RNA_LINKER))]); return sc

def rna_ligation_product():
    sc = Scene()
    rna = Segment('unassembled upstream RNA', '[unassembled RNA]', placeholder=True, inferred=True)
    linker = rna_linker_scene().strands['linker'].segs[0]
    sc.strand('template', (rna, linker), mod3='SpC3 non-nucleotide blocker',
              label='INFERRED — selected RNA–linker product')
    sc.junction('template', rna.name, linker.name, 'RNA 3′ end to linker 5′ end')
    return sc


def rt_binding_scene(template=None):
    """Postligation partial template: activation AMP has already left the donor."""
    if template is None:
        template = rna_ligation_product()
    parts = template.strands['template'].segs
    sc = Scene()
    sc.strand('template', parts, mod3=template.strands['template'].mod3)
    sc.junction('template', parts[0].name, parts[1].name, 'RNA 3′ end to linker 5′ end')
    sc.anneal('RT', [Segment('source unpaired5A', 'A'), Segment('RT complement', revcomp(RNA_LINKER))],
        to='template', pair=('RT complement', parts[1].name), unpaired=('source unpaired5A',))
    return sc

def rna3_mixture_descriptor():
    return {'copresent_byproducts':'Released activation AMP plus unreacted linker/RNA/off-products; amounts and fates unassigned',
            'scope':'One physical reaction mixture until source workup; AMP is separate from linker backbone, not physically separated'}

def qforward_scene():
    sc=Scene(); sc.strand('FP', [Segment('source qPCR FP', QPCR_FORWARD)]); return sc

def inferred_acceptor_scene():
    sc=Scene(); sc.strand('acceptor', [Segment('Recovered thiolated-adduct RNA',
                                               '[RNA sequence and adduct position open]',
                                               placeholder=True, inferred=True)],
                          mod3='INFERRED intended3primeOH')
    sc.ligation_end('acceptor', 'Recovered thiolated-adduct RNA', kind='single-strand',
                    polarity='3-prime', owner='substrate', text='INFERRED intended3OH acceptor class')
    return sc


def first_cdna(primer):
    scene = Scene()
    copied = Segment('RNA-derived cDNA', '[sequence and stop position unassigned]',
                     placeholder=True, inferred=True)
    scene.strand('cDNA', [*primer.strands['RT'].segs, copied], mod3='OH',
                 label='INFERRED — cDNA retaining the source RT primer')
    scene.ligation_end('cDNA', copied.name, kind='single-strand', polarity='3-prime',
                       owner='substrate', text='INFERRED intended cDNA 3′ hydroxyl')
    return scene

def ligation_geometry(which, substrate):
    if which == 'RNA3':
        sc=rna_linker_scene(); strand='linker'; first='RNA3 linker DNA body'
        statement='Source19nt preadenylated donor5rApp/3SpC3. IntendedRNA3OH population inferred/unassembled; activation AMP is a leaving group, not backbone nucleotide.'
    elif which == 'DNA5':
        sc=dna_adapter_scene(); strand='adapter'; first='source random N10'
        statement='Source32nt donor5P/3SpC3 with randomN10 fragmentbarcode; intendedcDNA3OH inferred/unassembled. SpC3 is a non-nucleotide blocker.'
    else: raise ValueError('Unknown source ligation branch')
    sc.ligation_end(strand, first, kind='single-strand', polarity='5-prime', owner='adapter')
    return AdapterLigationGeometry.known('single-strand', substrate, sc, statement=statement)

def adapted_cdna_view(substrate):
    scene = Scene()
    cdna = substrate.strands['cDNA'].segs
    adapter = dna_adapter_scene().strands['adapter'].segs
    scene.strand('cDNA', [*cdna, *adapter],
                 mod3='SpC3 non-nucleotide blocker', label='Representative adapter-ligated cDNA')
    scene.junction('cDNA', cdna[-1].name, adapter[0].name, 'cDNA-to-DNA-adapter ligation')
    return scene



def vendor_index_contact(retained):
    """Inferred NEBNext index-primer contact on the adapter-ligated cDNA."""
    scene = deepcopy(retained)
    adapter = scene.strands['cDNA'].segs[-1]
    primer = neb_index_primer().segments
    head = [replace(primer[0]), replace(primer[1]),
            Segment('Read 2 arm 5′ part', TRUSEQ_READ2[:-len(adapter.top)], inferred=True)]
    footprint = Segment('Read 2 arm 3′ contact', TRUSEQ_READ2[-len(adapter.top):], inferred=True)
    scene.anneal('NEBNext index primer', [*head, footprint], to='cDNA',
                 pair=(footprint.name, adapter.name), unpaired=tuple(x.name for x in head),
                 label='NEBNext index primer')
    return scene

def vendor_index_extension(retained):
    """First copy from the NEBNext index primer on the adapter-ligated cDNA."""
    template = Construct(retained.strands["cDNA"].segs,
                         name="Representative adapter-ligated first strand")
    return PrimerExtension(
        template, neb_index_primer(), len(DNA_ADAPTER_BODY),
        "The index primer copies the cDNA through the RT-primer arm.",
        template_mod3="SpC3",
    )


def vendor_universal_contact(retained):
    """Universal-primer contact on the copied RT-primer region."""
    indexed_copy = vendor_index_extension(retained).product("Index-initiated first copy")
    return PrimerExtension(
        indexed_copy, neb_universal_primer(), len(RT_PRIMER),
        "The universal primer’s terminal tract pairs to the copied RT-primer region.",
    )


NEB_SOURCE = ('NEBNext Multiplex Oligos for Illumina (E7335/E7500/E7710/E7730) manual, p. 5: '
              'universal primer and index-primer frame. Standard vendor chemistry, inferred '
              'for the NEB universal and index primers named in published ESI §10f.')


def neb_universal_primer():
    """Inferred NEBNext universal primer named in ESI §10f (vendor order, PS bond omitted)."""
    return Construct([Segment('NEBNext universal primer', TRUSEQ_P5_FULL, inferred=True,
                              note='Vendor order includes a phosphorothioate bond before the terminal T')],
                     name='NEBNext universal primer')


def neb_index_primer():
    """Inferred NEBNext single-index primer frame: P7, six-base index, TruSeq Read 2 arm."""
    return Construct([
        Segment('P7 arm of the NEBNext index primer', P7, inferred=True),
        Segment('Sample index (i7)', 'N' * 6, placeholder=True, inferred=True,
                feature=feature('m6aorl.sample_index', 'sample_index', 'unknown')),
        Segment('Read 2 arm of the NEBNext index primer', TRUSEQ_READ2, inferred=True),
    ], name='NEBNext index primer')


def amplified_library(cdna_parts):
    """Inferred final duplex made by the NEBNext universal and index primers."""
    tail = revcomp(TRUSEQ_READ2)[len(DNA_ADAPTER_BODY):]
    return Scene.duplex([
        Segment('P5 and Read 1 arm from the universal primer', TRUSEQ_P5_FULL[:-len(RT_PRIMER)],
                inferred=True),
        *cdna_parts,
        Segment('Read 2 arm completed by the index primer', tail, inferred=True),
        Segment('Sample index (i7) complement', 'N' * 6, placeholder=True, inferred=True,
                feature=feature('m6aorl.sample_index', 'sample_index', 'unknown')),
        Segment('P7 complement from the index primer', P7_RC, inferred=True),
    ], label='INFERRED — NEBNext-indexed library retaining the source fragment barcode')


def sequence_of(sc):
    return ''.join(s.top for strand in sc.strands.values() for s in strand.segs)

def protocol_graph():
    g=ProtocolGraph('m6A-ORL-Seq selected5ug293TpolyA branch', authority=AUTHORITY, representation='published_instance')
    preparation = AUTHORITY + " Experimental, Isolation of total RNA and poly (A)+ RNA from cells"
    cells = g.input('hek293t_cells', 'HEK-293T cells', K.MOLECULAR, primary=True, source=preparation)
    trizol = g.input('trizol', 'Invitrogen TRIzol', K.CONDITION, source=preparation)
    total = g.product('total_rna', 'Recovered HEK-293T total RNA', K.MOLECULAR)
    g.react('extract_total_rna', 'Extract total RNA using TRIzol', S.EXTRACTION,
            ((cells, R.TEMPLATE), (trizol, R.CONDITION)), (total,), source=preparation)
    dnase = g.input('turbo_dnase', 'Invitrogen TURBO DNase', K.CATALYST, source=preparation)
    treated = g.product('dnase_treated_rna', 'DNase-treated total RNA', K.MOLECULAR)
    g.react('digest_residual_dna', 'Treat the recovered RNA with TURBO DNase', S.DIGESTION,
            ((total, R.TEMPLATE), (dnase, R.CATALYST)), (treated,), source=preparation)
    oligo_dt = g.input('oligo_dt_beads', 'NEB Oligo d(T)25 Magnetic Beads', K.SELECTION,
                       source=preparation)
    x = g.product('polya_rna', 'Recovered poly(A)-enriched HEK-293T RNA', K.MOLECULAR)
    excluded = g.product('polya_excluded', 'Material outside the recovered poly(A) fraction', K.WASTE)
    g.react('enrich_polya_rna', 'Recover poly(A)-enriched RNA using oligo d(T)25 beads',
            S.AFFINITY_CAPTURE, ((treated, R.TEMPLATE), (oligo_dt, R.SELECTION)),
            (x, excluded), source=preparation,
            reason='The defining Experimental section delegates the TRIzol and bead procedures '
                   'to manufacturer instructions. Exact retained ends and carryover remain open.')
    g.discard(excluded, 'Outside the selected RNA fraction.')
    g.declare_reviewed_scope((cells.id, trizol.id, 'extract_total_rna', dnase.id,
                              'digest_residual_dna', oligo_dt.id, 'enrich_polya_rna'), preparation)
    def reagent(key,label,kind=K.CONDITION,role=R.CONDITION,**kw): return g.input(key,label,kind,**kw),role
    def op(key,label,kind,inputs=(),product='Source mixture including unreacted/background/off-products; whole molecules/occupancy/yield unassembled', chemical_state=None, state=None, **kw):
        nonlocal x
        y=g.product(key+'_product',product,K.MOLECULAR,chemical_state=chemical_state,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def cleanup(key,label):
        nonlocal x
        y=g.product(key+'_kept','Actual retained RNA/DNA fraction; recovery/carryover not class-pure',K.MOLECULAR,state=x.state)
        w=g.product(key+'_waste','Actual discarded workup fractions; imperfect molecular separation',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),reagent(key+'_conditions',label)),(y,w));g.discard(w,'Physical workup, not computational filtering');x=y
    def transfer(key,label):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR,state=x.state);r=g.product(key+'_remainder','Untransferred stock; actual subsequent fate unassigned',K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Remainder not automatically discarded'));x=y
    def qc(key, label):
        nonlocal x
        kept = g.product(key+'_stock', 'Production stock after analytical allocation',
                         K.MOLECULAR, state=x.state)
        aliquot = g.product(key+'_aliquot', label, K.QC, state=x.state)
        g.react(key+'_split', label, S.SPLIT, ((x, R.TEMPLATE),), (kept, aliquot))
        g.mark_terminal(Terminal(aliquot.id, Disposition.QC, label))
        x = kept

    op('fragment', 'Fragment the poly(A)-enriched RNA at 70 °C for 15 minutes',
       S.FRAGMENTATION, (reagent('fragmentation_reagent', 'Source Thermo RNA fragmentation reagent'),),
       product='Fragmented RNA, reported 60–200 nt range. Exact ends and populations remain open.',
       source=AUTHORITY + " Experimental, RNA fragmentation")
    op('nitrosate','SourceNOexposure/3Macetate4.5/2mMEDTA;ice6min then4C20h',S.CHEMICAL_CONVERSION,
       (reagent('no_reactant','SourceNO/O2 chemistry reactants, prepared prior to graph',K.MOLECULAR,R.STRUCTURAL),reagent('nitrosation_conditions','Source200ulRNA nitrosation conditions')),
       product='SourceNm6A-bearing RNA classes plus unreactedRNA and AtoI/GtoX/CtoU side-change classes; not nucleoside88percent-yield assignment')
    cleanup('nitrosation_rcc','SourceRCC after nitrosation')
    op('tdo_reduce','Source100mMTDO/300mMcarbonate10/2mMEDTA/30ul;50C10min1000rpm',S.CHEMICAL_CONVERSION,
       (reagent('tdo','SourcepreparedTDO consumed reactant, not catalytic default',K.MOLECULAR,R.STRUCTURAL),reagent('tdo_conditions','SourceRNA-specific30ul reduction conditions')),
       product='SourceAm6A marker class plus unreacted/otherRNA populations; wholeproducts/yields unassigned')
    cleanup('tdo_rcc','SourceRCC after TDO reduction')
    op('ba_label','Source2mMBA/100mMMES5.5/10percentDMF50ul;37C1h1000rpm',S.CHEMICAL_CONVERSION,
       (reagent('ba_probe','PreparedBA physical biotinylated aldehyde reactant withdisulfide; manufactureoutsidegraph',K.MOLECULAR,R.STRUCTURAL),reagent('ba_conditions','Source50ul labelingconditions')),
       product='SourceBm6A biotin-bearing RNA classes plus unreactedRNA/m6Am/background/offproducts; no exclusivem6A specificity claim')
    cleanup('ba_rcc','SourceRCC after BA labeling')
    op('carrier','Sourceadd50ugYeasttRNA AFTERchemicaltreatments',S.POOL,(reagent('yeast_trna','Actual50ugYeasttRNA carrier, not sequenced-target identity',K.MOLECULAR,R.TEMPLATE),))
    beads=g.input('c1_beads','Actual25ulC1streptavidinbeads:two200ulNaOH100mM/NaCl50mMprewashes/twowaterwashes/resuspend100ulbindingmixture',K.SELECTION)
    captured = g.product('capture_product', 'C1 beads carrying affinity-bound RNA, with possible carryover',
                         K.MOLECULAR)
    unbound = g.product('capture_unbound', 'Nonretained binding fraction, with RNA occupancy unassigned',
                        K.WASTE)
    binding_conditions = reagent('binding_conditions', 'Source Tris/EDTA/NaCl/Tween binding conditions')
    g.react('capture', 'Incubate with C1 streptavidin beads for one hour and retain the bead fraction',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION), binding_conditions),
            (captured, unbound))
    g.discard(unbound, 'Binding supernatant is excluded from the retained bead route.')
    x = captured
    cleanup('bead_wash', 'Wash retained beads three times with 1 ml high-salt buffer')
    # Consecutive releases consume the SAME residual bead fraction; supernatants pool later.
    eluate1=g.product('dtt_eluate1','Actualfirst50ulDTTsupernatant:Tm6Athiolated-adductRNA plus possiblecarryover',K.MOLECULAR,chemical_state=released_rna_descriptor())
    residual1=g.product('dtt_residual1','Residualbeads including biotin-side linker and incompletelyreleasedRNA classes',K.MOLECULAR)
    g.react('dtt_release1','Source50ul100mMDTT37C15min1000rpm; collectsupernatant',S.CHEMICAL_CONVERSION,
        ((x,R.TEMPLATE),reagent('dtt1','Actualfirst50ul100mMDTT reducingreactant',K.MOLECULAR,R.STRUCTURAL),reagent('dtt1_conditions','Source37C15min1000rpmfirstrelease')),(eluate1,residual1))
    eluate2=g.product('dtt_eluate2','Actualsecond50ulDTTsupernatant:thiolated-adductRNA andpossiblecarryover',K.MOLECULAR,chemical_state=released_rna_descriptor())
    residual2=g.product('dtt_residual2','Actualremainingbeads/biotin-side material and incomplete-releaseclasses; fateunassigned',K.MOLECULAR)
    g.react('dtt_release2','Source second50ul100mMDTT50C5min onresidualbeads; collectsupernatant',S.CHEMICAL_CONVERSION,
        ((residual1,R.TEMPLATE),reagent('dtt2','Actualsecond50ul100mMDTT reducingreactant',K.MOLECULAR,R.STRUCTURAL),reagent('dtt2_conditions','Source50C5minsecondrelease')),(eluate2,residual2))
    g.mark_terminal(Terminal(residual2.id,Disposition.UNRESOLVED,'Beads excluded from collectedRNA; notbiotin-streptavidinbondcleavage or restorationofunmodifiedm6A'))
    recovered_rna = Scene()
    recovered_rna.strand('released RNA', [
        Segment('Selected RNA fragment', '[RNA sequence unassigned]', placeholder=True),
    ], label='Selected RNA bearing the retained thiolated adduct')
    pooled=g.product('pooled_eluates','Actual combinedfirstandsecondsupernatants; Tm6A-bearing classes retainthiolatedadduct',K.MOLECULAR,chemical_state=released_rna_descriptor(),state=recovered_rna)
    g.react('eluate_pool','Physicallycombine TWOactualDTTeluates',S.POOL,((eluate1,R.TEMPLATE),(eluate2,R.TEMPLATE)),(pooled,));x=pooled
    cleanup('enriched_rcc','SourceRCC pooledeluates')
    qc('rna_qc','Source Qubit4 analyticalaliquot')
    transfer('rna_library_transfer','Source50ngRNA aliquot forlibrary, prepared5ulRNA forPNK; untransferredstockunassigned')
    op('pnk','Source10ul:5RNA/1buffer/1PNK/1inhibitor/2water;37C1h65C20min',S.MAGIC,
       (reagent('pnk_enzyme','Source1ulPNK catalyst',K.CATALYST,R.CATALYST),reagent('pnk_conditions','SourcePNKbuffer/inhibitor/water; NOATPaddition listed')),
       reason='SourcePNKoperation positive; do not assert creationofRNA5P withoutATP. Intended3OHacceptorpopulation/wholeends unassembled.',
       state=inferred_acceptor_scene())
    linker=g.input('rna3_linker','Source1ul10uM preadenylated19ntDNA3linker/3SpC3',K.ADAPTER,state=rna_linker_scene(),chemical_state={'five_prime':'rApp','three_prime':'SpC3','backbone_length':RNA_LINKER_LENGTH})
    lig=g.product('rna3_ligated','OnephysicalRNA3ligationmixture: intendedRNA-linkerproducts pluscopresentreleasedactivationAMP/unreactedlinker/RNA/offproducts',K.MOLECULAR,state=rna_ligation_product(),chemical_state=rna3_mixture_descriptor())
    g.react('rna3_ligate','SourceRNA10+linker1/preheat65C5minice+mix14.5→25.5ul;25C2h16Covernight',S.LIGATION,
       ((x,R.TEMPLATE),(linker,R.STRUCTURAL),reagent('rnl2','Source1ulT4RNAligase2truncatedKQ',K.CATALYST,R.CATALYST),reagent('rna3_conditions','Source2.5buffer/2.5DTT/7.5PEG/1inhibitor; noadditionalATPlisted')),
       (lig,),geometry=ligation_geometry('RNA3', x.state));x=lig
    selected_adapter_template = x.state
    op('deadenylase','Deadenylate excess activated linker before RecJf',S.CHEMICAL_CONVERSION,
       (reagent('deadenylase_enzyme','Source5primeDeadenylase',K.CATALYST,R.CATALYST),),product='Ligated RNA with processed excess linker; remaining free linker and byproducts unresolved',
       state=selected_adapter_template)
    op('recjf', 'Digest excess linker with RecJf after deadenylation', S.DIGESTION,
       (reagent('recjf_enzyme', 'Source RecJf', K.CATALYST,R.CATALYST),
        reagent('recjf_incubation', '37 °C for 1 hour')),
       product='Linker-digestion mixture with retained ligated RNA and unresolved residual species',
       state=selected_adapter_template, chemical_state=rna3_mixture_descriptor())
    g.declare_reviewed_scope(('recjf_incubation',), AUTHORITY)
    cleanup('rna3_occ','SourceOCC cleanup/elute12ul; copresentAMP/linker/byproductpartitionandrecoveryunassigned')
    transfer('rt_transfer','Source10ul from12ulRNAeluate')
    rt=g.input('rt_primer','Source1ul2uMRTprimer20nt',K.OLIGO,state=rt_primer_scene())
    op('rt_preheat', 'Heat the RNA and RT primer together, then chill on ice',
       S.THERMAL_TREATMENT,
       ((rt, R.STRUCTURAL),
        reagent('rt_preheat_conditions', '65 °C for 5 min, then immediately chill on ice')),
       product='Cooled RNA and RT primer in the same tube, before enzyme addition',
       state=rt_binding_scene(x.state), changes_molecule=False)
    template = g.product('rt_template', 'Selected RNA with the source primer contact',
                         K.MOLECULAR, state=x.state, inferred=True)
    retained_rt = g.product('retained_rt_primer', 'Primer supplied during preheat and retained in the same tube',
                            K.OLIGO, state=rt.state)
    g.react('rt_components', 'Identify the RNA template and the co-present primer',
            S.GENERIC, ((x, R.TEMPLATE),), (template, retained_rt), changes_molecule=False)
    x = template
    cdna = first_cdna(retained_rt.state)
    copying_mixture = Scene()
    linked_rna = template.state.strands['template']
    copying_mixture.strand('linked RNA', linked_rna.segs, mod3=linked_rna.mod3,
                           label='Adapted RNA retained before hydrolysis')
    strand = cdna.strands['cDNA']
    copying_mixture.strand('cDNA', strand.segs, mod3=strand.mod3, label=strand.label)
    op('rt', 'Add the reverse transcription mix and incubate', S.REVERSE_TRANSCRIPTION,
       ((retained_rt, R.STRUCTURAL),
        reagent('ssiii', '1 µL SuperScript III in the 9 µL added mix', K.CATALYST, R.CATALYST),
        reagent('rt_nts', '2 µL of 10 mM each dNTP mix', K.MOLECULAR, R.STRUCTURAL),
        reagent('rt_conditions', '4 µL First Strand Buffer, 1 µL DTT and 1 µL inhibitor. Source program: '
                '25 °C for 3 min, 42 °C for 7 min, 52 °C for 30 min, then hold at 4 °C. '
                'The scope of the adjacent ≤37 °C handling warning is ambiguous.')),
       product='RNA and cDNA mixture with the primer already supplied at preheat. '
               'Whole cDNA sequences and actual stop positions are unassigned.',
       state=copying_mixture)
    op('exoi', 'Digest excess RT primer with exonuclease I', S.DIGESTION,
       (reagent('exoi_enzyme', '1 µL exonuclease I', K.CATALYST, R.CATALYST),
        reagent('exoi_conditions', '37 °C for 30 min')),
       product='cDNA, RNA templates and primer digestion products before RNA hydrolysis',
       state=copying_mixture)
    op('rna_hydrolysis', 'Hydrolyze RNA templates before cDNA purification',
       S.CHEMICAL_CONVERSION,
       (reagent('hydroxide', '10 µL of 1 M NaOH', K.MOLECULAR, R.STRUCTURAL),
        reagent('hydrolysis_conditions', '10 µL of 0.5 M EDTA and 10 µL water, '
                '65 °C for 15 min')),
       product='cDNA, RNA hydrolysis products and residual reagents before column cleanup',
       state=cdna)
    cleanup('cdna_occ','SourceOCC/elute7ul')
    transfer('dna5_transfer','Source6ulcDNA from7uleluate')
    dna5=g.input('dna5_adapter','Source.3ul80uM5P/N10/22ntbody/3SpC3DNAadaptor',K.ADAPTER,state=dna_adapter_scene(),chemical_state={'five_prime':'P','three_prime':'SpC3','backbone_length':DNA_ADAPTER_LENGTH})
    op('dna5_ligate','Source6cDNA+.3adaptor+1DMSO/preheat65C5minice+mix12.7→20ul;25Covernight',S.LIGATION,
       ((dna5,R.STRUCTURAL),reagent('rnl1','Source1.5ulRNAligase1',K.CATALYST,R.CATALYST),reagent('dna5_atp','Actual.2ul.1MATP',K.MOLECULAR,R.STRUCTURAL),reagent('dna5_conditions','Source2ulbuffer/9ul50percentPEG8000/1ulDMSO')),
       geometry=ligation_geometry('DNA5', x.state),product='IntendedcDNA3OH-to-DNAadaptor5Pproducts withN10fragmentbarcode, freeadaptor/nativecDNA/offproducts; wholejunctionunassembled',state=adapted_cdna_view(x.state))
    cleanup('dna5_occ','SourceOCC/elute30ul')
    forward_primer = Construct(qforward_scene().strands['FP'].segs, name='FP-Library-qPCR')
    f=g.input('qpcr_forward','Source1ul10uMFP-Library-qPCR',K.OLIGO,state=forward_primer)
    r=g.input('qpcr_reverse','Source1ul10uMRP-Library-qPCR equalsRTprimer',K.OLIGO,state=rt_primer_scene())
    qm=g.input('qpcr_master','Actualprepared5ulHieffPCRSYBRGreenMasterMixstock',K.MOLECULAR)
    qe=g.product('qpcr_enzyme','Enzymecomponentofsame5ulSYBRmasterstock; identity/doseunassigned',K.CATALYST)
    qn=g.product('qpcr_nts','Nucleotidecomponentofsame5ulSYBRmasterstock; doseunassigned',K.MOLECULAR)
    qd=g.product('qpcr_dye','SYBRGreenfluorescentcomponentofsame5ulmasterstock; doseunassigned',K.MOLECULAR)
    qb=g.product('qpcr_buffer','Buffercomponentofsame5ulSYBRmasterstock; compositionunassigned',K.CONDITION)
    g.react('qpcr_components','Representcopresentcomponentsofoneactual5ulpreparedSYBRmasterstock, noindependentadditions',S.GENERIC,((qm,R.TEMPLATE),),(qe,qn,qd,qb),changes_molecule=False)
    aliquot = g.product('cycle_qc_aliquot', 'Withdrawn cDNA for analytical qPCR',
                        K.MOLECULAR, state=x.state)
    retained = g.product('cycle_qc_stock', 'Remaining cDNA after qPCR allocation',
                         K.MOLECULAR, state=x.state)
    g.react('cycle_qc_split', 'Withdraw the qPCR aliquot before production transfer',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, aliquot), changes_molecule=False)
    amplified_qc = g.product('cycle_qc_amplified', 'Analytical qPCR products', K.MOLECULAR)
    landing = StrandPCRGeometry(
        aliquot.state, (PCRStrandContact('cDNA', f.id, forward_primer, len(DNA_ADAPTER_BODY)),),
        'FP-Library-qPCR pairs across the printed DNA5 adapter body on the retained '
        'representative cDNA. Native occupancy and whole products remain open.')
    g.react('cycle_qc_measure', 'Amplify the aliquot with the source qPCR primers',
            S.PCR, ((aliquot, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (qe, R.CATALYST), (qn, R.STRUCTURAL), (qd, R.STRUCTURAL), (qb, R.CONDITION)),
            (amplified_qc,), geometry=landing)
    q_first, = landing.bindings()
    q_second = PrimerExtension(
        q_first.product('Representative analytical first copy'),
        Construct(r.state.strands['RT'].segs), len(RT_PRIMER),
        'RP-Library-qPCR pairs with the copied RT arm on the successive analytical strand.')
    g.annotate(DetailView('cycle_qc_measure', 'INFERRED — reciprocal analytical qPCR contact',
                          q_second.statement + ' Native occupancy remains open.',
                          state=q_second.rows()))
    assay = g.product('cycle_qc_assay', 'Measured qPCR result', K.QC)
    cycles = g.product('production_cycle_choice', 'Production cycle count informed by qPCR', K.CONDITION)
    g.react('cycle_qc_decision', 'Use the qPCR result to set production cycles',
            S.GENERIC, ((amplified_qc, R.TEMPLATE),), (assay, cycles), changes_molecule=False)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material from the qPCR aliquot.'))
    x = retained
    transfer('pcr_transfer','Actual23ulfromremaining27ul; nominal4ul untransferred')
    master = g.input('q5_master', '25 µL NEBNext Ultra II Q5 Master Mix, M0544L',
                     K.MOLECULAR, source='Published ESI §10f, PCR amplification reagent table. '
                     'M0544L identifies the master mix. Universal and index primers are '
                     'separate entries with no catalogue numbers.')
    enz=g.product('q5_enzyme','Catalystcomponentofsame25ulmasterstock',K.CATALYST)
    nts=g.product('q5_nts','Nucleotidecomponentofsame25ulmasterstock; doseunassigned',K.MOLECULAR)
    buf=g.product('q5_buffer','Buffercomponentofsame25ulmasterstock',K.CONDITION)
    g.react('q5_components','Componentrepresentationofactualmasterstock, notindependentfreshadditions',S.GENERIC,((master,R.TEMPLATE),),(enz,nts,buf),changes_molecule=False)
    pcr_reagent_source = (
        'Published ESI §10f, PCR amplification reagent table. This primer '
        'has its own entry with no catalogue number.'
    )
    pf = g.input('neb_universal', '1 µL NEB universal primer (inferred NEBNext order)',
                 K.OLIGO, state=neb_universal_primer(), source=pcr_reagent_source + ' ' + NEB_SOURCE)
    pr = g.input('neb_index', '1 µL NEB index primer (inferred NEBNext frame, index unassigned)',
                 K.OLIGO, state=neb_index_primer(), source=pcr_reagent_source + ' ' + NEB_SOURCE)
    native_cDNA = x.state
    copied_parts = [
        replace(part, top='XXXXXXXX', inferred=True) if part.is_role_token()
        else replace(part, inferred=True)
        for part in native_cDNA.strands['cDNA'].segs
    ]
    amplified = amplified_library(copied_parts)
    amplified.note('top', 'The source fragment barcode is retained. The NEBNext primer arms are '
                          'inferred from the vendor frame; the selected sample index is unassigned.')
    pcr_mixture = MolecularState(
        'Indexed library and possible original adapter-ligated cDNA',
        (*amplified.rows(), Row(), *x.state.rows()),
    )
    op('pcr','Amplify the selected cDNA with the primer stocks listed in ESI 10f',S.PCR,
       ((enz,R.CATALYST),(nts,R.STRUCTURAL),(buf,R.CONDITION),(pf,R.STRUCTURAL),(pr,R.STRUCTURAL),(cycles,R.CONDITION)),
       state=pcr_mixture,
       geometry=StrandPCRGeometry(native_cDNA, (PCRStrandContact('cDNA', pr.id, pr.state, len(DNA_ADAPTER_BODY)),),
           'INFERRED — the NEBNext index primer 3′ tract pairs across the 22-base DNA adapter body '
           'on the adapter-ligated cDNA. The universal primer then pairs with the copied RT-primer '
           'region of the index-initiated strand (see the detail views). The sample index is unassigned.'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — index-initiated first copy on retained cDNA',
        'The comparator extends across the actual modeled adapter and fragment barcode. '
        'The attached adapter interval is verified locally; the preparative primer choice stays unassigned.',
        state=vendor_index_extension(native_cDNA),
    ))
    cleanup_source = "Published ESI §10g, Cleanup of PCR Reaction, p. S22."
    beads = g.input('pcr_cleanup_beads', '45 µL VAHTS DNA Clean Beads for 50 µL PCR',
                    K.SELECTION, source=cleanup_source)
    bind_conditions = g.input('pcr_bead_capture_conditions',
                              'Mix by pipetting, incubate at room temperature, then magnetically clear',
                              K.CONDITION, source=cleanup_source)
    bound = g.product('pcr_bead_bound', 'Amplified cDNA retained on the magnetic beads',
                      K.MOLECULAR, state=amplified)
    initial_supernatant = g.product('pcr_cleanup_supernatant', 'Discarded PCR cleanup supernatant',
                                    K.WASTE)
    g.react('pcr_bind_beads', 'Bind the amplified library to VAHTS beads',
            S.AFFINITY_CAPTURE, ((x,R.TEMPLATE),(beads,R.SELECTION),(bind_conditions,R.CONDITION)),
            (bound,initial_supernatant), source=cleanup_source)
    g.discard(initial_supernatant, 'The source discards the liquid after magnetic bead capture.')
    ethanol = g.input('pcr_wash_ethanol', '80% ethanol used for the two bead washes',
                      K.CONDITION, source=cleanup_source)
    retained = bound
    wash_steps = []
    for number in (1, 2):
        washed = g.product(f'pcr_washed_{number}', 'Library retained on washed beads',
                           K.MOLECULAR, state=retained.state)
        wash = g.product(f'pcr_wash_liquid_{number}', 'Discarded ethanol wash',
                         K.WASTE)
        step = f'pcr_wash_{number}'
        g.react(step, f'Wash the retained library beads ({number} of 2)', S.CLEANUP,
                ((retained,R.TEMPLATE),(ethanol,R.CONDITION)), (washed,wash),
                source=cleanup_source)
        g.discard(wash, 'The source removes this wash liquid before library recovery.')
        retained = washed
        wash_steps.append(step)
    dry_conditions = g.input('pcr_bead_dry_conditions', 'Open-lid air drying on the magnet',
                             K.CONDITION, source=cleanup_source)
    dried = g.product('pcr_dried_beads', 'Washed bead-associated library after air drying',
                      K.MOLECULAR, state=retained.state)
    g.react('pcr_bead_dry', 'Air dry the retained beads before releasing the library',
            S.GENERIC, ((retained,R.TEMPLATE),(dry_conditions,R.CONDITION)), (dried,),
            source=cleanup_source, changes_molecule=False)
    te = g.input('pcr_elution_buffer', '23 µL of 0.1× TE after bead drying',
                 K.CONDITION, source=cleanup_source)
    recovered = g.product('pcr_clean_kept', 'Recovered library in the bead-free eluate',
                          K.MOLECULAR, state=retained.state)
    bead_residue = g.product('pcr_bead_residue', 'Spent beads with possible residual DNA',
                             K.MOLECULAR)
    g.react('pcr_clean', 'Elute the amplified library and magnetically retain the beads',
            S.EXTRACTION, ((dried,R.TEMPLATE),(te,R.CONDITION)),
            (recovered,bead_residue), source=cleanup_source, changes_molecule=False)
    g.mark_terminal(Terminal(bead_residue.id,Disposition.UNRESOLVED,
                             'Spent beads remain outside the selected library.'))
    g.declare_reviewed_scope((
        'pcr_cleanup_beads', bind_conditions.id, 'pcr_bind_beads', 'pcr_wash_ethanol',
        *wash_steps, dry_conditions.id, 'pcr_bead_dry', 'pcr_elution_buffer', 'pcr_clean',
    ), cleanup_source)
    x = recovered
    transfer('final_transfer', 'Transfer 21 µL of 23 µL eluate to a new tube')
    stored = g.product('stored_library', 'Recovered eluate held for sequencing',
                       K.LIBRARY, state=x.state, source=cleanup_source)
    g.react('store_library', 'Store the recovered library at −20 °C', S.GENERIC,
            ((x, R.TEMPLATE),), (stored,), changes_molecule=False, source=cleanup_source)
    g.declare_reviewed_scope(('store_library', stored.id), cleanup_source)
    lib = g.product('library', 'Library at HiSeq X Ten acquisition; exact primer landing unresolved',
                    K.LIBRARY, state=stored.state)
    run_source = 'Published m6A-ORL-Seq ESI, protocol 10, library sequencing'
    device = g.input('hiseq_x_ten', 'Illumina HiSeq X Ten, paired-end acquisition',
                     K.CONDITION, source=run_source)
    g.react('load', 'Submit the recovered library for HiSeq X Ten sequencing', S.GENERIC,
            ((stored, R.TEMPLATE), (device, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'load', lib.id), run_source)
    library = Construct(lib.state.strands['top'].segs,
                        name='Inferred NEBNext-indexed m6A-ORL-seq library')
    g.sequence(lib, SequencingPlan(
        library=library, primers=sp.standard_primers(library, ('Read 1', 'Index 1 (i7)', 'Read 2')),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'extract_then_include'},
        unassigned_roles=('Index 1 (i7)',),
        limitation='HiSeq X Ten paired-end 2 × 150. The treated 293T replicate deposit '
                   'GSM5623229 (SRA run SRR16301592) reports 300 bases per paired spot on average. '
                   'The author mapping script trims 10 bases from the Read 1 3′ end and the '
                   'Read 2 5′ end after Trim Galore and FASTUniq. The NEBNext primer arms and '
                   'TruSeq sequencing-primer sites are inferred from the vendor frame. The selected '
                   'sample index, index acquisition and loading allocation remain open.'))
    g.declare_reviewed_scope(REVIEWED_SCOPE, AUTHORITY)
    g.add_source_item(SourceItem('barcode_discrepancy', 'Published barcode-length discrepancy', AUTHORITY))
    g.cover_source_item(SourceCoverage('barcode_discrepancy', 'modelled', 'dna5_ligate'))
    g.annotate(SourceDiscrepancy(
        'dna5_ligate', 'Published barcode and trimming lengths differ',
        (SourceClaim('Main Data Preprocessing and ESI 10d', 'Ten random adapter bases.'),
         SourceClaim('Main Data Preprocessing', 'Removal of a random hexamer.'),
         SourceClaim('Authors’ 1_m6AMapping.py', 'Ten-base trim at the R1 3′ end and R2 5′ end.')),
        'The physical adapter retains the printed N10 fragment barcode.',
        'The script establishes the processing convention for paired mates after deduplication.',
        'The same positions in the acquired reads and physical sequencing contacts remain open.'))
    g.add_source_item(SourceItem('temperature_scope', 'Published RT temperature wording', AUTHORITY))
    g.cover_source_item(SourceCoverage('temperature_scope', 'modelled', 'rt'))
    g.annotate(SourceDiscrepancy(
        'rt', 'The scope of the 37 °C handling limit is unclear',
        (SourceClaim('ESI 10c RT schedule', 'The protocol includes 42 °C and 52 °C holds.'),
         SourceClaim('ESI 10c following instruction', 'The sample should remain at or below 37 °C.')),
        'The model retains the stated RT schedule and the separate warning.',
        'The source does not identify which handling operations the warning covers.',
        'Specific handling steps subject to the 37 °C limit remain open.'))
    g.add_source_item(SourceItem('chemistry_limits', 'Physical retained RNA adduct and byproducts', AUTHORITY))
    g.cover_source_item(SourceCoverage('chemistry_limits', 'modelled', 'dtt_release2'))
    g.add_source_item(SourceItem('preparative_primers', 'Study-specific preparative PCR oligos and indexing',
        'Published ESI §10f identifies M0544L as the Q5 master mix. The NEB universal and index primers are separate entries without catalogue numbers; their applicable set, occupied contacts and selected index remain open.'))
    g.cover_source_item(SourceCoverage('preparative_primers', 'modelled', 'pcr',
        'Standard NEBNext universal primer and single-index primer frame drawn as inferred '
        '(user rule 2026-12-20); the selected index stays a placeholder feature.'))
    return g

def render_page():
    from page import head, info
    from protocol_views import assemble_page, SequencingReadout

    graph = protocol_graph()
    precursor = graph.materials[graph.steps['pcr'].inputs[0].material].state
    universal_contact = vendor_universal_contact(precursor)
    released = graph.materials['pooled_eluates'].state
    route = Workflow(MolecularState('Recovered 293T RNA with the retained thiolated adduct',
                                    tuple(released.rows())), track_graph=False)
    for key, title in (
        ('rna3_ligated', 'Join the 3′ linker to the enriched RNA'),
        ('rt_preheat_product', 'Pair the RT primer to the known linker interval'),
        ('rt_product', 'INFERRED — copy the RNA from the linker-bound primer'),
        ('rna_hydrolysis_product', 'Hydrolyze the RNA template and retain the first cDNA'),
        ('dna5_ligate_product', 'Attach the DNA adapter and its ten-base fragment barcode'),
        ('pcr_clean_kept', 'INFERRED — add P5/P7 arms and a sample index with the NEB universal and index primers'),
    ):
        route.react(title, graph.materials[key].state.rows())
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>m6A-ORL-seq</h1>',
        info('The 293T poly(A) preparation enriches RNA fragments bearing an m6A-derived '
             'chemical tag. The sequenced cDNA retains a fragment barcode supplied by the DNA adapter. '
             'The NEB universal and index primers named in the ESI are drawn from the standard NEBNext '
             'frame (inferred); the selected sample index is unassigned. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        AnnotationSlot.INTRO,
        '<h2>From the recovered RNA fragment to the sequencing library</h2>',
        workflow_panel(route),
        '<details><summary>Full chemical enrichment and library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Separate qPCR aliquot and production cycle decision</summary>',
        info('The measured qPCR aliquot supplies a cycle decision. Production PCR uses the retained cDNA stock.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'cycle_qc_assay',
                                                    stop_steps={'cycle_qc_split'}), reference=True),
        '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — NEBNext-indexed library with the source fragment barcode and TruSeq primer sites.',
            note='Paired reads map the recovered fragments to the human reference. The analysis uses '
                 'clusters of cDNA ends near candidate m6A sites. Read 2 starts in the N10 fragment '
                 'barcode, which the author script trims after deduplication. Model RNA supports an RT '
                 'stop at the chemical adduct; the stop position in the representative diagram remains open.'),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>RT primer binding and NEBNext PCR primer contacts</summary>',
        panel(rt_binding_scene().rows(),
              caption='INFERRED — the source-defined local linker–primer duplex, with the upstream RNA unassembled.'),
        panel(vendor_index_contact(precursor).rows(),
              caption='INFERRED — the NEBNext index primer Read 2 arm pairs to the published cDNA adapter body. '
                      'The selected index remains open.'),
        panel(universal_contact.rows(),
              caption='INFERRED — the NEBNext universal primer pairs to the RT-primer region after '
                      'index-initiated copying.'),
        '</details>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();g=protocol_graph();root=sources_root()/HERE.parent.name
    p=root/'d2sc03181g_supp_SC-013-D2SC03181G-s002.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1039/d2sc03181g')):
        t=''.join(p.read_text().split()).upper()
        for name,ordering in [('RNA3modified','5’rAPP-'+RNA_LINKER+'-3SpC3'),('DNA5modified','5Phos-NNNNNNNNNN'+DNA_ADAPTER_BODY+'-3SpC3'),('RT',RT_PRIMER),('qPCRFP',QPCR_FORWARD)]:
            c('WholeESIsourceordering '+name,ordering.upper() in t,True)
    c('RT localpairing19bpwith5Aoverhang',len(rt_binding_scene().strands['RT'].segs[-1].top),19)
    c('BoundRTtemplatehasreleasedactivationAMP',rt_binding_scene().strands['template'].mod5,'')
    c('RNA3C3blockeraddsnoC',len(sequence_of(rna_linker_scene())),19)
    c('DNA5C3blockeraddsnoC',len(sequence_of(dna_adapter_scene())),32)
    c('Sourcebarcodeonlyinline',dna_adapter_scene().strands['adapter'].segs[0].feature.role,'inline_barcode')
    c('Retained cDNA is continuous from reverse transcription through DNA adapter ligation',
      (tuple(g.materials['rt_product'].state.strands['cDNA'].segs),
       tuple(g.materials['dna5_ligate_product'].state.strands['cDNA'].segs[:-2])),
      (tuple(g.materials['dna5_transfer_used'].state.strands['cDNA'].segs),) * 2)
    path=marker_pathway()
    c('DTTretainsRNAthiolatedadduct',path[-1].retained_thiolated_adduct,True)
    c('DTTdoesnotrestorem6A',path[-1].name,'Tm6A')
    c('BiotinnotonreleasedTmRNA',path[-1].biotin_on_rna,False)
    try:ResidueMarker('m6A').undergo('cleave_disulfide');bad=False
    except ValueError:bad=True
    c('RejectreleasebeforeBAlabel',bad,True)
    c('Carrierafterchemistry',g.steps['carrier'].inputs[0].material,'ba_rcc_kept')
    c('SecondDTTusesactualresidualbeads',g.steps['dtt_release2'].inputs[0].material,'dtt_residual1')
    c('Poolactualtwoeluates',tuple(p.material for p in g.steps['eluate_pool'].inputs),('dtt_eluate1','dtt_eluate2'))
    c('DeadenylasebeforeRecJf',g.steps['recjf'].inputs[0].material,'deadenylase_product')
    c('RT preheat uses the actual 10 µL aliquot',g.steps['rt_preheat'].inputs[0].material,'rt_transfer_used')
    c('PCRfrompostQC23ultransfer',g.steps['pcr'].inputs[0].material,'pcr_transfer_used')
    c('qPCRnotproduction',g.terminals['cycle_qc_assay'].disposition,Disposition.QC)
    c('QCmasteronephysicalstock',g.steps['qpcr_components'].inputs[0].material,'qpcr_master')
    c('NEB universal primer drawn as inferred vendor order',g.materials['neb_universal'].state.segments[0].inferred,True)
    c('Untransferredstocknotwaste',g.terminals['pcr_transfer_remainder'].disposition,Disposition.UNRESOLVED)
    c('Publishable graph', g.publication_problems(), [])
    c.report()

if __name__=='__main__':selftest()
