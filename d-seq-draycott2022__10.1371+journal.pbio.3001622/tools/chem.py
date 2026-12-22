"""Published D-seq WT borohydride/RT-stop route; source-owned private partial graph."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (
    MolecularState, Scene, Segment, Workflow, feature, workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_graph import (
    AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
    StepKind as S, SourceItem, Terminal, Disposition, SequencingPlan,
    SourceClaim, SourceCoverage, SourceDiscrepancy,
)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table
SOURCE = 'Draycott et al. 2022, PMC9129914, Methods 155/159–164, Results 108 and Figure 1D'
NOTICE = ('Published Figure 1D shows a 100–120 nt RNA selection, while the Methods '
          'state 70–80 nt. The diagram follows the Methods. The 90–100 nt full-length '
          'cDNA selection belongs to the separate RNA-seq control.')
FOLLOW_UP = 'Draycott et al. 2023 authored D-seq chapter, Key resources table and §3.8'
RNA_ADAPTER_REFERENCE = 'GGAATTCTCGGGTGCCAAGGC'
RT_PRIMER_REFERENCE = 'CCTTAAGAGCCCACGGTTCCG'[::-1]
RT_REFERENCE = 'Draycott et al. 2023 authored D-seq chapter, Key resources table and §§3.5–3.6.'
STOP_LINKER_BODY = 'GTGCAAGTCTCAAGATGTCAGGCTCGATC'[::-1]
CAPTURE_SOURCE = (
    'Draycott et al. 2022, yeast RNA isolation; Carlile et al. 2015, '
    'cited reference 38, §2.2 Poly(A) Selection'
)

def selected_rna_acceptor():
    sc = Scene()
    sc.strand('rna', [Segment('RNA', '[selected RNA fragment]', placeholder=True, inferred=True)],
              label='INFERRED — selected RNA 3′ acceptor', mod3='OH')
    sc.ligation_end('rna', 'RNA', kind='single-strand', polarity='3-prime', owner='substrate')
    return sc


def source_rna_adapter():
    sc = Scene()
    sc.strand('adapter', [Segment('RNA adapter', RNA_ADAPTER_REFERENCE, inferred=True)],
              label='INFERRED — preadenylated adapter from the later library method',
              mod5='App', mod3='terminal ddC')
    sc.ligation_end('adapter', 'RNA adapter', kind='single-strand', polarity='5-prime', owner='adapter')
    return sc


def stop_cdna(primer):
    scene = Scene()
    copied_rna = Segment('truncated RNA copy', '[truncated cDNA]', placeholder=True)
    scene.strand('stop product', [primer, copied_rna],
                 label='Representative truncated cDNA', mod3='OH')
    return scene


def linker_comparison():
    """Authors' later linker order. Study stock identity remains unassigned."""
    scene = Scene()
    umi = Segment('Linker UMI', 'NNNNNNNNNN', placeholder=True, inferred=True,
                  feature=feature('dseq.followup.umi', 'umi', 'fixed'))
    body = Segment('oWG920 adapter body', STOP_LINKER_BODY, inferred=True)
    scene.strand('oWG920', [umi, body], mod5='P', mod3='C3 spacer',
                 label='INFERRED — 2023 comparison linker')
    return scene

def select_polya(graph, total_rna):
    """Track the inherited two-round capture, including rebinding and bead reuse."""
    eluted = Scene()
    tail = Segment('Local poly(A) binding window', 'AAAAAA',
                   note='Total tail length and actual occupied register are unassigned.')
    eluted.strand('selected RNA', [Segment('Source RNA body', '[RNA]', placeholder=True), tail],
                  label='Representative poly(A)-enriched yeast RNA')
    dT = Segment('Local oligo(dT) window', 'TTTTTT', inferred=True)
    bead_view = Scene()
    bead_view.strand('cellulose oligo', [dT], label='Regional oligo(dT) cellulose contact')
    attached = deepcopy(eluted)
    attached.anneal('cellulose oligo', [dT], to='selected RNA', pair=(dT.name, tail.name),
                    label='INFERRED — local contact with bead-bound oligo(dT)')
    beads = graph.input('polya_cellulose', 'Oligo(dT) cellulose from the cited procedure',
                        K.SELECTION, state=bead_view, source=CAPTURE_SOURCE)
    retained = total_rna
    for round_number in (1, 2):
        prefix = f'polya_round_{round_number}'
        binding = graph.input(f'{prefix}_binding', 'Binding and reheating conditions',
                              K.CONDITION, source=CAPTURE_SOURCE)
        first_bound = graph.product(f'{prefix}_first_bound', 'First bound RNA on the capture cellulose',
                                    K.SELECTION, state=attached)
        flowthrough = graph.product(f'{prefix}_flowthrough', 'First supernatant for rebinding',
                                     K.MOLECULAR)
        graph.react(f'{prefix}_capture', 'Poly(A) RNA binds to the cellulose',
                    S.AFFINITY_CAPTURE,
                    ((retained, R.TEMPLATE), (beads, R.SELECTION), (binding, R.CONDITION)),
                    (first_bound, flowthrough), source=CAPTURE_SOURCE)
        rebound = graph.product(f'{prefix}_rebound', 'RNA retained on the same cellulose',
                                 K.MOLECULAR, state=attached)
        excluded = graph.product(f'{prefix}_unbound', 'Unbound supernatant after rebinding',
                                  K.WASTE)
        graph.react(f'{prefix}_rebind', 'The reheated supernatant returns to the same cellulose',
                    S.AFFINITY_CAPTURE,
                    ((flowthrough, R.TEMPLATE), (first_bound, R.SELECTION), (binding, R.CONDITION)),
                    (rebound, excluded), source=CAPTURE_SOURCE)
        graph.discard(excluded, 'Unbound RNA after the cited reapplication.')
        wash_elute = graph.input(f'{prefix}_wash_elute', 'Wash and warm-water elution stocks',
                                 K.CONDITION, source=CAPTURE_SOURCE)
        first_eluate = graph.product(f'{prefix}_first_eluate', 'First recovered RNA eluate',
                                      K.MOLECULAR, state=eluted)
        after_first_elution = graph.product(f'{prefix}_after_first_elution',
                                            'Cellulose-associated material after the first elution',
                                            K.MOLECULAR, state=attached)
        washes = graph.product(f'{prefix}_washes', 'Separated wash fractions', K.WASTE)
        graph.react(f'{prefix}_elution', 'The washed cellulose supplies a first eluate',
                    S.CLEANUP, ((rebound, R.TEMPLATE), (wash_elute, R.CONDITION)),
                    (first_eluate, after_first_elution, washes), source=CAPTURE_SOURCE)
        graph.discard(washes, 'The eluate pool excludes wash fractions.')
        second_eluate = graph.product(f'{prefix}_second_eluate', 'Second recovered RNA eluate',
                                       K.MOLECULAR, state=eluted)
        beads = graph.product(f'{prefix}_cellulose', 'Retained cellulose after both elutions',
                               K.SELECTION, state=bead_view)
        graph.react(f'{prefix}_elute_again', 'The same cellulose supplies the second eluate',
                    S.CLEANUP, ((after_first_elution, R.TEMPLATE), (wash_elute, R.CONDITION)),
                    (second_eluate, beads), source=CAPTURE_SOURCE)
        retained = graph.product(f'{prefix}_rna', 'Pooled recovered poly(A) RNA eluates',
                                  K.MOLECULAR, state=eluted)
        graph.react(f'{prefix}_pool_eluates', 'The two eluates are combined',
                    S.POOL, ((first_eluate, R.TEMPLATE), (second_eluate, R.TEMPLATE)),
                    (retained,), source=CAPTURE_SOURCE)
        graph.declare_reviewed_scope(
            (f'{prefix}_capture', f'{prefix}_rebind', f'{prefix}_elution',
             f'{prefix}_elute_again', f'{prefix}_pool_eluates', binding.id, wash_elute.id),
            CAPTURE_SOURCE)
    graph.mark_terminal(Terminal(beads.id, Disposition.UNRESOLVED,
                                 'Cellulose is separate from RNA; subsequent fate unassigned.'))
    membrane = graph.input('polya_filter', 'Cited cellulose acetate particle filter',
                           K.SELECTION, source=CAPTURE_SOURCE)
    filtrate = graph.product('polya_filtered', 'Second-round RNA eluate after particulate removal',
                              K.MOLECULAR, state=eluted)
    residue = graph.product('polya_filter_residue', 'Filter and retained particles', K.WASTE)
    graph.react('polya_filter_eluate', 'Residual cellulose particles are removed',
                S.CLEANUP, ((retained, R.TEMPLATE), (membrane, R.SELECTION)),
                (filtrate, residue), source=CAPTURE_SOURCE)
    graph.discard(residue, 'The retained RNA is the filtrate.')
    precipitant = graph.input('polya_recovery_reagents', 'Carrier and precipitation stocks',
                               K.CONDITION, source=CAPTURE_SOURCE)
    recovered = graph.product('polya_recovered', 'Recovered RNA for the defining D-seq fragmentation',
                               K.MOLECULAR, state=eluted)
    supernatant = graph.product('polya_recovery_waste', 'Separated supernatant and wash', K.WASTE)
    graph.react('polya_recover', 'The filtered poly(A) RNA is recovered',
                S.CLEANUP, ((filtrate, R.TEMPLATE), (precipitant, R.CONDITION)),
                (recovered, supernatant), source=CAPTURE_SOURCE)
    graph.discard(supernatant, 'Outside the recovered RNA preparation.')
    graph.declare_reviewed_scope(
        (total_rna.id, 'polya_cellulose', membrane.id, 'polya_filter_eluate',
         precipitant.id, 'polya_recover'), CAPTURE_SOURCE)
    return recovered


def protocol_graph():
 g=ProtocolGraph('D-seq selectedWTmRNA borohydrideroute',authority=SOURCE,representation='published_instance')
 x=g.input('total_rna','WT yeast total RNA recovered before poly(A) selection',
           K.MOLECULAR,primary=True)
 x=select_polya(g, x)
 def op(key,label,kind,items,product,geometry=None,reason=None,extra=(),state=None):
  nonlocal x
  ins=[(x,R.TEMPLATE)]
  for ident,text,mk,role in items:ins.append((g.input(ident,text,mk),role))
  y=g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
  if geometry is not None:kw['geometry']=geometry
  if reason:kw['reason']=reason
  g.react(key,label,kind,ins+list(extra),(y,),**kw);x=y
 def c(key,text):return(key,text,K.CONDITION,R.CONDITION)
 def e(key,text):return(key,text,K.CATALYST,R.CATALYST)
 def clean(key,label,cond=None):
  nonlocal x
  b=g.input(key+'_condition',cond or label,K.CONDITION);kept=g.product(key+'_kept','Sourcephysicallyretainedpreparation;actualrecovery/carryoverunassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physicalprecipitation/cleanupfractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(kept,w));g.discard(w,'Physicalworkup,notcomputationalfilterorperfectselection.');x=kept
 def size_select(key,label,cond=None):
  nonlocal x
  gel=g.input(key+'_gel',cond or label,K.SELECTION);kept=g.product(key+'_kept','Sourcegel-selectedmaterial; exactrecoveryandallcompanionstatesunassembled',K.MOLECULAR,state=x.state);w=g.product(key+'_outside','Physicalothergelregions/workupfractions',K.WASTE);g.react(key,label,S.SELECTION,((x,R.TEMPLATE),(gel,R.SELECTION)),(kept,w));g.discard(w,'Sourcephysicalsizefractionation; notsequencereadfiltering.');x=kept
 op('fragment','Fragment the poly(A) RNA with zinc',S.FRAGMENTATION,(c('zinc_condition','10 mM ZnCl2, 94 °C, 1 min; initial ends unassigned'),),'SourcefragmentedRNAandchemicalcompanions;exactenddistributionunassembled');clean('fragment_precip','Precipitate the fragmented RNA')
 op('reduce','Reduce dihydrouridine with sodium borohydride',S.CHEMICAL_CONVERSION,(c('bh4','18 µL RNA in water plus 2 µL of 10 mg/mL NaBH4 in 500 mM Tris pH 7.5 stock, 0 °C, 1 h'),),'SourceD→tetrahydrouridine-treatedRNA,unconvertedDandotherreactivebases/sideproducts; noabsoluteDselectivityorcompleteconversion')
 op('quench','Quench the borohydride with acetic acid',S.QUENCHING,(c('acid','4 µL of 6 N acetic acid'),),'SourcequenchedRNAreaction; degradationproductsnotphysicallygone');clean('reduce_precip','Precipitate the quenched RNA')
 op('end_process', 'Dephosphorylate and repair RNA ends with CIP and PNK', S.END_REPAIR,
    (e('cip', 'Source CIP'), e('pnk', 'Source PNK')),
    'Processed and residual RNA end classes. Enzyme order, ATP and exact end distributions unassigned.',
    state=selected_rna_acceptor())
 size_select('rna_select', 'Retain the 70–80 nt RNA fraction by gel selection',
             'Methods 70–80 nt RNA interval on 8% urea–TBE PAGE; Figure 1D labels 100–120 nt')
 clean('rna_gel_elute', 'Elute RNA from the selected gel slices', 'Overnight at 4 °C in '
       '400 µL of 300 mM sodium acetate pH 5.5, 1 mM EDTA and 100 U/mL RNasin')
 clean('rna_precip','Precipitate the gel-eluted RNA')
 a=g.input('three_adapter', 'Source preadenylated IDT adapter for the RNA 3′ end', K.ADAPTER,
           state=source_rna_adapter(), chemical_state={
               'source_activation':'preadenylated', 'terminal_blocking':'unassigned'})
 acceptor = x.state.strands['rna'].segs[0]
 donor = a.state.strands['adapter'].segs[0]
 adapted = Scene()
 adapted.strand('selected tagged RNA', [acceptor, donor],
                label='INFERRED — RNA joined to the candidate 3′ adapter', mod3='terminal ddC')
 adapted.junction('selected tagged RNA', acceptor.name, donor.name,
                  'RNA 3′ end to adapter 5′ end')
 geom=AdapterLigationGeometry.known(
     'single-strand', x.state, a.state,
     statement='Both methods attach a preadenylated IDT adapter to the RNA 3′ end. '
               'The later 20-base body plus terminal ddC is a candidate. '
               'The original stock and its terminal block remain unassigned.')
 op('rna_ligate','Ligate the preadenylated adapter to the RNA 3′ end',S.LIGATION,(e('rna_ligase','First T4 RNA ligase; BY4741 rep1 GEO record identifies ligase I'),c('rna_lig_buffer','ATP-free buffer: 50 mM Tris-HCl pH 7.8, 10 mM MgCl2, 10 mM DTT; 22 °C, 2.5 h')),'RNA3adapterligationmixture,unligatedRNA/adapterandbyproductsretained',geometry=geom,extra=((a,R.STRUCTURAL),),state=adapted)
 g.declare_reviewed_scope(
     ('rna_ligase', 'rna_ligate'),
     'Published D-seq library Methods line 160 and GEO GSM5341468 extraction protocol.')
 clean('rna_ligate_precip','Precipitate the adapter-ligated RNA')
 primer_region = Segment('RT primer region', RT_PRIMER_REFERENCE, inferred=True)
 primer_view = Scene()
 primer_view.strand('RT primer', [primer_region], mod3='OH')
 primer = g.input('rt_primer', 'Source RT primer shown with candidate oWG915 footprint', K.OLIGO,
                  state=primer_view)
 b = g.input('rt_anneal_condition', 'RNA and primer annealing conditions', K.CONDITION)
 primed = deepcopy(x.state)
 primed.anneal('retained primer', [primer_region], to='selected tagged RNA',
               pair=(primer_region.name, donor.name),
               label='INFERRED — oWG915 contact on the candidate linked adapter')
 template = g.product('rt_template', 'Adapter-ligated RNA after primer annealing',
                      K.MOLECULAR, state=primed, inferred=True)
 ret = g.product('rt_retained_primer', 'Primer carried forward from annealing',
                 K.OLIGO, state=primer_view)
 g.react('rt_anneal', 'INFERRED — the RT primer pairs to the RNA-linked adapter', S.THERMAL_TREATMENT,
         ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (b, R.CONDITION)), (template, ret))
 g.annotate(DetailView('rt_anneal', 'Authors’ later RNA adapter and oWG915 contact',
                      RT_REFERENCE + ' The printed 5′-to-3′ primer is the reverse complement '
                      'of the DNA adapter including its final dideoxycytidine. The original '
                      'kit orders and occupancy remain unassigned.', state=primed))
 rt = g.input('ssiii', 'SuperScript III reverse transcriptase', K.CATALYST)
 nts = g.input('rt_dntps', 'RT nucleotide supply', K.MOLECULAR)
 buf = g.input('rt_conditions', 'Source RT buffer, DTT and RNase inhibitor', K.CONDITION)
 y = g.product('rt_product', 'RT mixture containing truncated and full-length cDNA',
               K.MOLECULAR, state=stop_cdna(ret.state.strands['RT primer'].segs[0]))
 g.react('rt', 'Reverse transcription yields a selected truncated cDNA class',
         S.REVERSE_TRANSCRIPTION,
         ((template, R.TEMPLATE), (ret, R.STRUCTURAL), (nts, R.NUCLEOTIDES),
          (rt, R.CATALYST), (buf, R.CONDITION)), (y,))
 g.declare_reviewed_scope(
     ('three_adapter', 'rna_lig_buffer', 'rna_ligate_precip_condition', 'rna_ligate_precip',
      'rt_primer', 'rt_anneal_condition', 'rt_anneal', 'ssiii', 'rt_dntps', 'rt_conditions', 'rt'),
     'Published D-seq Methods, PMC9129914 lines 159–161, plus Figure 1D.')
 x = y
 size_select('cdna_select', 'Retain the 50–80 nt truncated cDNA fraction by gel selection', '50–80 nt window on 8% urea–TBE PAGE')
 clean('cdna_gel_elute', 'Elute the selected cDNA from the gel slices', 'Overnight at room temperature in '
       '400 µL of 300 mM NaCl and 10 mM Tris pH 8.0')
 clean('cdna_precipitate', 'Recover the selected cDNA by precipitation before linker ligation')
 g.declare_reviewed_scope(
     ('cdna_select_gel', 'cdna_select', 'cdna_gel_elute_condition', 'cdna_gel_elute',
      'cdna_precipitate_condition', 'cdna_precipitate'),
     'Published D-seq library preparation, PMC9129914 Methods line 160.')
 used=g.product('cdna_5ul','Source5ulelutedcDNAselectedforlinkerligation',K.MOLECULAR,state=x.state);rest=g.product('cdna_remainder','UntransferredDNAeluate;actualrecoveredvolumeunassigned',K.MOLECULAR);g.react('cdna_aliquot','Transfer part of the eluted cDNA to linker ligation',S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No400ulperfectrecovery/395ulremainderassumed.'));x=used
 linker_view = Scene()
 linker_span = Segment('linker at RT stop', '[linker start]', placeholder=True, inferred=True,
                       note='Start of the linker. The original UMI location and span remain unassigned.')
 linker_body = Segment('Inferred stop-side adapter body', STOP_LINKER_BODY, inferred=True,
                       note='Authors’ follow-up oWG920 constant sequence in the matching linker step.')
 linker_view.strand('IDT linker', [linker_span, linker_body], mod5='P',
                    label='INFERRED — compatible 5′ end and candidate constant linker body')
 linker_view.ligation_end('IDT linker', linker_span.name, kind='single-strand',
                          polarity='5-prime', owner='adapter')
 linker = g.input('cdna_linker', 'Source 0.8 µL of 80 µM IDT linker called the 5′ adapter',
                  K.ADAPTER, state=linker_view)
 mix = g.input('linker_anneal_condition', 'Source 1 µL DMSO, 75 °C for 2 minutes, then ice for 2 minutes', K.CONDITION)
 bound = g.product('linker_preparation', 'Selected cDNA in the prepared linker mixture',
                   K.MOLECULAR, state=x.state)
 link = g.product('retained_linker', 'The same IDT linker carried in the mixture',
                  K.ADAPTER, state=linker.state)
 g.react('linker_prepare', 'Prepare the selected cDNA and linker with DMSO and heat',
         S.THERMAL_TREATMENT, ((x,R.TEMPLATE),(linker,R.STRUCTURAL),(mix,R.CONDITION)),
         (bound,link))
 lig = g.input('cdna_ligase', 'Source 0.5 µL T4 RNA ligase 2; variant unassigned', K.CATALYST)
 buff = g.input('cdna_lig_condition', 'Source 2 µL ligase buffer, 0.2 µL of 0.1 M ATP, 6.5 µL PEG8000 and 3.6 µL water; overnight at 22 °C',
                K.CONDITION)
 cDNA_parts = tuple(bound.state.strands['stop product'].segs)
 tagged = Scene()
 tagged.strand('stop product', [*cDNA_parts, linker_span, linker_body],
               label='INFERRED — cDNA with a linker at its RT-stop end')
 tagged.junction('stop product', cDNA_parts[-1].name, linker_span.name,
                 'Inferred cDNA 3′ to linker 5′ junction')
 acceptor = deepcopy(bound.state)
 acceptor.ligation_end('stop product', cDNA_parts[-1].name, kind='single-strand',
                       polarity='3-prime', owner='substrate')
 y = g.product('cdna_ligate_product', 'Source cDNA/linker ligation mixture with unligated and off-product classes',
               K.MOLECULAR, state=tagged)
 g.react('cdna_ligate', 'Ligate the reported 5′ adapter to the selected RT-stop cDNA',
         S.LIGATION, ((bound,R.TEMPLATE),(link,R.STRUCTURAL),(lig,R.CATALYST),(buff,R.CONDITION)),
         (y,), geometry=AdapterLigationGeometry.known(
             'single-strand', acceptor, link.state,
             statement='The published route puts the linker at the cDNA stop. The later oWG920 '
                       'procedure matches the source aliquot, heating and incubation. Its '
                       '5′ phosphate and constant body form a candidate. The original '
                       'identifier region and distal block remain open.'))
 g.annotate(DetailView(y.id, 'Authors’ 2023 stop-side linker comparison',
                      FOLLOW_UP + '. The 2023 RT program differs from the original study; '
                      'the later printed linker, UMI and distal block are comparison features.',
                      state=linker_comparison()))
 x = y
 # The original guide supports the material transfers. The study's
 # cleanup buffer formulation and exact guide revision remain unassigned.
 silane_source = 'Invitrogen Dynal MyOne SILANE 370.02D/05D, Rev. 001, May 2008, §2 and Fig. 1'
 beads = g.input('silane_beads', 'Dynabeads MyOne Silane magnetic silica-like surface',
                 K.SELECTION, source=silane_source)
 bound = g.product('silane_bound', 'Bead-bound DNA fraction including ligated cDNA',
                   K.MOLECULAR, state=x.state)
 unbound = g.product('silane_unbound', 'Unbound supernatant from magnetic separation', K.WASTE)
 g.react('silane_capture', 'Capture DNA on MyOne Silane and remove unbound material',
         S.CLEANUP, ((x,R.TEMPLATE),(beads,R.SELECTION)), (bound,unbound), source=silane_source)
 g.discard(unbound, 'Removed on the magnet; composition and DNA loss unresolved.')
 wash = g.input('silane_wash_conditions', 'Silane wash conditions; study formulation unassigned',
                K.CONDITION, source=silane_source)
 washed = g.product('silane_washed', 'Ligated cDNA in the retained washed bead fraction',
                    K.MOLECULAR, state=bound.state)
 washes = g.product('silane_washes', 'Separated Silane wash fractions', K.WASTE)
 g.react('silane_wash', 'Wash the bead-bound cDNA and remove the wash fractions',
         S.CLEANUP, ((bound,R.TEMPLATE),(wash,R.CONDITION)), (washed,washes), source=silane_source)
 g.discard(washes, 'The guide separates the washes from the retained beads.')
 elution = g.input('silane_elution_conditions', 'DNA release conditions; study formulation unresolved',
                   K.CONDITION, source=silane_source)
 eluate = g.product('silane_kept', 'Recovered ligated cDNA-containing eluate', K.MOLECULAR,
                    state=washed.state)
 residual = g.product('silane_waste', 'Beads and retained material after elution', K.WASTE)
 g.react('silane', 'Elute the cDNA from the washed MyOne Silane beads', S.CLEANUP,
         ((washed,R.TEMPLATE),(elution,R.CONDITION)), (eluate,residual), source=silane_source)
 g.discard(residual, 'Excluded from the recovered PCR input.')
 g.declare_reviewed_scope(
     ('silane_beads', 'silane_capture', 'silane_wash_conditions', 'silane_wash',
      'silane_elution_conditions', 'silane'), silane_source)
 x = eluate
 reporter = x.state.strands['stop product']
 amplified_view = Scene.duplex(
  [reporter.segs[0],
   replace(reporter.segs[1], top='X' * 24),
   replace(reporter.segs[2], top='XXXX'), reporter.segs[3]],
  label='Representative copied interval of the two-linker RT-stop cDNA',
 )
 amplified_view.junction('top', 'truncated RNA copy', 'linker at RT stop',
                         'INFERRED copied RT-stop boundary from Figure 1D')
 amplified_view.note('top', 'The library copies the represented RT-stop boundary. '
                     'Exact PCR-defined termini and placement of the UMI remain unassigned.')
 p1=g.input('pcr_forward','SourcePCRforwardprimerwholeorderingunassembled',K.OLIGO);p2=g.input('pcr_reverse','SourcePCRreverseprimerwholeorderingunassembled',K.OLIGO);pol=g.input('phusion','SourcePhusionDNApolymerase',K.CATALYST);y=g.product('pcr_product','Sourceampliconandoriginaltemplate/freeprimer/backgroundmixture;wholeproductunassembled',K.MOLECULAR,state=amplified_view);g.react('pcr','Amplify the two-linker cDNA with Phusion polymerase',S.PCR,((x,R.TEMPLATE),(p1,R.STRUCTURAL),(p2,R.STRUCTURAL),(pol,R.CATALYST)),(y,),geometry=PCRGeometry.unavailable(x.state, reason='PCR receives recovered linker-ligated cDNA. Figure 1D places the added linker at the RT-stop end and supports a two-linker substrate, but the ordered primers and exact contacts remain open.'),source=SOURCE);x=y
 size_select('pcr_gel','Gel-purify the PCR product','PCR product gel purification; exact size window unassigned');clean('pcr_precip','Precipitate the gel-purified PCR product')
 other=g.input('other_libraries','ActualotherPCRproductsinthestudypool;number/compositionunassembled',K.MOLECULAR);pool=g.product('pool','Sourcepooledsequencingpreparation',K.MOLECULAR,state=x.state);g.react('pooling','Pool the PCR libraries',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
 acquisition_source = 'Published PLOS Biology D-seq Methods PMC9129914 lines 160 and 168'
 sequencer = g.input('hiseq_2500', 'Illumina HiSeq 2500', K.CONDITION, source=acquisition_source)
 lib = g.product('library', 'The retained wild-type D-seq library pool on the instrument', K.LIBRARY,
                 state=pool.state)
 g.react('loading', 'Submit the gel-purified PCR library pool for acquisition', S.GENERIC,
         ((pool, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,), changes_molecule=False,
         source=acquisition_source)
 g.declare_reviewed_scope(
     ('pcr_gel', 'pcr_precip', 'pooling', sequencer.id, 'loading', lib.id), acquisition_source)
 g.sequence(lib, SequencingPlan(
     acquisition='unspecified',
     limitation='The published library preparation names Illumina HiSeq 2500. Mate layout, cycles, '
                'index acquisition and loaded primer sites remain open. GSM5341468 describes '
                'trimming the first ten bases as the UMI after adapter trimming and duplicate '
                'collapse. The documented interval belongs to the processed read. Its position '
                'in the original library and at instrument acquisition remains unassigned. '
                'Official archive metadata queries did not associate a raw run with this sample.'))
 g.declare_reviewed_scope(
     ('zinc_condition', 'fragment', 'fragment_precip_condition', 'fragment_precip',
      'bh4', 'reduce', 'acid', 'quench', 'reduce_precip_condition', 'reduce_precip',
      'cip', 'pnk', 'end_process', 'rna_select_gel', 'rna_select',
      'rna_gel_elute_condition', 'rna_gel_elute', 'rna_precip_condition', 'rna_precip'),
     'Published D-seq Methods, PMC9129914 line 160, yeast RNA fragmentation through gel recovery. '
     'The Methods window is preserved and the distinct Figure 1D window remains documented.',
 )
 g.declare_reviewed_scope(
     ('cdna_aliquot', 'cdna_linker', 'linker_anneal_condition', 'linker_prepare',
      'cdna_ligase', 'cdna_lig_condition', 'cdna_ligate',
      'pcr_forward', 'pcr_reverse', 'phusion', 'pcr',
      'pcr_gel_gel', 'pcr_precip_condition', 'other_libraries'),
     'Published D-seq Methods, PMC9129914 line 160, cDNA recovery, linker attachment and PCR. '
     'The complete linker and primer orders are still unassigned.',
 )
 g.add_source_item(SourceItem('pending', 'Whole adapter/RT/PCR ends, junctions, purification and read layout',
                              'Published Methods and processed dataset GSE175549 identify the route. '
                              'Reference 38 accounts for poly(A) capture. Original adapter orders/contacts '
                              'and matched run layout remain open. The later authors’ method uses '
                              'a different RT program and cannot identify the original stocks.'))
 g.cover_source_item(SourceCoverage(
     'pending', 'modelled', 'pcr',
     'Reviewed 2026-12-20: the 2022 article Methods and all SI originals (S1–S3 Fig, S1–S3 '
     'Tables, S1 Raw images) print no library adapter, linker or PCR orders; the library '
     'Methods cite no procedural predecessor; Carlile 2015 (poly(A)), the MyOne Silane guide '
     'and GEO GSE175549/GSM5341468 are read; SRA/BioSample return no raw runs. The route is '
     'modelled with the authors’ 2023 intervals as labelled inferences and the undisclosed '
     'study-specific orders, PCR contacts and acquisition layout kept as open placeholders.'))
 g.annotate(SourceDiscrepancy(
     'rna_select', 'RNA size-selection window',
     (SourceClaim('Draycott et al. 2022, Methods, D-seq library preparation', 'RNA fragments of 70 to 80 nt are size-selected on 8% urea–TBE PAGE.'),
      SourceClaim('Draycott et al. 2022, Figure 1D', 'The schematic labels the RNA size selection 100–120 nt.')),
     'The diagram uses the 70–80 nt window from the Methods.',
     'The Methods give the explicit bench window. The figure is a schematic.',
     'Whether the figure uses another counting convention or depicts a different window is not stated.'))
 g.annotate(SourceDiscrepancy(
     'reduce', 'Order of fragmentation and borohydride treatment',
     (SourceClaim('Draycott et al. 2022, Methods, D-seq library preparation', 'RNA is fragmented with ZnCl2 and then treated with NaBH4.'),
      SourceClaim('GEO GSM5341468 (BY4741 rep1 D-seq), extraction protocol', 'Borohydride treatment is described before fragmentation, and the first adapter ligation uses T4 RNA ligase I.')),
     'The workflow follows the article order: fragmentation, then reduction.',
     'The article is the version of record. The GEO record is author-deposited metadata for one sample.',
     'The order actually used for the deposited sample remains unresolved.'))
 return g.require_publishable()

PAGE_FILE = 'd-seq.html'

PCR_PRIMER_EXCEPTIONS = {
    'pcr': 'Draycott et al. 2022 Methods amplify the 5′- and 3′-linker-ligated cDNA with Phusion '
           'without printing primer orders; the article supplements (S1–S3 Fig, S1–S3 Tables, '
           'S1 Raw images) contain none, and the Methods cite no procedural source for them. '
           'The authors’ 2023 chapter uses a changed protocol and cannot assign the 2022 stocks.',
}


def render_page():
    graph = protocol_graph()
    terminal = 'library'
    starting_rna = graph.materials['rna_precip_kept'].state
    workflow = Workflow(MolecularState('Recovered 70–80 nt RNA', tuple(starting_rna.rows())),
                        track_graph=False)
    for material, title, caption in (
        ('rt_template', 'Add the 3′ RNA adapter and place the RT primer',
         'The later author protocol supports the inferred adapter contact. The exact study stock remains open.'),
        ('cdna_select_kept', 'Retain the truncated cDNA class',
         'The selected copy ends at a polymerase stop. The published Methods recover 50–80 nt cDNA.'),
        ('cdna_ligate_product', 'Mark the stop boundary with a second linker',
         'The attached linker distinguishes the newly formed cDNA end from the original RNA adapter end.'),
        ('pcr_gel_kept', 'Recover copies bearing the stop boundary',
         'The final selected library retains the two flanking regions for indexing and sequencing.'),
    ):
        workflow.react(title, graph.materials[material].state.rows(), name=title, note=caption)
    return '\n'.join((
        head('D-seq (Draycott 2022)'),
        '<main class="wrap" data-protocol-complete="true"><h1>D-seq (Draycott 2022)</h1>',
        '<p><a href="01_d-seq.html">Research notes</a></p>',
        '<p>D-seq reduces dihydrouridine in fragmented yeast mRNA so that reverse '
        'transcription stops next to it. The truncated cDNA is selected, marked at its '
        'stop end with a second linker and amplified. <a href="#sequencing-readout">Jump '
        'to the sequencing readout</a>.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        info('INFERRED — the authors’ 2023 chapter supplies candidate RNA adapter, RT '
             'primer and stop-side linker intervals. The original and later methods '
             'use different RT programs and describe different stop-side ligases. '
             'The 2022 article and its supplements print no library oligo orders, so '
             'the actual primer stocks, PCR contacts and index layout remain open.'),
        '<h2>From the selected RNA to the library pool</h2>',
        workflow_panel(workflow),
        '<details><summary>Full preparation and instrument handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        '</details>',
        '<details><summary>Authors’ later linker order</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>The strand-specific mapped read end reports the RT stop. In the published '
        'assay, reduced dihydrouridine can cause a stop one nucleotide to its 3′ side. '
        'The BY4741 replicate 1 deposit describes '
        'a ten-base UMI trimmed from the start of the already adapter-trimmed reads '
        'after duplicate collapse. The deposit supplies processed tracks. The official '
        'archive lookups supplied no matching run to assign mate layout or raw cycle positions.</p>',
        read_spec_table((read_spec('Sequencing output', 'Unassigned',
                                   'RT-stop cDNA and UMI', 'extract_then_include'),),
                        graph.sequencing[terminal].limitation),
        '</section>',
        '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph()
 c('The second selection uses RNA and cellulose recovered from the first round',
   tuple(port.material for port in g.steps['polya_round_2_capture'].inputs[:2]),
   ('polya_round_1_rna', 'polya_round_1_cellulose'))
 c('NoTAPorDUSgeneticconstructioninvented',not any('tap'in s or'dus'in s for s in g.steps),True)
 c('RNAendrepairkeepsbothsourceenzymes',[i.material for i in g.steps['end_process'].inputs if i.role==R.CATALYST],['cip','pnk'])
 c('Firstligationconsumesactualsourceadapter','three_adapter'in[i.material for i in g.steps['rna_ligate'].inputs if i.role==R.STRUCTURAL],True)
 c('RTconsumesproducedprimer',[i.material for i in g.steps['rt'].inputs if i.role==R.STRUCTURAL and g.materials[i.material].kind==K.OLIGO],['rt_retained_primer'])
 c('Actual5ulstockremainderretained','cdna_remainder'in g.terminals,True)
 c('Secondligationusesretainedlinker',[i.material for i in g.steps['cdna_ligate'].inputs if i.role==R.STRUCTURAL],['retained_linker'])
 c('The stop-side product retains the cDNA it receives',
   g.materials['cdna_ligate_product'].state.strands['stop product'].segs[:-2],
   g.materials['cdna_5ul'].state.strands['stop product'].segs)
 src=Source(sources_root()/'d-seq-draycott2022__10.1371+journal.pbio.3001622'/'journal.pbio.3001622_PMC9129914.xml.txt','PublishedmainMethods159/Fig1Doriginalp3')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('SourceRNAselectionMethods70to80','RNAfragments(70to80nt)'in t,True);c('SourcecDNAtruncationwindow50to80','TruncatedcDNAsweresizeselected(50to80nt)'in t,True)
 c('Graph is publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
