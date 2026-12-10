"""Rho-seq associated-manuscript chemical R+/R− pair; private partial graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow,complement_segments,feature,revcomp,workflow_from_protocol_graph,workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table
from illumina import P7, TRUSEQ_P5_FULL, TRUSEQ_READ1,TRUSEQ_READ2
from protocol_views import render_annotations
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
PAGE_FILE = 'rho-seq.html'
TITLE='Rho-seq: selected S.pombe R+/R− endogenous-RNA preparation'
SOURCE = ('Finet et al., published STAR Methods, Rho-seq library preparation. '
          'Associated PMC8792297 Methods and Key Resources; STAR Protocols 101369 '
          'supports the inferred RT primer footprint and Silane recovery boundaries.')
RNA_ADAPTER_BODY=revcomp(TRUSEQ_READ1)[:19]
DNA_ADAPTER_BODY=revcomp(TRUSEQ_READ2)[:22]
COMPANION_RT = 'ACACGACGCTCTTCCGA'
COMPANION_SOURCE = 'STAR Protocols Rho-seq, published Key Resources table (PMC9092995)'

SOURCE_ORDERINGS={arm+'_'+kind+'_adapter':{'source':'AssociatedMS keyresources '+('884'if kind=='rna'else'886'),'written':'5′-P-'+('AGATCGGAAGAGCGTCGTG'if kind=='rna'else'AGATCGGAAGAGCACACGTCTG')+'-ddC'}for arm in ('plus','minus')for kind in ('rna','dna')}
SOURCE_OLIGO_EXCEPTIONS={key:'AssociatedMS keyresource wholeordering ends in literal -ddC. Model retains the additional terminal modified C nucleotide; current source-text matching omits that terminal base. Exact whole body, phosphate and ddC are locally checked against selected original, not repaired or declared absent.'for key in SOURCE_ORDERINGS}

def adapter(name):
    if name not in {'rna','dna'}:raise ValueError('ExplicitRNA-targetorDNA-targetadapter')
    body=RNA_ADAPTER_BODY if name=='rna'else DNA_ADAPTER_BODY
    sc=Scene();sc.strand('adapter',[Segment('source_body',body),Segment('terminal_ddC','C',note='Source-ddCisadditionalterminalmodifiedcytidine')],mod5='P',mod3='ddC; no3OH')
    sc.ligation_end('adapter','source_body',through='terminal_ddC',kind='single-strand',
                    polarity='5-prime',owner='adapter',text='Source 5′-phosphorylated donor')
    return sc

def written_ordering(name):
    st=adapter(name).strands['adapter']
    terminal='ddC'if st.segs[-1].top=='C'and st.mod3.startswith('ddC')else'INVALID_TERMINAL'
    return '5′-'+st.mod5+'-'+''.join(x.top for x in st.segs[:-1])+'-'+terminal

def treated_ends():
    scene = Scene()
    scene.strand('RNA', [Segment('fragment', '[fragmented RNA]', placeholder=True)],
                 label='Representative dephosphorylated RNA fragment', mod5='OH', mod3='OH')
    return scene


def before_rna_recovery():
    scene = treated_ends()
    scene.strand('DNA cleavage products', [
        Segment('residual DNA material', '[DNA digestion products]', placeholder=True)
    ], label='Concurrent DNA digestion products before cleanup')
    return scene


def ligated_window(name, *, substrate=None):
    scene = Scene()
    if substrate is None:
        substrate = [Segment('source substrate', 'X' * 24, placeholder=True)]
    adapter_parts = list(adapter(name).strands['adapter'].segs)
    scene.strand('adapted', [*substrate, *adapter_parts], label='Representative ligated strand',
                 mod3='ddC; no 3′ OH')
    scene.junction('adapted', substrate[-1].name, adapter_parts[0].name, 'Source 3′ adapter bond')
    scene.strand('companions', [
        Segment('unresolved companions', '[other ligated and unligated material]', placeholder=True)
    ], label='Other reaction products')
    return scene



def indexed_primer(arm):
    sc=Scene();sc.strand('barcoded_primer',[Segment('source_prefix','[PCR context unassembled]',placeholder=True),Segment('source_index','[sample index unassigned]',placeholder=True,feature=feature('rho_'+arm,'sample_index','unknown')),Segment('source_binding','[binding arm unassembled]',placeholder=True)]);return sc

def companion_pcr(arm):
    priming_template = Construct([
        Segment('Transcript RNA', 'X' * 16, placeholder=True),
        Segment('RNA adapter', RNA_ADAPTER_BODY),
        Segment('Terminal ddC', 'C'),
    ])
    rt_primer = Construct([Segment('Companion RT primer', COMPANION_RT)])
    rt = PrimerExtension(priming_template, rt_primer, len(COMPANION_RT) - 1,
                         'The paired 3′ tract leaves the first 5′ base of the RT primer free.',
                         template_mod3='ddC')
    first_strand = rt.product()
    template = Construct([
        *first_strand.segments,
        Segment('Transcript-derived cDNA window', 'X' * 16, placeholder=True),
        Segment('DNA adapter body', DNA_ADAPTER_BODY),
        Segment('Terminal ddC', 'C'),
    ], name='Companion Rho-seq first-strand reference')
    indexed = Construct([
        Segment('P7 arm', P7, inferred=True),
        Segment('Unassigned sample index', 'NNNNNN', placeholder=True,
                feature=feature('rho_'+arm, 'sample_index', 'unknown')),
        Segment('Indexed primer binding arm', TRUSEQ_READ2, inferred=True),
    ], name='STAR Protocols indexed primer reference')
    return PrimerExtension(template, indexed, len(DNA_ADAPTER_BODY),
                           'The indexed primer pairs to the ligated DNA adapter body.',
                           template_mod3='ddC')


def companion_universal_contact(indexed_extension):
    primer = Construct([Segment('Companion universal PCR primer', TRUSEQ_P5_FULL)])
    site = len(COMPANION_RT) + 3
    return PrimerExtension(
        indexed_extension.product(), primer, site,
        'The universal primer pairs to the copied RT primer and three adjacent bases '
        'originally copied from the RNA adapter.',
    )


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance');stock=g.input('rna','Selected wild-type S. pombe total RNA before separation into R+ and R− preparations',K.MOLECULAR,primary=True)
    pair={a:g.product(a+'_input','Source30ugtotalRNAfor'+a+'chemicalcondition',K.MOLECULAR)for a in ('plus','minus')};rem=g.product('rna_remainder','UntransferredstartingRNAstockifany;amountunassigned',K.MOLECULAR);g.react('allocate_pair','SourceR+/R−chemistryallocations',S.SPLIT,((stock,R.TEMPLATE),),(*pair.values(),rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Actualstockallocationbeyondselectedconditionpairunassembled'))
    for arm,x in pair.items():
        def key(k):return arm+'_'+k
        def op(k,label,kind,stocklabel,product,cat=False,extra=(),reason=None,structural=False,state=None):
            nonlocal x
            c=g.input(key(k+'_stock'),stocklabel,K.CATALYST if cat else K.MOLECULAR if structural else K.CONDITION);y=g.product(key(k+'_product'),product,K.MOLECULAR,state=state);kw={}
            if kind==S.MAGIC:kw['reason']=reason or'Sourceoperationpositive;fullstock/productgeometryunassembled.'
            if kind==S.GENERIC:kw['changes_molecule']=False
            if structural:
                conditions=g.input(key(k+'_conditions'),'Source37C90min dark; acidic formate mixture retained from preceding step',K.CONDITION)
                extra=(*extra,(conditions,R.CONDITION))
            g.react(key(k),label,kind,((x,R.TEMPLATE),(c,R.CATALYST if cat else R.STRUCTURAL if structural else R.CONDITION),*extra),(y,),**kw);x=y
        def clean(k,label,state=None):
            nonlocal x
            c=g.input(key(k+'_buffer'),label,K.CONDITION);y=g.product(key(k+'_kept'),'Sourcephysicallyretainedpreparation;yield/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(key(k+'_waste'),'Actualsourcephysicalwash/organic/cleanupfraction',K.WASTE);g.react(key(k),label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Actualphysicalfractionnotperfectmolecularselection');x=y
        def aliquot(k,label):
            nonlocal x
            take=g.product(key(k+'_selected'),label,K.MOLECULAR);left=g.product(key(k+'_remaining'),'Untransferredstockifany;amount/fateunassigned',K.MOLECULAR);g.react(key(k),'Sourceproductionstockallocation',S.SPLIT,((x,R.TEMPLATE),),(take,left));g.mark_terminal(Terminal(left.id,Disposition.UNRESOLVED,'Sourceallocationdoesnotestablishwholestockconsumptionorlaterfate'));x=take
        op('reduce','Source25C60mindark750rpm',S.CHEMICAL_CONVERSION,'Source400ul40mMTris7.4/'+('4mgNaBH4freshin1mMKOH'if arm=='plus'else'KOHalonewithoutNaBH4'),'Source'+arm+'chemicallyprocessedRNA;modificationselectivitynotperfect')
        op('quench','SourceglacialAcOHfinalapproximately.3M',S.QUENCHING,'Sourceaceticacid','Sourceacid-quenchedRNA/reagentmixture');clean('precip1','Sourceethanolprecipitationasmain250')
        op('resuspend','Source5ulwater+85ul100mMformatepH4/65C7min',S.THERMAL_TREATMENT,'Sourcewater/formatebuffer','SourceresuspendedRNA')
        op('rhodamine','SourceRho1102.2mM37C90mindarkBOTHconditions',S.CHEMICAL_CONVERSION,'SourceRhodamine110chloride;10xstockinmethanol','SourceRNAwithdifferentialRhoadductsandunmodifiedclasses;notD-specificwithoutgenotypecontrols',structural=True)
        op('neutralize','SourcepHraised7.5with.8MTris8.5',S.QUENCHING,'SourceTris','SourceneutralizedRhoRNAmixture');clean('phenol','Sourcephenolextraction65C60min/collectupperphase');clean('precip2','Sourceethanolprecipitationasmain250')
        aliquot('for_ribodepletion','Source2–5ugchemicallyprocessedRNAforlibraryribodepletion')
        op('ribodeplete','SourceS.pombemodifiedThermoA15020/K155005manufacturerprotocol',S.MAGIC,'Sourcehistoricalribodepletionkitconditions;exactguide/versionunread','SourceRNAafterribodepletion;exactphysicalsubsteps/wholeprobepoolunassembled')
        qc=g.product(key('rna_qc'),'SourceQubitRNAHS/BioAnalyzeranalyticalallocations;volumesunassigned',K.QC);prod=g.product(key('postrnaqc'),'SourceproductionribodepletedRNAstock',K.MOLECULAR);g.react(key('rna_qc_split'),'ActualRNAanalyticalallocation',S.SPLIT,((x,R.TEMPLATE),),(prod,qc));g.mark_terminal(Terminal(qc.id,Disposition.QC,'Analyticalmaterialnotreturned'));x=prod;aliquot('for_fragment','Source90–125ngribodepletedRNAforzincfragmentation')
        op('fragment', 'Fragment the selected RNA with zinc reagent', S.FRAGMENTATION,
           'Source zinc fragmentation conditions: 70 °C for 15 minutes', 'Fragmented RNA; ends and lengths unresolved')
        op('stop_fragmentation', 'Stop the fragmentation before the bead workup', S.QUENCHING,
           'Stop conditions following the cited Thermo AM8740 instructions', 'Stopped fragmented RNA mixture')
        clean('silane1', 'Recover fragmented RNA by the companion MyONE SILANE procedure')
        dn = g.input(key('dnase'), 'TURBO DNase, 2 U', K.CATALYST)
        ap = g.input(key('fastap'), 'FastAP, 3 U', K.CATALYST)
        b = g.input(key('end_buffer'), 'Source end processing: 37 °C, 30 min; Tris/Mg/Ca/K/Triton/DTT and RNase inhibitor', K.CONDITION)
        y = g.product(key('end_processed'), 'Dephosphorylated RNA and concurrent DNA digestion products',
                      K.MOLECULAR, state=before_rna_recovery(), inferred=True)
        g.react(key('end_process'), 'Dephosphorylate RNA while digesting DNA in the same reaction',
                S.DEPHOSPHORYLATION, ((x,R.TEMPLATE),(dn,R.CATALYST),(ap,R.CATALYST),(b,R.CONDITION)),
                (y,), source='Associated manuscript PMC8792297 JATS line 288')
        x = y
        clean('silane2', 'Recover the end-processed RNA before adapter addition', state=treated_ends())
        a=g.input(key('rna_adapter'),'Source20pmolRNA-targetadapter;targetlabeldoesnotassignallsugarchemistry',K.ADAPTER,state=adapter('rna'),chemical_state={'five_prime':'P','three_prime':'ddC','polymer':'RNA-targetadapter;exactbodiesaswrittenwithT,sugarpartitionunassigned'})
        b=g.input(key('rna_adapter_heat'),'Source70C2min',K.CONDITION);templ=g.product(key('rna_template'),'RNA component of the same heated mixture',K.MOLECULAR,state=x.state);aret=g.product(key('retained_rna_adapter'),'Co-retained20pmoladaptercomponent;notnewaddition',K.ADAPTER,state=adapter('rna'));g.react(key('rna_adapter_prepare'),'Sourceadapteradditionanddenaturation',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(a,R.STRUCTURAL),(b,R.CONDITION)),(templ,aret))
        lig=g.input(key('rna_ligase'),'SourceT4RNAligase39U/RNaseinh12U/Ligase1buffer/9percentDMSO/1mMATP/20percentPEG8000',K.CATALYST);y=g.product(key('rna_adapted'),'Source3adapter-ligated/unligatedRNAclasses;wholejunctionunassembled',K.MOLECULAR,state=ligated_window('rna'),inferred=True);g.react(key('rna_ligate'),'Source25C90min3endligation',S.LIGATION,((templ,R.TEMPLATE),(aret,R.STRUCTURAL),(lig,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known('single-strand',aret.state,templ.state,statement='Associated manuscript line 288 and Key Resources line 884 establish the selected RNA 3′ acceptor and the 5′-phosphorylated donor. Full RNA and donor sugar assignments remain open.'));x=y;clean('silane3','Recover the adapter-bearing RNA before priming',state=y.state)
        primer = Segment('Companion 2022 RT primer', COMPANION_RT, inferred=True)
        primer_state = Scene()
        primer_state.strand('RT primer', [primer], label='INFERRED — companion RT primer')
        p = g.input(key('rt_primer'), 'RT primer; candidate order from the author follow-up',
                    K.OLIGO, state=primer_state)
        b = g.input(key('rt_heat'), 'Source primer addition and heat', K.CONDITION)
        reference = PrimerExtension(
            Construct(list(x.state.strands['adapted'].segs), name='RNA adapter-bearing substrate'),
            Construct([primer]), len(COMPANION_RT) - 1, 'The published follow-up primer supports this '
            'local contact on the retained RNA adapter. Actual occupancy remains open.',
            template_mod3='ddC')
        templ = g.product(key('rt_template'), 'RNA component after adding the RT primer',
                          K.MOLECULAR, state=x.state)
        pret = g.product(key('retained_rt_primer'), 'Same-tube retained RT primer',
                         K.OLIGO, state=primer_state)
        g.react(key('rt_prepare'), 'Add the DNA primer and prepare the adapted RNA for RT',
                S.THERMAL_TREATMENT, ((x,R.TEMPLATE),(p,R.STRUCTURAL),(b,R.CONDITION)), (templ,pret))
        g.annotate(DetailView(key('rt_prepare'), 'INFERRED — companion RT primer contact',
                              reference.statement, state=reference.rows()))
        rt=g.input(key('ssiii'),'SuperScript III for the library RT',K.CATALYST)
        nts=g.input(key('rt_dntps'),'Source RT dNTPs; per-base versus total concentration unassigned',K.MOLECULAR)
        first_copy = Scene()
        copied = reference.product().segments
        first_copy.strand('cDNA', copied,
                          label='INFERRED — first-strand cDNA from the companion primer contact',
                          mod3='OH')
        first_copy.ligation_end('cDNA', copied[-1].name, kind='single-strand',
                                polarity='3-prime', owner='substrate')
        rt_product = ligated_window('rna')
        rt_product.strand('cDNA', list(first_copy.strands['cDNA'].segs),
                          label='cDNA copy shown separately', mod3='OH')
        cdna=g.product(key('cdna'),'Source RNA and cDNA after reverse transcription',K.MOLECULAR,state=rt_product)
        excess=g.product(key('excess_rt_primer'),'Unincorporated DNA primer from the RT mixture',K.OLIGO)
        g.react(key('rt'),'Reverse-transcribe the adapter-ligated RNA',S.REVERSE_TRANSCRIPTION,
                ((templ,R.TEMPLATE),(pret,R.STRUCTURAL),(nts,R.STRUCTURAL),(rt,R.CATALYST)),
                (cdna,excess))
        exosap=g.input(key('exosap_stock'),'ExoSAP-IT; inactivate after primer digestion',K.CATALYST)
        x=g.product(key('exosap_product'),'cDNA, RNA and primer digestion products in the same mixture',
                    K.MOLECULAR,state=rt_product)
        g.react(key('exosap'),'Digest excess RT primer with ExoSAP-IT',S.DIGESTION,
                ((cdna,R.TEMPLATE),(excess,R.TEMPLATE),(exosap,R.CATALYST)),(x,))
        op('stop_exosap', 'Heat-inactivate ExoSAP-IT after primer digestion',
           S.THERMAL_TREATMENT, 'Source 80 °C for 1 minute',
           'Primer-digested mixture after the thermal stop', state=x.state)
        hydrolysis_products = Scene()
        hydrolysis_products.strand('RNA hydrolysate', [
            Segment('RNA fragments and soluble reaction products', '[reaction products]',
                    placeholder=True)])
        hydrolyzed = MolecularState(
            'First-strand cDNA and products of RNA hydrolysis',
            tuple(first_copy.rows()) + tuple(hydrolysis_products.rows()))
        op('hydrolyze_rna', 'Hydrolyze RNA with NaOH', S.CHEMICAL_CONVERSION,
           'Source 100 mM NaOH at 70 °C for 10 minutes',
           'First-strand DNA and RNA hydrolysis products', state=hydrolyzed)
        op('neutralize2', 'Neutralize the hydrolysis mixture with acetic acid',
           S.QUENCHING, 'Source acetic acid', 'Neutralized cDNA mixture',
           state=x.state)
        clean('silane6', 'Recover cDNA with MyOne SILANE beads in RLT after neutralization',
              state=first_copy)
        g.declare_reviewed_scope(
            (key('stop_exosap'), key('stop_exosap_stock'), key('silane6'), key('silane6_buffer')),
            'Associated PMC8792297 JATS Methods line 288, RT primer digestion, RNA hydrolysis and cleanup')

        a=g.input(key('dna_adapter'),'Source40pmolDNAadapter',K.ADAPTER,state=adapter('dna'),chemical_state={'polymer':'DNA','five_prime':'P','three_prime':'ddC'});b=g.input(key('dna_heat'),'Source75C2min',K.CONDITION);templ=g.product(key('dna_template'),'cDNAcomponentofheatedmixture',K.MOLECULAR,state=x.state);aret=g.product(key('retained_dna_adapter'),'Co-retained40pmolDNAadaptercomponent;notnewaddition',K.ADAPTER,state=adapter('dna'));g.react(key('dna_prepare'),'SourceDNAadapteradditionanddenaturation',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(a,R.STRUCTURAL),(b,R.CONDITION)),(templ,aret))
        lig=g.input(key('dna_ligase'),'SourceT4RNAligase48U/Ligase1buffer/4percentDMSO/1mMATP/23.75percentPEG8000',K.CATALYST);y=g.product(key('dna_adapted'),'Source3adapter-ligatedandunligatedcDNAclasses;wholejunctionunassembled',K.MOLECULAR,state=ligated_window('dna', substrate=templ.state.strands['cDNA'].segs),inferred=True);g.react(key('dna_ligate'),'Source25CovernightDNA3endligation',S.LIGATION,((templ,R.TEMPLATE),(aret,R.STRUCTURAL),(lig,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known('single-strand', aret.state, templ.state, statement='Published library Methods give the cDNA 3′ ligation and 5′-phosphorylated, ddC-blocked donor. The selected companion primer region continues into the joined product.'));x=y;clean('silane7', 'Recover adapter-ligated cDNA by the companion SILANE procedure', state=y.state)
        mix=g.input(key('pcr_mix'),'Source50ulPCRmixwith25ulNEBNextHiFi2xM0541/1uMbarcodedanduniversalprimers',K.MOLECULAR);e=g.product(key('pcr_e'),'CatalystcomponentofsamePCRbulkaddition',K.CATALYST);f=g.product(key('pcr_f'),'BarcodedPCRprimercomponent;exactordering/indexunassembled',K.OLIGO,state=indexed_primer(arm));r=g.product(key('pcr_r'),'UniversalPCRprimercomponent;wholeorderingunassembled',K.OLIGO);b=g.product(key('pcr_b'),'Buffercomponentofsamebulkaddition',K.CONDITION);nt=g.product(key('pcr_nt'),'Molecular dNTP substrate component of same PCR bulk addition; concentration convention unassigned',K.MOLECULAR);g.react(key('pcr_components'),'RepresentoneactualPCRbulkaddition',S.GENERIC,((mix,R.TEMPLATE),),(e,f,r,b,nt),changes_molecule=False)
        index = f.state.strands['barcoded_primer'].segs[1]
        adapted_segments = x.state.strands['adapted'].segs
        # The terminal blocking nucleotide is beyond the reference indexed-primer footprint.
        retained = adapted_segments[:-1]
        opposite = complement_segments(retained)
        amplified = Scene()
        amplified.strand('selected library strand', (*retained, index),
                         label='INFERRED — retained cDNA with primer-derived index region')
        amplified.anneal('opposite copied interval', opposite, to='selected library strand',
                         pair=(opposite[-1].name, retained[0].name),
                         label='Representative paired cDNA interval')
        amplified.note('selected library strand', 'The index symbol identifies the primer-derived '
                       'feature. Its exact physical placement and index read remain unassigned.')
        mixture = MolecularState(
            'Representative amplicon duplex and residual adapter-bearing inputs',
            tuple(amplified.rows()) + tuple(x.state.rows()),
        )
        y = g.product(key('pcr_product'), 'Barcoded amplicons and reaction companions',
                      K.MOLECULAR, state=mixture)
        g.react(key('pcr'),'Source98C30s/5cycles98C10s67C30s72C30s/13cycles98C10s72C30s/final72C60s',S.PCR,((x,R.TEMPLATE),(e,R.CATALYST),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(nt,R.STRUCTURAL),(b,R.CONDITION)),(y,),geometry=PCRGeometry.unavailable(x.state,reason='PCR receives the recovered 3′-adaptor-ligated cDNA fraction. The companion orders support two reference contacts, while actual study index and occupied native sites remain unresolved.'),source=SOURCE)
        x = y
        clean('size1', 'Source1.2xAMPure', state=amplified)
        clean('size2', 'Source1.1xAMPure', state=x.state)
        qc = g.product(key('dna_qc'), 'Qubit and DNA microchip aliquots', K.QC, state=x.state)
        prod = g.product(key('production'), 'Production library after analytical allocation',
                         K.MOLECULAR, state=x.state)
        g.react(key('dna_qc_split'), 'Reserve analytical material from this library',
                S.SPLIT, ((x,R.TEMPLATE),), (prod,qc))
        g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Analytical material is not returned.'))
        library = g.product(key('library'), 'Independent ' + arm + ' Rho-seq sequencing library',
                            K.LIBRARY, state=prod.state)
        run_source = 'Finet et al., published STAR Methods, Rho-seq library preparation'
        instrument = g.input(key('sequencer'), 'HiSeq 2500 or NovaSeq S1; assignment open',
                             K.CONDITION, source=run_source)
        g.react(key('identity'), 'Submit this library for paired-end Illumina sequencing',
                S.GENERIC, ((prod, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, key('identity'), library.id), run_source)
        g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 50, 'Read 2': 50},
            read_uses={
                'Read 1': 'Use the paired alignment to reconstruct the fragment span.',
                'Read 2': 'Use the mapped 5′ end to count reverse-transcription stops.',
            },
            limitation='The published Methods report paired 50-base reads on HiSeq 2500 or NovaSeq S1. '
                       'The wild-type yeast R+ and R− examples SRR11139084 and SRR11139085 '
                       'are HiSeq 2500 paired runs with a mean of 100 bases per spot. '
                       'Index acquisition and occupied primers remain unassigned. '
                       'Companion RNA and ribosome profiling libraries are outside this graph.'))
    for arm in pair:
        contact = companion_pcr(arm)
        g.annotate(DetailView(arm+'_pcr', 'INFERRED — companion Rho-seq indexed PCR contact',
                              contact.statement + ' STAR Protocols Key Resources provides the oligo order.',
                              state=contact))
        universal = companion_universal_contact(contact)
        g.annotate(DetailView(arm+'_pcr', 'INFERRED — companion Rho-seq universal PCR contact',
                              universal.statement + ' ' + COMPANION_SOURCE + '.',
                              state=universal))
    g.declare_reviewed_scope(
        ('allocate_pair',),
        'Associated Rho-seq PMC8792297 JATS, RNA rhodamine labeling, line 286. '
        'The matched S. pombe reduction and control allocations are modeled separately.',
    )
    for arm in pair:
        g.declare_reviewed_scope(
            tuple(f'{arm}_{step}' for step in (
                'for_ribodepletion', 'rna_qc_split', 'for_fragment', 'fragment_stock',
                'fragment', 'stop_fragmentation_stock', 'stop_fragmentation',
                'dnase', 'fastap', 'end_buffer', 'end_process', 'rna_adapter',
                'rna_adapter_heat', 'rna_adapter_prepare', 'rna_ligase', 'rna_ligate',
                'rt_primer', 'rt_heat', 'rt_prepare', 'ssiii', 'rt_dntps', 'rt',
                'exosap_stock', 'exosap', 'hydrolyze_rna_stock', 'hydrolyze_rna',
                'neutralize2_stock', 'neutralize2', 'dna_adapter', 'dna_heat',
                'dna_prepare', 'dna_ligase', 'dna_ligate', 'pcr_mix', 'pcr_components',
            )),
            'Associated Rho-seq PMC8792297 line 288 and Key Resources adapter rows 884–886. '
            'The scope covers the selected S. pombe library operations and printed adapter bases. '
            'Exact RiboDepletion revision, priming contacts and individual Silane groupings remain open.',
        )
    g.declare_reviewed_scope(('rna',), 'Published Finet et al. STAR Methods, endogenous yeast RNA input')
    for arm in pair:
        g.declare_reviewed_scope(tuple(f'{arm}_{step}' for step in (
            'reduce', 'reduce_stock', 'quench', 'quench_stock', 'precip1', 'precip1_buffer',
            'resuspend', 'resuspend_stock', 'rhodamine', 'rhodamine_stock', 'rhodamine_conditions',
            'neutralize', 'neutralize_stock', 'phenol', 'phenol_buffer', 'precip2', 'precip2_buffer',
            'ribodeplete', 'ribodeplete_stock',
        )), 'Published Finet et al. STAR Methods, RNA rhodamine labeling and downstream input')
        g.declare_reviewed_scope(tuple(f'{arm}_{step}' for step in (
            'silane1', 'silane1_buffer', 'silane2', 'silane2_buffer', 'silane3', 'silane3_buffer',
            'silane7', 'silane7_buffer', 'pcr', 'size1', 'size1_buffer', 'size2', 'size2_buffer',
            'dna_qc_split',
        )), 'Published Finet et al. STAR Methods and companion STAR Protocols steps 7–14, corresponding recoveries')
    g.add_source_item(SourceItem(
        'selected', SOURCE,
        'Published STAR Methods verify the local yeast library handoff and still cite '
        'Engreitz et al. 2013, Shishkin et al. 2015 and a modified Thermo yeast ribodepletion '
        'protocol. The later author method places the spike-in before rhodamine labeling '
        'and documents the corresponding SILANE recoveries and candidate RT primer. The '
        'defining study allocation and exact workup implementation, procedural predecessors, '
        'historical ribodepletion and occupied library contacts remain open.'))
    return g

def render_page():
    graph = protocol_graph()
    start = graph.materials['plus_rna_adapted']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for action, product, title in (
        ('Copy the adapter-ligated RNA from the companion primer region', 'plus_cdna', 'RNA and cDNA'),
        ('Remove the RNA template and recover the first-strand DNA', 'plus_silane6_kept', 'Recovered cDNA'),
        ('Join the blocked DNA adapter to the cDNA 3′ end', 'plus_dna_adapted', 'Adapter-bearing cDNA'),
        ('Amplify the adapted cDNA and add the sample identifier', 'plus_library', 'Selected library duplex'),
    ):
        route.react(action, graph.materials[product].state.rows(), name=title)
    plan = graph.sequencing['plus_library']
    return "\n".join((
        head("Rho-seq"), '<main class="wrap"><h1>Rho-seq</h1>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 50, 'Other end of the RNA-derived fragment',
                      'include'),
            read_spec('Read 2', 50, 'Reverse-transcription stop at the mapped 5′ end',
                      'include'),
        ), 'Published paired-end schedule for the selected yeast preparations.'),
        info('The PCR primer carries a sample index. Index bases, acquisition and occupied '
             'primer contacts remain open.'),
        '<h2>From adapter-bearing R+ RNA to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full R+ preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'plus_library')),
        '</details>',
        '<details><summary>Independent R− control preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'minus_library')),
        '</details>',
        '<details><summary>Run evidence and conditional PCR contacts</summary>',
        info(plan.limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<p><a href="01_chem.html">Research notes</a></p></main>',
    ))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('WholeRNAadapterordering',RNA_ADAPTER_BODY,'AGATCGGAAGAGCGTCGTG')
    c('WholeDNAadapterordering',DNA_ADAPTER_BODY,'AGATCGGAAGAGCACACGTCTG')
    c('WholeRNAmodelmodordering',written_ordering('rna'),SOURCE_ORDERINGS['plus_rna_adapter']['written'])
    c('WholeDNAmodelmodordering',written_ordering('dna'),SOURCE_ORDERINGS['plus_dna_adapter']['written'])
    c('ddCisadditionalnucleotide',len(''.join(s.top for s in adapter('dna').strands['adapter'].segs)),len(DNA_ADAPTER_BODY)+1)
    c('BotharmsreceiveRhodamine',all(a+'_rhodamine'in g.steps for a in ('plus','minus')),True)
    c('MockhasnoNaBH4',g.materials['minus_reduce_stock'].label.count('withoutNaBH4'),1)
    c('Labelstockallocationexplicit',g.terminals['plus_for_ribodepletion_remaining'].disposition,Disposition.UNRESOLVED)
    c('Fragmentstockallocationexplicit',g.terminals['plus_for_fragment_remaining'].disposition,Disposition.UNRESOLVED)
    c('RTconsumesretainedprimer',[(i.material,i.role)for i in g.steps['plus_rt'].inputs if i.material=='plus_retained_rt_primer'],[('plus_retained_rt_primer',R.STRUCTURAL)])
    c('RNAadapterconsumesretainednotnewstock',[(i.material,i.role)for i in g.steps['plus_rna_ligate'].inputs if i.role==R.STRUCTURAL],[('plus_retained_rna_adapter',R.STRUCTURAL)])
    c('DNAadapterconsumesretainednotnewstock',[(i.material,i.role)for i in g.steps['plus_dna_ligate'].inputs if i.role==R.STRUCTURAL],[('plus_retained_dna_adapter',R.STRUCTURAL)])
    c('RTnucleotidesarestructuralsubstrate',[(i.material,i.role)for i in g.steps['plus_rt'].inputs if i.material=='plus_rt_dntps'],[('plus_rt_dntps',R.STRUCTURAL)])
    c('Knownlocalendgeometry',g.steps['plus_dna_ligate'].geometry.availability,'known')
    src=Source(sources_root()/'rho-seq__10.1016+j.molcel.2021.11.003'/'j.molcel.2021.11.003_PMC8792297.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC8792297.1/PMC8792297.1.xml;keyadapters884–886')
    if have(c,src):
        t=src.path.read_text();c('WholeRNAadaptermodorderingagainstoriginal',written_ordering('rna')in t,True);c('WholeDNAadaptermodorderingagainstoriginal',written_ordering('dna')in t,True)
    c('Privatepartialgraph',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
