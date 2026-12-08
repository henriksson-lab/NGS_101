"""hydro-tRNAseq size enrichment, hydrolysis and source-specific end treatment."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Segment, feature
from protocol_graph import (DepositedReadLayout, ProtocolGraph, MaterialKind, InputRole,
                            StepKind, Terminal, Disposition)
SOURCE='Gogakos et al.2017 doi:10.1016/j.celrep.2017.07.029, accepted-manuscript Methods122–124'
PREDECESSOR='Hafner et al.2012 doi:10.1016/j.ymeth.2012.07.030, accepted-manuscript adapter table92–148'
GEO_ADAPTER_SOURCE = ('Gogakos et al., GEO GSM2521598, Extraction protocol, '
                      'explicit 3′ adapter orders for replicates 1–4')
REPLICATE_BARCODES = {1: '', 2: 'TCACT', 3: 'TCACT', 4: 'TCTAG'}
BOUNDARY=('Barcoded small-RNA library is explicitly inherited from Hafner2012; actual adapter '
          'chemistry, exact fragment-selection stage and acquired read geometry remain deferred. '
          'Gated defining supplements and VOR verification remain open. CIP treatment does '
          'not establish complete resolution of every possible cyclic/2′/3′ phosphate species.')

def graph_for_replicate(replicate):
    if replicate not in (1,2,3,4): raise ValueError("source replicates are1–4")
    duration=10 if replicate==1 else 60
    g=ProtocolGraph('hydro-tRNAseq — size enrichment and hydrolysis',authority=SOURCE,
                    representation='published_instance')
    total=g.input('total_rna','HEK293 total RNA after TRIzol extraction',MaterialKind.MOLECULAR,primary=True)
    gel=g.input('urea_page','12%urea-PAGE;60–100nt window',MaterialKind.SELECTION)
    gel_slice=g.product('selected_gel_slice','RNA in the selected 60–100 nt gel slice',MaterialKind.MOLECULAR)
    enriched=g.product('enriched_rna','60–100nt RNA including mature and precursor tRNAs',MaterialKind.MOLECULAR)
    rejected=g.product('outside_window','RNA outside recovered60–100nt window',MaterialKind.WASTE)
    g.react('size_enrich','Resolve 20 µg total RNA and select the 60–100 nt gel interval',StepKind.SELECTION,
            ((total,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(gel_slice,rejected))
    g.discard(rejected,'Physical PAGE fraction outside the collected window')
    elution=g.input('rna_gel_elution','Gel elution condition; formulation unassigned',MaterialKind.CONDITION)
    spent_gel=g.product('rna_spent_gel','Gel matrix outside the recovered RNA eluate',MaterialKind.WASTE)
    g.react('elute_enriched_rna','Elute the selected RNA fraction before hydrolysis',
            StepKind.CLEANUP,((gel_slice,InputRole.TEMPLATE),(elution,InputRole.CONDITION)),
            (enriched,spent_gel))
    g.discard(spent_gel,'The defining Methods carries the eluate into hydrolysis.')
    carbonate=g.input('carbonate','10mMNa2CO3+10mMNaHCO3,pH9.7,65°C',MaterialKind.CONDITION)
    mixture=g.product('hydrolysis_mixture','all hydrolysis fragments and any deacylation-derived molecular products',MaterialKind.MOLECULAR)
    g.react('hydrolyze',f'Limited alkaline hydrolysis:{duration}min, source replicate{replicate}',
            StepKind.FRAGMENTATION,((enriched,InputRole.TEMPLATE),(carbonate,InputRole.CONDITION)),(mixture,))
    cip=g.input('cip','Calf intestinal phosphatase',MaterialKind.CATALYST)
    cip_buffer = g.input('cip_buffer', 'Source CIP buffer with Tris, NaCl, MgCl₂, DTT and carbonate',
                         MaterialKind.CONDITION)
    cip_heat = g.input('cip_temperature', '37 °C for 1 hour', MaterialKind.CONDITION)
    treated=g.product('cip_treated','CIP-treated fragment mixture; exact residual cyclic/2′/3′phosphate distribution unassigned',MaterialKind.MOLECULAR)
    g.react('dephosphorylate','Source CIP dephosphorylation of hydrolysis products',
            StepKind.DEPHOSPHORYLATION,((mixture,InputRole.TEMPLATE),(cip,InputRole.CATALYST),
             (cip_buffer,InputRole.CONDITION),(cip_heat,InputRole.CONDITION)),(treated,))
    transfer_source = "Published hydro-tRNAseq Methods, PMC5564215 line 124"
    prepared = g.product(
        'pnk_input', 'CIP-treated RNA contribution to the 20 µl PNK reaction',
        MaterialKind.MOLECULAR, state=treated.state)
    g.react('cip_pnk_interface', 'Carry CIP-treated RNA into the PNK reaction',
            StepKind.GENERIC, ((treated, InputRole.TEMPLATE),), (prepared,),
            changes_molecule=False, source=transfer_source,
            reason='The source explicitly rephosphorylates the resulting RNA. The physical transfer, '
                   'reconstitution and allocation between the 50 µl and 20 µl reactions remain unassigned.')
    pnk=g.input('pnk','T4 polynucleotide kinase',MaterialKind.CATALYST)
    pnk_buffer=g.input('pnk_buffer','Source Tris–MgCl₂–DTT PNK buffer',MaterialKind.CONDITION)
    pnk_incubation=g.input('pnk_incubation','Source PNK incubation at 37 °C for 1 hour',MaterialKind.CONDITION)
    atp=g.input('atp','Source1mMATP molecular phosphate-donor supply; stockvolume unassigned',MaterialKind.MOLECULAR)
    repaired_state = Scene()
    repaired_state.strand("eligible RNA", [role("hydrolyzed RNA fragment")],
                          label="Eligible repaired 5′-phosphorylated, 3′-hydroxyl RNA",
                          mod5="P",mod3="OH")
    repaired_state.ligation_end("eligible RNA","hydrolyzed RNA fragment",
                                kind="single-strand",polarity="3-prime",owner="substrate")
    repaired_state.strand("other ends",[role("Ineligible or unrepaired ends remain possible")],
                          label="Other source fragment classes")
    repaired=g.product('rephosphorylated','PNK-treated RNA-fragment mixture; no undeclared physical debris removal',
                       MaterialKind.MOLECULAR,state=repaired_state)
    g.react('rephosphorylate','Rephosphorylate with T4PNK and ATP',StepKind.PHOSPHORYLATION,
            ((prepared,InputRole.TEMPLATE),(pnk,InputRole.CATALYST),(atp,InputRole.STRUCTURAL),
             (pnk_buffer,InputRole.CONDITION),(pnk_incubation,InputRole.CONDITION)),(repaired,))
    inherited_library_trace(g,repaired,replicate)
    g.declare_reviewed_scope(('cip_pnk_interface',),SOURCE)
    g.declare_reviewed_scope(('total_rna','urea_page','size_enrich','rna_gel_elution','elute_enriched_rna','carbonate','hydrolyze',
                             'cip','cip_buffer','cip_temperature','dephosphorylate','pnk','pnk_buffer','pnk_incubation','atp','rephosphorylate'),SOURCE)
    return g.require_publishable()

def protocol_graph():
    """Default source instance: replicate1,10min alkaline hydrolysis."""
    return graph_for_replicate(1)

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('molecular hydrolysis products remain before physical separation',
      g.materials['hydrolysis_mixture'].kind,MaterialKind.MOLECULAR)
    c('single-lane replicate 1 has no inline adapter barcode',
      any(part.feature for part in g.materials['three_adapter'].state), False)
    c('replicate 4 barcode is retained as a sample identifier',
      next(iter(graph_for_replicate(4).materials['three_adapter'].state)).feature.role, 'sample_index')
    c('source-supported DNA finish passes normal gate',g.publication_problems(),[])
    ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
    c('sequencing material is actual produced DNA',g.materials['library_loaded'].chemical_state['polymer'],'DNA')
    c('DNA produced by typedPCR',g.steps['library_pcr'].kind,StepKind.PCR)
    c('DNA produced after actual reverse transcription',g.steps['library_rt'].kind,StepKind.REVERSE_TRANSCRIPTION)
    c('RT carries source primer from elution','retained_carrier' in ports('library_rt'),True)
    c('RT does not re-add carrier stock','reverse_carrier' in ports('library_rt'),False)
    c('PCR continues with the nucleotide supply from the first-copy preparation',
      'carried_library_pcr_nucleotides' in ports('library_pcr'),True)
    c('untransferred cDNA remains accounted',g.terminals['pcr_template_rest'].disposition,Disposition.UNRESOLVED)
    c('ancestral polymer applicability marked inferred',all(g.materials[i].inferred for i in ('three_adapter','five_adapter','reverse_carrier','pcr_forward','pcr_reverse')),True)
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/LIBRARY_FOLDER/LIBRARY_FILE,LIBRARY_SOURCE)
    if have(c,source,label='Inherited library original'):
        text=''.join(source.path.read_text().split())
        c('whole ancestral forward ordering',FORWARD in text,True)
        c('whole ancestral reverse ordering',REVERSE in text,True)
        c('whole ancestral RNA5 ordering',(RA5 if BARCODED else ''.join('r'+b for b in RA5)) in text,True)
        c('whole ancestral activated blockedDNA3 ordering',('rAppTCACT'+COMMON3+'-L' if BARCODED else 'App'+COMMON3+'-L') in text,True)
    c('PNK ATP molecular donor',g.materials['atp'].kind,MaterialKind.MOLECULAR)
    c.report()



LIBRARY_FOLDER='doi_10.1016+j.ymeth.2012.07.030'
LIBRARY_FILE='j.ymeth.2012.07.030_PMC3508525.xml.txt'
BARCODED=True
PAGE_FILE='hydro_trnaseq.html'
NOTE_FILE='01_hydro_trnaseq.html'
PAGE_TITLE='hydro-tRNAseq'
LIBRARY_SOURCE=PREDECESSOR+'; common-core barcoded smallRNA ligation/RT/PCR inheritance explicitly cited2017Methods124; individual-study choices unresolved'
READ_LIMIT = (
    "GEO GSM2521595 identifies replicate 1, the selected single-lane preparation. "
    "Its HiSeq 2500 run deposits one 101-base application read. GSM2521598/SRX2612122 "
    "describes multiplexed replicate 4 and its inline sample prefix. The instrument "
    "cycle mask, index acquisition and occupied primers of replicate 1 remain open."
)
READ_ARCHIVE = 'https://www.ebi.ac.uk/ena/browser/api/xml/SRR5312294'
REPLICATE_ONE_READS = DepositedReadLayout('SRR5312294', (('Read 1', 101),), READ_ARCHIVE)
PAGE_SOURCE='<a href="https://doi.org/10.1016/j.celrep.2017.07.029">Gogakos et al.2017</a>, associatedAMPMC5564215, and explicitly cited Hafner2012 library method, associatedAMPMC3508525.'
PAGE_SUMMARY='Size-enrich60–100nt HEK293 RNA, partially hydrolyze it, treat ends with CIP and ATP/PNK, then produce the source-reported barcoded small-RNA cDNA library. The default graph is source replicate1(10min); replicates2–4 use60min.'
PAGE_LIMITS='The50µlCIP→20µlPNK preparation interface is unassembled, not a new invented cleanup. CIP is not proof that every cyclic/2′/3′phosphate has become ligation-compatible. The19–35nt fragment class does not locate a distinct preligationPAGE step: cited-guide adapter-bearing-product size selection is retained at a qualified recovery boundary. Calibrator/PmeI use and exact pooling remain unassigned. Gated defining supplements and finalVOR comparison remain open; no source-absence claim.'

# Source-owned common-core inheritance only. No study barcode/variant/run defaults.
# References are inferred by constructor: target-study exact applicability remains open.
import illumina as il
from chemdraw import (Scene, revcomp, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import Drawing, role
from protocol_graph import AnnotationSlot, DetailView, MaterialKind as K,InputRole as R,StepKind as S,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import assemble_page, deposited_read_layouts
from page import head,info
from seqprimers import read_spec, read_spec_table
RA5=il.TRUSEQ_SMALL_RNA_RA5.replace('T','U')
REVERSE=il.P7[:21]  # Whole historical source primer verified, not modern full P7.
COMMON3=revcomp(REVERSE)
FORWARD='AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'

def reagent_reference(name,body,*,inferred=True):
    return Construct([Segment(name,body,inferred=inferred)],name='INFERRED inherited source reference: '+name)

def library_end_scene(three=True, *, replicate=1):
    sc=Scene()
    if three:
        body=three_reference(replicate)
        sc.strand('adapter',list(body),label='INFERRED activation and block on the deposited 3′ adapter sequence',mod5='App',mod3='L (blocked)')
        sc.strand('rna',[role('eligible RNA3OH substrate class; residual ends unassigned')],label='INFERRED eligible class only',mod3='OH')
        sc.ligation_end('adapter',list(body)[0].name,kind='single-strand',polarity='5-prime',owner='adapter')
        sc.ligation_end('rna','eligible RNA3OH substrate class; residual ends unassigned',kind='single-strand',polarity='3-prime',owner='substrate')
    else:
        sc.strand('adapter',list(reagent_reference('RNA5 adapter',RA5)),label='INFERRED ancestral RNA5adapter',mod3='OH')
        sc.strand('rna',[role('adapter-bearing eligible RNA5P class')],label='INFERRED eligible class only',mod5='P')
        sc.ligation_end('adapter','RNA5 adapter',kind='single-strand',polarity='3-prime',owner='adapter')
        sc.ligation_end('rna','adapter-bearing eligible RNA5P class',kind='single-strand',polarity='5-prime',owner='substrate')
    return sc

def three_reference(replicate):
    barcode = REPLICATE_BARCODES[replicate]
    parts = []
    if barcode:
        parts.append(Segment('source pentamer', barcode, 'cbc',
                             feature=feature('hydro_sample', 'sample_index', 'fixed')))
    parts.append(Segment('source 3′ adapter DNA body', COMMON3))
    return Construct(parts, name='Deposit-listed 3′ adapter polymer')


def ligated_rna_scene(replicate, *, five_prime_adapter=False):
    """Show the covalent reference order for an eligible source fragment."""
    insert = role('hydrolyzed tRNA insert; exact fragment unassigned')
    three_prime = list(three_reference(replicate))
    five_prime = list(reagent_reference('RNA5 adapter', RA5)) if five_prime_adapter else []
    scene = Scene()
    scene.strand('ligated', [*five_prime, insert, *three_prime],
                 label='INFERRED eligible ligated RNA reference',
                 mod5='OH' if five_prime_adapter else 'P', mod3='L (blocked)')
    scene.junction('ligated', insert.name, three_prime[0].name, '3′ adapter ligation')
    if five_prime:
        scene.junction('ligated', five_prime[-1].name, insert.name, '5′ adapter ligation')
    return scene


def cdna_reference(replicate):
    three_prime = list(three_reference(replicate))
    barcode = [Segment(part.name, revcomp(part.top), inferred=True, feature=part.feature)
               for part in three_prime[:-1]]
    return Construct([
        Segment('incorporated historical reverse primer', REVERSE, inferred=True),
        *barcode,
        role('RNA-derived tRNA fragment; exact DNA sequence unassigned'),
        Segment('copied 5′ RNA adapter', revcomp(RA5.replace('U','T')), inferred=True),
    ], name='INFERRED inherited first-strand cDNA reference')


def cdna_mixture(reference, label):
    scene=Scene()
    scene.strand('dna',list(reference),label=label)
    scene.strand('other',[role('remaining RNA/reagent or digestion material; physical partition unassigned')],
                 label='same tube until separation')
    return Drawing(tuple(scene.rows()))


def inherited_library_trace(g,source_rna,replicate):
    """Actual source-positive DNA producer; inherited core, not whole-recipe identity."""
    def recover(i,x,label,carrier=None):
        c=g.input(i+'_conditions',label,K.CONDITION)
        y=g.product(i+'_rna','Recovered source adapter-bearing RNA class; yield/carryover unassigned',K.MOLECULAR,state=x.state)
        waste=g.product(i+'_removed','Source physical recovery rejects; composition unassigned',K.WASTE)
        ports=[(x,R.TEMPLATE),(c,R.CONDITION)]
        if carrier:ports.append((carrier,R.STRUCTURAL))
        outputs=[y,waste]
        if carrier:
            retained=g.product('retained_carrier','Same-tube retained reverse-primer carrier for RT, not new dose',K.OLIGO,state=carrier.state,inferred=True)
            outputs.append(retained)
        g.react(i,label,S.CLEANUP,ports,outputs);g.discard(waste,'Physical source-guide recovery; no full contaminant removal or study-specific schedule inferred.')
        return y
    adapter=g.input('three_adapter','Deposit-listed 3′ DNA adapter with inferred ancestral activation and block',K.ADAPTER,state=three_reference(replicate),chemical_state={'5prime':'source App activating group','3prime':'source L blocker; 2012 aminohexyl, 2008 aminolinker/blocker'},inferred=True)
    ligase3=g.input('ligase3',('Source2012 Rnl2(1–249)K227Q reference; target-study exact enzyme/dose applicability unassigned' if BARCODED else 'Source2008 truncatedRnl2 orK227Q alternatives; target-study choice unassigned'),K.CATALYST)
    buffer3=g.input('ligase3_buffer','Source-guide ATP-free ligation buffer/DMSO; source-study stock volumes unassigned',K.CONDITION)
    a3=g.product('rna_three_adapter','Representative source3adapter-bearing eligible class; actual fragment/member unassigned',K.MOLECULAR,state=ligated_rna_scene(replicate),inferred=True)
    g.react('ligate_three','INFERRED reagent reference — source-inherited RNA3adapter ligation',S.LIGATION,((source_rna,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase3,R.CATALYST),(buffer3,R.CONDITION)),(a3,),geometry=AdapterLigationGeometry.known('single-strand',source_rna.state,library_end_scene(replicate=replicate),statement='Ancestral AppDNA5donor/blocked3end and eligible RNA3OH class; Native modifications and end distribution remain unresolved.'))
    a3=recover('recover_three',a3,'Source inherited adapter-product gel/ethanol recovery; actual barcode-pool composition and19–35nt selection placement unassigned')
    five=g.input('five_adapter','INFERRED ancestral RNA5adapter reference; no modern tail extension',K.ADAPTER,state=reagent_reference('RNA5 adapter',RA5),inferred=True)
    ligase5=g.input('ligase5','Source-guide T4RNA ligase1; target-study dose/variant applicability unassigned',K.CATALYST)
    atp5=g.input('five_atp','Actual ATP-containing molecular donor supply for inherited RNA5ligation; study dose unassigned',K.MOLECULAR)
    buffer5=g.input('five_buffer','Source-guide RNA5ligation buffer/DMSO; stock formulation unassigned here',K.CONDITION)
    a5=g.product('rna_two_adapters','Representative two-adapter-bearing sourceRNA class',K.MOLECULAR,state=ligated_rna_scene(replicate, five_prime_adapter=True),inferred=True)
    g.react('ligate_five','INFERRED reagent reference — source-inherited RNA5adapter ligation',S.LIGATION,((a3,R.TEMPLATE),(five,R.STRUCTURAL),(ligase5,R.CATALYST),(atp5,R.STRUCTURAL),(buffer5,R.CONDITION)),(a5,),geometry=AdapterLigationGeometry.known('single-strand', a3.state, library_end_scene(False),
            statement='Ancestral RNA5adapter3OH accepts the eligible RNA5P class of the recovered 3′-adapter-bearing RNA. Native contact occupancy remains unresolved.'))
    carrier=g.input('reverse_carrier','INFERRED inherited reverse-PCR-primer carrier reference added during RNA-product gel elution; actual study amount unassigned',K.OLIGO,state=reagent_reference('reverse primer',REVERSE),inferred=True)
    recovered=recover('recover_five',a5,'Source-guide RNA5ligation-product gel elution/ethanol recovery with reverse primer carrier; retained components same tube',carrier)
    rt=g.input('library_rt_enzyme','Source-inherited reverse-transcriptase supplies; cited guides use SuperScriptIII, exact target-study dose/variant unassigned',K.CATALYST)
    nt=g.input('rt_nucleotides','Actual nucleotide-containing molecular supplies for inherited RNA→DNA synthesis; study formulation/dose unassigned',K.MOLECULAR)
    reference=cdna_reference(replicate)
    cdna=g.product('library_cdna','Actual source RT-produced DNA and RNA template mixture',K.MOLECULAR,
                   state=cdna_mixture(reference,'INFERRED strand copied through the RNA5 adapter'),chemical_state=reference)
    g.react('library_rt','Actual source-inherited reverse transcription produces cDNA; INFERRED carrier-primer reference',S.REVERSE_TRANSCRIPTION,((recovered,R.TEMPLATE),(g.materials['retained_carrier'],R.STRUCTURAL),(rt,R.CATALYST),(nt,R.STRUCTURAL)),(cdna,))
    koh=g.input('library_koh','Source-guide KOH/Tris RNA-template hydrolysis afterRT; study volumes unassigned',K.CONDITION)
    hydro=g.product('library_hydrolysate','cDNA plus RNA hydrolysis products; fragments not automatically discarded',K.MOLECULAR,state=cdna_mixture(reference,'INFERRED cDNA survives template hydrolysis'),chemical_state=reference)
    g.react('library_rna_hydrolysis','Source-inherited postRT RNA hydrolysis; keep digestion products in mixture',S.CHEMICAL_CONVERSION,((cdna,R.TEMPLATE),(koh,R.CONDITION)),(hydro,))
    acid=g.input('library_neutralization','Source-guide HCl neutralization/pH requirement before PCR; exact study implementation unassigned',K.CONDITION)
    neutral=g.product('neutral_cdna','Neutralized source cDNA-containing mixture',K.MOLECULAR,state=hydro.state,chemical_state=hydro.chemical_state)
    g.react('library_neutralize','Source-inherited neutralization before DNA amplification',S.QUENCHING,((hydro,R.TEMPLATE),(acid,R.CONDITION)),(neutral,))
    aliquot=g.product('pcr_template','Selected actual source cDNA PCR contribution; guide10µl, study transfer volume unassigned',K.MOLECULAR,state=neutral.state,chemical_state=neutral.chemical_state)
    rest=g.product('pcr_template_rest','Untransferred neutralized cDNA stock, if any; amount/future use unassigned',K.MOLECULAR,state=neutral.state)
    g.react('library_pcr_transfer','Source cDNA template contribution and remainder',S.SPLIT,((neutral,R.TEMPLATE),),(aliquot,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No whole-stock consumption or invented remaining amount.'))
    forward=reagent_reference('historical forward',FORWARD)
    f=g.input('pcr_forward','INFERRED historical forwardPCR primer reference, no modernP5 extension',
              K.OLIGO,state=forward,inferred=True)
    r=g.input('pcr_reverse','INFERRED fresh source PCR reverse-primer reference; separate from earlier carrier dose',K.OLIGO,state=reagent_reference('historical reverse',REVERSE),inferred=True)
    pol=g.input('library_pcr_enzyme','Source-inherited PCR catalyst supplies; guides nameTaq, target-study exact dose/cycle program unassigned',K.CATALYST)
    pcrnt=g.input('library_pcr_nucleotides','Actual molecular nucleotide supplies for source DNA amplification; study doses unassigned',K.MOLECULAR)
    adapter_dna=RA5.replace('U','T')
    footprint=max(n for n in range(1,len(adapter_dna)+1) if FORWARD.endswith(adapter_dna[:n]))
    opening=PrimerExtension(reference,forward,footprint,
        'Hafner’s written forward primer pairs to 21 bases copied from the written 5′ RNA adapter. '
        'This representative first copy assumes those inherited reagent variants and RT through the adapter.')
    copy=opening.product('INFERRED first forward-primer copy')
    paired_scene=Scene()
    paired_scene.strand('first cDNA',list(reference),label='representative inherited first strand')
    paired_scene.anneal('forward copy',list(copy),to='first cDNA',
                        pair=('historical forward','copied 5′ RNA adapter'),
                        shift=len(adapter_dna)-footprint,
                        label='representative forward-primer extension',
                        unpaired=tuple(part.name for part in copy if part.placeholder))
    paired_scene.strand('other',[role('possible carried RNA hydrolysates and other reaction components')])
    copied=g.product('library_first_copy','INFERRED local library-PCR copy with same-tube carryover',
                     K.MOLECULAR,state=paired_scene,chemical_state=copy,inferred=True)
    pcr_reagents = ((f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (pol, R.CATALYST), (pcrnt, R.STRUCTURAL))
    continuation = tuple(
        (g.product('carried_' + reagent.id, reagent.label + ' carried in the same PCR mixture',
                   reagent.kind, state=reagent.state, chemical_state=reagent.chemical_state), role)
        for reagent, role in pcr_reagents)
    g.react('library_pcr_first_copy','INFERRED local copy — extend the historical forward primer within PCR',
            S.EXTENSION, ((aliquot, R.TEMPLATE), *pcr_reagents),
            (copied, *(port for port, _ in continuation)), geometry=opening,
            reason='Both primers are present in the same PCR mixture. Only the forward-primer '
                   'contact is assigned on the inherited first strand.')
    reverse_copy = PrimerExtension(
        copy, reagent_reference('historical reverse', REVERSE), len(REVERSE),
        'The first forward-primer extension copies the incorporated RT primer, providing '
        'the complementary site for the historical PCR reverse primer.')
    g.annotate(DetailView(
        copied.id, 'INFERRED — historical reverse primer on the first PCR copy',
        reverse_copy.statement + ' This is conditional on the cited reagent family and full copying '
        'through the terminal primer interval.',
        state=reverse_copy.rows()))
    copied_region = reverse_copy.product('INFERRED — inherited local reverse PCR copy')
    pcr_view = Scene()
    pcr_view.strand('PCR DNA', tuple(copied_region), label=copied_region.name)
    pcr_view.note('PCR DNA', 'The region follows the compared historical reagent family. '
                             'Selected stock, complete PCR products and read geometry remain open.')
    amplified=g.product(
        'library_amplified','PCR-produced source DNA with unassigned full amplicons and side products',
        K.MOLECULAR, state=pcr_view,
        chemical_state={'polymer':'DNA','source_production':'RNA→RTcDNA→PCRDNA',
                        'conditional_copy':copied_region})
    g.react('library_pcr', 'Continue amplification in the same inherited PCR mixture',
            S.PCR, ((copied, R.TEMPLATE), *continuation), (amplified,),
            geometry=StrandPCRGeometry(
                copied.state,
                (PCRStrandContact('forward copy', continuation[1][0].id,
                                  reverse_copy.primer, reverse_copy.anneal_nt),),
                'Within the inherited Hafner reference, the carried reverse primer pairs '
                'to the RT-primer interval on the first forward copy. The actual target-study '
                'oligo variants, occupancy and complete products remain open.'))
    recovery_source = 'Hafner et al. 2012, Preparative PCR, steps 54–61'
    extraction = g.input('library_extraction_conditions', 'Reference solvent extraction workup',
                         K.CONDITION, source=recovery_source)
    aqueous = g.product('library_aqueous', 'Recovered aqueous PCR DNA fraction',
                        K.MOLECULAR, state=amplified.state, chemical_state=amplified.chemical_state)
    solvent_waste = g.product('library_solvent_waste', 'Separated organic and interphase fractions', K.WASTE)
    g.react('library_extract', 'INFERRED — retain the aqueous fraction after solvent workup',
            S.CLEANUP, ((amplified, R.TEMPLATE), (extraction, R.CONDITION)),
            (aqueous, solvent_waste), source=recovery_source)
    g.discard(solvent_waste, 'Outside the recovered PCR DNA fraction.')
    precipitation = g.input('library_precipitation_conditions', 'Reference ethanol precipitation workup',
                            K.CONDITION, source=recovery_source)
    pellet = g.product('library_pellet', 'Recovered PCR DNA pellet', K.MOLECULAR,
                       state=aqueous.state, chemical_state=aqueous.chemical_state)
    supernatant = g.product('library_precipitation_waste', 'Separated ethanol supernatant', K.WASTE)
    g.react('library_precipitate', 'INFERRED — recover the precipitated PCR DNA pellet',
            S.CLEANUP, ((aqueous, R.TEMPLATE), (precipitation, R.CONDITION)),
            (pellet, supernatant), source=recovery_source)
    g.discard(supernatant, 'Outside the recovered PCR DNA pellet.')
    finish_source = 'Hafner et al. 2012 accepted manuscript, steps 62–67; historical finishing reference'
    gel = g.input('library_finish_conditions', 'Reference agarose separation of insert-bearing DNA',
                  K.SELECTION, inferred=True, source=finish_source)
    band = g.product('library_insert_band', 'Excised insert-bearing PCR DNA band',
                     K.MOLECULAR, state=pellet.state, chemical_state=pellet.chemical_state,
                     inferred=True, source=finish_source)
    excluded = g.product('library_other_bands', 'Unselected gel fractions including shorter insert-free class',
                         K.WASTE)
    g.react('library_finish', 'INFERRED — select the insert-bearing PCR DNA band', S.SELECTION,
            ((pellet, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
            changes_molecule=False, source=finish_source)
    g.discard(excluded, 'Reference physical separation of unselected gel fractions.')
    extraction_kit = g.input('library_gel_extract_conditions', 'Reference QIAquick or comparable gel extraction',
                             K.CONDITION, inferred=True, source=finish_source)
    library = g.product('library', 'Recovered source sequenced DNA-library class',
                        K.LIBRARY, state=band.state, chemical_state=band.chemical_state)
    spent_gel = g.product('library_gel_extract_waste', 'Gel matrix and excluded workup fractions', K.WASTE)
    g.react('library_gel_extract', 'INFERRED — recover the selected DNA from the gel', S.CLEANUP,
            ((band, R.TEMPLATE), (extraction_kit, R.CONDITION)), (library, spent_gel),
            changes_molecule=False, source=finish_source)
    g.discard(spent_gel, 'Outside the recovered sequencing DNA fraction.')
    loaded=g.product('library_loaded','Selected actual sequencing-library DNA contribution; loading amount unassigned',K.LIBRARY,state=library.state,chemical_state=library.chemical_state)
    remaining=g.product('library_remaining','Untransferred source DNA library stock, if any; amount/future use unassigned',K.LIBRARY,state=library.state)
    g.react('library_loading','Source DNA sequencing contribution and stock remainder',S.SPLIT,((library,R.TEMPLATE),),(loaded,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Actual loading quantities unassigned.'))
    g.sequence(loaded, SequencingPlan(library=loaded.chemical_state['conditional_copy'],
                                     limitation=READ_LIMIT, acquisition='unspecified',
                                     deposited_reads=(REPLICATE_ONE_READS,)))
    g.declare_reviewed_scope(LIBRARY_SCOPE,LIBRARY_SOURCE)
    g.declare_reviewed_scope(('three_adapter',), GEO_ADAPTER_SOURCE)

LIBRARY_SCOPE=('ligase3','ligase3_buffer','ligate_three','recover_three_conditions','recover_three','five_adapter','ligase5','five_atp','five_buffer','ligate_five','reverse_carrier','recover_five_conditions','recover_five','library_rt','library_rt_enzyme','rt_nucleotides','library_cdna','library_koh','library_rna_hydrolysis','library_neutralization','library_neutralize','library_pcr_transfer','pcr_forward','pcr_reverse','library_pcr_enzyme','library_pcr_nucleotides','library_pcr_first_copy','library_pcr','library_extraction_conditions','library_extract','library_precipitation_conditions','library_precipitate','library_finish_conditions','library_finish','library_gel_extract_conditions','library_gel_extract','library','library_loading','library_loaded','library_remaining')

def render_page():
    g=protocol_graph().require_publishable()
    plan = g.sequencing['library_loaded']
    archive, = plan.deposited_reads
    (_, read_length), = archive.reads
    return assemble_page(g, (
        head(PAGE_TITLE), '<div class="wrap" data-protocol-complete="true"><h1>' + PAGE_TITLE + '</h1>',
        info(PAGE_SOURCE),
        f'<p class="research-notes"><a href="{NOTE_FILE}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> maps tRNA-derived cDNA fragments to annotate mature tRNAs '
        'and precursors. The HEK293 replicate 1 archive records one '
        f'{read_length}-base application read. Instrument cycles '
        'and index acquisition remain unassigned.</p>',
        panel(g.materials["library_loaded"].state.rows(),
              caption="INFERRED — regional cDNA library from the selected HEK293 replicate 1 preparation"),
        info('The deposited 3′ adapter sequence is known. The conditional PCR copy uses the cited '
             'historical primer references. Native primer placement and exact fragment sequence remain open.'),
        '<h2>From size-enriched tRNA to a fragment cDNA library</h2>',
        '<p>The selected replicate supplies size-enriched, partially hydrolysed RNA. '
        'The retained fragments undergo end treatment before receiving the adapters '
        'used to make the cDNA library. The exact handoff from CIP to PNK remains open.</p>',
        workflow_panel(workflow_from_protocol_graph(
            g, "library_insert_band", stop_steps=frozenset({"hydrolyze"}),
            omit_unchanged=frozenset({"library_neutralize", "library_pcr_transfer",
                                      "library_extract", "library_precipitate"})),
            caption="From partially hydrolysed tRNA to the insert-bearing cDNA band"),
        '<details><summary>Full tRNA enrichment, recovery and material outcomes</summary>',
        protocol_graph_panels(g, collapse_precursors=True), '</details>',
        '<details><summary>Read settings and replicate identities</summary>',
        read_spec_table([read_spec("Read 1", None, "cDNA copies of hydrolysed tRNA fragments", "include")],
                        plan.limitation), deposited_read_layouts(plan), '</details>',
        '<details><summary>Adapter orders and source limits</summary>',
        f'<p>The submitter lists <code>{COMMON3}</code> for the replicate 1 3′ adapter without '
        'an inline prefix. Activation and terminal blocking follow a conditional historical reference.</p>',
        f'<p>Historical RNA 5′ adapter <code>{RA5}</code><br>Historical PCR forward '
        f'<code>{FORWARD}</code><br>Historical PCR reverse <code>{REVERSE}</code></p>',
        info(PAGE_LIMITS),
        '<p>The historical final gel separates insert-bearing DNA from adapter-only DNA. Marker use, '
        'PmeI digestion, band boundaries, control schedule and the study pool remain unassigned.</p>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))

if __name__=='__main__':selftest()
