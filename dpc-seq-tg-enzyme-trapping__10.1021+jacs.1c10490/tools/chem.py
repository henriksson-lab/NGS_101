"""Private Tg DPC-Seq, source-qualified associated-manuscript preparation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, MolecularState, Workflow, complement_segments
from protocol_graph import AnnotationSlot, DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,DetailView,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
TITLE='DPC-Seq thymidine-glycol enzyme trapping'
AUTHORITY='AssociatedAM PMC8755629 selected84/98/108/110–116/132–134; and NEB E7103S manual v6.1 (May 2020), fig. 1 for conditional end geometry. PublishedACSmain403/associatedSIgate; no final-AMequivalenceorSIsequenceclaim.'
def tg_duplex(mark, *, trapped=False, tailed=False):
    """Selected lesion interval, with the original base absent after trapping."""
    left = Segment('Unknown upstream region', 'X' * 12, placeholder=True)
    site = Segment('Selected thymidine glycol position', 'X' if trapped else 'T',
                   placeholder=trapped, inferred=True)
    right = Segment('Unknown downstream region', 'X' * 12, placeholder=True)
    top = [left, site, right]
    bottom = complement_segments(top)
    if trapped:
        bottom[1] = Segment('Illustrative opposite adenine', 'A', inferred=True)
    tail = Segment('3′ dA', 'A', inferred=True)
    if tailed:
        top.append(tail)
        bottom.append(tail)
    sc = Scene()
    sc.strand('Tg-derived strand', top, mod5='P' if tailed else '',
              label='Selected genomic strand')
    sc.anneal('reciprocal genomic strand', bottom, to='Tg-derived strand',
              pair=(left.name + "'", left.name), unpaired=(bottom[1].name,) if trapped else (),
              label='Selected complementary strand', mod5='P' if tailed else '')
    if tailed:
        for strand in sc.strands:
            sc.ligation_end(strand, tail.name, kind='cohesive', polarity='3-prime', owner='substrate')
    sc.mark('Tg-derived strand', site.name, mark)
    return sc


def vendor_end_contact():
    """One conditional contact in the NEBNext vendor hairpin alternative."""
    d_a = Segment("substrate 3′ dA", "A", inferred=True)
    d_t = Segment("adaptor 3′ dT", "T", inferred=True)
    scene = Scene()
    scene.strand("substrate terminal base", [d_a])
    scene.anneal("reference adaptor terminal base", [d_t],
                 to="substrate terminal base", pair=(d_t.name, d_a.name))
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('dna','SourceextractedHEK293Tgenomic DNA from parental HEK293T; separate DKO preparation outside this view',K.MOLECULAR,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,label,kind,**kw),role)
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def op(key,label,kind,inputs=(),product='Source mixture with residualsubstrates/offproducts/freereagents retained untilphysicalworkup',state=None,**kw):
        nonlocal x
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Source-specific historicalkitfinish/wholemoleculargeometryunassembled.'
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);a=g.product(key+'_kept','Sourcephysicallyretainedpreparation; recovery/carryoverunassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Separatedsourceworkupfractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Sourcephysicalworkup,noperfectmolecularspecificity.');x=a
    def aliquot(key,label,rest):
        nonlocal x
        a=g.product(key+'_used',label,K.MOLECULAR,state=x.state);b=g.product(key+'_rest',rest,K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.UNRESOLVED,rest));x=a
    op('fragment','SourceNEBNextdsDNAFragmentaseM0348,target100–300bp;sonicationexplicitlyavoided',S.FRAGMENTATION,(stock('fragmentase','SourceFragmentase'),))
    clean('fragment_clean','SourceNEBNextbeadpurificationand sizeselection; detailedfractionsunassembled')
    aliquot('dna_aliquot','Source10ugfragmentedDNAselected','UntransferredfragmentedDNAstock,mass/laterfateunassigned')
    op('pretreat','SourceSMUG1/Fpg/EndoIV25mMTris7.5/50mMNaCl/5mMMgCl2/0.5mMDTT37C60min',S.DIGESTION,(stock('smug1','SourceSMUG1'),stock('fpg','SourceFpg'),stock('endoiv','SourceEndoIV')),product='SourcepretreatedDNAwithprocessedinterferinglesion/APclassesandresidualsubstrates;validationenzymevolumesnotimported, no perfectTgspecificity',state=tg_duplex('Illustrative native thymidine glycol'))
    clean('pretreat_clean','SourceNEBNextSamplePurificationBeadsafterpretreatment')
    nth=stock('nthl1','Source0.8uMHis6-NTHL1in40ul: covalentlyincorporatedproteincontributor,notanewlateenzymestock',K.MOLECULAR,R.STRUCTURAL,chemical_state={'protein':'NTHL1-CterminalHis6','source_fate':'reductively trapped protein-DNA conjugates; exactDNAend/bondgeometryunassembled'})
    op('trap','Source50mMTris7/1mMEDTA/1mMDTT/10mMNaBH3CN37C60min',S.CHEMICAL_CONVERSION,(nth,stock('reductant','Source10mMNaBH3CNmolecularreductant; exactincorporation/bondrelationunassembled',K.MOLECULAR,R.STRUCTURAL),cond('trap_condition','SourceTris/EDTA/DTTreactionbuffer')),product='SourceNTHL1-DNAconjugates, freeNTHL1anduntrappedDNA; originalTgconvertedbytheassay, notnativeendogenousDPCcapture',state=tg_duplex('Captured NTHL1 at the former Tg position', trapped=True))
    resin=g.input('ni_resin','Source20ulHisPurNi-NTAresin',K.SELECTION);block=g.input('salmon_blocker','Source50ugsssalmon-spermDNA;incomingmolecularblockingstockcancontributebackground',K.MOLECULAR);cc=g.input('capture_condition','Source800ulPBS4Covernight',K.CONDITION);bound=g.product('bound','SourceNi-NTA-boundHisprotein/DPCsplusnonspecific/blockingDNAclasses',K.MOLECULAR,state=x.state);unbound=g.product('capture_supernatant','Source6000gsupernatant',K.WASTE)
    g.react('capture','SourceNi-NTAenrichment',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(resin,R.SELECTION),(block,R.STRUCTURAL),(cc,R.CONDITION)),(bound,unbound));g.discard(unbound,'Sourceexplicitlydiscardsfirstcapturesupernatant.');x=bound
    clean('capture_wash','Sourcetwice1mlPBSandtwice1ml20mMTris7.5/0.2percentTween;retainresin')
    prepared = tg_duplex('NTHL1–DNA crosslink retained on resin', trapped=True, tailed=True)
    op('endprep','INFERRED — ON-RESINadd50ulwater/3ulEndPrep/7ulbufferE7103S;20C1h65C30min1200rpmintermixing',S.END_REPAIR,(stock('endprep_enzyme','SourceNEBE7103EndPrep'),),product='End-prepared DNA on resin with retained NTHL1 conjugates and free protein',state=prepared)
    adapter=stock('adapter','Source2.5ulNEBNextAdaptorE7103S;historicalwholeordering/stockendsunassembled',K.ADAPTER,R.STRUCTURAL)
    op('ligate','ON-RESINsource30ulLigationMasterMix+2.5uladapter+1ulenhancer20C1h,flip10min',S.LIGATION,(adapter,stock('ligase','SourceNEBligationmastermix')),geometry=AdapterLigationGeometry('unavailable','unavailable',(prepared,),'Conditional substrate dA ends from NEB E7103S manual v6.1 (May 2020), fig. 1. Study adapter stock and sealed geometry remain open.'))
    g.annotate(DetailView("adapter", "INFERRED — Vendor hairpin end contact",
        "NEB E7103 v6.1 Fig. 1 and E7500 family v8.0 pp. 3–4 show the vendor "
        "hairpin with a 3′ dT contact and USER-mediated loop opening. "
        "This reference contact depends on the study using that hairpin stock. "
        "The actual adaptor and sealed junction remain unresolved.",
        state=vendor_end_contact()))
    op('user','Source3ulUSER37C30minonresin',S.DIGESTION,(stock('user_enzyme','SourceUSER E7500S'),),product='SourceUSER-processedDNA/adapterclassesandretainedcrosslinkprotein/resin;exactcleavage/endpaths unassembled',state=tg_duplex('Crosslink retained; USER-processed ends unresolved', trapped=True))
    clean('postligation_wash','SourcetwicePBSandtwicewashingbufferafteron-resinligation/USER')
    op('imidazole','Source20ulPBS500mMimidazole37C30min1200rpmintermixing',S.GENERIC,(cond('imidazole_condition','Sourceimidazoleelution'),))
    eluate=g.product('imidazole_eluate','SourcecollectedDPC-containingeluate',K.MOLECULAR,state=g.materials['user_product'].state);spent=g.product('spent_resin','Sourceco-separatedresin/residualboundmaterial',K.MOLECULAR);g.react('elute_separate','Physicalsourceeluate/resin separation',S.SPLIT,((x,R.TEMPLATE),),(eluate,spent));g.mark_terminal(Terminal(spent.id,Disposition.UNRESOLVED,'Sourceunreleasedmaterial/resinlaterfateunassigned.'));x=eluate
    op('page_transfer','Source10percentSDS-PAGE90V60min→nitrocelluloseblot;local108procedureexplicitlyinheritedby116',S.GENERIC,(cond('page_condition','SourcePAGE/membranetransfer'),),state=x.state)
    aliquot('band','Sourceexcised50–250kDaDPCbandincut1–2mmnitrocelluloseslices','Othergel/membraneregions anduntransferredmaterial;laterfateunassigned')
    clean('membrane_wash','Sourcewashselectedslices500ul30mMTris8;retainmembraneslices')
    released_view = tg_duplex('Possible peptide remnant at the former Tg position', trapped=True)
    op('proteinase','Source20ulProteinaseK+130ul30mMTris8,55Covernightthen70C20min1200rpmintermixing',S.DEPROTEINIZATION,(stock('proteinase_k','SourceProteinaseK'),),product='SourceDNAreleasedwithproteinfragments/peptide-DNAremnantsandmembraneslices; proteolysisdoesnotchemicallyrestorepristineDNA',state=released_view)
    released=g.product('released_liquid','Source150ulliquidtransferredtoDNALoBindtube',K.MOLECULAR,state=released_view);mem=g.product('residual_membrane','Sourceuntransferredmembrane/residualDNA',K.MOLECULAR);g.react('transfer_150','Physical150ulrelease-fractiontransfer',S.SPLIT,((x,R.TEMPLATE),),(released,mem));g.mark_terminal(Terminal(mem.id,Disposition.UNRESOLVED,'NoassumedcompleteDNAreleasefrommembrane.'));x=released
    clean('release_clean','SourceQIAquickNucleotideRemoval28304')
    q=g.product('bioanalyzer_qc','SourceBioanalyzeranalyticalaliquot;allocationunassigned',K.QC);kept=g.product('qc_kept','ProductionDNAretained',K.MOLECULAR,state=x.state);g.react('qc','SourceBioanalyzerQCseparatefromproduction',S.SPLIT,((x,R.TEMPLATE),),(kept,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'SourceBioanalyzerQC'));x=kept
    op('kit_finish','SourceNEBNextUltraDNAE7103SfinishafterpriorON-BEADadapterligation;remainingoperations/cycles/indexesunassembled',S.MAGIC,(stock('kit_finish_preparation','SourcehistoricalNEBNextUltraDNAfinishpreparation; contributingoligos/nucleotidesunassembled,noinventedsecondligation',K.MOLECULAR,R.STRUCTURAL),),product='Sourcefinishedlibrarieswithunassembledhistoricalkitgeometry;noinventedsecondligationorQ5cyclecount',
       state=Scene.duplex([Segment('Unassigned library arm', 'X' * 8, placeholder=True),
                           Segment('Copied genomic interval', 'X' * 24, placeholder=True),
                           Segment('Unassigned distal library arm', 'X' * 8, placeholder=True)],
                          label='Selected sequencing-library class'))
    final=g.product('final_qc_kept','Finishedproductionlibraryretained',K.MOLECULAR,state=x.state);fq=g.product('final_bioanalyzer','SourceSECONDpost-finishBioanalyzeranalyticalaliquot;allocationunassigned',K.QC);g.react('final_qc','SourcesecondBioanalyzerassessmentafterkitfinish',S.SPLIT,((x,R.TEMPLATE),),(final,fq));g.mark_terminal(Terminal(fq.id,Disposition.QC,'Sourcepost-kitBioanalyzerQC'));x=final
    lib=g.product('library','SourceHiSeq4000multiplexedsequencingpreparation',K.LIBRARY,state=x.state);g.react('load','Sourcepool/loadingpreparation;exactaliquotsunassigned',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Map human genomic fragment coverage and compare enrichment with input.'},
        deposited_reads=(DepositedReadLayout('SRR15905056', (('Read 1', 101),),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRX12195495'),),
        limitation='The matched parental HEK293T Tg-enriched run SRR15905056 stores one fixed '
                   '101-base read on HiSeq 4000. The independent matched input SRR15905054 '
                   'also stores one fixed 101-base read. Instrument cycles, sample-index '
                   'acquisition and occupied sequencing-primer geometry remain open.'))
    g.declare_reviewed_scope(
        ('dna', 'fragment', 'fragmentase', 'fragment_clean_condition', 'fragment_clean',
         'dna_aliquot', 'pretreat', 'smug1', 'fpg', 'endoiv', 'pretreat_clean_condition',
         'pretreat_clean', 'trap', 'nthl1', 'reductant', 'trap_condition', 'capture',
         'ni_resin', 'salmon_blocker', 'capture_condition', 'capture_wash_condition',
         'capture_wash'),
        'Associated PMC8755629 DPC-Seq Experimental Section lines 110–116, the selected genomic preparation.')
    g.declare_reviewed_scope((
        'endprep', 'endprep_enzyme', 'adapter', 'ligase', 'ligate', 'user', 'user_enzyme',
        'postligation_wash', 'postligation_wash_condition', 'imidazole', 'imidazole_condition',
        'elute_separate', 'page_transfer', 'page_condition', 'band', 'membrane_wash',
        'membrane_wash_condition', 'proteinase', 'proteinase_k', 'transfer_150',
        'release_clean', 'release_clean_condition', 'qc', 'kit_finish',
        'kit_finish_preparation', 'final_qc', 'load', 'library',
    ), 'Associated PMC8755629 Experimental Section lines 108 and 114–116. '
       'The genomic membrane recovery refers back to the preceding enrichment workup. '
       'The native oligo orders and occupied contacts remain open.')
    g.add_source_item(SourceItem(
        'pending', 'Published article, supporting original and native library geometry',
        'The associated manuscript supports the named stages. Final-version procedural '
        'equivalence, the supporting original and the historical adapter and primer '
        'assignment remain open.'))
    return g

PAGE_FILE = 'dpc-seq-tg.html'


def render_page():
    import seqprimers as sp
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import render_annotations

    graph = protocol_graph()
    start = graph.materials['pretreat_clean_kept'].state
    route = Workflow(MolecularState('Pretreated genomic duplex from parental HEK293T DNA',
                                     tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('trap_product', 'NTHL1 is covalently trapped at the processed lesion',
         'The selected duplex illustrates a processed thymidine-glycol position. The original lesion base is removed.'),
        ('bound', 'Nickel affinity retains the tagged crosslink',
         'The trapped protein carries the affinity handle. Only selected bead-associated material continues.'),
        ('endprep_product', 'INFERRED — the retained on-resin DNA acquires 3′ dA ends',
         'The named vendor kit supports this representative end structure while the crosslink remains attached.'),
        ('user_product', 'Adapter ligation and USER treatment precede release from the resin',
         'The source uses the two operations in this order. The exact native attachment and USER-processed ends remain open.'),
        ('band_used', 'The selected membrane fraction retains DNA–protein complexes',
         'Electrophoretic separation enriches the conjugate fraction transferred for proteolysis.'),
        ('released_liquid', 'Protein digestion releases DNA with a possible peptide remnant',
         'The complementary strand provides a candidate copying template. Lesion bypass is unresolved for a native library molecule.'),
        ('library', 'The recovered material enters the multiplexed sequencing library',
         'The assay measures enrichment of genomic fragments around lesions. The exact copied and loaded molecules remain open.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    return "\n".join((
        head(TITLE), '<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p><a href="01_dpc-seq-tg.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec('Read 1', '101 stored',
                                         'Genomic fragment coverage supports Tg enrichment peaks against input.',
                                         'include'),), graph.sequencing['library'].limitation),
        info('The manuscript names NEBNext Ultra and gives E7103S. The May 2020 vendor guide '
             'identifies E7103S as Ultra II with purification beads. This guide supports the '
             'conditional end geometry. The exact separate oligo stock remains open.'),
        info('The model peptide adduct stalls Q5 in the study’s extension assay. The authors propose '
             'that the complementary strand can supply amplification. The enriched reads place genomic '
             'fragments, with the original nucleotide position unresolved.'),
        '<h2>From the trapped lesion to the genomic fragment library</h2>',
        workflow_panel(route),
        '<details><summary>Full parental HEK293T enrichment and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('GenomicpretreatmentprecedesNTHL1trap',g.steps['trap'].inputs[0].material,'pretreat_clean_kept')
    c('NTHL1isphysicalcontributor',[(p.material,p.role)for p in g.steps['trap'].inputs if p.material=='nthl1'],[('nthl1',R.STRUCTURAL)])
    c('BlockingDNAisphysicalcontributor',[(p.material,p.role)for p in g.steps['capture'].inputs if p.material=='salmon_blocker'],[('salmon_blocker',R.STRUCTURAL)])
    c('Onresinendprepaftercapturewash',g.steps['endprep'].inputs[0].material,'capture_wash_kept')
    c('USERbeforeelution',g.steps['postligation_wash'].inputs[0].material,'user_product')
    c('Noadditionaladapterstockafterprotease',sum(p.material=='adapter'for s in g.steps.values()for p in s.inputs),1)
    c('Selectedbandleavesphysicalremainder',g.terminals['band_rest'].disposition,Disposition.UNRESOLVED)
    c('ProteinaseafterPAGEselection',g.steps['proteinase'].inputs[0].material,'membrane_wash_kept')
    c('150ultransferprecedesQIAquick',g.steps['release_clean'].inputs[0].material,'released_liquid')
    c('Residualmembranefateexplicit',g.terminals['residual_membrane'].disposition,Disposition.UNRESOLVED)
    c('SourceQCisindependent',g.terminals['bioanalyzer_qc'].disposition,Disposition.QC)
    c('OnlysourceFragmentasefragmentation',sum(s.kind==S.FRAGMENTATION for s in g.steps.values()),1)
    c('Molecularreductantpresent',[(p.material,p.role)for p in g.steps['trap'].inputs if p.material=='reductant'],[('reductant',R.STRUCTURAL)])
    c('Kitfinishhasmolecularpreparedcontribution',[(p.material,p.role)for p in g.steps['kit_finish'].inputs if p.material=='kit_finish_preparation'],[('kit_finish_preparation',R.STRUCTURAL)])
    c('SecondQCafteractualfinish',g.steps['final_qc'].inputs[0].material,'kit_finish_product')
    c('Privatepartialscope',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
