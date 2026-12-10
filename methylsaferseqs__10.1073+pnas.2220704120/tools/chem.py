"""Published selected preparation; private partial molecular model, not a complete audit."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import (Construct, Scene, Segment, complement_segments, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension

PAGE_FILE = 'methylsaferseqs.html'
TITLE='MethylSaferSeqS selected paired LA/LM WGS preparation'
AUTHORITY='PublishedPMC10104560 main244/250–274/398–410;published SI Table S1 (prior pass); cited SaferSeqS Methods and Supplementary Table 7 for the first adapter boundary.'
INITIAL='Source cfDNA molecular preparation; extraction/sourcecohort identityunassigned; originalcytosinemethylationretained'
READOUT='SourceNovaSeq6000PE100 WGS. LMandLA arephysicallydifferent libraries fromsharedoriginalUIDs; nativeLMbisulfiteconvertschemicalCtoU thenPCRreportsT, whilecopiedLAhasunmodifiedCs. No quantitativeperfectduplexyield/strandpartition/conversionguarantee.'
DEFERRED = ('Historical SaferSeqS reagent details, complete ligation and LM PCR geometry, '
            'and validation branches outside the selected WGS preparation')

from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,NEBNEXT_ARM_READ2
from chemdraw import feature
R2_ARM=TRUSEQ_READ2[2:]
def ordered_sequence(name):
    return {'Source3primeadapter':'ATAAAACGACGGC'+'N'*14+'A'+NEBNEXT_ARM_READ2,'Source5primeadapter':TRUSEQ_READ1,'Sourcebiotin-dUcopyprimer':'T'*10+'U'+R2_ARM,'SourceLAprimer1':TRUSEQ_READ1,'SourceLAprimer2':R2_ARM,'SourceLMprimer1':TRUSEQ_READ1[:22],'SourceLMprimer2':R2_ARM[:21],'SourceWGSprimer1':P5+'N'*8+TRUSEQ_READ1,'SourceWGSprimer2':P7+'N'*8+TRUSEQ_READ2}.get(name)
def inventory_chemistry(name):
    seq=ordered_sequence(name)
    if not seq:return None
    d={'polymer':'DNA','sequence':seq}
    if name in {'Source3primeadapter','Source5primeadapter'}:d['five_methyl_c_positions']=tuple(i for i,b in enumerate(seq) if b=='C')
    if name=='Source3primeadapter':d.update(five_prime='P',three_prime='SpC3',phosphorothioate_after=(len(seq)-3,len(seq)-2),uid_start=13,uid_length=14)
    if name=='Sourcebiotin-dUcopyprimer':d.update(five_prime='dual biotin /52-Bio/',spacer='iSp18',deoxy_u_positions=(10,))
    if name in {'SourceLAprimer2','SourceLMprimer2'}:d['five_prime']='dual biotin /52-Bio/'
    if name.startswith('SourceWGS'):d['phosphorothioate_after']=(len(seq)-3,len(seq)-2)
    return d
def inventory_state(name):
    seq=ordered_sequence(name)
    if not seq:return None
    sc=Scene();d=inventory_chemistry(name);parts=[]
    if name=='Source3primeadapter':parts=[Segment('sourceprefix',seq[:13]),Segment('source14UID',seq[13:27],placeholder=True,feature=feature('methsafer_uid','umi','random')),Segment('source3adapterarm',seq[27:])]
    elif name.startswith('SourceWGS'):
        n=len(P5) if name.endswith('1')else len(P7);parts=[Segment('sourceflowcellarm',seq[:n]),Segment('sourceWGSwellindex',seq[n:n+8],placeholder=True,feature=feature('methsafer_wgs_index','sample_index','unknown')),Segment('sourceprimerarm',seq[n+8:])]
    else:parts=[Segment(name,seq,note='Source ordering inventory; modifications retained in structured chemical_state, fullreactiongeometryunassembled')]
    end=d.get('five_prime','');end+=('/iSp18/'if 'spacer'in d else'');sc.strand(name,parts,mod5=end,mod3=d.get('three_prime',''));return sc

SOURCE_ORDERINGS={
'Source3primeadapter':{'source':'pnas.2220704120_supp_pnas.2220704120.sapp.pdf p4; .txt124–127','raw':'/5Phos/ATAAAA/iMe-dC/GA/iMe-dC/GG/iMe-dC/NNNNNNNNNNNNNNAGAT/iMe-dC/GGAAGAG/iMe-dC/A/iMe-dC/A/iMe-dC/GT/iMe-dC/TGAA/iMe-dC/T/iMe-dC//iMe-dC/AG*T*/iMe-dC//3SpC3/'},
'SourceWGSprimer1':{'source':'pnas.2220704120_supp_pnas.2220704120.sapp.pdf p4; .txt142–144','raw':'AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGAT*C*T'},
'SourceWGSprimer2':{'source':'pnas.2220704120_supp_pnas.2220704120.sapp.pdf p4; .txt145–147','raw':'CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T'}}
SOURCE_OLIGO_EXCEPTIONS={'base_ligate_oligo_0':'PublishedSIwholeTableS1originalp4 visually verified; mixed/iMe-dC/and/iMedC/andwrappedPS/blocker notation fragmentstextmatching. Local normalized-original wholeordering check retains all modifications separately.','lm_wgs_pcr_oligo_0':'PublishedSIoriginalTableS1p4 WGS1 fullrowverified; extraction interleaves purpose-column prose before wrapped C*T tail. Localwholeprimer fixture andstructuredPS/indexdata checked.','lm_wgs_pcr_oligo_1':'PublishedSIoriginalTableS1p4 WGS2fullrowverified; purpose-column prose interrupts wrapped terminal T. Localwholeprimer fixture/PS/indexdata checked.','la_wgs_pcr_oligo_0':'Same sourceTableS1p4 WGS1ordering asLM; separatephysicalPCR addition, locallychecked.','la_wgs_pcr_oligo_1':'Same sourceTableS1p4 WGS2ordering asLM; separatephysicalPCR addition, locallychecked.'}
def library_amplicon(branch):
    """Sequence intervals of a successful copy bracketed by the printed primers."""
    forward = ordered_sequence(f'Source{branch}primer1')
    reverse = ordered_sequence(f'Source{branch}primer2')
    return Construct([
        Segment('Forward primer-derived region', forward, inferred=True),
        Segment('Library insert and unresolved junctions', '[DNA]', placeholder=True),
        Segment('Copy of the reverse primer region', revcomp(reverse), inferred=True),
    ], name=f'Representative {branch} duplex')

def copy_primer_footprint():
    adapter = ordered_sequence('Source3primeadapter')
    site = revcomp(R2_ARM)
    if not adapter.endswith(site):
        raise ValueError('The copy-primer footprint must match the printed adapter tail')
    scene = Scene()
    scene.strand('ligated template',[Segment('methylated adapter window',site,
                                             note='Source adapter cytosines are methylated')],
                 label='Local source 3′ adapter window in the ligated template')
    scene.anneal('copy primer',[Segment('spacer-side dT and dU block','T'*10+'U'),
                               Segment('copy primer 3′ arm',R2_ARM)],
                 to='ligated template',pair=('copy primer 3′ arm','methylated adapter window'),
                 mod5='dual biotin /iSp18/')
    return scene



def _first_ligation_views(substrate, adapter_parts, blocker):
    """Align the methylated donor with the source-supported terminal blocker."""
    constant = adapter_parts[0]
    genomic = substrate.strands["top"].segs[0]
    opposite = substrate.strands["bottom"].segs[0]
    reagent = Scene()
    reagent.strand("methylated donor", adapter_parts, mod5="P", mod3="SpC3")
    reagent.anneal("blocker", [blocker], to="methylated donor",
                   pair=(blocker.name, constant.name), mod3="3′-deoxy T")
    reagent.ligation_end("methylated donor", constant.name, kind="blunt", polarity="5-prime",
                         text="Phosphorylated donor on the paired adapter end")

    ligated = Scene()
    ligated.strand("joined genomic strand", [genomic, *adapter_parts], mod5="OH", mod3="SpC3")
    ligated.anneal("opposite cfDNA strand", [opposite], to="joined genomic strand",
                   pair=(opposite.name, genomic.name), mod5="OH")
    ligated.anneal("blocker", [blocker], to="joined genomic strand",
                   pair=(blocker.name, constant.name), mod3="3′-deoxy T")
    ligated.junction("joined genomic strand", genomic.name, constant.name,
                     "Genomic 3′ end to methylated adapter 5′ end")
    return reagent, ligated


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    return "\n".join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_methylsaferseqs.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two libraries are sequenced separately on NovaSeq 6000. '
        'LA reads report copied strands and are '
        'grouped into duplex families for mutation analysis. LM reads report '
        'bisulfite-treated original strands and are aligned to a converted reference '
        'for methylation analysis. A shared molecule identifier ties the two '
        'libraries to the same original duplex.</p>',
        read_spec_table((
            read_spec('Read 1', 100, 'One end of the LA or LM library fragment', 'include'),
            read_spec('Read 2', 100, 'Opposite end of the same library fragment', 'include'),
        )),
        panel(graph.materials['la_sequencing_stock'].state.rows(), cls='long',
              caption='INFERRED — representative LA WGS amplicon with primer-derived arms'),
        '<p>The pictured arms are a conditional LA product. Complete LM primer '
        'geometry, instrument index masks and exact sample indices remain open.</p>',
        '<h2>Attach and copy the shared molecular identifier</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'bound', stop_steps={'first_ligation_cleanup'})),
        '<p>The linked strands separate into two library preparations. Originals '
        'released from the beads go to conversion and the LM library. Captured copies '
        'released from the beads go to the LA library.</p>',
        '<details><summary>LM library from the original strands</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "lm_sequencing_stock",
                                                    stop_steps={'capture'})), '</details>',
        '<details><summary>LA library from the copied strands</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "la_sequencing_stock",
                                                    stop_steps={'capture'})), '</details>',
        '<details><summary>Mate assignments, earlier source steps and read evidence</summary>',
        *(read_spec_table(
            (read_spec(role, 100, plan.read_uses[role], 'include')
             for role in ('Read 1', 'Read 2')),
            branch + ' library. ' + plan.limitation)
          for branch in ('LA', 'LM')
          for plan in (graph.sequencing[branch.lower() + '_sequencing_stock'],)),
        workflow_panel(workflow_from_protocol_graph(graph, 'base_finish_ligation_product')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,oligos=(),*,state=None,library_id=None,pcr_geometry=None,pcr_limit=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION,S.REVERSE_TRANSCRIPTION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a),chemical_state=inventory_chemistry(a));inputs.append((o,R.STRUCTURAL))
        kw={'changes_molecule':False} if kind==S.GENERIC else {}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind==S.LIGATION:
            kw['geometry']=AdapterLigationGeometry.unavailable(
                "The first ligation and its cleanup supply the input. The coupled UID-copying and "
                "subsequent 5′ ligation remain unresolved for the complete methylated precursor.",
                x.state, *(reagent.state for reagent, port in inputs if port == R.STRUCTURAL))
        if kind==S.PCR:
            kw['geometry'] = pcr_geometry or PCRGeometry.unavailable(
                x.state, reason=pcr_limit)
        y = g.product(library_id or key + '_product', product,
                      K.LIBRARY if library_id else K.MOLECULAR, state=state)
        g.react(key, label, kind, inputs, (y,), **kw)
        x = y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def aliquot(key,label):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR,state=x.state);r=g.product(key+'_rest','Physicalsource remainder; mass/fateunassigned',K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Not implicitly discarded or counted as sequenced.'));x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR);q=g.product(key+'_assay',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    genomic = Segment("cfDNA body", "X" * 24, placeholder=True)
    blunt = Scene.duplex((genomic,), label="Selected blunt cfDNA from the cited SaferSeqS preparation",
                         mod5="OH", mod3="OH")
    blunt.strands["top"].mod5 = "OH"
    blunt.ligation_end("top", genomic.name, kind="blunt", polarity="3-prime", owner="substrate",
                       text="Selected genomic 3′-OH")
    op("base_preligation", "Prepare blunt, dephosphorylated cfDNA ends", S.END_REPAIR,
       "Cited SaferSeqS preparation; internal reagent stages remain open",
       "Representative blunt dephosphorylated cfDNA", state=blunt)

    donor_name = "Source3primeadapter"
    donor = g.input("base_ligate_oligo_0", "MethylSaferSeqS Table S1 methylated 3′ adapter donor",
                    K.OLIGO, state=inventory_state(donor_name), chemical_state=inventory_chemistry(donor_name))
    blocker = Segment("Inherited blunt-end blocker register", "GCCGUCGUUUUAT", inferred=True,
                      note="SaferSeqS Table 7: dU and terminal 3′-deoxy T; MethylSaferSeqS blocker modifications unassigned")
    blocker_scene = Scene()
    blocker_scene.strand("blocker", [blocker], mod3="3′-deoxy T")
    blocker_stock = g.input("blunt_adapter_blocker", "SaferSeqS blocking-oligo reference", K.OLIGO,
                            state=blocker_scene, inferred=True)
    adapter, joined = _first_ligation_views(blunt, donor.state.strands[donor_name].segs, blocker)
    adapter_stock = g.product("blunt_adapter", "Annealed methylated donor in the inherited register",
                              K.ADAPTER, state=adapter, inferred=True)
    g.react("assemble_blunt_adapter", "INFERRED — pair the blocker with the methylated donor",
            S.HYBRIDIZATION, ((donor, R.TEMPLATE), (blocker_stock, R.STRUCTURAL)), (adapter_stock,))
    ligase = g.input("blunt_ligase", "First ligation catalyst of the cited preparation", K.CATALYST)
    ligated = g.product("base_ligate_product", "Selected strand with the 3′-adapter junction",
                        K.MOLECULAR, state=joined, inferred=True)
    g.react("base_ligate", "INFERRED — join the methylated adapter to the cfDNA 3′ end", S.LIGATION,
            ((x, R.TEMPLATE), (adapter_stock, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "blunt", blunt, adapter,
                statement="SaferSeqS Figure 1a and Table 7 specify the genomic 3′ acceptor and the 13-base "
                          "blocked donor register. MethylSaferSeqS Table S1 specifies the methylated donor.",
            ))
    x = ligated
    clean("first_ligation_cleanup", "Recover first-ligation material by the cited SPRI cleanup")
    uid = next(part for part in donor.state.strands[donor_name].segs if part.feature is not None)
    genomic_interval = Segment("Retained native genomic duplex", "X" * 24, placeholder=True)
    copied_uid = Scene.duplex(
        [genomic_interval, Segment("Symbolic adapter context", "X" * 8, placeholder=True), uid],
        label="INFERRED — retained genomic and copied UID intervals after the coupled reaction",
    )
    copied_uid.note("top", "The complementary UID is synthesized from the original adapter barcode. "
                    "The outer adapter and genomic seals are unresolved in this view.")
    op("base_finish_ligation", "Copy the UID and join the methylated 5′ adapter in the second ligation",
       S.LIGATION, "Coupled polymerase, cohesive-end ligase and uracil glycosylase activities",
       "Adapter-ligated originals among partially ligated and unligated material",
       ("Source5primeadapter",), state=copied_uid)
    g.annotate(DetailView(x.id,'INFERRED — biotin-dU copy-primer footprint',
                          'The 3′ arm pairs with the methylated adapter window. The primer '
                          'and the copied strand retain the source capture-side modifications.',
                          state=copy_primer_footprint()))
    copy_state = Scene()
    genomic_region = Segment("Original genomic interval", "X" * 24, placeholder=True,
                             note="Native modifications remain on this strand")
    copied_region = Segment("New complementary genomic copy", "X" * 24, placeholder=True)
    copy_state.strand(
        "original", (role("Original adapter-associated end"), genomic_region,
                     role("Original methylated adapter context"), uid),
        label="Selected original strand with its adapter UID and native methylation")
    copied_identifier, = complement_segments((uid,))
    copy_state.anneal(
        "copy", (role("Copied adapter context"), copied_identifier, copied_region,
                 role("New strand end unassigned")),
        to="original", pair=(copied_region.name, genomic_region.name),
        unpaired=("Copied adapter context", copied_identifier.name, "New strand end unassigned"),
        label="Selected copy stratum; newly synthesized genomic bases carry no native methylation")
    copy_state.note("original", "The paired region is the locally copied genomic interval. "
                    "Adapter-arm spacing and other copy classes remain unassigned.")
    op('copy','Source3denaturation/copyingrounds;singleprimer5uM,notexponentialPCR',S.EXTENSION,
       'KAPAHiFiHotStartUracilPlus7959052001',
       'Sourceoriginal/copiedhybridsplusadditionalunpairedcopiedstrands/freeprimer/reagents; nativeDNAmarksnotcopied',
       ('Sourcebiotin-dUcopyprimer',), state=copy_state)
    beads=g.input('capture_beads','SourceStreptavidinMyOneDynabeadsT1',K.SELECTION)
    bound=g.product('bound','Source bead-associated copies including original/copied hybrids',
                    K.MOLECULAR,state=x.state)
    unbound=g.product('capture_unbound','Physical unretained fraction; exact content and fate unassigned',K.MOLECULAR)
    g.react('capture','Source copied strand capture',S.AFFINITY_CAPTURE,
            ((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,unbound))
    g.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,'Capture and unbound purity unassigned.'))
    h=g.input('heat_water','Source22.5ulwater75C2mintwice; samebeadpreparationsequentially',K.CONDITION);original1=g.product('original1','Sourcefirst22.5ulsupernatantoriginal-strandenrichedfraction;copycarryoverunquantified',K.MOLECULAR);remain1=g.product('remain1','Sourcebead-retainedcopiedstrandsplusremainingoriginals',K.MOLECULAR);g.react('heat1','Sourcefirstheat/magneticseparation',S.STRAND_SEPARATION,((bound,R.TEMPLATE),(h,R.CONDITION)),(original1,remain1));original2=g.product('original2','Sourcesecond22.5ulsupernatant',K.MOLECULAR);remain2=g.product('remain2','Sourcebead-retainedcopiesaftertwoheatreleases',K.MOLECULAR);g.react('heat2','Sourcesecondheat/magneticseparation',S.STRAND_SEPARATION,((remain1,R.TEMPLATE),(h,R.CONDITION)),(original2,remain2));native=g.product('native_pool','Sourcecombined45ulsupernatantforLM',K.MOLECULAR);g.react('pool_originals','Actualtwoeluatescombined',S.POOL,((original1,R.TEMPLATE),(original2,R.TEMPLATE)),(native,))
    x=native
    op('bisulfite','SourceD5004:afterdenaturationadd100ulCTreagent;dark50C3h/4C10min',S.CHEMICAL_CONVERSION,'SourceEZDNAMethylationKitCTreagent','Sourcebisulfite-treatednativeDNAwithU/conversionintermediatesandprotectedmethylatedCs; exactconversionfractionunassigned')
    clean('bind_wash','SourceSiliconAbindingplate/600ulMbinding/2800g5min/500ulMwash;physicalwaste')
    lm_input = Scene()
    lm_input.strand('Converted native strand', [
        Segment('Original-strand region', '[DNA with chemical U; full ends unresolved]', placeholder=True),
    ])
    op('desulfonate','Source200ulMDesulphonationRT15min',S.CHEMICAL_CONVERSION,'Sourcekitdesulphonationbuffer','SourcechemicalU-containingnative-derivedDNA andunprocessedclasses',state=lm_input)
    clean('lm_wash_first', 'Centrifuge the plate and wash with 600 µL M-Wash buffer')
    clean('lm_wash', 'Wash the plate again with 400 µL M-Wash buffer')
    elution_buffer = g.input('lm_elution_buffer', '21 µL M-Elution buffer per elution', K.CONDITION)
    eluates = []
    for number in (1, 2):
        eluate = g.product(f'lm_eluate_{number}', f'LM DNA eluate {number}', K.MOLECULAR, state=lm_input)
        retained = g.product(f'lm_column_{number}', f'Column material after elution {number}', K.MOLECULAR,
                             state=lm_input)
        g.react(f'lm_elute_{number}', f'Collect LM eluate {number}', S.EXTRACTION,
                ((x, R.TEMPLATE), (elution_buffer, R.CONDITION)), (eluate, retained))
        eluates.append((eluate, R.TEMPLATE))
        x = retained
    g.mark_terminal(Terminal(x.id, Disposition.UNRESOLVED, 'Residual column material after both elutions.'))
    pooled_lm = g.product('lm_pooled_eluates', 'Combined LM DNA eluates', K.MOLECULAR, state=lm_input)
    g.react('lm_pool_eluates', 'Combine the two LM eluates for PCR', S.POOL, tuple(eluates), (pooled_lm,))
    x = pooled_lm
    op('lm_pcr','Source100ulUracilPlus/primers5uM;98C45s,8x98C15s60C30s72C30s',S.PCR,'KAPAHiFiHotStartUracilPlus7959052001','SourceLMlibraryPCRcopies;UreportedT,originalDNAmethylmarksnotchemicallycopied',('SourceLMprimer1','SourceLMprimer2'),state=library_amplicon('LM'),
       pcr_limit='The template is the combined LM eluate after deamination and workup. '
                 'The printed LM primer orders do not establish both sites on those retained strands.')
    clean('lm_clean','Source180ulSPRISelect/elute100ulEB')
    aliquot('lm_wgs_input','Source100ngLMforWGS;remainingLMretainedoutsidechosenreaction')
    op('lm_wgs_pcr','Source50ulUltraQ5/primers2uM;98C30s,7x98C10s65C75s',S.PCR,'SourceUltraQ5','SourceLMWGSindexedpreparation',('SourceWGSprimer1','SourceWGSprimer2'),
       library_id='lm_library',
       pcr_limit='The WGS input is an aliquot of cleaned LM PCR product. The modeled '
                 'LM product does not contain both complete WGS primer footprints.')
    lm=x
    x=remain2
    la_input = Scene()
    la_input.strand('Released copy strand', [
        role('Copy-primer-derived region downstream of the removed dU'),
        copied_identifier,
        Segment('USER-released DNA copy', '[DNA; full ends unresolved]', placeholder=True),
        role('Opposite adapter region; full end unassigned'),
    ], label='INFERRED — copied UID retained in the USER-released strand')
    user_mix = g.input('user_stock', 'One supplied USER M5505S enzyme mix', K.MOLECULAR)
    udg = g.product('user_udg', 'Uracil DNA glycosylase in the USER mix', K.CATALYST)
    endoviii = g.product('user_endoviii', 'Endonuclease VIII in the USER mix', K.CATALYST)
    g.react('user_components', 'Identify the two enzymes in the same USER aliquot',
            S.GENERIC, ((user_mix,R.TEMPLATE),), (udg,endoviii), changes_molecule=False)
    window = g.input('user_conditions', 'Source elution buffer and 37 °C incubation', K.CONDITION)
    cleaved = g.product('user_product', 'Released copied DNA with bead-bound remnants and uncut classes',
                        K.MOLECULAR, state=la_input)
    g.react('user', 'Excise dU and cleave the copy primer backbone', S.DIGESTION,
            ((x,R.TEMPLATE),(udg,R.CATALYST),(endoviii,R.CATALYST),(window,R.CONDITION)),
            (cleaved,), source='Published Library Preparation, LA release, JATS 404')
    x = cleaved
    clean('la_release','Sourceactualmagneticseparation;40ulreleasedsupernatantretained')
    op('la_pcr','Source100ulHiFiHotStartK2601/primers5uM;98C45s,8x98C15s60C30s72C30s',S.PCR,'KAPAHiFiHotStartK2601 (notLMUracilPlus)','SourceLAgeneticlibraryPCRcopies andoriginalreactioncompanions',('SourceLAprimer1','SourceLAprimer2'),state=library_amplicon('LA'),
       pcr_limit='The magnetic supernatant carries the USER-released UID-bearing strand. '
                 'Its copied UID does not determine the complete LA amplification sites.')
    clean('la_clean','Source180ulSPRISelect/elute100ulEB')
    aliquot('la_wgs_input','Source100ngLAforWGS;remainingLAretainedoutsidechosenreaction')
    la_wgs_geometry = PCRGeometry.exact(
        x.state,
        PCRPrimer("Table S1 WGS primer 1", ordered_sequence("SourceWGSprimer1"),
                  anneal_nt=len(TRUSEQ_READ1), inferred=True),
        PCRPrimer("Table S1 WGS primer 2", ordered_sequence("SourceWGSprimer2"),
                  anneal_nt=len(R2_ARM), inferred=True),
        statement="The source WGS primers face inward across the retained representative "
                  "LA pre-PCR product. The common 3′ regions are checked. The selected index "
                  "members and full amplicon relation remain unassigned.")
    reverse_order = inventory_state('SourceWGSprimer2').strands['SourceWGSprimer2'].segs
    reverse_copy = PrimerExtension(
        la_wgs_geometry.template, Construct(reverse_order), len(R2_ARM),
        'A WGS primer 2 copy can retain its ordered P7 and index regions while extending '
        'through the selected LA interval.',
    ).product('Selected WGS primer 2 daughter')
    forward_order = inventory_state('SourceWGSprimer1').strands['SourceWGSprimer1'].segs
    forward_copy = PrimerExtension(
        reverse_copy, Construct(forward_order), len(TRUSEQ_READ1),
        'WGS primer 1 can bind the copied Read 1 arm and add its own P5 and index region.',
    )
    indexed_la = forward_copy.product('Representative dual-arm LA WGS copy')
    la_wgs_products = Scene.duplex(
        [replace(part, top='N' * len(part.top), bottom=None) if part.is_role_token() else part
         for part in indexed_la],
        label='INFERRED — representative dual-arm LA WGS amplicon')
    la_wgs_products.strand('other products', [role('Other WGS daughters, original templates and primers')],
                           label='Independent classes; exact occupancy and abundance unresolved')
    op('la_wgs_pcr','Source50ulUltraQ5/primers2uM;98C30s,7x98C10s65C75s',S.PCR,'SourceUltraQ5','SourceLAWGSindexedpreparation',('SourceWGSprimer1','SourceWGSprimer2'),
       library_id='la_library',pcr_geometry=la_wgs_geometry,state=la_wgs_products)
    g.annotate(DetailView(
        'la_wgs_pcr', 'INFERRED — WGS primer 1 on the WGS primer 2 daughter',
        forward_copy.statement + ' Both index members and the intervening junctions remain open.',
        state=forward_copy.rows()))
    la=x
    g.annotate(DetailView(
        "lm_wgs_pcr", "LM-specific precursor limit",
        "The printed LM primer-derived product lacks the complete 3′ sites required "
        "by the LA check. The original describes this amplification but the supplied "
        "LM projection cannot establish its starting contacts.",
        state=g.materials['lm_wgs_input_used'].state))
    acquisition = "Published MethylSaferSeqS Methods, Sequencing and Analysis, PMC10104560 lines 408–410"
    instrument = g.input('novaseq', 'NovaSeq 6000 paired 100-base acquisition', K.CONDITION,
                         source=acquisition)
    g.declare_reviewed_scope((instrument.id,), acquisition)
    for branch, library in (('lm', lm), ('la', la)):
        submitted = g.product(branch+'_sequencing_stock', 'Submitted '+branch.upper()+' indexed library',
                              K.LIBRARY, state=library.state, inferred=library.inferred)
        step_id = branch+'_submit_to_sequencer'
        g.react(step_id, 'Submit the '+branch.upper()+' indexed library to NovaSeq',
                S.GENERIC, ((library,R.TEMPLATE),(instrument,R.CONDITION)), (submitted,),
                changes_molecule=False, source=acquisition)
        g.declare_reviewed_scope((step_id,submitted.id), acquisition)
        read_use = ('Align to the bisulfite-converted hg19 reference using BSMAP for methylation analysis.'
                    if branch == 'lm' else
                    'Demultiplex and group reads into duplex families for mutation analysis.')
        g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                            read_lengths={'Read 1': 100, 'Read 2': 100},
                                            read_uses={'Read 1': read_use, 'Read 2': read_use},
                                            limitation=READOUT))
    g.declare_reviewed_scope(
        ('lm_wgs_pcr', 'la_wgs_pcr'),
        'Published Methods, Library Preparation and Sequencing and Analysis '
        '(PMC10104560 lines 406–410)')

    methods = 'Published MethylSaferSeqS, Library Preparation (PMC10104560)'
    g.declare_reviewed_scope(
        ('base_preligation', 'base_preligation_stock', 'base_ligate_oligo_0',
         'blunt_adapter_blocker', 'assemble_blunt_adapter', 'blunt_ligase',
         'base_ligate', 'first_ligation_cleanup', 'first_ligation_cleanup_condition',
         'base_finish_ligation', 'base_finish_ligation_stock', 'base_finish_ligation_oligo_0'),
        methods + '; line 400 and SI Appendix Table S1 establish the methylated adapter '
        'orders and explicitly delegate the remaining ligation procedure to SaferSeqS. '
        'SaferSeqS Methods line 125, Figure 1a and Supplementary Note p. 10 cover the selected orientation, '
        'first cleanup and coupled second ligation, with the original blocker used only '
        'as a reference and the complete MethylSaferSeqS geometry open.',
    )
    g.declare_reviewed_scope(
        ('input', 'copy', 'copy_oligo_0', 'copy_stock', 'capture', 'capture_beads',
         'heat1', 'heat2', 'heat_water', 'pool_originals'),
        methods + '; cfDNA substrate, strand copying, bead capture and release, line 400',
    )
    g.declare_reviewed_scope(
        ('bisulfite', 'bisulfite_stock', 'bind_wash', 'bind_wash_condition',
         'desulfonate', 'desulfonate_stock', 'lm_elute_1', 'lm_elute_2',
         'lm_elution_buffer', 'lm_pool_eluates', 'lm_wash', 'lm_wash_condition',
         'lm_wash_first', 'lm_wash_first_condition'),
        methods + '; LM bisulfite route and two eluates, line 402',
    )
    g.declare_reviewed_scope(
        ('user', 'user_components', 'user_conditions', 'user_stock',
         'la_release', 'la_release_condition'),
        methods + '; USER treatment and LA release, line 404',
    )
    g.declare_reviewed_scope(
        ('lm_pcr', 'lm_pcr_oligo_0', 'lm_pcr_oligo_1', 'lm_pcr_stock',
         'lm_clean', 'lm_clean_condition', 'lm_wgs_input',
         'lm_wgs_pcr_oligo_0', 'lm_wgs_pcr_oligo_1', 'lm_wgs_pcr_stock',
         'la_pcr', 'la_pcr_oligo_0', 'la_pcr_oligo_1', 'la_pcr_stock',
         'la_clean', 'la_clean_condition', 'la_wgs_input',
         'la_wgs_pcr_oligo_0', 'la_wgs_pcr_oligo_1', 'la_wgs_pcr_stock'),
        methods + '; specified branch PCR inputs, cleanup and WGS aliquots, line 406 and SI Table S1',
    )
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected original sections read; linked-source/whole molecular geometry review incomplete. No accepted absence claim.'))
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Copying uses singleprimerextension',g.steps['copy'].kind,S.EXTENSION)
    c('Secondheatretainsfirstbeadfraction',g.steps['heat2'].inputs[0].material,'remain1')
    c('LMreceivestwooriginaleluates',g.steps['bisulfite'].inputs[0].material,'native_pool')
    c('LAcopyreleaseusesremainingbeads',g.steps['user'].inputs[0].material,'remain2')
    c('LMhasseparateuracilPCR',g.steps['lm_pcr'].inputs[0].material,'lm_pooled_eluates')
    c('LAphysicallyreleasedbeforePCR',g.steps['la_pcr'].inputs[0].material,'la_release_kept')
    c('Twoactualsequencinglibraries',set(g.sequencing),{'lm_sequencing_stock','la_sequencing_stock'})
    c('SourceWGS1wholeordering',ordered_sequence('SourceWGSprimer1'),'AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT')
    c('SourceWGS2wholeordering',ordered_sequence('SourceWGSprimer2'),'CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT')
    for name,entry in SOURCE_ORDERINGS.items():
        raw=entry['raw'].replace('/5Phos/','').replace('/3SpC3/','').replace('/iMe-dC/','C').replace('*','');c('Wholemodifiedorderingfixture '+name,ordered_sequence(name),raw)
    c('Sourcecopyprimer retains dualbiotin' ,inventory_chemistry('Sourcebiotin-dUcopyprimer')['five_prime'],'dual biotin /52-Bio/')
    c('SourceUIDdoesnotbecomeWGSindex',inventory_chemistry('Source3primeadapter')['uid_length'],14)
    from checks import Source,have
    from storage import sources_root
    import re
    src=Source(sources_root()/'methylsaferseqs__10.1073+pnas.2220704120'/'pnas.2220704120_supp_pnas.2220704120.sapp.pdf.txt','PublishedSITableS1originalp4')
    if have(c,src,label='Published3adapter'):
        raw=src.path.read_text().split('/5Phos/',1)[1].split('/3SpC3/',1)[0];raw=re.sub(r'\s+','',raw);raw=raw.replace('/iMe-dC/','C').replace('/iMedC/','C').replace('*','');c('Whole3adapter normalizedsource ordering',ordered_sequence('Source3primeadapter'),raw)
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
