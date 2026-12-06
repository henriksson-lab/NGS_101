"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition,AnnotationSlot
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,inputs=()):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y




from adapter_ligation import AdapterLigationGeometry
from illumina import P5,P7,TRUSEQ_READ1
from chemdraw import MolecularState,Workflow,workflow_panel
from protocol_model import closed_circle,role
from circular import CircularizationGeometry
from dataclasses import replace
AUTHORITY='PublishedPMC6821191 FICCMethods/introductionFig1/computation plusoriginalSupplementaryMethodsDOCXfullselectedrecipe. EndogenousHEK293TRMT2A/5FU only; noHAP1/iCLIP/mutantmiCLIP/LCMSrecipeinheritance. Twooriginals; cappedpartialnotabsenceaudit.'
SOURCE_ORDERS={'l3':'rAppAGATCGGAAGAGCGGTTCAG/ddC/','rt':'5Phos/NNXXXXNNNAGATCGGAAGAGCGTCGTGGATCCTGAACCGC','bamhi':'GTTCAGGATCCACGACGCTCTTCAAAA','p5':'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT','p3':'CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT'}
L3='AGATCGGAAGAGCGGTTCAG';RT_FIXED=revcomp(TRUSEQ_READ1[-18:])+'GGATCC'+'TGAACCGC'
# Literal curator-reviewed inventories: adding graph targets does not extend review.
REVIEWED_TRAP = '''source fu_reagent fu_conditions lysis_buffer turbo_dnase rnase_i
clarify_condition protein_g_beads anti_trmt2a antibody_buffer ip_wash_condition
fu_exposure lysis nuclease clarify antibody_prewash antibody_prewash_condition
antibody_bind prepare_antibody_beads antibody_postwash_condition ip ip_wash'''.split()
REVIEWED_RNA = '''pnk3_enzyme pnk3_conditions pnk3_wash_condition l3_adapter l3_ligase
l3_conditions l3_wash_condition radio_pnk_enzyme gamma_atp radio_conditions
radio_supernatant_condition heat_conditions gel_transfer_conditions pk pk_urea_conditions
phenol_condition rna_glycoblue rna_precip_condition pnk3 pnk3_wash l3_ligation l3_wash
radio_pnk radio_supernatant heat_elute gel_transfer membrane_select pk_urea phenol rna_precip'''.split()
REVIEWED_DNA = '''rt_primer rt_dntp ssii rt_conditions cdna_glycoblue cdna_precip_condition
cdna_gel_conditions cdna_extract_condition size_glycogen size_precip_condition circligase
circle_conditions bamhi_oligo bamhi_anneal_conditions bamhi linear_glycoblue
linear_precip_condition p5 p3 accuprime_master pcr_conditions sybr library_gel_conditions
library_extract_condition library_glycogen library_precip_condition rt_anneal rt_components
rt cdna_precip cdna_gel cdna_band cdna_extract size_precip circle bamhi_anneal bamhi_digest
linear_precip pcr_input accuprime_components pcr library_gel library_band library_extract
library_precip loading load library'''.split()
def rt_parts():
    return [Segment('umi_first','NN',feature=feature('ficc.molecule.first','umi','random',group='ficc.molecule',part='first',note='Source five random deduplication bases split N2 + N3; first two here')),Segment('sample_index','XXXX',placeholder=True,feature=feature('ficc.sample','sample_index','fixed',note='Sourcefixed4ntsampledemultiplexingcode; actualsequenceunassigned')),Segment('umi_last','NNN',feature=feature('ficc.molecule.last','umi','random',group='ficc.molecule',part='last',note='Source five random deduplication bases split N2 + N3; remaining three here')),Segment('fixed_adapter_prefix',RT_FIXED[:6]),Segment('bamhi_binding_window',RT_FIXED[6:29]),Segment('fixed_rt_suffix',RT_FIXED[29:])]
def linear_reference():
    cut = RT_FIXED.index("GGATCC") + 1
    return [
        Segment("post-cut RT primer region", RT_FIXED[cut:], inferred=True),
        role("copied RNA and ligation interval", inferred=True),
        *rt_parts()[:3],
        Segment("pre-cut RT primer region", RT_FIXED[:cut], inferred=True),
    ]


def linear_precursor():
    scene = Scene()
    scene.strand("dna", linear_reference(), label="INFERRED linear cDNA")
    return scene


def library_pcr_geometry(template, primer):
    cut = RT_FIXED.index("GGATCC") + 1
    return StrandPCRGeometry(
        template, (PCRStrandContact("dna", "p5", primer, cut),),
        "The printed P5 suffix is complementary to the pre-cut RT interval on "
        "the retained, linearized source strand. This anchors one incoming contact. "
        "The other founding contact and complete product remain unresolved.",
    )


def oligo_scene(name):
    s=Scene()
    if name=='l3':
        s.strand('oligo',[Segment('l3_body',L3),Segment('additional_ddC','C')],mod5='App',mod3='ddC');s.ligation_end('oligo','l3_body',kind='single-strand',polarity='5-prime',owner='adapter',text='Sourcepreadenylated5primeL3donor; terminaladditionalddCnucleotideat3prime. WholeoccupiedRNA/sealedjunctionunassembled.')
    elif name=='rt':s.strand('oligo',rt_parts(),mod5='P')
    elif name=='p5':s.strand('oligo',[Segment('canonicalP5',P5),Segment('canonicalRead1body',TRUSEQ_READ1[4:])])
    elif name=='p3':s.strand('oligo',[Segment('canonicalP7',P7),Segment('sourcecustombody',SOURCE_ORDERS['p3'][len(P7):])])
    else:s.strand('oligo',[Segment('bamhi_complement',SOURCE_ORDERS['bamhi'][:23]),Segment('sourceunpairedtail',SOURCE_ORDERS['bamhi'][23:])])
    return s

def local_bamhi_interface():
    s=Scene();s.strand('primer_derived_local_cdna',[Segment('bamhi_binding_window',RT_FIXED[6:29])]);s.note('primer_derived_local_cdna','Local23ntRT-derivedtargetwindowonly; omittedknownRTflanksremaininthewholeRTinventory. SourceBamHIoligoAAAAisnotforcedtopairwiththeRTprefix; fullcircleoccupiedgeometryunassembled.')
    s.anneal('bamhi_oligo',[Segment('bamhi_complement',SOURCE_ORDERS['bamhi'][:23]),Segment('sourceunpairedtail',SOURCE_ORDERS['bamhi'][23:])],to='primer_derived_local_cdna',pair=('bamhi_complement','bamhi_binding_window'))
    return s

def rt_primer_reference():
    footprint = next(
        RT_FIXED[-width:] for width in range(len(RT_FIXED), 0, -1)
        if L3.endswith(revcomp(RT_FIXED[-width:]))
    )
    site = Segment('L3 terminal pairing interval', revcomp(footprint), inferred=True)
    s = Scene()
    s.strand('adapter-ligated RNA', [
        role('Recovered RNA interval', inferred=True),
        Segment('Upstream L3 sequence', L3[:-len(footprint)], inferred=True),
        site,
        Segment('Physical terminal ddC', 'C', inferred=True),
    ], mod3='ddC')
    unpaired = (*rt_parts()[:3],
                Segment('Unassigned primer-side context', RT_FIXED[:-len(footprint)], inferred=True))
    contact = Segment('RT primer 3′ footprint', footprint, inferred=True)
    s.anneal('Source RT primer', [*unpaired, contact], to='adapter-ligated RNA',
             pair=(contact.name, site.name), mod5='P',
             unpaired=tuple(part.name for part in unpaired))
    return s


def oligo_input(b,key,name):
    chem={'source_ordering':SOURCE_ORDERS[name]}
    if name=='l3':chem.update({'five_prime':'adenylated phosphate','three_prime':'ddCblock','terminal_nucleotide':'additionalphysicalC','source_polymer':'DNA20nt;5adenylationnotanextraRNApolymerresidue'})
    if name=='rt':chem.update({'five_prime':'P','identifier_scope':'N2+N3UMI; X4fixedsamplecode, actualsampleunassigned'})
    return b.g.input(key,'SourceFICC '+name,K.OLIGO,state=oligo_scene(name),chemical_state=chem)

def protocol_graph():
    b=B('FICC-Seq selectedendogenousHEK293TRMT2A catalytictrap preparation',AUTHORITY,'SourceexponentiallygrowingHEK293cellswithendogenousTRMT2A; noengineeredmutantinput',K.BIOLOGICAL);g=b.g
    g.add_source_item(SourceItem('catalytic_trap','MainFig1/introduction5FU→FUTPincorporation/normalmethyltransfer→failureofreleasefrombaseC6.','Intracellularpathways/adductatommap/occupiedsites/convertedfractionunassembled. NoUV/AzaC/mutantmiCLIPorliteralall-RNAmodificationclaim.'))
    g.add_source_item(SourceItem('source_units','Supplementtwiceprints400mlTEforgelcrushing/extractionfollowedbycollectioninto1.5mltube; otherworkupvolumesinul.','Preserveliteral400ml; executedvolumeunassigned, no silent400ulrepair. Listedligationmix12ulnotnormalizedbyinventedwater.'))
    adduct = g.product(
        'fu_trapped_cells', 'Cells containing trapped TRMT2A–RNA intermediates and other material',
        K.MOLECULAR, state=molecular_class('trap'),
        chemical_state={
            'reaction_class': 'Covalent adduct at C6 of the incorporated fluorouridine base',
            'enzyme_provenance': 'Endogenous TRMT2A in the treated cells',
            'metabolic_substrate': '5FU-derived FUTP can enter nascent RNA',
        },
    )
    g.react('fu_exposure', 'Trap endogenous TRMT2A on fluorouridine-containing RNA',
            S.CROSS_LINKING, ((b.x, R.TEMPLATE),
                             b.stock('fu_reagent', 'Source 100 µM 5FU in the culture medium'),
                             b.cond('fu_conditions', 'Source 24 h exposure before cell harvest')),
            (adduct,), source='Published Introduction and Figure 1A; HEK293 FICC Supplementary Methods.')
    b.x = adduct
    b.op('lysis', 'Lyse treated cells and release the trapped complexes into the lysate',
         S.PERMEABILIZATION, inputs=(b.cond('lysis_buffer', 'Source Tris/NaCl/NP40/SDS/deoxycholate lysis buffer, 30 min at 4 °C'),),
         product='Cell lysate containing covalently trapped complexes and other cellular material',
         state=adduct.state)
    b.op('nuclease','Source2ulTurboDNase+2ulRNaseI1to200/37C3min/ice5min',S.DIGESTION,(b.cat('turbo_dnase','Actual2ulTurboDNaseAM2239'),b.cat('rnase_i','Actual2ulRNaseI1to200AM2295')));b.clean('clarify','Source13000rpm15min4Cinsolublematerialexcluded')
    lysate = b.x
    b.x = g.input('protein_g_beads', '100 µL source Protein G Dynabead stock', K.MOLECULAR)
    ab = g.input('anti_trmt2a', '5 µg source anti-TRMT2A antibody (OTI1C3)', K.MOLECULAR)
    b.clean('antibody_prewash', 'Wash the Protein G beads three times with 1 mL lysis buffer per wash')
    b.op('antibody_bind', 'Bind anti-TRMT2A to the prewashed Protein G beads', S.BINDING,
         ((ab, R.STRUCTURAL), b.cond('antibody_buffer', '0.5 mL lysis buffer, 30 min at 4 °C')),
         product='Antibody loading mixture with the source Protein G beads')
    loaded = g.product('prepared_antibody_beads', 'Washed Protein G–antibody beads', K.SELECTION)
    wash = g.product('antibody_wash', 'Antibody-loading wash fractions', K.WASTE)
    g.react('prepare_antibody_beads', 'Wash the antibody-loaded beads three times with lysis buffer',
            S.CLEANUP, ((b.x, R.TEMPLATE),
                        b.cond('antibody_postwash_condition', '1 mL lysis buffer per wash')),
            (loaded, wash))
    g.discard(wash, 'Actual wash fractions excluded before immunoprecipitation')
    b.x = lysate
    bound=g.product('ip_bound','ActualselectedTRMT2A-RNA/beadpreparation',K.MOLECULAR);sup=g.product('ip_supernatant','ActualexcludedIPsupernatant',K.WASTE);g.react('ip','SourceendogenousTRMT2AIP2h4Cgentlerotation',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(loaded,R.SELECTION)),(bound,sup));g.discard(sup,'ActualunboundIPfractionexcluded, nopurecapture/yieldclaim');b.x=bound;b.clean('ip_wash','Source5xlysisbuffer/2xPNKwash')
    acceptor = Scene()
    acceptor.strand('RNA end', [Segment('native RNA interval', '[RNA]', placeholder=True, inferred=True)],
                    mod3='OH', label='INFERRED — selected end class after PNK')
    acceptor.ligation_end('RNA end', 'native RNA interval', kind='single-strand',
                          owner='substrate', polarity='3-prime')
    b.op('pnk3','Source20ulPNKpH6.5noaddedATP37C20min',S.DEPHOSPHORYLATION,(b.cat('pnk3_enzyme','Actual.5ulT4PNK'),b.cond('pnk3_conditions','Actual4ul5xPNK6.5/.5ulRNaseinhibitor/15ulwater')),state=acceptor);b.clean('pnk3_wash','Source3xPNKwash')
    l3=oligo_input(b,'l3_adapter','l3')
    b.op('l3_ligation','Source5ul4xbuffer/1ulligase/.5ulinhibitor/1.5ul20uML3/4ulPEG400/16Covernight1100rpm',S.LIGATION,((l3,R.STRUCTURAL),b.cat('l3_ligase','ActualT4RNAligaseNEB, exactsubtypeunassigned'),b.cond('l3_conditions','Source4xbufferTris/Mg/DTT/PEG400; listed12ul, no furtherwateraddedinmodel')),geometry=AdapterLigationGeometry.known('single-strand',l3.state,b.x.state,statement='Sourceknown5App/3ddCL3localend; healedRNA3OHconditional, wholeRNA/adduct/sealedjunctionunassembled.'));b.clean('l3_wash','Source3xPNKwash')
    b.op('radio_pnk','SourcefreshPNK/gamma32PATP37C5min5endlabel',S.PHOSPHORYLATION,(b.cat('radio_pnk_enzyme','Actual1ulPNK'),b.stock('gamma_atp','Actual2ulgamma32P-ATPphosphatedonor'),b.cond('radio_conditions','Actual2ul10xPNKbuffer/15ulwater')));b.clean('radio_supernatant','Actualsupernatantremovedbeforeloadingbuffer')
    eluate = g.product('gel_input', 'Heat eluate containing labelled RNPs', K.MOLECULAR)
    beads = g.product('heat_residual_beads', 'Residual bead fraction', K.MOLECULAR)
    g.react('heat_elute', 'Heat-elute labelled protein–RNA complexes for gel loading',
            S.CLEANUP, ((b.x, R.TEMPLATE),
                        b.cond('heat_conditions', '20 µL 1× NuPAGE loading buffer, 70 °C for 5 min')),
            (eluate, beads))
    g.mark_terminal(Terminal(beads.id, Disposition.UNRESOLVED, 'Residual bead fate unassigned'))
    b.x = eluate
    gel_source = 'Published FICC-Seq Supplementary Methods, RNP electrophoresis and membrane transfer'
    b.op('rnp_electrophoresis', 'Resolve labelled RNPs in the Bis-Tris gel', S.GENERIC,
         inputs=(b.cond('gel_transfer_conditions', 'Source 4–12% Bis-Tris gel and MOPS running buffer'),),
         product='Resolved RNP bands with molecular composition unassigned', source=gel_source)
    membrane = b.stock('rnp_nitrocellulose', 'Nitrocellulose membrane used for wet transfer',
                       K.SELECTION, R.SELECTION, source=gel_source)
    b.op('gel_transfer', 'Transfer RNP bands to the nitrocellulose membrane', S.BINDING,
         inputs=(membrane,), product='Transferred RNPs on the membrane', source=gel_source)
    selected = g.product('membrane_slice', 'Excised endogenous TRMT2A RNP membrane region',
                         K.MOLECULAR)
    excluded = g.product('membrane_rest', 'Remaining membrane regions', K.MOLECULAR)
    g.react('membrane_select', 'Excise the source region located by film exposure', S.SPLIT,
            ((b.x, R.TEMPLATE),), (selected, excluded), source=gel_source)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             'The remaining membrane does not feed the selected library.'))
    g.declare_reviewed_scope(('rnp_electrophoresis', membrane[0].id), gel_source)
    b.x = selected
    b.op('pk_urea','Source200ugPK200ul37C20minthen200ul7Mureamix/further20min',S.DEPROTEINIZATION,(b.cat('pk','Actual200ugPK'),b.cond('pk_urea_conditions','SourceTris/NaCl/EDTA; secondadditiongives3.5Murea')),product='ReleasedRNA/adapter/peptideremnantclasses; completeadductproteolysis/yieldunassembled')
    b.clean('phenol','Source400ulsolution+400ulphenol/chloroform30C5min/spin; retainaqueousphase')
    b.clean('rna_precip','Source40ul3MNaOAc5.5/1mlEtOH/overnightminus20/pellet/wash/resuspend5ul',inputs=(b.stock('rna_glycoblue','Actual1ulGlycoBluecarrier'),))
    primer=oligo_input(b,'rt_primer','rt');nt=g.input('rt_dntp','Actual1uldNTPmixNEB',K.MOLECULAR)
    mix = g.product('rt_annealed_mixture', 'RNA, RT primer and dNTPs after source annealing',
                    K.MOLECULAR, state=rt_primer_reference(), inferred=True)
    g.react('rt_anneal', 'INFERRED local contact — anneal the source RT primer',
            S.HYBRIDIZATION, ((b.x, R.TEMPLATE), (primer, R.STRUCTURAL), (nt, R.STRUCTURAL)),
            (mix,))
    template=g.product('rt_template','Templatecomponentofsameannealedmixture',K.MOLECULAR);retained=g.product('rt_retained_primer','SameactualexternalRTprimercomponentalreadyannealed',K.OLIGO,state=oligo_scene('rt'),chemical_state={'source_ordering':SOURCE_ORDERS['rt'],'provenance':'sameexternalprimeralreadyadded, notnewstock'});retained_nt=g.product('rt_retained_nt','SameactualdNTPcomponentalreadyadded',K.MOLECULAR);g.react('rt_components','Same-tubecomponentbookkeeping,nophysicalsplitorfreshprimer/NTaddition',S.GENERIC,((mix,R.TEMPLATE),),(template,retained,retained_nt),changes_molecule=False);b.x=template
    b.op('rt','SourceSSII25C5min/42C20min/50C40min/80C5min',S.REVERSE_TRANSCRIPTION,inputs=((retained,R.STRUCTURAL),(retained_nt,R.STRUCTURAL),b.cat('ssii','Actual.5ulSuperscriptII'),b.cond('rt_conditions','Actual7ulwater/.5ulinhibitor/1ul.1MDTT/4ul5xbuffer')),product='SourceRT-truncatedcDNA/RNA/peptideremnantclasses; fulloccupiedprimingandproductjunctionunassembled')
    b.clean('cdna_precip','Source380ulwater/40ulNaOAc/1mlEtOH/overnightminus20/pellet/wash/resuspend6ul',inputs=(b.stock('cdna_glycoblue','Actual1ulGlycoBluecarrier'),))
    b.op('cdna_gel', 'Separate the recovered cDNA by denaturing gel electrophoresis',
         S.GENERIC, inputs=(b.cond('cdna_gel_conditions', 'Source denaturation at 70 °C, then 6% TBE-urea electrophoresis at 180 V for 40 minutes'),),
         product='Electrophoresed cDNA in the gel before physical band excision')
    b.aliquot('cdna_band','Actual70to150ntcDNAgelbandexcision','Actualselected70to150ntcDNAgelpiece','UnselectedcDNAgelbands/material; fateunassigned')
    b.clean('cdna_extract','Sourcegelcrush2h37C1100rpm/SpinXglasswoolflowthrough; literal400mlTE/executedvolumeunassigned')
    b.clean('size_precip','Source40ulNaOAc/1mlEtOH/overnightminus20/pellet/wash/resuspend6.5ul',inputs=(b.stock('size_glycogen','Actual1ulglycogencarrier'),))
    circle_source = 'Published FICC-seq Supplementary Methods, cDNA recovery, circularization and linearization'
    b.op('circle', 'Circularize gel-recovered single-stranded cDNA',
         kind=S.CIRCULARIZATION,
         inputs=(b.cat('circligase', 'Source CircLigase II'),
                 b.cond('circle_conditions', 'Source CircLigase buffer, MnCl₂ and incubation')),
         product='Circularization mixture with circular cDNA and possible open products',
         geometry=CircularizationGeometry.known(
             'single-strand intramolecular ligation',
             statement='The named CircLigase II step closes the source phosphorylated first strand. '
                       'The complete cDNA extent and closed-to-open distribution remain unassigned.'),
         source=circle_source)
    bam = oligo_input(b, 'bamhi_oligo', 'bamhi')
    b.op('bamhi_anneal', 'Anneal the source cut oligo across the BamHI site',
         kind=S.HYBRIDIZATION,
         inputs=((bam, R.STRUCTURAL),
                 b.cond('bamhi_anneal_conditions', 'Source annealing program in FastDigest buffer')),
         product='Circular cDNA mixture with representative local cut-oligo contact',
         state=local_bamhi_interface(), source=circle_source)
    b.op('bamhi_digest','Source2ulFastDigestBamHI37C30min',S.DIGESTION,(b.cat('bamhi','Actual2ulFastDigestBamHI'),),product='SourcelinearizedcDNA/unreacted/offproductclasses; fullcirclecut/retainedoligodistributionunassembled',state=linear_precursor())
    b.clean('linear_precip','Source350ulTE/40ulNaOAc/1mlEtOH/overnightminus20/pellet/wash/resuspend20ul',inputs=(b.stock('linear_glycoblue','Actual1ulGlycoBluecarrier'),))
    b.aliquot('pcr_input','Actual10of20ullinearizedcDNAforPCR','Actual10ulPCRtemplate','Actual10uluntransferredlinearizedcDNAstock')
    p5_scene = oligo_scene('p5')
    p5_construct = Construct(p5_scene.strands['oligo'].segs, name='Source P5 Solexa PCR primer')
    pf = g.input('p5', 'Source FICC P5 primer', K.OLIGO,
                 state=p5_scene, chemical_state=p5_construct)
    pr = oligo_input(b, 'p3', 'p3')
    master = g.input('accuprime_master', 'Actual AccuPrime SuperMix stock', K.MOLECULAR)
    enz = g.product('accuprime_enzyme', 'Polymerase from that SuperMix', K.CATALYST)
    dn = g.product('accuprime_nt', 'Nucleotides from that SuperMix', K.MOLECULAR)
    buf = g.product('accuprime_buffer', 'Buffer from that SuperMix', K.CONDITION)
    g.react('accuprime_components', 'Identify components of one AccuPrime SuperMix stock',
            S.GENERIC, ((master, R.TEMPLATE),), (enz, dn, buf), changes_molecule=False)
    pcr_geometry = library_pcr_geometry(b.x.state, p5_construct)
    p5_copy, = pcr_geometry.bindings()
    p5_window = Scene()
    p5_region = list(p5_copy.product())[:len(p5_construct.segments)]
    p5_window.strand('P5-bearing window', [*p5_region, role('Remaining library sequence')],
                     label='INFERRED — tracked P5-derived end of one library class')
    p5_window.note('P5-bearing window', 'The complete amplified duplex and P3-side geometry remain open.')
    b.op('pcr', 'Amplify the recovered linear cDNA with source P5 and P3 primers', S.PCR,
         geometry=pcr_geometry, state=p5_window,
         inputs=((pf, R.STRUCTURAL), (pr, R.STRUCTURAL), (enz, R.CATALYST),
                 (dn, R.STRUCTURAL), (buf, R.CONDITION),
                 b.cond('pcr_conditions', 'Source primer aliquots and water')),
         product='Amplified library and unresolved companion material')
    b.op('library_electrophoresis', 'Resolve amplified library products on the source gel', S.GENERIC,
         inputs=(b.cond('library_gel_conditions', 'Source 6% TBE polyacrylamide gel'),),
         product='Library and companion bands in the gel before staining', state=b.x.state)
    b.op('library_gel', 'Stain the resolved library products for band selection', S.BINDING,
         inputs=(b.stock('sybr', 'Source SYBR Green I stain'),),
         product='Stained gel before excision; dye carryover unassigned', state=b.x.state)
    g.declare_reviewed_scope(('library_electrophoresis',),
                             'Published FICC-Seq Supplementary Methods, library gel and recovery')
    b.aliquot('library_band','Actual150to200ntlibrarybandexcision','Actualselected150to200ntlibrarygelpiece','Unselectedlibrarygelbands/material; fateunassigned')
    b.clean('library_extract','Sourcegelcrush/SpinXglasswoolflowthrough; literal400mlTE2h37C/executedvolumeunassigned')
    b.clean('library_precip','Source40ulNaOAc/1mlEtOH/overnightminus20/pellet/wash/resuspend20ul',inputs=(b.stock('library_glycogen','Actual1ulglycogencarrier'),))
    b.aliquot('loading','ActualHiSeq4000loadingallocation; amountunassigned')
    lib=g.product('library','SourceFICCSeqDNAsequencinglibraryclass; wholemolecules/readlandingunassembled',K.LIBRARY,state=b.x.state);g.react('load','SourceHiSeq4000singleend50cycles',S.GENERIC,((b.x,R.TEMPLATE),),(lib,),changes_molecule=False);g.sequence(lib,SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1':50}, read_uses={'Read 1':'extract_then_include'},
        limitation='The published Supplementary Methods specify 50 single-end instrument cycles. iCount uses the inline random UMI to remove PCR duplicates and strips adapter and sample barcode sequences before mapping. Unique alignments support inferred crosslink positions and cluster counts. Exact sample code and primer landing remain unassigned.'))
    g.cover_source_item(SourceCoverage('catalytic_trap','modelled','fu_exposure'))
    g.cover_source_item(SourceCoverage('source_units','modelled','cdna_extract'))
    g.declare_reviewed_scope(REVIEWED_TRAP,'Published PMC6821191 main52/56/78 and SupplementaryMethods FICC opening: endogenous HEK293/5FU, actual prepared antibody bead capture, not mutant/UV/iCLIP comparison.')
    g.declare_reviewed_scope(REVIEWED_RNA,'Published SupplementaryMethods FICC: source PNK/ligation/radioactive donor, RNP membrane selection, proteolysis and recovered RNA; whole adducts/recovery unassembled.')
    g.declare_reviewed_scope(REVIEWED_DNA,'Published SupplementaryMethods FICC: five whole source oligos, RNA/primer/dNTP annealing, SSII, size selection/circle/BamHI, 10of20ul PCR, gel selection and actual HiSeq4000SE50 contribution. Literal400ml TE retained; actual extraction volume unassigned.')
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as ET
    c=Check();g=protocol_graph()
    c('AppadaptercontainsadditionalphysicalddC', ''.join(x.top for x in oligo_scene('l3').strands['oligo'].segs),L3+'C')
    c('RTpolymerretainsallsourceplaceholderandfixedbases',''.join(x.top for x in oligo_scene('rt').strands['oligo'].segs),SOURCE_ORDERS['rt'].split('/')[1])
    c('CanonicalP5stillwholepublishedbody',''.join(x.top for x in oligo_scene('p5').strands['oligo'].segs),SOURCE_ORDERS['p5'])
    c('CanonicalP7prefixretainswholecustomP3',''.join(x.top for x in oligo_scene('p3').strands['oligo'].segs),SOURCE_ORDERS['p3'])
    c('KnownBamHIlocalduplexactuallyconstructed',len(local_bamhi_interface().strands),2)
    c('ActualRNAenters65Cannealing',g.steps['rt_anneal'].inputs[0].material,'rna_precip_kept')
    c('RTusesproducedprimercomponentnotnewstock',g.steps['rt'].inputs[1].material,'rt_retained_primer')
    c('RTusesproducedNTcomponentnotnewstock',g.steps['rt'].inputs[2].material,'rt_retained_nt')
    c('RadioPNKphosphatedonorisstructural',g.steps['radio_pnk'].inputs[2].role,R.STRUCTURAL)
    c('PKprecedesureaextractionclass',g.steps['pk_urea'].kind,S.DEPROTEINIZATION)
    c('OnlyselectedcDNAbandentersextraction',g.steps['cdna_extract'].inputs[0].material,'cdna_band_selected')
    c('Onlyselectedlibrarybandentersextraction',g.steps['library_extract'].inputs[0].material,'library_band_selected')
    c('PCRtakesselected10ulof20stock',g.steps['pcr'].inputs[0].material,'pcr_input_selected')
    pcr_contact, = g.steps['pcr'].geometry.bindings()
    retained = g.materials['pcr_input_selected'].state
    c('Production P5 site reaches the incoming BamHI-cut terminus',
      pcr_contact.site()[1], len(Construct(retained.strands['dna'].segs)))
    c('Pooledloadingwhole-stockconsumptionavoided',g.steps['load'].inputs[0].material,'loading_selected')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkz658_supp_gkz658_supplemental_files_Supplementary_Methods.docx'
    if have(c,Source(p,'https://doi.org/10.1093/nar/gkz658')):
        with zipfile.ZipFile(p)as z:text=''.join(ET.fromstring(z.read('word/document.xml')).itertext())
        for name,raw in SOURCE_ORDERS.items():c('OriginalDOCXwholemodifiedordering '+name,raw in text,True)
        c('Literal400mlTEsourcewordingretained','400ml TE buffer' in text,True)
        c('SourceSE50','single end using 50 cycles' in text,True)
    c('Source-reviewed preparation satisfies normal public gate',g.publication_problems(),[])
    g.input('unreviewed_addition','Regression-only stock not in curated source inventory',K.CONDITION)
    c('New source input cannot auto-publish',any('unreviewed_addition' in x and 'source-inventory' in x for x in g.publication_problems()),True)
    c.report()

PAGE_FILE = 'ficc_seq.html'
def molecular_class(kind):
    if kind in {'circle','bamhi'}:
        parts=tuple([replace(x,inferred=True)for x in rt_parts()]+[
            role('copied RNA interval; RT endpoint and circle junction unassembled',inferred=True)])
        rows=list(closed_circle('INFERRED — intended circularized cDNA class',parts,
                   closure_label='INFERRED — 3′ cDNA to 5′ phosphorylated primer-derived end; occupied junction unassembled').rows())
        if kind=='bamhi':rows+=local_bamhi_interface().rows()
        return rows
    sc=Scene()
    if kind in {'input','trap','ligated','labelled','peptide','rt'}:
        parts=[role('native RNA sequence; cell-specific molecule unassembled'if kind=='input'else'TRMT2A-associated RNA fragment; native sequence / adduct site unassembled',inferred=True)]
        if kind not in {'input','trap'}:parts+=[Segment('ligated L3 body',L3,inferred=True),Segment('physical terminal ddC','C',inferred=True)]
        sc.strand('rna',parts,mod5='32P'if kind in {'labelled','peptide','rt'}else'',
                  mod3='ddC'if kind not in {'input','trap'}else'',label='INFERRED RNA class')
        sc.note('rna','Native RNA and endogenous TRMT2A in growing HEK293 cells; no stabilized adduct is assigned before 5FU exposure.'if kind=='input'else'Endogenous TRMT2A remains covalently trapped on incorporated fluorouridine.'if kind in {'trap','ligated','labelled'}else'Proteinase K leaves a peptide–RNA crosslink class; complete proteolysis and occupied remnants are not assigned.')
        if kind=='rt':
            sc.strand('cdna',[replace(x,inferred=True)for x in rt_parts()]+[role('reverse-complement RNA copy, endpoint near peptide adduct',inferred=True)],mod5='P',
                      label='INFERRED RT cDNA')
    elif kind=='linear':
        return linear_precursor().rows()
    else:
        sc.strand('dna',[Segment('P5 primer-derived boundary',SOURCE_ORDERS['p5'],inferred=True),
            role('retained cDNA interval; whole PCR/read geometry unassembled',inferred=True),
            Segment('opposite P3 primer-derived boundary',revcomp(SOURCE_ORDERS['p3']),inferred=True)],
            label='INFERRED PCR reference')
    return sc.rows()


def molecular_walkthrough(pcr_geometry):
    w=Workflow(MolecularState('INFERRED — native RNA before 5FU treatment',tuple(molecular_class('input'))),track_graph=False)
    def step(title,kind,note):w.react(title,molecular_class(kind),name=title,note=note)
    step('1 · Trap endogenous TRMT2A on fluorouridine-containing RNA','trap',
         'Selected HEK293 route: 100 µM 5-fluorouracil for 24 h. Cellular FUTP incorporation allows the methyltransferase to form a catalytic covalent intermediate and transfer methyl; normal enzyme release then fails. This is not UV crosslinking, a purified-enzyme addition or an engineered TRMT2A mutant recipe. Exact incorporated sites and trapping yield remain unassigned.')
    step('2 · Fragment RNA and immunocapture the covalent complexes','trap',
         'Lyse in 0.8 ml buffer at 4°C for 30 min. Treat with Turbo DNase and RNaseI (1:200) at 37°C for 3 min, then ice 5 min and clarify. Capture with 5 µg anti-TRMT2A on 100 µl ProteinG beads for 2 h at 4°C; wash in lysis and PNK buffers. Limited RNaseI digestion trims RNA; antibody capture is distinct from the covalent catalytic adduct.')
    step('3 · Dephosphorylate RNA 3′ ends; ligate preadenylated L3','ligated',
         'PNK in the source pH6.5 buffer, 37°C 20 min, then wash. Ligate L3 with T4 RNA ligase and PEG400 overnight at 16°C. The L3 donor has a 5′ adenylated phosphate and an additional physical 3′ ddC nucleotide. The intended RNA–L3 join is inferred in an unresolved occupied RNA context; full end conversion and ligation yield are not asserted. The source listed additions total 12 µl; no unlisted water is supplied.')
    step('4 · Radiolabel RNA 5′ ends and isolate the RNP membrane region','labelled',
         'Fresh PNK and gamma-32P-ATP, 37°C 5 min, then remove supernatant. Heat-elute in NuPAGE buffer at 70°C 5 min; resolve 4–12% Bis-Tris gel, transfer to nitrocellulose and locate/excise radioactive RNP regions. The phosphate labels guide physical selection; they are not molecular barcodes.')
    step('5 · Proteolyze the selected complexes and recover peptide-bearing RNA','peptide',
         'Proteinase K 200 µg in 200 µl, 37°C 20 min, then 200 µl 7 M urea mix and a further 20 min. Phenol/chloroform extraction, precipitation and water resuspension recover RNA. Protein degradation does not establish removal of the covalent peptide–RNA remnant that can stall RT.')
    step('6 · INFERRED — source primer adds split UMI and sample code during RT','rt',
         'Anneal the 5′-phosphorylated NN–XXXX–NNN RT primer with dNTPs at 65°C 5 min / ice 5 min. SuperScriptII programme: 25°C 5 min, 42°C 20 min, 50°C 40 min, 80°C 5 min. N2+N3 are five random deduplication bases; X4 is a fixed sample code, whose selected value remains unassigned. Catalytic-crosslink truncation is interpreted under the FICC-specific source analysis, not a universal UV-iCLIP offset.')
    step('7 · Select 70–150-nt cDNA and circularize with CircLigaseII','circle',
         'Precipitate cDNA and run 6% TBE-urea gel after 70°C denaturation; excise 70–150-nt cDNA and recover. CircLigaseII reaction: 8 µl total, 60°C 1 h. The circular reference class preserves primer feature identities and an unknown copied-RNA interval. The source gel extraction prints 400 ml TE while later collecting into 1.5-ml tubes; executed volume remains unresolved.')
    step('8 · Anneal the BamHI oligo to the known primer-derived window','bamhi',
         'Add 26 µl water, 3 µl FastDigest buffer and 1 µl 10 µM BamHI oligo; 95°C 2 min, then 70 steps cooling by 1°C. The separate cropped duplex is a local view of the same primer-derived site; it is not a second molecule added to the circle inventory. Its 23-bp core is computed, while the oligo AAAA tail is not forced to pair with incompatible flanks.')
    step('9 · BamHI linearization; recover and allocate half the stock to PCR','linear',
         'FastDigest BamHI 2 µl, 37°C 30 min, then source precipitation and resuspension in 20 µl. Select 10 µl for PCR and keep the remaining stock explicit. The cleavage product is represented as a class because whole occupied circle/cut products and remnant-oligo fates remain unassembled.')
    w.react('INFERRED — P5 contact on the retained linear cDNA', pcr_geometry.rows(),
            name='One primer bound to its supported incoming site', note=pcr_geometry.statement)
    step('10 · P5/P3 PCR and final library-band selection', 'library',
         '40 µl Accuprime PCR, 25 cycles after 94°C 2 min: 94°C 15 s / 65°C 30 s / 68°C 30 s, then 68°C 3 min. Use the exact source P5 and custom P3 orders shown below. Select the 150–200-nt final library on 6% TBE gel; source again prints 400 ml TE for extraction, left unresolved. The boundary diagram does not establish a complete primer-landing or read-cycle map.')
    step('11 · Sequence single-end 50 cycles on HiSeq4000','library',
         'Recovered library is physically allocated for sequencing. Source UMI deduplication and four-base sample demultiplexing are computational interpretations, not further wet-lab ligations or physical molecule removal. Exact identifier cycle spans and selected sample code remain unassigned without a complete assembled read geometry.')
    return w


def render_page():
    from page import head,info
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection,PlanLimitationSection
    g=protocol_graph().require_publishable()
    parts=[head('FICC-Seq'),'<div class="wrap" data-protocol-complete="true"><h1>FICC-Seq</h1>',
      '<p>Fluorouracil-induced catalytic crosslinking captures RNA substrates of endogenous TRMT2A. Metabolically incorporated fluorouridine traps the enzyme–RNA catalytic intermediate; reverse transcription can stop at the recovered peptide–RNA crosslink.</p>',
      info('Source: <a href="https://doi.org/10.1093/nar/gkz658">FICC-Seq: a method for enzyme-specified profiling of methyl-5-uridine in cellular RNA</a>, published article and Supplementary Methods. This schematic selects endogenous TRMT2A in HEK293 cells treated with 100 µM 5-fluorouracil for 24 hours. HAP1, mutant miCLIP, UV-iCLIP and LC–MS comparisons are separate branches; their recipes are not substituted here.'),
      '<h2>Source volume ambiguity</h2>',info('The Supplementary Methods print “400ml TE buffer” twice: after the 70–150-nt cDNA gel and after the final 150–200-nt library gel. Each extraction subsequently collects flow-through into a 1.5-ml tube. The model preserves 400 ml as printed and leaves the executed volume unresolved; it does not silently replace it with 400 µl. The listed ligation additions total 12 µl, with no extra water invented.'),
      '<h2>Step by step</h2><p>INFERRED — the molecular classes below explain changes in RNA association, terminal handles, cDNA topology and primer-derived features. Exact occupied RNA/adduct/ligation/circle products remain unassembled. Literal source oligos and checked local pairing are shown separately below.</p>',
      workflow_panel(molecular_walkthrough(g.steps['pcr'].geometry),caption='Endogenous TRMT2A catalytic trapping through cDNA circularization, BamHI opening and library PCR'),
      AnnotationSlot.AFTER_WORKFLOW,
      '<h2>Known oligos and identifiers</h2><p>The preadenylated L3 adapter ends in an additional physical ddC nucleotide. The 5′-phosphorylated RT primer carries a split five-base UMI (N2 + N3) and a fixed four-base sample code (X4). The actual sample-code value is unassigned. The BamHI oligo pairs with a known local RT-derived window; a complete occupied circle is not inferred.</p>']
    for name,caption in [('l3','Source L3 adapter: 5′ adenylation and terminal physical ddC.'),('rt','Source RT primer: N2–X4–N3 identifier arrangement and 5′ phosphate.'),('bamhi','Source BamHI annealing oligo; its terminal AAAA is retained.'),('p5','Source P5 amplification primer.'),('p3','Source custom P3 amplification primer.')]:
        parts.append(panel(oligo_scene(name).rows(),caption=caption))
    parts += [panel(rt_primer_reference().rows(), caption='INFERRED — contiguous local RT primer pairing on L3.'),
      panel(local_bamhi_interface().rows(),caption='Known local 23-bp BamHI-oligo pairing; whole circle, remote flanks and occupied products remain unassembled.'),
      '<h2>Preparation and reads</h2><p>Trim lysate RNA and capture endogenous TRMT2A complexes on antibody beads. Dephosphorylate RNA 3′ ends, ligate L3 and radiolabel 5′ ends with fresh PNK and gamma-32P-ATP. Resolve the complexes, transfer to nitrocellulose and excise the radioactive region. Proteolyze, recover RNA and reverse transcribe with the source primer. Select 70–150-nt cDNA, circularize, anneal the BamHI oligo and linearize. Use 10 µl of the 20-µl stock for PCR, select the 150–200-nt library band and allocate material for sequencing.</p>',
      info('Intracellular 5FU metabolism, adduct occupancy, peptide remnants, complete RNA/cDNA/circle structures, ligation junctions, yields and primer landing remain unresolved. The local duplex checks complementarity only. The source library is sequenced single-end for 50 cycles on HiSeq 4000; exact identifier cycle spans and read orientation are not computed from a complete construct. Computational duplicate removal does not physically purify the preparation.'),PlanLimitationSection('library'),
      '<details><summary>Full preparation and chemistry warnings</summary>',WorkflowSection('Published endogenous TRMT2A preparation'),'</details>',
      '<p><a href="01_ficc-seq.html">Source notes and model limits</a></p></div>']
    return assemble_page(g,parts)
if __name__=='__main__':selftest()
