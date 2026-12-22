"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition,AnnotationSlot,DetailView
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
def rt_footprint():
    return next(
        RT_FIXED[-width:] for width in range(len(RT_FIXED), 0, -1)
        if L3.endswith(revcomp(RT_FIXED[-width:]))
    )


def copied_cdna_tail():
    upstream = L3[:-len(rt_footprint())]
    return (Segment("Copied upstream L3", revcomp(upstream), inferred=True),
            role("Copied RNA to the RT stop", inferred=True))


def linear_reference():
    cut = RT_FIXED.index("GGATCC") + 1
    return [
        Segment("post-cut RT primer region", RT_FIXED[cut:], inferred=True),
        *copied_cdna_tail(),
        *rt_parts()[:3],
        Segment("pre-cut RT primer region", RT_FIXED[:cut], inferred=True),
    ]


def rt_product():
    sc = Scene()
    sc.strand('cdna', (*rt_parts(), *copied_cdna_tail()), mod5='P',
              label='Inferred cDNA from the source RT primer and L3 adapter')
    return sc


def linear_precursor():
    scene = Scene()
    scene.strand("dna", linear_reference(), label="INFERRED linear cDNA")
    return scene


def library_pcr_geometry(template, primer):
    cut = RT_FIXED.index("GGATCC") + 1
    return StrandPCRGeometry(
        template, (PCRStrandContact("dna", "p5", primer, cut),),
        "The printed P5 suffix is complementary to the pre-cut RT interval on "
        "the retained, linearized source strand. The copied L3 interval then "
        "supplies the conditional P3 site on the P5 daughter.",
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
    footprint = rt_footprint()
    site = Segment('L3 terminal pairing interval', revcomp(footprint), inferred=True)
    s = Scene()
    s.strand('adapter-ligated RNA', [
        role('Recovered RNA interval', inferred=True),
        Segment('Upstream L3 sequence', L3[:-len(footprint)], inferred=True),
        site,
        Segment('Physical terminal ddC', 'C', inferred=True),
    ], mod3='ddC')
    body = RT_FIXED[:-len(footprint)]
    read1 = revcomp(TRUSEQ_READ1[-18:])
    assert body.startswith(read1)
    unpaired = (*rt_parts()[:3],
                Segment('RT primer Read 1-site complement (unpaired)', read1, inferred=True),
                Segment('RT primer BamHI-site 5′ part (unpaired)', body[len(read1):], inferred=True))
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
        K.MOLECULAR, state=trapped_rna_class(),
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
    template = g.product('rt_template', 'Template component of the same annealed mixture',
                         K.MOLECULAR, state=mix.state, inferred=True)
    retained = g.product('rt_retained_primer', 'The RT primer already annealed in the same tube',
                         K.OLIGO, state=oligo_scene('rt'),
                         chemical_state={'source_ordering': SOURCE_ORDERS['rt'],
                                         'provenance': 'The primer already added during annealing'})
    retained_nt = g.product('rt_retained_nt', 'dNTPs already added to the same tube', K.MOLECULAR)
    g.react('rt_components', 'Track the template, primer and dNTPs in one tube', S.GENERIC,
            ((mix, R.TEMPLATE),), (template, retained, retained_nt), changes_molecule=False)
    b.x = template
    b.op('rt','SourceSSII25C5min/42C20min/50C40min/80C5min',S.REVERSE_TRANSCRIPTION,inputs=((retained,R.STRUCTURAL),(retained_nt,R.STRUCTURAL),b.cat('ssii','Actual.5ulSuperscriptII'),b.cond('rt_conditions','Actual7ulwater/.5ulinhibitor/1ul.1MDTT/4ul5xbuffer')),product='Source RT-truncated cDNA and companion material; selected cDNA shown',
         state=rt_product())
    b.clean('cdna_precip','Source380ulwater/40ulNaOAc/1mlEtOH/overnightminus20/pellet/wash/resuspend6ul',inputs=(b.stock('cdna_glycoblue','Actual1ulGlycoBluecarrier'),))
    b.op('cdna_gel', 'Separate the recovered cDNA by denaturing gel electrophoresis',
         S.GENERIC, inputs=(b.cond('cdna_gel_conditions', 'Source denaturation at 70 °C, then 6% TBE-urea electrophoresis at 180 V for 40 minutes'),),
         product='Electrophoresed cDNA in the gel before physical band excision', state=b.x.state)
    b.aliquot('cdna_band','Actual70to150ntcDNAgelbandexcision','Actualselected70to150ntcDNAgelpiece','UnselectedcDNAgelbands/material; fateunassigned')
    b.clean('cdna_extract','Sourcegelcrush2h37C1100rpm/SpinXglasswoolflowthrough; literal400mlTE/executedvolumeunassigned')
    b.clean('size_precip','Source40ulNaOAc/1mlEtOH/overnightminus20/pellet/wash/resuspend6.5ul',inputs=(b.stock('size_glycogen','Actual1ulglycogencarrier'),))
    circle_source = 'Published FICC-seq Supplementary Methods, cDNA recovery, circularization and linearization'
    b.op('circle', 'Circularize gel-recovered single-stranded cDNA',
         kind=S.CIRCULARIZATION,
         inputs=(b.cat('circligase', 'Source CircLigase II'),
                 b.cond('circle_conditions', 'Source CircLigase buffer, MnCl₂ and incubation')),
         product='Circularization mixture with circular cDNA and possible open products',
         state=closed_circle('Inferred circular cDNA', (*rt_parts(), *copied_cdna_tail()),
                             closure_label='Inferred 3′ cDNA-to-5′ RT primer bond'),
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
    p3_construct = Construct(oligo_scene('p3').strands['oligo'].segs,
                             name='Source P3 Solexa PCR primer')
    p3_copy = PrimerExtension(
        p5_copy.product('Inferred P5 daughter'), p3_construct, len(L3),
        'P3 binds the reconstructed L3 sequence on the P5 daughter. The short '
        'BamHI-side flank extends beyond that footprint and is outside the product.',
    )
    final_copy = PrimerExtension(
        p3_copy.product('Inferred P3 daughter'), p5_construct, len(TRUSEQ_READ1),
        'The reciprocal P5 extension installs both published PCR primer tails.',
    ).product()
    names = ("P5 outer arm", "Read 1 priming arm", "UMI part 1 in Read 1",
             "Inline sample code", "UMI part 2 in Read 1", "Crosslink-derived insert",
             "L3-derived P3 priming arm", "P3 outer arm complement")
    final_library = Construct(
        tuple(replace(part, name=name) for name, part in zip(names, final_copy, strict=True)),
        name="Inferred full FICC-Seq library",
    )
    final_state = Scene.duplex(
        final_library.segments, label=final_library.name,
        unpaired=tuple(part.name + "'" for part in final_library if part.is_role_token()),
    )
    b.op('pcr', 'Amplify the recovered linear cDNA with source P5 and P3 primers', S.PCR,
         geometry=pcr_geometry, state=final_state,
         inputs=((pf, R.STRUCTURAL), (pr, R.STRUCTURAL), (enz, R.CATALYST),
                 (dn, R.STRUCTURAL), (buf, R.CONDITION),
                 b.cond('pcr_conditions', 'Source primer aliquots and water')),
         product='Amplified library and unresolved companion material')
    g.annotate(DetailView('pcr', 'Inferred P3 contact on the P5 daughter',
                          p3_copy.statement, state=p3_copy.rows()))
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
    lib=g.product('library','Selected FICC-Seq library at submission',K.LIBRARY,state=b.x.state);g.react('load','SourceHiSeq4000singleend50cycles',S.GENERIC,((b.x,R.TEMPLATE),),(lib,),changes_molecule=False);g.sequence(lib,SequencingPlan(
        library=final_library,
        primers=(sp.SeqPrimer("Read 1", "Compatible P5-side Read 1 contact", TRUSEQ_READ1),),
        acquired_roles=('Read 1',), read_lengths={'Read 1':50}, read_uses={'Read 1':'extract_then_include'},
        limitation='The published Supplementary Methods specify 50 single-end instrument cycles. iCount uses the inline random UMI to remove PCR duplicates and strips adapter and sample barcode sequences before mapping. Unique alignments support inferred crosslink positions and cluster counts. The P5-side contact follows from the printed PCR primer and is drawn as the standard Illumina TruSeq Read 1 primer (inferred; the Supplementary Methods do not name the loaded sequencing primer). The paper and Supplementary Methods print the 4-nt sample code only as XXXX, not the per-sample sequences.'))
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
    plan = g.sequencing['library']
    c('The source P3 3′ end matches the full L3 footprint on the P5 daughter',
      pcr_contact.product().segments[-2].top + pcr_contact.product().segments[-1].top[:-4], L3)
    c('Both outer PCR ends persist through gel recovery and loading',
      (plan.library.segments[0].top, plan.library.segments[-1].top),
      (P5, revcomp(P7)))
    c('The inferred Read 1 contact enters the reversed inline tag',
      sp.locate(plan.library, plan.primers[0]).reads_from, 'UMI part 1 in Read 1')
    tag = plan.library.segments[2:5]
    c('Reversed Read 1 tag has the source 3 + 4 + 2 layout',
      (tuple(len(part) for part in tag), tuple(part.feature.role for part in tag)),
      ((3, 4, 2), ('umi', 'sample_index', 'umi')))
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
def trapped_rna_class():
    scene = Scene()
    scene.strand('rna', [role('TRMT2A-associated RNA fragment', inferred=True)],
                 label='Inferred RNA class')
    scene.note('rna', 'Endogenous TRMT2A remains covalently trapped on incorporated fluorouridine.')
    return scene


def render_page():
    from page import head, info
    from chemdraw import panel, protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    parts = [
        head('FICC-Seq'), '<div class="wrap" data-protocol-complete="true"><h1>FICC-Seq</h1>',
        info('Source: <a href="https://doi.org/10.1093/nar/gkz658">FICC-Seq published article and '
             'Supplementary Methods</a>. Selected endogenous TRMT2A in HEK293 cells. The mutant, '
             'UV-iCLIP and LC–MS comparisons remain separate.'),
        '<p>The supplementary extraction volume is inconsistent with its collection tube. '
        'The model leaves the executed volume open.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>Fluorouridine incorporation traps endogenous TRMT2A before RNA recovery. '
        'The RT primer on the recovered L3-tagged RNA supplies the identifiers, and the '
        'crosslink can stop copying. Closing the cDNA and reopening it at the local '
        'BamHI site prepares the PCR template.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("rt_annealed_mixture", "rna_precip_kept"),
                                          ("library", "rt_template"))),
        SequencingReadout(
            "library", caption="Inferred full library from the published FICC-Seq oligos.",
            note="The compatible P5-side Read 1 contact enters the UMI and sample code "
                 "before the crosslink-derived cDNA. Cycle positions follow the modelled "
                 "primer contact. The source does not identify the loaded sequencing primer.",
            reads=(SourceRead("Read 1", 50, "Inline split UMI and sample code, followed by "
                              "crosslink-derived cDNA", "extract_then_include"),),
        ),
        '<details><summary>Supporting molecular views and oligo orders</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<p>The Supplementary Methods print 400 ml TE in both gel extractions and '
        'subsequent collection in a 1.5-ml tube. The executed volume remains unassigned.</p>',
    ]
    for name in ('l3', 'rt', 'bamhi', 'p5', 'p3'):
        parts.append(panel(oligo_scene(name).rows(), caption=f"Source {name.upper()} oligo"))
    parts.extend((
        panel(rt_primer_reference().rows(), caption='INFERRED — contiguous local RT primer pairing on L3.'),
        panel(local_bamhi_interface().rows(), caption='Known local 23-bp pairing to the BamHI oligo.'),
        '</details>',
        '<p><a href="01_ficc-seq.html">Source notes and model limits</a></p></div>',
    ))
    return assemble_page(graph, parts)

if __name__=='__main__':selftest()
