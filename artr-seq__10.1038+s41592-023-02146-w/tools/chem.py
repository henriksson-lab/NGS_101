"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_model import role
from dataclasses import replace
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',*,state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,inputs=(),*,state=None):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR,state=self.x.state)
        r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r),changes_molecule=False)
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y




from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from illumina import NEBNEXT_UNIVERSAL_PRIMER, TRUSEQ_READ1,TRUSEQ_READ2
AUTHORITY='PublishedPMC10864177 Strategy/Methods186–246/ExtendedData1selectedRTaseandbiotinNTcontext pluspublishedSI1MOESM1actualTables1–3p3. Standard40kHepG2PTBP1branch; noTn5/CLIP/lowinput/tissue/controlrecipeinheritance. Twooriginals; partialnotabsenceaudit.'
RT_ARM=TRUSEQ_READ2[-21:];ADAPTER_FIXED=revcomp(TRUSEQ_READ1[-18:])+'GT'
def vendor_pcr_extensions(native_precursor):
    """Check the named E7335S example on the carried library substrate."""
    strand = native_precursor.strands["cDNA"]
    precursor = Construct(strand.segs, name="Recovered adapter-ligated ARTR cDNA")
    forward = Construct([Segment('Universal PCR Primer', NEBNEXT_UNIVERSAL_PRIMER)],
                        name='E7335S universal forward primer')
    width = max(n for n in range(1, len(ADAPTER_FIXED) + 1)
                if revcomp(NEBNEXT_UNIVERSAL_PRIMER[-n:]) in ADAPTER_FIXED)
    first = PrimerExtension(precursor, forward, width,
                            'The universal primer pairs with the written cDNA adapter.',
                            template_mod3=strand.mod3)
    reverse = Construct([Segment('i7 PCR primer contact arm', TRUSEQ_READ2)],
                        name='E7335S reverse-primer arm')
    second = PrimerExtension(first.product(), reverse, len(RT_ARM),
                             'A first copy through the RT primer exposes the i7 primer contact.')
    return first, second


SOURCE_ORDERS={'rt':'AGACGTGTGCTCTTCCGATCTNNNNNNNNNN','adapter':'5′Phos-NNNNNNNNAGATCGGAAGAGCGTCGTGT-3′SpC3'}
NT_COMPOSITION=(('biotin_dutp','.05mMbiotin-16-dUTP; DNAdeoxyuridinenucleotide, notRNAUTP'),('biotin_dctp','.05mMbiotin-16-dCTP'),('dttp','.05mMdTTP'),('dctp','.05mMdCTP'),('datp','.1mMdATP'),('dgtp','.1mMdGTP'))
# Curator-written inventory checked against the published standard ARTR Methods.
# These literals do not grow automatically when a graph input or operation is added.
REVIEWED_PREPARATION = '''source pfa fix_condition glycine_reagent glycine_conditions
fix_wash_condition triton permeabilization_wash_condition blocking_buffer primary_ab
primary_wash_condition secondary_ab secondary_wash_condition fusion_stock fusion_wash_condition
fix glycine fix_wash permeabilize permeabilization_wash block primary primary_wash
secondary secondary_wash localize_rt fusion_wash localized_components'''.split()
REVIEWED_COPY_CAPTURE = '''rt_primer rt_biotin_dutp rt_biotin_dctp rt_dttp rt_dctp rt_datp
rt_dgtp rt_inhibitor rt_mix_buffer rt_stop_conditions imaging_antibody hoechst
imaging_conditions proteinase_k pk_conditions phenol_condition nucleic_precip_condition
rnase_h rnase_at1 rna_digest_buffer c1_stock bead_bsa bead_salmon_dna bead_yeast_trna
prepare_rt_mix rt_mix_components rt rt_stop imaging pk phenol nucleic_precip
rna_digest preblock_conditions preblock_c1 c1_allocate capture'''.split()
REVIEWED_LIBRARY = '''cdna_adapter rnl1 ligation_atp ligation_conditions release_conditions
cdna_precip_condition pcr_master pcr_primer_inventory pcr_conditions gel_conditions
gel_supplies adapter_ligate release cdna_precip pcr_components pcr_primer_components pcr
library_band gel_recovery loading load library'''.split()
def oligo_scene(name):
    s=Scene()
    if name=='rt':s.strand('oligo',[Segment('source_RT_handle',RT_ARM),Segment('random_priming_N10','N'*10,note='Source10ntrandompriming; notassignedUMI/cellbarcode')])
    else:
        s.strand('oligo',[Segment('adapter_UMI','N'*8,feature=feature('artr.molecule','umi','random',note='Mainprimarydata-processing8ntUMIdeduplication; notRTN10randomprimer')),Segment('source_adapter_fixed',ADAPTER_FIXED)],mod5='P',mod3='SpC3');s.ligation_end('oligo','adapter_UMI',kind='single-strand',polarity='5-prime',owner='adapter',text='KnownsourcecDNAadapter5P/N8donor; SpC3isnonnucleotide3block. WholeoccupiedcDNA/sealedjunctionunassembled.')
    return s

def antibody_stock(b,key,label):
    return b.stock(key,label+' inactualblockingbuffer1mgmlBSA/.2UulRNaseOUT; volumeunassigned',chemical_state={'actual_molecular_components':['Sourceantibodyprotein','SourceBSAcarrier1mgml','SourceRNaseOUTprotein.2Uul'],'packaging':'Actualsourcepreparedantibodydilution; notfreshfreeBSAaddedtwice'})

def protocol_graph():
    b=B('ARTR-seq selectedstandardHepG2/PTBP1 antibody-directedin-situRT preparation',AUTHORITY,'Actualsource40kHepG2cells/standardPTBP1preparation; upstreamcultureunassembled',K.BIOLOGICAL);g=b.g
    g.add_source_item(SourceItem('proximity_scope','MainStrategy/ResultsARTRusesantibodylocalizedpAGRTtoidentifydirectorpotentiallynearbyindirectRNA.','NotallreadsprovedirectcovalentRBPcontacts. NoUV/IP/RTandTagoligodT/Tn5constructororinputcontrolperfectspecificityinferred.'))
    g.add_source_item(SourceItem('identifier_scope','MainstandardRTprimerhasN10randompriming; cDNAadapterN8isUMIperprimarydataprocessing.','Optionaltissue/lowinputRTprimeradds8ntsamplebarcode; notinheritedasbaselinecellbarcode/UMI. SI1qPCRprimers/siRNAsnotlibraryPCRprimers.'))
    b.op('fix', 'Fix the cells and associated RNP population', S.CROSS_LINKING,
         inputs=(b.stock('pfa', 'Source 1.5% paraformaldehyde'),
                 b.cond('fix_condition', 'Published 10-minute room-temperature fixation')),
         product='Fixed cell and RNP populations; occupied crosslinks unresolved')
    b.op('glycine','Source125mMglycine5minRT',S.QUENCHING,(b.stock('glycine_reagent','Actualglycinequenchchemicalcontribution'),b.cond('glycine_conditions','Actualsource125mM/5minRT')));b.clean('fix_wash','Source2xDPBS3minRT')
    b.op('permeabilize','Source.5percentTritonDPBSice10min',S.PERMEABILIZATION,(b.cond('triton','Actualsourcepermeabilizationbuffer'),));b.clean('permeabilization_wash','Source2xDPBS3minRT')
    b.op('block','Block nonspecific binding sites for 30 minutes at room temperature',S.BINDING,inputs=(b.stock('blocking_buffer','Actual1mgmlBSA/.2UulRNaseOUTinDPBSblockingbuffer',chemical_state={'source_molecular_carrier':'BSAprotein1mgml','source_inhibitor':'RNaseOUTprotein.2Uul'}),))
    b.op('primary','Incubate the fixed PTBP1 sample with primary antibody for one hour at room temperature',S.BINDING,inputs=(antibody_stock(b,'primary_ab','ActualPTBP1primaryantibodydilution; executedratioaslocallyguidedorfallback, notassumedalways1to200'),));b.clean('primary_wash','Source3xDPBS3minRTafterprimarystain')
    b.op('secondary','Incubate with the fluorescent secondary antibody for 30 minutes at room temperature',S.BINDING,inputs=(antibody_stock(b,'secondary_ab','Actualfluorophore-labeledsecondaryantibody1to500'),));b.clean('secondary_wash','Source3xDPBS3minRTaftersecondarystain')
    localization_source = 'Published ARTR-seq Methods and Extended Data Fig. 1a'
    fusion = b.stock('fusion_stock', '10 nM prepared pAG-RTase fusion in blocking buffer',
                     chemical_state={'enzyme_provenance': 'Published purified fusion stock',
                                     'source_molecular_carrier': 'BSA and RNaseOUT in the blocking buffer'})
    incubation = b.cond('fusion_binding_condition', '30 min at room temperature')
    b.op('localize_rt', 'Bind pAG-RTase to antibody-associated complexes', S.BINDING,
         inputs=(fusion, incubation), source=localization_source,
         product='Fixed-cell preparation with antibody-bound and unbound pAG-RTase classes')
    g.declare_reviewed_scope(('fusion_binding_condition',), localization_source)
    b.clean('fusion_wash', 'Wash three times with DPBS after pAG-RTase binding')
    template=g.product('localized_cell_template','Templatecomponentofactualwashedcells/RNA/antibodycomplexes',K.MOLECULAR);retained=g.product('retained_pag_rtase','SameactualpAGRTasealreadylocalized/washed, amountretainedunassigned',K.CATALYST,chemical_state={'provenance':'Producedcomponentofwashedlocalize_rtpreparation, notfreshRTenzymeaddition','occupied_antibody_linkage':'Unassembledsourceproximitytargetingcomplex'})
    g.react('localized_components','Same-cellcomponentbookkeeping, nophysicalRTaseisolationordissociation',S.GENERIC,((b.x,R.TEMPLATE),),(template,retained),changes_molecule=False);b.x=template
    primer=g.input('rt_primer','Actual2uMadapterN10RTprimer',K.OLIGO,state=oligo_scene('rt'),chemical_state={'source_ordering':SOURCE_ORDERS['rt'],'N10meaning':'Randomprimingsequence, notUMI'})
    nt_inputs=[]
    for key,label in NT_COMPOSITION:nt_inputs.append(b.stock('rt_'+key,'Actualsource '+label))
    rnaseout=g.input('rt_inhibitor','ActualRTmixtureRNaseOUT 1Uul',K.MOLECULAR);master=g.product('prepared_rt_mix','ActualRTmixturepreparedin 50ulbuffer; finalvolumeconvention/stockvolumesunassigned',K.MOLECULAR)
    g.react('prepare_rt_mix','SourceRTmixturepreparedin 50ulbufferbeforeadditiontocells',S.GENERIC,((primer,R.TEMPLATE),)+tuple(nt_inputs)+((rnaseout,R.STRUCTURAL),b.cond('rt_mix_buffer','Source50ulDPBSbuffer+3mMMg; exactfinalvolumeconventionunassigned')),(master,),changes_molecule=False)
    rp=g.product('retained_rt_primer','SameactualN10primercomponentofpreparedRTmix',K.OLIGO,state=oligo_scene('rt'),chemical_state={'source_ordering':SOURCE_ORDERS['rt'],'N10meaning':'RandomprimingnotUMI'});nt=g.product('rt_mix_nt','SameactualsixnucleotideclassesofRTmix',K.MOLECULAR,chemical_state={'source_nucleotides':dict(NT_COMPOSITION),'scope':'Biotin-dU/dCchemicalclasses, notallRNAorallDNAresiduesmodified'});other=g.product('rt_mix_other','OtheractualRTmixRNaseOUT/DPBS/Mgcomponents',K.MOLECULAR)
    g.react('rt_mix_components','Sameactualpreparedmixcomponents, nofreshduplicateprimer/NTadditions',S.GENERIC,((master,R.TEMPLATE),),(rp,nt,other),changes_molecule=False)
    rt=g.product('rt_product','Sourcebiotin-bearingcDNA/RNAhybridclassesinsidefixedcells',K.MOLECULAR,chemical_state={'polymer_class':'SourceDNAcontainsbiotin-16-deoxyuridineandbiotin-16-dCsubsetalongwithregulardeoxynucleotides','chemical_vs_readout':'DeoxyuridineisnotRNAuridine; exactpositionsandpostPCRbase/strandcopiesunassembled','primer':'ActualexternalN10randompriming, sourceN10notUMI'})
    g.react('rt','Sourcein-situRT37C30min',S.REVERSE_TRANSCRIPTION,((b.x,R.TEMPLATE),(retained,R.CATALYST),(rp,R.STRUCTURAL),(nt,R.STRUCTURAL),(other,R.STRUCTURAL)),(rt,));b.x=rt
    b.op('rt_stop','Source20mMEDTA/10mMEGTA3minRT',S.QUENCHING,(b.cond('rt_stop_conditions','Actualsourcechelationstop'),))
    imaged = g.product('imaging_product', 'Imaged cells retained for nucleic acid recovery',
                       K.MOLECULAR)
    fluorescence = g.product('fluorescence_profile', 'Confocal images and ImageJ line profiles', K.QC)
    g.react('imaging', 'Stain and image the same cells before nucleic acid recovery', S.GENERIC,
            ((b.x, R.TEMPLATE),
             b.stock('imaging_antibody', 'Anti-biotin BK-1/39–Alexa Fluor 488, 1:200'),
             b.stock('hoechst', 'Hoechst 33342 nuclear stain, 1 µg/mL'),
             b.cond('imaging_conditions', 'Antibody for 1 h at room temperature, then Hoechst for 15 min. '
                    'Leica SP8 confocal microscopy and ImageJ line analysis.')),
            (imaged, fluorescence), changes_molecule=False)
    g.mark_terminal(Terminal(fluorescence.id, Disposition.QC,
                             'Published fluorescence observation and quantification.'))
    b.x = imaged
    b.op('pk','Source1mgmlPK37C2h',S.DEPROTEINIZATION,(b.cat('proteinase_k','ActualsourcePK1mgml'),b.cond('pk_conditions','Actualsource37C2h')))
    b.clean('phenol','Sourcephenol-chloroformpH8nucleicacidrecovery');b.clean('nucleic_precip','Sourceethanolconcentration; formulation/volumesunassigned')
    b.op('rna_digest','SourceRNaseH/RNaseAT1in 50ul37C1h',S.DIGESTION,(b.cat('rnase_h','ActualRNaseHsource.2Uulwording'),b.cat('rnase_at1','Actual1to20RNaseA/T1'),b.cond('rna_digest_buffer','Source50mMTris7.5/75mMKCl/10mMMg/10mMDTT')),product='SourcecDNApreparationafterRNAdigestion; completeRNAremoval/biotinoccupancyunassembled')
    raw = g.input('c1_stock', 'Streptavidin C1 bead stock for preblocking', K.MOLECULAR)
    blocked = g.product('preblocked_c1', 'Bead and blocker mixture before aliquoting; '
                        'surface occupancy and unbound blocker amounts unassigned', K.MOLECULAR)
    g.react('preblock_c1', 'Incubate C1 beads with BSA, salmon sperm DNA and yeast tRNA',
            S.BINDING, ((raw, R.TEMPLATE),
                        b.stock('bead_bsa', '1 µg/µL UltraPure BSA'),
                        b.stock('bead_salmon_dna', '1 µg/µL UltraPure salmon sperm DNA'),
                        b.stock('bead_yeast_trna', '1 µg/µL yeast tRNA'),
                        b.cond('preblock_conditions', '30 min at room temperature')),
            (blocked,))
    portion=g.product('c1_ten_ul','Actual10ulpreblockedC1portionforenrichment',K.SELECTION);rest=g.product('c1_untransferred','AnyuntransferredpreblockedC1preparation; amountmayzero/unassigned',K.MOLECULAR);g.react('c1_allocate','Actual10ulpreblockedbeadallocation',S.SPLIT,((blocked,R.TEMPLATE),),(portion,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Preblockedstockremainderamount/fateunassigned'))
    cdna_parts = [
        Segment('RT primer handle', RT_ARM),
        Segment('random priming N10', 'N' * 10),
        role('RNA-derived DNA copy; biotin positions open', inferred=True),
    ]
    acceptor = Scene()
    acceptor.strand('cDNA acceptor', cdna_parts, mod3='OH',
                    label='INFERRED — selected bead-associated cDNA with ligatable 3′ end')
    acceptor.ligation_end('cDNA acceptor', cdna_parts[-1].name,
                          kind='single-strand', polarity='3-prime', owner='substrate')
    bound=g.product('c1_bound','ActualselectedC1associatedbiotin-cDNAclasses',K.MOLECULAR,state=acceptor);sup=g.product('c1_supernatant','Actualexcludedcaptureunboundfraction',K.WASTE);g.react('capture','Sourcebiotin-cDNAenrichment20minRT',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(portion,R.SELECTION)),(bound,sup));g.discard(sup,'Actualunboundcapturefractionexcluded; nocompleteRNAremoval/captureyieldclaim');b.x=bound
    adapter=g.input('cdna_adapter','Actualsource5uM5P/N8/SpC3cDNAadapter',K.OLIGO,state=oligo_scene('adapter'),chemical_state={'source_ordering':SOURCE_ORDERS['adapter'],'five_prime':'P','three_prime':'SpC3nonnucleotideblocker','N8meaning':'SourceUMIperdata-processingMethods'})
    precursor = Scene()
    precursor.strand('cDNA', [
        *cdna_parts,
        *[replace(part, inferred=True) for part in oligo_scene('adapter').strands['oligo'].segs],
    ], mod3='SpC3', label='INFERRED representative adapter-ligated cDNA')
    precursor.junction('cDNA', cdna_parts[-1].name,
                       oligo_scene('adapter').strands['oligo'].segs[0].name,
                       'Selected cDNA 3′ end joined to adapter')
    b.op('adapter_ligate','Sourcebead-associatedcDNA3adapterligation25C16h',S.LIGATION,((adapter,R.STRUCTURAL),b.cat('rnl1','ActualT4RNAligase1at1Uul'),b.stock('ligation_atp','Actual1mMATP'),b.cond('ligation_conditions','Source50mMTris7.5/10mMMg/25percentPEG8000/5uMadapter')),state=precursor,geometry=AdapterLigationGeometry.known('single-strand',acceptor,oligo_scene('adapter'),statement='The selected cDNA 3′ hydroxyl attaches to the printed adapter 5′ phosphate. The adapter retains its UMI and distal C3 block. Native insert ends, bead occupancy and product fractions remain open.'))
    free = g.product('released_cdna', 'Formamide eluate carrying cDNA', K.MOLECULAR,
                     state=b.x.state)
    residual = g.product('released_bead_residual', 'Residual beads and retained material',
                         K.MOLECULAR)
    g.react('release', 'Recover cDNA in the heated formamide eluate', S.EXTRACTION,
            ((b.x, R.TEMPLATE), b.cond('release_conditions', 'Source formamide, EDTA and heat')),
            (free, residual))
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Residual bead and retained-material fate unassigned.'))
    b.x = free
    b.clean('cdna_precip', 'Source ethanol precipitation and dissolution in water', state=free.state)
    pcrmaster=g.input('pcr_master','ActualNEBNextUltraIIQ5MasterMixcontribution, final1xin40ul; stockvolumeunassigned',K.MOLECULAR);enz=g.product('pcr_enzyme','SameactualQ5masterDNApolymerasecomponent',K.CATALYST);pn=g.product('pcr_nt','SameactualmasterdNTPcomponent',K.MOLECULAR);pb=g.product('pcr_buffer','Sameactualmasterbuffercomponent',K.CONDITION);g.react('pcr_components','Namedactualmastercomponents, nofreshseparateenzyme/NTadditions',S.GENERIC,((pcrmaster,R.TEMPLATE),),(enz,pn,pb),changes_molecule=False)
    primer_inventory=g.input('pcr_primer_inventory','Actual.5uMIlluminasequencingprimeraggregate supplies; sourceE7335Sisexample, stockcount/packaging/wholeorders/indexvaluesunassembled',K.MOLECULAR)
    pf=g.product('pcr_forward','ActualPCRforward-roleprimerclass; wholeorder/unassignedspeciescount',K.OLIGO);pr=g.product('pcr_reverse','ActualPCRreverse-roleprimerclass; wholeorder/unassignedspeciescount',K.OLIGO);g.react('pcr_primer_components','Aggregateactualprimersuppliesdecomposedintoforward/reversefunctionalclasses; noprovenpremixornewextraaddition',S.GENERIC,((primer_inventory,R.TEMPLATE),),(pf,pr),changes_molecule=False)
    contacts = vendor_pcr_extensions(b.x.state)
    copied = contacts[-1].product().segments
    reference_duplex = Scene.duplex(copied,
                                   unpaired=tuple(part.name + "'" for part in copied if part.is_role_token()),
                                   label='INFERRED — selected E7335S reference duplex')
    retained_umi = next(segment for segment in b.x.state.strands['cDNA'].segs
                        if segment.feature is not None and segment.feature.role == 'umi')
    native_duplex = Scene.duplex(
        [Segment('Amplified native cDNA window', 'XXXXXXXX', placeholder=True),
         retained_umi,
         Segment('Unassigned amplified adapter-side sequence', 'XXXXXXXX', placeholder=True)],
        label='INFERRED — representative native indexed cDNA class',
    )
    native_duplex.note('top', 'The ligation-adapter UMI is retained in the source library readout. '
                       'The illustrated insert and adapter-side widths are symbolic.')
    b.op('pcr','Source40ul/all10ulcDNA/13PCRcycles',S.PCR,inputs=((pf,R.STRUCTURAL),(pr,R.STRUCTURAL),(enz,R.CATALYST),(pn,R.STRUCTURAL),(pb,R.CONDITION),b.cond('pcr_conditions','Source98C30s;13x98C10s/60C30s/65C45s;65C5min')),geometry=PCRGeometry.unavailable(b.x.state,reason='SourceactualPCRwithtwofunctionalprimerclasses; wholehistoricalprimerorders/landing/occupiedtemplateandampliconunassembled. E7335Sisexample, noconstructororabsenceinherited.'),state=native_duplex,product='Amplified native library; study primer occupancy unassigned')
    for title, extension in zip(('Universal primer on the ligated cDNA',
                                 'i7 arm on its complementary copy'), contacts):
        g.annotate(DetailView('pcr', 'INFERRED — ' + title,
                              extension.statement + ' E7335S is a published example; the study primer pair is open.',
                              state=extension.rows()))
    g.annotate(DetailView(
        b.x.id, 'INFERRED — library example using E7335S',
        'The vendor-derived example copies the carried cDNA if the reported example primers '
        'were used. The study does not identify the selected primer pair.',
        state=reference_duplex,
    ))
    gel = g.input('gel_conditions', 'Source 6% Novex TBE gel, 180–400 bp collection window',
                  K.SELECTION)
    band = g.product('library_selected_band', 'Excised 180–400 bp DNA band',
                     K.MOLECULAR, state=b.x.state)
    other_bands = g.product('library_other_bands', 'Gel regions outside the collection window',
                            K.WASTE)
    g.react('library_band', 'Resolve PCR DNA and select the 180–400 bp band', S.SELECTION,
            ((b.x, R.TEMPLATE), (gel, R.SELECTION)), (band, other_bands),
            changes_molecule=False)
    g.discard(other_bands, 'Excluded from the selected production fraction.')
    recovery = g.input('gel_supplies', 'Source gel recovery; extraction conditions unassigned',
                       K.CONDITION)
    recovered = g.product('library_gel_eluate', 'Gel-recovered sequencing DNA',
                          K.MOLECULAR, state=band.state)
    spent_gel = g.product('library_spent_gel', 'Gel matrix and excluded recovery fractions',
                          K.WASTE)
    g.react('gel_recovery', 'Recover DNA from the selected gel band', S.EXTRACTION,
            ((band, R.TEMPLATE), (recovery, R.CONDITION)), (recovered, spent_gel),
            changes_molecule=False)
    g.discard(spent_gel, 'Outside the recovered sequencing DNA fraction.')
    b.x = recovered
    b.aliquot('loading','Actualsequencingloadingallocation; amountunassigned')
    lib=g.product('library','Source ARTR sequencing library with a separate comparator view',K.LIBRARY,state=b.x.state,inferred=True);g.react('load','SourceNextSeq550/2000orNovaSeq6000',S.GENERIC,((b.x,R.TEMPLATE),),(lib,),changes_molecule=False);g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',), read_uses={'Read 1': 'extract_then_include'},
        deposited_reads=(DepositedReadLayout(
            'SRR23628465', (('Read 1', 86),), 'https://www.ncbi.nlm.nih.gov/sra/SRR23628465',
        ),),
        limitation='The original cycle mask and loaded primer remain unassigned for this '
                   'standard HepG2/PTBP1 replicate. Acquisition for the low-input and tissue '
                   'preparations is separate.',
    ))
    g.cover_source_item(SourceCoverage('proximity_scope','modelled','localize_rt'))
    g.cover_source_item(SourceCoverage('identifier_scope','modelled','adapter_ligate'))
    g.declare_reviewed_scope(REVIEWED_PREPARATION, 'Published PMC10864177 standard ARTR Methods: fixation through washed antibody-localized RTase; prepared fusion stock boundary.')
    g.declare_reviewed_scope(REVIEWED_COPY_CAPTURE, 'Published PMC10864177 standard ARTR Methods: six nucleotide classes, retained RTase, imaging, digestion and preblocked C1 capture; no claim of quantitative yield.')
    g.declare_reviewed_scope(REVIEWED_LIBRARY, 'Published PMC10864177 standard ARTR Methods: source adapter/ATP/Rnl1, release, all10ul cDNA PCR, gel and actual sequencing contribution. Whole PCR oligos/run layout remain unresolved.')
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('SourcewholeRTprimerretained',''.join(x.top for x in oligo_scene('rt').strands['oligo'].segs),SOURCE_ORDERS['rt'])
    c('AdapterSpC3notextraneousSbase',''.join(x.top for x in oligo_scene('adapter').strands['oligo'].segs),'N'*8+'AGATCGGAAGAGCGTCGTGT')
    c('N10randomprimerisnotUMI',oligo_scene('rt').strands['oligo'].segs[1].feature,None)
    c('N8adapterhasUMImeaning',oligo_scene('adapter').strands['oligo'].segs[0].feature.role,'umi')
    c('RTconsumesproducedretainedfusion',g.steps['rt'].inputs[1].material,'retained_pag_rtase')
    c('Fusioncomesfromwashedtargetingcomplex',g.steps['localized_components'].inputs[0].material,'fusion_wash_kept')
    c('ActualsixNTclassesaddedoncebeforeRTmix',len(g.steps['prepare_rt_mix'].inputs[1:7]),6)
    c('RTusespreparedmixprimercomponent',g.steps['rt'].inputs[2].material,'retained_rt_primer')
    c('BeadpreblockcontainsphysicalDNAandtRNA',tuple(x.material for x in g.steps['preblock_c1'].inputs[2:4]),('bead_salmon_dna','bead_yeast_trna'))
    c('Captureusesproducedpreblocked10ulportion',g.steps['capture'].inputs[1].material,'c1_ten_ul')
    c('PKprecedesRNAdigestion',g.steps['pk'].kind,S.DEPROTEINIZATION)
    c('Releasehasactualresidualbeadfraction','released_bead_residual'in g.terminals,True)
    c('PCRconsumesbothproducedfunctionalprimerclasses',tuple(x.material for x in g.steps['pcr'].inputs[1:3]),('pcr_forward','pcr_reverse'))
    c('PCRtypedwithunassembledlandinggeometry',g.steps['pcr'].kind,S.PCR)
    c('PCRuseswhole10ulrecoveredsourcecDNA',g.steps['pcr'].inputs[0].material,'cdna_precip_kept')
    c('Loadingusesselectedaliquotonly',g.steps['load'].inputs[0].material,'loading_selected')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41592-023-02146-w_PMC10864177.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41592-023-02146-w')):
        t=p.read_text();flat=''.join(t.split())
        c('WholeoriginalRTprimer',SOURCE_ORDERS['rt'] in t,True);c('Wholeoriginalmodifiedadapter',SOURCE_ORDERS['adapter'] in t,True)
        c('ActualRNAdigestionbeforebiotincDNAenrichment',t.index('RNA was digested')<t.index('followed by biotinylated cDNA enrichment'),True)
        c('ActualbiotinDUTPsource','.05mMbiotin-16-dUTP'in flat or '0.05mMbiotin-16-dUTP'in flat,True)
    c('Selected source-supported preparation passes normal publication gate',g.publication_problems(),[])
    g.input('unreviewed_addition','Regression-only new input',K.CONDITION)
    c('New source input requires independent inventory review',any('unreviewed_addition' in x and 'source-inventory' in x for x in g.publication_problems()),True)
    c.report()

PAGE_FILE = 'artr_seq.html'
def render_page():
    import seqprimers as sp
    from chemdraw import MolecularState, Workflow, panel, workflow_panel
    from page import head
    from protocol_views import WorkflowSection, assemble_page, deposited_read_layouts
    from protocol_graph import AnnotationSlot

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    loaded_rows = graph.materials['library'].state.rows()
    captured = graph.materials['c1_bound']
    workflow = Workflow(MolecularState('Captured biotin-bearing cDNA',
                                       tuple(captured.state.rows())), track_graph=False)
    ligated = graph.materials['adapter_ligate_product']
    workflow.react('Attach the adapter carrying the molecule UMI', ligated.state.rows(),
                   name='Inferred bead-associated, adapter-ligated cDNA',
                   note='The selected cDNA 3′ hydroxyl meets the adapter 5′ phosphate. '
                        'The UMI is the adapter’s eight variable bases.')
    released = graph.materials['released_cdna']
    workflow.react('Retain the ligated cDNA in the eluate', released.state.rows(),
                   name='Released cDNA carrying the adapter',
                   note='This moves the ligated cDNA into the fraction used for amplification.')
    workflow.react('Amplify and recover the selected library band', loaded_rows,
                   name='Indexed cDNA class in the sequenced preparation',
                   note='The 180–400 bp gel fraction supplies the library. Study primer occupancy remains open.')
    return assemble_page(graph, [
        head('ARTR-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>ARTR-seq</h1>',
        '<p>Profile RNA near PTBP1 in fixed HepG2 cells. Antibody-localized reverse '
        'transcription can also copy indirectly associated transcripts. '
        '<a href="https://doi.org/10.1038/s41592-023-02146-w">Published ARTR-seq</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec(
            'Read 1', 'unassigned', 'RNA-derived cDNA and adapter-borne 8-nt UMI',
            plan.read_uses['Read 1'],
        ),), 'The HepG2/PTBP1 replicate was deposited as a single NextSeq 550 read. The run mask, '
             'primer landing and exact UMI position remain unassigned.'),
        panel(loaded_rows, caption='INFERRED — the loaded class preserves the adapter UMI. '
                                   'The surrounding widths and full strand order remain open.'),
        '<p>The RT primer’s ten random bases serve priming. Processing moves the adapter-borne '
        'eight-base UMI to the read name and trims four further bases from the adapter-free 3′ end.</p>',
        AnnotationSlot.SEQUENCING,
        '<details><summary>Stored read length for the standard HepG2 replicate</summary>',
        deposited_read_layouts(plan),
        '</details>',
        '<h2>Retained molecular route</h2>',
        '<p>The opening cDNA is copied near PTBP1 using biotin-bearing nucleotides and '
        'recovered through affinity capture.</p>',
        workflow_panel(workflow, cls='long'),
        '<details><summary>Full proximity capture and library preparation</summary>',
        WorkflowSection('Complete molecular preparation'),
        '</details>',
        '<details><summary>Source RT primer, UMI adapter and conditional PCR contacts</summary>',
        panel(oligo_scene('rt').rows(), caption='Standard RT primer with ten random priming bases.'),
        panel(oligo_scene('adapter').rows(), caption='Ligation adapter with the eight-base UMI, '
                                                   '5′ phosphate and 3′ SpC3 block.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<p class="research-notes"><a href="01_artr-seq.html">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__=='__main__':selftest()
