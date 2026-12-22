"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem,
                            StepKind as S, Terminal)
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
from pcr import PCRStrandContact, StrandPCRGeometry
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
from hairpin import Hairpin
from dataclasses import dataclass, replace
import re
import seqprimers as sp
PAGE_FILE = 'msr-seq.html'
TITLE = 'MSR-seq — capture hairpin ligation and self-priming'
ARCHIVE = DepositedReadLayout('SRR18302291', (('Read 1', 100), ('Read 2', 100)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR18302291')

SOURCE_ORDERS={'cho': '/5Phos/rACT GGAA AGA TCG Gaa gag cac acg at /iBiodT/agaCGT GTG CTC TTC CGA TCT TTCC AG rU/3Phos/', 'l2':'/5Phos/NN NNN NGA TCG TCG GAC TGT AGA A/3ddC/','pcr_f':'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC','pcr_r':'CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'}
SOURCE_OLIGO_EXCEPTIONS={'cho':'Published Data5 Read2-4nt CHO contains /iBiodT/, an actual biotinylated deoxythymidine nucleotide. Model retains its physical T at zero-based position27 plus terminal rU. Generic text parsing drops the internal modified nucleotide; whole original-order fixture and model-polymer/token comparison verify the complete ordering. Narrow modified-nucleotide transcription exception, not chemistry or source absence.'}
AUTHORITY='PublishedPMC9072684 main49–65/165–203/301; actualData5MOESM8 Read2-4ntCHO/L2/customPCR wholeorders; SI1Fig1controls. Standarddeacylation/shortRT branch; noCMC/AlkB/charging/overnightRT/mRNA merge.'
STEM5='AGATCGGAAGAGCACACG';STEM3=revcomp(STEM5)
BARCODE=feature('msr.capture_sample','sample_index','whitelist',whitelist='PublishedData5Read2four-baseCHO12-memberfamily',note='Source selectedreferenceTTCC; actualexperimentalCHO/indexpairingunassigned')
INDEX=feature('msr.pcr_sample','sample_index','whitelist',whitelist='PublishedData5customPCR24indexes',note='SelectedsourceI1CGTGAT reference, notcommercialRPLprimerbody')
@dataclass(frozen=True)
class SelectedHairpin(Hairpin):
    inferred:bool=True

def cho_parts():
    return [Segment('5prime rA','A'),Segment('5prime DNA CT','CT'),Segment('barcode complement','GGAA',feature=BARCODE,note='Reversecomplementcopyofsource4ntsamplecode'),Segment('left stem',STEM5),Segment('loop prefix','AT'),Segment('internal biotin dT','T',note='Actual nucleotide with internal biotin modification'),Segment('loop suffix','AGA'),Segment('right stem',STEM3),Segment('read2 sample code','TTCC',feature=BARCODE),Segment('terminal DNA AG','AG'),Segment('terminal rU','U')]
def selected_capture_scene(*, phosphorylated=False, extended=False):
    # This is the covalent order from Fig. 1, drawn straight so that the
    # native occupied fold and individual input RNA sequence stay unassigned.
    sample = role('sample RNA')
    cho = cho_parts()
    parts = [sample, *cho]
    if extended:
        cdna = role('copied cDNA', inferred=True)
        parts.append(cdna)

    scene = Scene()
    scene.strand('capture', parts, label='Selected RNA–CHO strand',
                 mod3='P' if phosphorylated else 'OH')
    scene.junction('capture', sample.name, cho[0].name, 'First ligation')
    if extended:
        scene.junction('capture', cho[-1].name, cdna.name, 'RT extends the CHO 3′ end')
    return scene


def tokens(name):
    raw=''.join(SOURCE_ORDERS[name].split());raw=raw.replace('/iBiodT/','{BIOTIN_T}');raw=re.sub('/[^/]+/','',raw)
    out=re.findall(r'\{BIOTIN_T\}|r[ACGUTN]|[ACGUTN]',raw,flags=re.I)
    seq=''.join('T'if x=='{BIOTIN_T}'else x[-1].upper() for x in out)
    if name=='l2':seq+='C'
    return seq

def fold_candidate():
    seq=''.join(p.top for p in cho_parts());return SelectedHairpin('INFERRED source-compatible CHO core; known5prime7ntoverhangoutsidecore',seq[7:],18,overhang_3_len=7)

def oligo_scene(name):
    s=Scene()
    if name=='cho':
        fold_candidate();s.strand('oligo',cho_parts(),mod5='P',mod3='P');s.ligation_end('oligo','5prime rA',kind='single-strand',polarity='5-prime',owner='adapter',text='CHO 5′ phosphate on rA; occupied fold unassigned')
    elif name=='l2':
        seq=tokens(name);s.strand('oligo',[Segment('N6complexitywindow','N'*6,placeholder=True,note='BaselineData5diversitywindow; CMCspecificUMImeaningnotautomaticallyinherited'),Segment('sourceL2fixedDNA',seq[6:-1]),Segment('terminalddCnucleotide','C')],mod5='P',mod3='ddC');s.ligation_end('oligo','N6complexitywindow',kind='single-strand',polarity='5-prime',owner='adapter',text='Source5P second-adapter end; occupiedcDNA/productunassembled')
    elif name=='pcr_f':
        seq=SOURCE_ORDERS[name];parts=[Segment('canonical P5 body',P5),Segment('source multiplex suffix',seq[len(P5):])]if seq.startswith(P5)else[Segment('source multiplex fullbody',seq)];s.strand('oligo',parts)
    else:
        seq=SOURCE_ORDERS[name];prefix=seq[:24];s.strand('oligo',[Segment('source P7 prefix',P7[:24]),Segment('source I1sampleindex','CGTGAT',feature=INDEX),Segment('sourcecustomPCRbindingbody',seq[30:])])
    return s


def retained_cdna_scene(*, l2_attached=False):
    """Selected CHO-linked molecule following RNA hydrolysis and end selection."""
    scene = Scene()
    copied = role('copied cDNA; stop position unassigned', inferred=True)
    l2 = oligo_scene('l2').strands['oligo'].segs if l2_attached else ()
    scene.strand('cDNA template', [*cho_parts(), copied, *l2], mod3='ddC' if l2_attached else 'OH',
                 label='INFERRED — selected bead-associated CHO-linked cDNA')
    if l2_attached:
        scene.junction('cDNA template', copied.name, l2[0].name, 'cDNA–L2 attachment')
    else:
        scene.ligation_end('cDNA template', copied.name, kind='single-strand',
                          polarity='3-prime', owner='substrate')
    return scene


def selected_pcr_template():
    return retained_cdna_scene(l2_attached=True)


def initial_multiplex_contact():
    sc = selected_pcr_template()
    paired_length = len(tokens('l2')) - 6
    primer = SOURCE_ORDERS['pcr_f']
    tail = Segment('multiplex primer 5′ tail', primer[:-paired_length])
    footprint = Segment('multiplex primer 3′ footprint', primer[-paired_length:])
    sc.anneal('multiplex primer', [tail, footprint], to='cDNA template',
              pair=(footprint.name, 'sourceL2fixedDNA'), unpaired=(tail.name,))
    return sc


def conditional_indexed_contact():
    sc = Scene()
    primer = oligo_scene('pcr_r').strands['oligo'].segs
    constant = primer[-1].top
    copied_cho = revcomp(tokens('cho'))
    # The productive indexed site lies in the copy of the CHO at
    # the end opposite the copied L2 region.
    site = Segment('copied CHO contact region', copied_cho[7:28], inferred=True)
    size = len(site.top)
    tail = Segment('indexed primer fixed 5′ tail', constant[:-size])
    footprint = Segment('indexed primer 3′ footprint', constant[-size:])
    sc.strand('CHO-derived PCR copy', [site, role('remaining PCR copy span')],
              label='Local contact if the first PCR copy reaches the CHO arm')
    unpaired = (*primer[:-1], tail)
    sc.anneal('indexed primer', [*unpaired, footprint], to='CHO-derived PCR copy',
              pair=(footprint.name, site.name),
              unpaired=tuple(segment.name for segment in unpaired))
    return sc


def conditional_library():
    """Selected workbook example after copying L2 and the relevant CHO end."""
    forward = SOURCE_ORDERS['pcr_f']
    if not forward.endswith(revcomp(tokens('l2')[6:])):
        raise ValueError('the multiplex primer must cover the fixed L2 sequence and terminal ddC')
    # The indexed primer overlaps the next 21 bases beyond these three CHO
    # elements. The full indexed primer supplies that interval in the product.
    cho_before_contact = complement_segments(cho_parts()[-3:])
    indexed = complement_segments(oligo_scene('pcr_r').strands['oligo'].segs)
    segments = [
        Segment('Multiplex PCR primer', forward),
        Segment('Copied L2 diversity window', revcomp(tokens('l2')[:6]), placeholder=True),
        Segment('Sample-derived insert; length unassigned', 'N', placeholder=True),
        *cho_before_contact,
        *indexed,
    ]
    library = Construct([replace(s,inferred=True) for s in segments],
                        name='Conditional Read2 four-base CHO and I1 product')
    r2 = sp.locate(library,sp.TRUSEQ['R2'])
    if r2 is None or r2.free5 or r2.strand != 'top' or not r2.reads.startswith(cho_parts()[-3].top):
        raise ValueError('the Read 2 primer must read the selected CHO barcode first')
    index = sp.locate(library, sp.TRUSEQ['I1'])
    i1_order = SOURCE_ORDERS['pcr_r'][24:30]
    if index is None or index.free5 or index.strand != 'bottom' or not index.reads.startswith(revcomp(i1_order)):
        raise ValueError('the index primer must read the complement of the selected I1 order first')
    return library


def source_oligo(b,key,name):
    chem={'source_ordering':SOURCE_ORDERS[name]}
    if name=='cho':chem.update({'sugar_blocks':[{'start':0,'end':1,'sugar':'RNA'},{'start':1,'end':55,'sugar':'DNA'},{'start':55,'end':56,'sugar':'RNA'}],'modified_bases':[{'index':27,'base':'T','modification':'biotin'}],'five_prime':'P','three_prime':'P','hairpin_core_candidate':{'inferred':True,'five_prime_overhang':7,'stem':18,'loop':6,'three_prime_overhang':7}})
    if name=='l2':chem.update({'five_prime':'P','terminal_nucleotide':'additionalphysicalddC','N6meaning':'baselinecomplexity; CMCcontextUMIseparate'})
    view = oligo_scene(name)
    if name == 'pcr_f':
        primer = Construct(view.strands['oligo'].segs, name='Source multiplex primer')
        return b.g.input(key, primer.name, K.OLIGO, state=primer)
    return b.g.input(key,'Source modified '+name,K.OLIGO,state=view,chemical_state=chem)

def protocol_graph():
    b=B('MSR-seq selectedcapturehairpin/beadretainedsmallRNApreparation',AUTHORITY,'Source up-to1ugtotalRNA, standarddeacylationbranch');g=b.g
    g.add_source_item(SourceItem('selected_reference','SourceData5 offers multiple3/4ntread1/read2CHO and24customPCRindexes. Model selects sourceprovidedRead2-4ntbc1 andI1 aslocalreferenceorders.','ActualstudyRNA/CHO/PCRindexpairingunassigned; not a claimthesetwoorderswereusedtogetherinaspecificrun. No commercialRPLbody orCMC100bp readlength substituted.'))
    g.add_source_item(SourceItem('degenerate_meaning', 'Baseline L2 random hexamer scope',
                                 'Supplementary Data 5, Read 2 four-base barcode primer sheet. '
                                 'The separate CMC read-processing Methods report a UMI.'))
    b.op('deacylate','Source100mMTris9/37C30min',inputs=(b.cond('deacyl_condition','Actualsourcebasicdeacylation'),))
    b.op('neutralize','SourceNaOAc4.8to180mM',S.QUENCHING,(b.cond('sodium_acetate','Actualneutralizationconditions'),));b.clean('deacyl_clean','Selectsourceethanolprecipitation/water, spincolumnalternativeoutsidetrace')
    cho=source_oligo(b,'cho','cho')
    b.op('first_ligate','Source50ulRnl1/CHO1uM/16C12+h RNA3primebarcoding',S.LIGATION,((cho,R.STRUCTURAL),b.cat('first_rnl1','Actual1UulT4RNAligaseI'),b.stock('first_atp','Actual50uMATP'),b.cond('first_lig_conditions','Sourcebuffer/15percentPEG/1mMcobalt/5percentDMSO')),geometry=AdapterLigationGeometry.known('single-strand',oligo_scene('cho'),statement='CHO 5′ phosphate on rA. Internal biotin-dT and terminal rU/3′ phosphate remain on the ligated strand.'),product='Ligation preparation with selected RNA–CHO adduct, free CHO and other products',state=selected_capture_scene(phosphorylated=True))
    b.op('dilute', 'Dilute the RNA–CHO ligation preparation before capture', S.GENERIC,
         (b.cond('dilute_water','Source equal volume of water'),), state=b.x.state)
    bound = g.product('capture_bound', 'Retained C1 bead fraction with the represented RNA–CHO adduct',
                      K.MOLECULAR, state=b.x.state)
    free = g.product('capture_supernatant', 'Removed liquid with unassigned carryover', K.WASTE)
    g.react('capture','SourceC1RT15min/1.2capacityratio;12ulper50pmolexample',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('c1','ActualsourceC1beadallocation',K.SELECTION,R.SELECTION)),(bound,free));g.discard(free,'Actualsourceunboundfractionremoved; no complete RNAcaptureclaim.');b.x=bound;b.clean('capture_wash','Sourcehighsalt1MNaCl/20mMTris7.4 thenlowsalt100mMNaCl/20mMTris7.4')
    b.aliquot('pool_aliquot','Selectedsourcebarcodedbeadcontribution, amountunassigned')
    others=g.input('other_barcoded_bead_aliquots','Otherindividuallybarcoded/captured/washedsourcebeadcontributions; actualsamplecount/CHOorders/amountsunassigned',K.MOLECULAR)
    pool=g.product('barcoded_pool','Actualselectedbarcodedbeadpool',K.MOLECULAR);g.react('pool','Selectsourceoptionalbarcodedbeadpoolingroute',S.POOL,((b.x,R.TEMPLATE),(others,R.TEMPLATE)),(pool,));b.x=pool
    b.op('cip','Source50ul.04UulCIP/10mMMg/.5mMZn/20mMHEPES7.3/37C30min',S.DEPHOSPHORYLATION,(b.cat('cip_enzyme','Actualcalf-intestinephosphatase'),b.cond('cip_conditions','Actualsourceconditions')),product='Bead-associated CHO classes with 3′ OH available for RT',state=selected_capture_scene());b.clean('cip_wash','Sourcehighsalt/lowsaltwash,resuspend20ulwater')
    vilo_source = ('MSR-seq Methods, Reverse transcription; Thermo MAN0015862, Product description')
    master = g.input('vilo_master', 'SuperScript IV VILO 5× master mix', K.MOLECULAR,
                     source=vilo_source)
    enzyme = g.product('vilo_ssiv', 'SuperScript IV RT in the same VILO stock', K.CATALYST)
    nt = g.product('vilo_nt', 'Nucleotides in the same VILO stock', K.MOLECULAR)
    other = g.product('vilo_other', 'Other VILO components in the same stock', K.MOLECULAR)
    kit_primers = g.product(
        'vilo_primers', 'Reference VILO stock includes oligo(dT)18 and random hexamers',
        K.OLIGO, inferred=True, source=vilo_source)
    g.react('vilo_components', 'Identify the co-present VILO components', S.GENERIC,
            ((master, R.TEMPLATE),), (enzyme, nt, other, kit_primers),
            changes_molecule=False, source=vilo_source)
    rtproduct=g.product('rt_product','Sourcehairpin-extendedcDNA/RTstop/fullproducts+unextendedCHO mixture',K.MOLECULAR,state=selected_capture_scene(extended=True),chemical_state={'primer_provenance':{'kind':'intramolecularCHO3primeend','whole_covalent_occupied_geometry':'unassembled'},'terminal_classes':'ExtendedDNA3OH versus unextendedCHO3rU3OH; unreacted/TdTclassesretained'})
    g.react('rt', 'INFERRED — reverse-transcribe from the CHO 3′ end', S.REVERSE_TRANSCRIPTION,
            ((b.x, R.TEMPLATE), (b.x, R.SELF_PRIMER), (enzyme, R.CATALYST),
             (nt, R.STRUCTURAL), (other, R.STRUCTURAL), (kit_primers, R.STRUCTURAL)),
            (rtproduct,), source=vilo_source,
            reason='The dephosphorylated CHO 3′ end supplies the selected intramolecular primer. '
                   'The manufacturer lists other primer classes within the master mix. Their '
                   'occupancy and products in this reaction remain unassigned.')
    b.x = rtproduct
    b.clean('rt_high_salt', 'Wash once with high-salt buffer')
    b.clean('rt_wash', 'Wash once with low-salt buffer')
    retained_dna = retained_cdna_scene()
    b.op('rnase_h','Source50ul.4UulRNaseH37C15min',S.DIGESTION,(b.cat('rnase_h_enzyme','ActualRNaseH'),b.cond('rnase_h_buffer','Actual1xRNaseHbuffer')),state=retained_dna);b.clean('rnase_h_wash','Sourcehighsalt/lowsaltwash/resuspend40ulwater')
    b.op('periodate','Source10ul250mMperiodate/.5MNaOAc5 added/RT30min',inputs=(b.stock('periodate_reagent','Actualperiodatechemicalcontributor'),b.cond('periodate_conditions','Actualsourceconditions')),product='Source unextended terminal-rU oxidation classes and retained DNA-ended cDNA',state=retained_dna)
    b.op('quench_periodate','Source167mMriboseRT5min',S.QUENCHING,(b.stock('ribose','Actualribosequenchreagent'),b.cond('ribose_conditions','Source167mMfinal/RT5min')),state=b.x.state);b.clean('periodate_wash','Sourcehighsalt/lowsaltwash')
    l2=source_oligo(b,'l2','l2')
    g.cover_source_item(SourceCoverage(
        'degenerate_meaning', 'modelled', l2.id,
        'The selected baseline L2 contributes the random hexamer at the start of Read 1 '
        'for sequence complexity. The CMC analysis uses a distinct assignment.'))
    b.op('second_ligate','Source50ul2UulRnl1/L22uM/RT12+h',S.LIGATION,((l2,R.STRUCTURAL),b.cat('second_rnl1','ActualfreshT4RNAligaseI2Uul'),b.stock('second_atp','Actual50uMATP'),b.cond('second_lig_conditions','Sourcebuffer/25percentPEG/7.5percentDMSO/1mMcobalt')),geometry=AdapterLigationGeometry.known('single-strand',l2.state,b.x.state,statement='KnownsourceL25P andterminalddC; fullextendedDNA3OH/RNAhairpinoccupiedproductunassembled.'),product='Sourceon-beadsecond-adaptercDNA/freeCHO/TdT/unreactedpreparation; no completeoxidation/rejection/yieldclaim',state=selected_pcr_template())
    b.op('second_dilute','Sourceadd50ulwater',S.GENERIC,(b.cond('second_water','Actualsourcewateraddition'),),state=b.x.state);b.clean('second_wash','Sourcehighsalt/lowsaltwash,resuspend6ulperoriginalsample; samplecountunassigned')
    b.aliquot('pcr_template','Actual5–10percentbeadslurryPCRallocation','Actualselected5–10percentbeadslurry','Actualuntransferredbarcodedbeadstock')
    pf=source_oligo(b,'pcr_f','pcr_f');pr=source_oligo(b,'pcr_r','pcr_r')
    l2_footprint_length = len(tokens('l2')) - 6
    geometry = StrandPCRGeometry(
        b.x.state,
        (PCRStrandContact('cDNA template', pf.id, pf.state, l2_footprint_length),),
        'Supplementary Data 5 establishes the multiplex-primer contact on retained L2. '
        'The indexed primer depends on a reciprocal CHO-bearing copy, so the complete '
        'first-cycle geometry and bead-associated population remain open.',
    )
    reference = conditional_library()
    schematic = Scene.duplex(list(reference),label=reference.name)
    pcr_view = deepcopy(schematic)
    pcr_view.strand("bead-associated material", [
        Segment("Original bead-bound CDNA and possible other molecules",
                "[bead-associated]", placeholder=True),
    ], label="Separate retained bead material before column workup")
    b.op('pcr','INFERRED — selected product of the source 9–15-cycle Q5 PCR',S.PCR,inputs=((pf,R.STRUCTURAL),(pr,R.STRUCTURAL),b.cat('q5','Actual.02UulQ5polymerase'),b.stock('pcr_nt','Actual.2mMdNTP'),b.cond('pcr_buffer','Actual1xQ5buffer/.5uMeachprimer')),product='Off-bead PCR products, possible free-CHO-derived amplicons, and residual bead-bound molecules; one conditional product shown',state=pcr_view,geometry=geometry)
    cleanup_source = 'Published MSR-seq Library amplification, PMC9072684 JATS line 199'
    libstock = g.product('off_bead_dna', 'Zymo-cleaned off-bead PCR product',
                         K.MOLECULAR, state=schematic)
    beadremain = g.product('post_pcr_beads', 'Residual original beads and associated material',
                           K.MOLECULAR)
    waste = g.product('column_waste', 'Excluded column workup fractions', K.WASTE)
    column = b.cond('pcr_cleanup_condition', 'Zymo DNA Clean and Concentrate kit')
    g.react('pcr_cleanup', 'Clean and desalt the PCR products before gel resolution',
            S.CLEANUP, ((b.x,R.TEMPLATE),column), (libstock,beadremain,waste),
            source=cleanup_source, changes_molecule=False,
            reason='The study reports column cleanup. The bead handling and its timing remain unassigned.')
    g.discard(waste, 'The column-cleaned DNA continues to the gel.')
    g.mark_terminal(Terminal(beadremain.id,Disposition.UNRESOLVED,
                             'The paper does not specify how or when residual beads were handled.'))
    b.x = libstock
    band = g.product('selected_gel_band', 'Excised PCR product band', K.MOLECULAR,
                     state=b.x.state)
    rest = g.product('other_gel_regions', 'Nonselected gel regions', K.WASTE)
    marker = g.input('gel_conditions', '10% native TBE gel and dsDNA size markers', K.SELECTION)
    g.react('gel', 'Resolve PCR products and excise the desired band', S.SELECTION,
            ((b.x, R.TEMPLATE), (marker, R.SELECTION)), (band, rest))
    g.discard(rest, 'Nonselected regions are excluded during gel excision. The paper '
              'identifies this cut as a way to remove free-CHO-derived PCR products; '
              'carryover into the selected band is unassigned.')
    b.x = band
    b.clean('gel_extract', 'Crush the selected gel band and extract overnight in '
            '500 mM sodium acetate, pH 5.0')
    b.clean('gel_precip', 'Recover gel-extracted DNA by ethanol precipitation')
    run_source = 'Published PMC9072684, Read processing and mapping, line 301'
    platform = g.input('sequencing_platform', 'Illumina HiSeq or NextSeq, sample assignment open',
                       K.CONDITION, source=run_source)
    lib = g.product('library', 'Selected MSR library contribution on the instrument', K.LIBRARY,
                    state=b.x.state)
    g.react('load', 'Transfer the retained library for paired-end sequencing', S.GENERIC,
            ((b.x, R.TEMPLATE), (platform, R.CONDITION)), (lib,), changes_molecule=False,
            source=run_source)
    g.declare_reviewed_scope((platform.id, 'load', lib.id), run_source)
    g.declare_reviewed_scope(
        ('source', 'deacyl_condition', 'deacylate', 'sodium_acetate', 'neutralize',
         'deacyl_clean_condition', 'deacyl_clean'),
        'Published MSR-seq Methods, Standard tRNA deacylation, PMC9072684 lines 163–165. '
        'The selected recovery uses the stated ethanol precipitation route.')
    g.declare_reviewed_scope(
        ('cho', 'first_rnl1', 'first_atp', 'first_lig_conditions', 'first_ligate',
         'dilute_water', 'dilute', 'c1', 'capture', 'capture_wash_condition', 'capture_wash',
         'pool_aliquot', 'other_barcoded_bead_aliquots', 'pool'),
        'Published MSR-seq Methods, First barcode ligation and immobilization, '
        'PMC9072684 lines 169–175, and Supplementary Data 5 CHO orders. '
        'The sample-to-order mapping remains unassigned.')
    g.declare_reviewed_scope(
        ('cip_enzyme', 'cip_conditions', 'cip', 'cip_wash_condition', 'cip_wash',
         'vilo_master', 'vilo_components', 'rt', 'rt_high_salt_condition', 'rt_high_salt',
         'rt_wash_condition', 'rt_wash'),
        'Published MSR-seq Methods, dephosphorylation and reverse transcription, '
        'PMC9072684 lines 177–183, with the MAN0015862 VILO component reference.')
    g.declare_reviewed_scope(
        ('rnase_h_enzyme', 'rnase_h_buffer', 'rnase_h', 'rnase_h_wash_condition', 'rnase_h_wash',
         'periodate_reagent', 'periodate_conditions', 'periodate', 'ribose', 'ribose_conditions',
         'quench_periodate', 'periodate_wash_condition', 'periodate_wash'),
        'Published MSR-seq Methods, RNA hydrolysis and periodate treatment, PMC9072684 lines 185–191.')
    g.declare_reviewed_scope(
        ('second_rnl1', 'second_atp', 'second_lig_conditions', 'second_ligate', 'second_water',
         'second_dilute', 'second_wash_condition', 'second_wash'),
        'Published MSR-seq Methods, Second ligation, PMC9072684 lines 193–195.')
    g.declare_reviewed_scope(
        ('pcr_template', 'pcr_f', 'pcr_r', 'q5', 'pcr_nt', 'pcr_buffer', 'pcr',
         'pcr_cleanup_condition', 'pcr_cleanup', 'gel_conditions', 'gel',
         'gel_extract_condition', 'gel_extract', 'gel_precip_condition', 'gel_precip'),
        'Published MSR-seq Methods, Library amplification and TBE-PAGE extraction, '
        'PMC9072684 lines 197–203 and Supplementary Data 5 primer orders.')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(ARCHIVE,),
        read_uses={
            'Read 1': 'Acquired; aligned when this is the barcode-leading mate for the selected sample',
            'Read 2': 'Acquired; aligned when this is the barcode-leading mate for the selected sample',
        },
        limitation='The baseline study acquired paired-end reads. After demultiplexing, the authors '
                   'aligned one mate per pair, the barcode-leading read, usually Read 2. '
                   'Demultiplexing uses sample-specific barcode lengths and mate assignments. '
                   'The distinct human rRNA modification analysis reports 100-base paired reads '
                   'and processing of both mates. Exact baseline cycles, sample-specific mate '
                   'assignment and primer landing remain open.'))
    from protocol_graph import AnnotationSlot, SourceClaim, SourceDiscrepancy
    g.annotate(SourceDiscrepancy(
        'second_ligate', 'Second-ligation substrate wording versus the DNA-ended example',
        (SourceClaim('Published PMC9072684 Results, CHO feature (vi), JATS line 57',
                     'Only 2′,3′ hydroxyls allow for the ligation of the second adapter'),
         SourceClaim('Published PMC9072684 Results, JATS line 61, and Figure 1d',
                     'The cDNA-extended CHO ends in a deoxyribonucleotide and is the second-ligation '
                     'substrate; Figure 1d measures ligation to oligonucleotides with 3′ dA, dC, dG and T')),
        'The model ligates L2 to the DNA 3′ end of the extended cDNA and uses the ribose '
        'cis-diol only to explain periodate inactivation of free CHO.',
        'Both statements are printed in the published article; Figure 1d reports measured '
        'ligation to DNA 3′ ends.',
        'The wording in feature (vi) probably describes oxidation of the ribose diol rather than a '
        'requirement for a 2′ hydroxyl, but the article does not say so.',
        slot=AnnotationSlot.INTRO))
    g.cover_source_item(SourceCoverage(
        'selected_reference', 'modelled', 'pcr_r',
        'Representative orders, checked 2026-12-20 against Supplementary Data 5 (MOESM8): '
        'read2_bc1 (TTCC) in the Read 2 4 nt Barcode primers sheet and index 1 (CGTGAT) in '
        'the Index PCR primers sheet, with the shared multiplex primer. The other Read 2 '
        'four-base CHOs and custom indexes share the same route and differ only at those '
        'positions. The Methods, the GSE198441 sample records and Supplementary Data 5 do not '
        'assign CHO and index orders to samples, so the page shows one labelled example and '
        'states that the pairing is unassigned.'))
    return g

def render_page():
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations
    from protocol_graph import AnnotationSlot

    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['capture_bound']
    retained = Workflow(MolecularState('RNA linked to the capture hairpin on beads', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('rt_product', 'Copy the RNA from the CHO end',
         'Dephosphorylation exposes the hairpin’s 3′ hydroxyl. The resulting cDNA remains attached to the capture hairpin.'),
        ('periodate_product', 'Retain the extended, DNA-ended molecule',
         'After RNA hydrolysis, periodate blocks unextended RNA-ended hairpins. The shown extended cDNA '
         'keeps its DNA 3′ end and capture barcode.'),
        ('second_ligate_product', 'Ligate the second adapter to the cDNA',
         'The affected cDNA end acquires L2, including its diversity region and terminal ddC.'),
        ('pcr_product', 'Amplify the two-adapter template',
         'The selected product retains the CHO sample barcode and the separate PCR index. Both derive from the workbook reference orders.'),
        ('library', 'Recover the selected DNA band for sequencing',
         'The illustrated off-bead duplex survives the column cleanup and gel selection.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=title, note=caption)
    readout = '\n'.join((
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        sp.diagram(conditional_library(), (sp.TRUSEQ['R2'], sp.TRUSEQ['I1']),
                   caption='INFERRED — candidate Read 2 and index primer sites on the workbook product.'),
        sp.read_spec_table((
            sp.read_spec('Read 1', 100, 'Opposite mate in the modeled Read 2 barcode family', 'technical'),
            sp.read_spec('Read 2', 100, 'Four-base capture barcode followed by CHO sequence and the RNA-derived insert', 'extract_then_include'),
        ), 'The stored lengths are for the matched HEK293T no-treatment short-RT archive on HiSeq 4000. '
           'Other samples can use a different barcode-bearing mate.'),
        '<p>The example uses one CHO barcode (read2_bc1) and one PCR index (index 1) from the '
        'Supplementary Data 5 order sheets. The paper does not say which barcode and index '
        'pair each sample used, and index acquisition remains open.</p>',
        '<details><summary>Matched HEK293T short-RT archive</summary>',
        deposited_read_layouts(plan), '</details>',
        '</section>',
    ))
    return '\n'.join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>MSR-seq</h1>',
        '<p><a href="01_msr-seq.html">Research notes</a></p>',
        '<p>MSR-seq profiles small RNAs using a capture hairpin that supplies a sample barcode and primes cDNA synthesis. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the barcoded capture hairpin to the sequenced cDNA</h2>',
        workflow_panel(retained),
        '<details><summary>Full retained preparation and product selection</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Conditional PCR, Read 2 and index primer contacts</summary>',
        info(graph.sequencing['library'].limitation),
        panel(initial_multiplex_contact().rows(),
              caption='INFERRED — multiplex PCR primer on L2, including its terminal ddC'),
        panel(conditional_indexed_contact().rows(),
              caption='INFERRED — indexed primer contact on a complementary CHO copy'),
        info('The Read 2 site starts at the CHO barcode. The separate index primer site '
             'faces the I1 index in the opposite orientation. Index 1 acquisition remains open '
             'for the selected study run.'),
        '</details>',
        readout,
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as E
    c=Check();g=protocol_graph();h=fold_candidate()
    c('WholeCHOphysicalorderingwithbiotindT',''.join(p.top for p in cho_parts()),tokens('cho'))
    c('Uncertainfoldcandidatedefault',h.inferred,True)
    c('BiotinisphysicalT',tokens('cho')[27],'T')
    c('CIPafterpool',g.steps['cip'].inputs[0].material,'barcoded_pool')
    c('NoexternalRTprimerstock',all('rt_primer'!=m.id for m in g.materials.values()),True)
    c('RTselfprimerprovenance',g.materials['rt_product'].chemical_state['primer_provenance']['kind'],'intramolecularCHO3primeend')
    c('PeriodateafterRNaseHwash',g.steps['periodate'].inputs[0].material,'rnase_h_wash_kept')
    c('PCRusesactualbeadaliquot',g.steps['pcr'].inputs[0].material,'pcr_template_selected')
    c('Remainingbeadstocknotconsumed','pcr_template_remainder'in g.terminals,True)
    c('OffbeadPCRproductnotresidualbeads',g.steps['gel'].inputs[0].material,'off_bead_dna')
    initial = g.materials['periodate_product'].state.strands['cDNA template'].segs
    ligated = g.materials['second_ligate_product'].state.strands['cDNA template'].segs
    c('L2 ligation retains the full selected CHO-cDNA interval', ligated[:len(initial)], initial)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-022-30261-3_supp_41467_2022_30261_MOESM8_ESM.xlsx'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-022-30261-3')):
        z=zipfile.ZipFile(p);ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'};ss=[''.join(x.itertext())for x in E.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)];actual={''.join(x.split()).upper()for x in ss}
        for k,v in SOURCE_ORDERS.items():c('Wholemodifiedsourceorder '+k,''.join(v.split()).upper()in actual,True)
    archive = Source(p.parent / 'sra-SRX14439707-full.xml', 'Official SRA XML for the matched HEK293T short-RT sample')
    if have(c, archive):
        record = E.parse(archive.path)
        reads = record.findall(f".//RUN[@accession='{ARCHIVE.accession}']/Statistics/Read")
        c('The standard short-RT sample stores 100 bases per mate',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [(str(length), '0') for _, length in ARCHIVE.reads])
    c('Graph publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
