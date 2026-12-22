"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, iupac_complement, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from circular import CircularizationGeometry, circularize_ssdna
from protocol_model import molecule, role
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from page import head,info

PAGE_FILE = "flash.html"
TITLE = "FLASH selected human QKI XF2 library preparation"
CIRCLIGASE_GUIDE = (
    "https://www.cambio.co.uk/library/images/html_images/2022%20protocols/"
    "manual_CircLigase-II-ssDNA-Ligase.pdf"
)
XF2_V1 = "https://www.protocols.io/view/flash-zv9f696.pdf"
from protocol_graph import (
    AnnotationSlot, DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
    ProtocolGraph, SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy,
    SourceItem, StepKind as S, Terminal,
)
ARCHIVE = DepositedReadLayout('SRR7657635', (('Read 1', 75), ('Read 2', 75)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR7657635')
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
    def clean(self,key,label,inputs=(),state=None):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False,state=None):
        y=self.g.product(key+'_selected',kept,K.QC if qc else K.MOLECULAR,state=state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y




from adapter_ligation import AdapterLigationGeometry
from illumina import TRUSEQ_READ1,TRUSEQ_READ2
import re
AUTHORITY='PublishedPMC7026646 main76–126/150/170–176 andsameoriginalFig1; actualTableS1s-oligos/qPCR andSI1XF2blueprint. SelectedQKIHis→Strep/PK/SSIII/RNaseH XF2 only; noXF1/3/4/FLAG/transientbranchmerge.'
LEFT=revcomp(TRUSEQ_READ1[-18:]);RIGHT=TRUSEQ_READ2[-19:]
# Exact whole modified ordering fixtures from original TableS1, not inferred hairpin sequences.
SOURCE_ORDERINGS={'r2A-P': '/5Phos/rNrNrCrArCrUrUrGrNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', 'r2B-P': '/5Phos/rNrNrCrArCrUrUrGrNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', 'r4A-P': '/5Phos/rNrNrGrGrCrUrArArNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '4B-P': '/5Phos/rNrNrGrGrCrUrArArNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '6A-P': '/5Phos/rNrNrUrUrCrCrArCrNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '6B-P': '/5Phos/rNrNrUrUrCrCrArCrNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '11A-P': '/5Phos/rNrNrCrUrCrArCrArNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '11B-P': '/5Phos/rNrNrCrUrCrArCrArNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '13A-P': '/5Phos/rNrNrGrUrUrCrCrArNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '13B-P': '/5Phos/rNrNrGrUrUrCrCrArNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '15A-P': '/5Phos/rNrNrGrUrArArCrCrNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '15B-P': '/5Phos/rNrNrGrUrArArCrCrNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '17A-P': '/5Phos/rNrNrGrUrGrArUrGrNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '17B-P': '/5Phos/rNrNrGrUrGrArUrGrNrRrRrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/', '410a': 'TACACGACGCTCTTCCGATCT', '410b': 'GACGTGTGCTCTTCCGATCT'}

def polymer(name):
    raw=re.sub(r'/[^/]+/','',SOURCE_ORDERINGS[name]);return ''.join(re.findall(r'r?([ACGUTNRY])',raw))
def adapter_parts(name='r2A-P'):
    seq=polymer(name);tag=seq[:13]
    umi_feature = feature('flash.molecule', 'umi', 'random', group='flash.molecule',
                          note='Selected XF1–8 processing uses five random positions for deduplication')
    return [Segment('random_first',tag[:2],feature=umi_feature),Segment('pulldown_condition',tag[2:8],feature=feature('flash.pulldown','sample_index','whitelist',whitelist='PublishedTableS1sevenRNAfixedsixconditioncodes')),Segment('random_middle',tag[8:9],feature=umi_feature),Segment('replicate_code',tag[9:11],placeholder=True,feature=feature('flash.replicate','sample_index','degenerate',note='SourceRY-spacebiologicalreplicatetags; notselectedpipelineUMI')),Segment('random_last',tag[11:13],feature=umi_feature),Segment('left_stem',LEFT[:13]),Segment('left_loop_flank',LEFT[13:]),Segment('right_loop_flank',RIGHT[:6],note='Non-nucleotideiSp18connectspreviousDNAflankandthisflank; itisnot18DNA/RNAbases'),Segment('right_stem',RIGHT[6:])]
def oligo_scene(name='r2A-P'):
    s=Scene()
    if name in ('410a','410b'):
        seq=SOURCE_ORDERINGS[name];canonical=('T'+TRUSEQ_READ1[-20:])if name=='410a'else('G'+RIGHT)
        if canonical!=seq:raise ValueError('CanonicalqPCRbodymustpreservewholesourceordering')
        s.strand('oligo',[Segment('sourceqPCRprimer',canonical)]);return s
    parts=adapter_parts(name)
    if LEFT[:13]!=revcomp(RIGHT[6:]):raise ValueError('Sources-oligo13bpstemdoesnotpair')
    if ''.join(p.top for p in parts)!=polymer(name):raise ValueError('Sourcepolymerorderingchanged')
    s.strand('oligo',parts[:7],mod5='P',mod3='iSp18 continuation');s.strand('oligo_after_spacer',parts[7:],mod5='iSp18 continuation',mod3='P');s.note('oligo','ONE covalent source oligo: RNA13 plus leftDNA18 → nonnucleotide iSp18 → rightDNA19. Separate linker-connected nucleotide tracts, not free oligos or direct nucleotide adjacency across spacer.');s.ligation_end('oligo','random_first',kind='single-strand',polarity='5-prime',owner='adapter',text='KnownsourceRNA5P/s-oligolocalend; fulloccupiedRNA/hairpinjunctionunassembled')
    return s

def circle_precursor_parts():
    """Representative full-length first strand with the RNA tract removed."""
    source = adapter_parts()
    copied_tags = tuple(
        replace(segment, name='Copied ' + segment.name,
                top=iupac_complement(segment.top)[::-1], inferred=True)
        for segment in reversed(source[:5])
    )
    return (Segment('First s-oligo DNA arm', LEFT, inferred=True),
            role('IDT internal Spacer 18 (hexaethylene glycol)'),
            Segment('Self-priming s-oligo DNA arm', RIGHT, inferred=True),
            *copied_tags, Segment('Variable copied target interval', 'N' * 24, placeholder=True))


PRIMER_REFERENCE = ('Article Methods line 126 (universal P5, barcoded P3); XF2 v1 recipe step 19 '
                    '(NEBNext E7600 or Index Primers Set 1 named as compatible); NEB E7600 manual v6.0 '
                    'primer bodies; standard vendor chemistry drawn as inferred')
P3_INDEX = feature('flash.production_sample', 'sample_index', 'unknown',
                   note='Barcoded P3 primer; study barcode member unassigned')


def production_primer_constructs():
    """INFERRED standard Illumina production primers named by the article roles."""
    from illumina import NEBNEXT_UNIVERSAL_PRIMER, P7
    p5 = Construct([Segment('NEBNext Universal PCR Primer body', NEBNEXT_UNIVERSAL_PRIMER,
                            inferred=True)], 'INFERRED — universal P5 production primer')
    p3 = Construct([Segment('P7', P7, inferred=True),
                    Segment('P3 primer i7 barcode', 'NNNNNN', placeholder=True, feature=P3_INDEX),
                    Segment('P3 primer Read 2 arm', TRUSEQ_READ2, inferred=True)],
                   'INFERRED — barcoded P3 production primer')
    if not TRUSEQ_READ2.endswith(RIGHT) or revcomp(NEBNEXT_UNIVERSAL_PRIMER)[:len(LEFT)] != LEFT:
        raise ValueError('Production primer references must repeat the s-oligo DNA arms')
    return p5, p3


def library_segments(circle_state):
    """Linear PCR product read through the circle from the second arm to the first arm."""
    from illumina import NEBNEXT_UNIVERSAL_PRIMER
    _, p3 = production_primer_constructs()
    circle = tuple(circle_state.linear.segments)
    first_arm, _spacer, second_arm, *copied = circle
    p7, barcode, read2 = p3.segments
    return (p7, barcode,
            Segment('P3 primer Read 2 arm outside the s-oligo', read2.top[:-len(RIGHT)], inferred=True),
            replace(second_arm, name='Second s-oligo DNA arm'), *copied,
            replace(first_arm, name='First s-oligo DNA arm'),
            Segment('Complement of the universal P5 primer tail',
                    revcomp(NEBNEXT_UNIVERSAL_PRIMER)[len(LEFT):], inferred=True))

def protocol_graph():
    b=B('FLASH selectedXF2 dual-affinity/RNAhairpin/selfprimedcDNAcircle preparation',AUTHORITY,'SourcepreparedinducedQKI3xFlag-HBHcells; constructengineering/upstreamcultureunassembled',K.BIOLOGICAL);g=b.g
    g.add_source_item(SourceItem('tag_meaning','Main172 genericNNXXXXXXNNNNN describes7randomribonucleotides. Main150 prints processing pattern NNB1B2NT1T2T3T4T5T6NN with fiveNdedup/twoRYbioreplicate/sixcondition roles; TableS1 raw RNA order is NN+[fixed6]+N+[YY/RR]+NN.','Both literal source orderings retained, not silently normalized into one coordinate map. TableS1literalYY/RR retainedasbioreplicatefeature, notuniformrandom7ntUMI. Roleassignment source-qualified; actualprocessingcoordinates/readorientation/wholeprimerlandingunassembled; no inferredreadmask.'))
    g.add_source_item(SourceItem(
        'spacer', 'IDT internal Spacer 18 in the study s-oligo',
        'Methods name IDT as the supplier. Supplementary Table S1 prints /iSp18/, '
        'which the IDT catalogue identifies as an internal hexaethylene glycol spacer.'))
    g.add_source_item(SourceItem('source_programmes','Main96literal0.15mJ/cm2UVC; main126PCRlistedcomponents20+1+1+9+8ul.','LiteralUVvalueandlisted39ultotalretainedwithoutrepair; actualUVcalibration/volumeconventionunassigned. 410a/bareqPCRprequantificationprimers, notproductionP5/P3wholebodies.'))
    b.op('uv','SourcePBSwash/0.15mJcm2UVCicewatercrosslink',inputs=(b.cond('uv_conditions','ActualsourceUVprogramme'),),product='SourceUVcrosslinkedcell/RNPclasses; crosslinksites/yieldunassembled')
    b.clean('cell_pellet','Actual500g/PBSwash/re-pellet/snapfreeze/thaw')
    b.op('lysis','Source550ulNLB/sonicate5min30sONOFFLOW5cycles4C',inputs=(b.cond('nlb','ActualNLBsourceformulation'),));b.clean('clarify','Source20000g10min4Cinsolublematerialexcluded')
    def capture(key,label):
        bound=g.product(key+'_bound','ActualselectedaffinitybeadassociatedRNPpreparation',K.MOLECULAR);sup=g.product(key+'_supernatant','Actualremovedunboundfraction',K.WASTE)
        g.react(key,label,S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock(key+'_beads','Actual25ulsourceaffinitybeads washed/resuspended500ulNLB',K.SELECTION,R.SELECTION)),(bound,sup));g.discard(sup,'Actualsourceunboundfractionremoved; noquantitativecaptureclaim');b.x=bound
    capture('his','Source25ulHisbeads5minmax10min');b.clean('his_wash','Source800ulNLBwash')
    eluate=g.product('his_eluate','Actual250mMimidazoleeluate',K.MOLECULAR);res=g.product('his_residual','ActualresidualHisbeads/retainedmaterial',K.MOLECULAR)
    g.react('imidazole_release','Source250mMimidazoleNLB10minice',S.MAGIC,((b.x,R.TEMPLATE),b.cond('imidazole','Actual250mMimidazoleNLB')),(eluate,res),reason='Sourceimidazoleaffinityrelease; fullmolecularclassesandresidualyieldunassembled.');g.mark_terminal(Terminal(res.id,Disposition.UNRESOLVED,'SourceHisresidualfateunassigned'));b.x=eluate
    capture('strep','Source25ulC1streptavidin4C1h');b.clean('strep_wash','SourceLDS/PLB/HSB/NDBserialwash')
    b.op('trim','Source1mlNDB/2ulTurboDNase/10ulRNaseI1to2000/37C3minice2min',S.DIGESTION,(b.cat('turbo_dnase','Actual2ulTurboDNase'),b.cat('rnase_i','Actual10uldilutedRNaseI1to2000'),b.cond('trim_conditions','Actualsourcebuffer/time')));b.clean('trim_wash','Actualsupernatantremoval/HSB/NDBwash')
    def pnk(key,label):
        b.op(key,label,S.DEPHOSPHORYLATION,(b.cat(key+'_enzyme','Actualfresh1ulT4PNK10Uul'),b.cond(key+'_buffer','Actual20ulPNKMES6/RNasin/betaME/noATP/37C20min')));b.clean(key+'_wash','SourceHSB/NDBwash')
    pnk('rna_heal','SourceRNA3cyclicphosphatehealingbeforeadapterligation')
    oligo=g.input('s_oligo','SourceTableS1r2A-Pselectedlocalreference, actualstudyconditionassignmentunassigned',K.OLIGO,state=oligo_scene(),chemical_state={'source_ordering':SOURCE_ORDERINGS['r2A-P'],'sugar_blocks':[{'start':0,'end':13,'sugar':'RNA'},{'start':13,'end':50,'sugar':'DNA'}],'five_prime':'P','three_prime':'P','non_nucleotide_linker':{'after_polymer_index':30,'ordering':'/iSp18/','atom_count_nomenclature':'unassembled'},'fold_candidate':{'inferred':True,'paired_stem':13,'loop_flanks':[5,6],'non_nucleotide_spacer':'iSp18'}})
    b.op('adapter_ligate','Source20ulRnl1/1ul10uMs-oligo/2ul1mMATP/PEG/25C1h',S.LIGATION,((oligo,R.STRUCTURAL),b.cat('rnl1','Actual1ulT4RNAligase1'),b.stock('lig_atp','Actual2ul1mMATP'),b.cond('lig_conditions','Actual2ul10xbuffer/4ulPEG/.5ulRNasin/9.5ulwater')),geometry=AdapterLigationGeometry.known('single-strand',oligo_scene(),statement='KnownsourceRNA5P localadapterend; RNA3OHconditionalafterPNK, fulloccupiedhairpin/sealedRNAjunctionunassembled.'),product='Sourcebeadassociateds-oligoligatedRNP/freeadapter/unreactedclasses; fullproductsunassembled');b.clean('lig_wash','SourceHSB/NDBwash')
    b.aliquot('tagged_pool_input','Actualselecteduniquelytaggedsamplepoolcontribution; amountunassigned')
    others=g.input('other_tagged_samples','Otheractualuniquelytaggedsamplebeadcontributions; count/allocations/ordersunassigned',K.MOLECULAR);pool=g.product('tagged_pool','Actualuniquelytaggedbeadpool',K.MOLECULAR);g.react('tagged_pooling','SourcepoolrelevantsamplesAFTERuniqueadaptertagging',S.POOL,((b.x,R.TEMPLATE),(others,R.TEMPLATE)),(pool,));b.x=pool
    pnk('adapter_deprotect','SourcefreshPNKremovess-oligo3Paftertaggedpooling')
    b.op('pk','SelectedXF2source100ulPKmix/10ul20mgmlPK37Cdurationunassigned',S.DEPROTEINIZATION,(b.cat('proteinase_k','Actual10ul20mgmlPKin100ulmix'),b.cond('pk_conditions','SourceTris/NaCl/Tween/EDTA/SDS37C')),product='SourceRNAreleasedfromprotein; wholecovalentRNA/s-oligoandresidualclassesunassembled')
    b.clean('rna_column','SourceZymoOligo200ulbinding/400ulEtOH/elute9.5ul')
    b.aliquot('rt_input','Actual9of9.5ulRNAeluate','Actual9ulRNAforRT','Actual.5uluntransferredRNAeluate')
    parts = circle_precursor_parts()
    hybrid = Scene()
    hybrid.strand('cDNA', parts, mod3='OH', label='Representative cDNA after self-primed copying')
    source_tags = adapter_parts()[:5]
    hybrid.anneal('RNA tag tract', source_tags, to='cDNA',
                  pair=('pulldown_condition', 'Copied pulldown_condition'),
                  label='Local original s-oligo RNA paired to its DNA copy')
    hybrid.note('RNA tag tract', 'Only this paired tract is shown. The original RNA continues into '
                'the target RNA at its 5′ side and the same s-oligo DNA at its 3′ side.')
    hybrid.note('cDNA', 'The 5′ phosphate becomes a terminal feature of this DNA after RNA removal.')
    rt = g.product('rt_product', 'Selected s-oligo-tagged RNA–cDNA hybrid', K.MOLECULAR,
                   state=hybrid, inferred=True, chemical_state={
                       'primer_provenance': 'Retained s-oligo DNA 3′ end after dephosphorylation',
                       'copied_tags': 'Original 13-nt s-oligo RNA tag tract copied into DNA',
                   })
    g.react('rt', 'Reverse-transcribe from the retained s-oligo 3′ end', S.REVERSE_TRANSCRIPTION,
            ((b.x, R.TEMPLATE), (b.x, R.SELF_PRIMER),
             b.cat('ssiii', 'SuperScript III'),
             b.stock('rt_dntp', 'dNTPs', role=R.NUCLEOTIDES),
             b.cond('rt_conditions', 'Source reverse transcription mix and programme')),
            (rt,), reason='The covalently retained s-oligo supplies the primer after removal of its '
                          '3′ phosphate. The known tag contact is shown. Full occupancy remains open.',
            source='Published PMC7026646 Methods line 104, Results lines 170–174 and Fig. 1D')
    b.x = rt
    precursor = Scene()
    precursor.strand('cDNA', parts, mod5='phosphate', mod3='OH',
                     label='Representative 5′-phosphorylated first strand after RNase H')
    precursor.note('cDNA', 'The copied tags are DNA. The original RNA tract is removed in this selected class.')
    b.op('rnase_h','SelectedXF2direct1ulRNaseH37C20minthen54ulwater',S.DIGESTION,(b.cat('rnase_h_enzyme','Actual1ulRNaseH'),b.cond('rnase_h_conditions','Actual37C20min/add54ulwater→75ul')),product='Sourceintended5PcDNAafterRNAhybridandoriginalRNAadaptersegmentdigestion; incompleteconversion/fullproductsunassembled',state=precursor)
    b.clean('cdna_column','SourceZymo150ulbinding/300ulEtOH/elute6.5ul',state=precursor)
    b.aliquot('circle_input','Actual6of6.5ulcDNAeluate','Actual6ulforcircle',
              'Actual.5uluntransferredcDNAeluate',state=precursor)
    circle = circularize_ssdna(
        Construct(parts, 'INFERRED — representative FLASH cDNA circle'),
        five_prime_phosphate=precursor.strands['cDNA'].mod5 == 'phosphate',
        three_prime_oh=precursor.strands['cDNA'].mod3 == 'OH',
    )
    circ = b.op('circle', 'INFERRED — close the compatible first-strand cDNA',
                S.CIRCULARIZATION,
                (b.cat('circligase','Actual.5ulCircLigaseII'),
                 b.cond('circle_conditions','Actual1ulbuffer/.5ul50mMMn/2ul5Mbetaine')),
                product='Circularized cDNA with possible unreacted and off-product classes',
                state=circle,
                geometry=CircularizationGeometry.known(
                    'single-strand intramolecular ligation',
                    statement='Article Methods and Figure 1 describe joining the 5′-phosphate and '
                              '3′-OH with CL9021K. The Lucigen MA298E July 2019 manual independently '
                              'specifies those termini for intramolecular ligation.'))
    q = g.product('qpcr_aliquot', 'Actual1ulcircleforcycle-estimatingqPCR', K.MOLECULAR, state=circle)
    prod = g.product('production_aliquot', 'Actual9ulcircleforproductionPCR', K.MOLECULAR, state=circle)
    g.react('circle_allocation', 'SelectedsourceqPCRguidedroute1ulqPCR/9ulproduction', S.SPLIT,
            ((circ,R.TEMPLATE),), (q,prod), changes_molecule=False)
    analytical_forward = Construct(
        oligo_scene('410a').strands['oligo'].segs, 'Table S1 analytical primer 410a')
    qpf = g.input('qpcr_410a', 'Analytical primer 410a', K.OLIGO,
                  state=analytical_forward)
    qpr = g.input('qpcr_410b', 'Analytical primer 410b', K.OLIGO,
                  state=oligo_scene('410b'), chemical_state={'source_ordering': SOURCE_ORDERINGS['410b']})
    contact = PCRStrandContact('circle', qpf.id, analytical_forward, len(LEFT))
    qpcr_pol = g.input('qpcr_polymerase', 'Analytical qPCR polymerase contribution', K.CATALYST)
    qdone = g.product('qpcr_readout', 'Products of the separate cycle-estimating qPCR', K.MOLECULAR)
    g.react('qpcr', 'Amplify the separate circular cDNA aliquot for quantification', S.PCR,
            ((q, R.TEMPLATE), (qpf, R.STRUCTURAL), (qpr, R.STRUCTURAL), (qpcr_pol, R.CATALYST)),
            (qdone,), geometry=StrandPCRGeometry(
                q.state, (contact,),
                'The Table S1 410a primer has a checked terminal contact on the '
                'first DNA arm of the representative circularized cDNA. Full-length '
                'cDNA recovery, the 410b landing and analytical products remain open.'))
    assay = g.product('qpcr_assessment', 'Analytical material after Ct measurement',
                      K.QC, state=qdone.state)
    cycles = g.product('production_cycle_choice', 'Production cycling decision from the measured Ct',
                       K.CONDITION)
    g.react('read_qpcr', 'Use the measured Ct to set the production cycle count', S.GENERIC,
            ((qdone, R.TEMPLATE),), (assay, cycles), changes_molecule=False)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical cycle-estimation material.'))
    b.x=prod
    master=g.input('q5_master','Actual20ul2xNEBNextQ5MasterMix',K.MOLECULAR);enz=g.product('q5_enzyme','SameactualmasterQ5enzymecomponent',K.CATALYST);nt=g.product('q5_nt','SameactualmasterdNTPcomponent',K.MOLECULAR);buffer=g.product('q5_buffer','Sameactualmasterbuffercomponent',K.CONDITION);g.react('q5_components','SamephysicalPCRmastercomponents, nonewseparateadditions',S.GENERIC,((master,R.TEMPLATE),),(enz,nt,buffer),changes_molecule=False)
    p5_view, p3_view = production_primer_constructs()
    p5 = g.input('production_p5', 'INFERRED — universal P5 production primer (NEBNext Universal PCR Primer reference)',
                 K.OLIGO, state=p5_view,
                 inferred=True, source=PRIMER_REFERENCE)
    p3 = g.input('production_p3', 'INFERRED — barcoded P3 production primer (NEBNext i7 index primer reference)',
                 K.OLIGO, state=p3_view,
                 inferred=True, source=PRIMER_REFERENCE,
                 chemical_state={'sample_index': P3_INDEX})
    contact = PCRStrandContact('circle', p5.id, p5_view, len(LEFT))
    library_view = Scene.duplex(list(library_segments(prod.state)),
                                label='INFERRED — tag-bearing library copied from the circle')
    library_view.note('top', 'Standard Illumina P5/P7 primer bodies are inferred from NEBNext references. '
                             'The displayed tags are a Table S1 example; the study P3 barcode is unassigned.')
    pcr_source = 'Published PMC7026646 Methods line 126, FLASH circle and production PCR'
    water = g.input('production_pcr_water', '8 µL water in the reported production PCR',
                    K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope((water.id,), pcr_source)
    b.op('production_pcr', 'Amplify the retained circularized cDNA with the production primers',
         S.PCR, ((p5, R.STRUCTURAL), (p3, R.STRUCTURAL), (enz, R.CATALYST),
                 (nt, R.NUCLEOTIDES), (buffer, R.CONDITION), (water, R.CONDITION),
                 (cycles, R.CONDITION)),
         geometry=StrandPCRGeometry(
             prod.state, (contact,),
             'INFERRED — the universal P5 primer 3′ end pairs with the first s-oligo DNA arm of the '
             'representative circle. The P3 primer 3′ end repeats the second arm and primes the copy. '
             'Polymerase cannot cross iSp18, so products run from the second arm through the tags '
             'and insert to the first arm.'),
         product='Source production PCR reaction, including library products', state=library_view)
    b.clean('ampure_first', 'Actual1.5xAMPurecleanup', state=b.x.state)
    b.clean('ampure_second', 'Actualsecond1.5xAMPurecleanup/elute10mMTris8/.1percentTween', state=b.x.state)
    b.aliquot('library_qc', 'ActualQubitDNAHS/BioanalyzerHSQCaliquot; amountunassigned',
              qc=True, state=b.x.state)
    acquisition = 'QKI-A XF2 replicate A sample GSM3323934 / SRR7657635'
    instrument = g.input('nextseq_500', 'NextSeq 500', K.CONDITION, source=acquisition)
    library = g.product('library', 'FLASH XF2 sequencing library', K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit retained library for paired-end sequencing', S.GENERIC,
            ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
            changes_molecule=False, source=acquisition)
    g.declare_reviewed_scope((instrument.id, 'load', library.id), acquisition)
    import seqprimers as sp
    g.sequence(library, SequencingPlan(
        library=Construct(library.state.strands['top'].segs, 'INFERRED — FLASH XF2 library'),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1']),
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        read_uses={'Read 1': 'include', 'Read 2': 'extract_then_include'},
        deposited_reads=(ARCHIVE,),
        limitation='GSM3323934 / SRR7657635 records two 75-base archived mates on a NextSeq 500 '
                   'for QKI-A XF2 replicate A. Read primer contacts are inferred from the standard '
                   'Illumina arms of the s-oligo. Acquisition of the P3 barcode as an index read '
                   'is not reported.',
    ))
    g.declare_reviewed_scope(
        ('source', 'uv', 'uv_conditions', 'cell_pellet', 'cell_pellet_condition',
         'lysis', 'nlb', 'clarify', 'clarify_condition'),
        'Published PMC7026646 Methods line 96, from prepared human cells through lysate clarification')
    g.declare_reviewed_scope(
        ('his', 'his_beads', 'his_wash', 'his_wash_condition', 'imidazole_release',
         'imidazole', 'strep', 'strep_beads', 'strep_wash', 'strep_wash_condition',
         'trim', 'turbo_dnase', 'rnase_i', 'trim_conditions', 'trim_wash',
         'trim_wash_condition', 'rna_heal', 'rna_heal_enzyme', 'rna_heal_buffer',
         'rna_heal_wash', 'rna_heal_wash_condition', 's_oligo', 'adapter_ligate',
         'rnl1', 'lig_atp', 'lig_conditions', 'lig_wash', 'lig_wash_condition',
         'tagged_pool_input', 'other_tagged_samples', 'tagged_pooling',
         'adapter_deprotect', 'adapter_deprotect_enzyme', 'adapter_deprotect_buffer',
         'adapter_deprotect_wash', 'adapter_deprotect_wash_condition'),
        'Published PMC7026646 Methods lines 76–90 and 100 plus Supplementary Table S1; '
        'QKI affinity, trimming and tagging scope, without allocation of individual sample tags')
    g.declare_reviewed_scope(
        ('pk', 'proteinase_k', 'pk_conditions', 'rna_column', 'rna_column_condition',
         'rt_input', 'rt', 'ssiii', 'rt_dntp', 'rt_conditions'),
        'Published PMC7026646 Methods line 104, XF1/XF2 recovery and reverse transcription')
    g.declare_reviewed_scope(
        ('rnase_h', 'rnase_h_enzyme', 'rnase_h_conditions', 'cdna_column',
         'cdna_column_condition', 'circle_input'),
        'Published PMC7026646 Methods lines 112 and 126, XF2 cDNA recovery and circle allocation')
    g.declare_reviewed_scope(
        ('circle', 'circligase', 'circle_conditions', 'q5_master', 'q5_components',
         'production_p5', 'production_p3', 'production_pcr', 'ampure_first',
         'ampure_first_condition', 'ampure_second', 'ampure_second_condition', 'library_qc'),
        'Published PMC7026646 Methods line 126, circularization, production PCR and library QC; '
        'native PCR orders, contact and volume discrepancies remain open')
    g.declare_reviewed_scope(
        ('circle_allocation', 'qpcr', 'qpcr_410a', 'qpcr_410b', 'qpcr_polymerase',
         'read_qpcr'),
        'Published PMC7026646 Methods line 126 and Supplementary Table S1, '
        'separate analytical qPCR and the Ct-guided production cycling decision')
    g.cover_source_item(SourceCoverage('spacer', 'modelled', 's_oligo'))
    g.cover_source_item(SourceCoverage(
        'tag_meaning', 'modelled', 's_oligo',
        reason='Reviewed 2026-12-21: Table S1 r2A-P order, article lines 150 and 172 and XF2 v1 '
               'step 21 (NNNNNXXXXXXNN at the start of Read 2). The model keeps the Table S1 order '
               'and the five-random, six-condition, two-replicate roles of the selected pipeline.'))
    g.cover_source_item(SourceCoverage(
        'source_programmes', 'modelled', 'production_pcr',
        reason='Reviewed 2026-12-21: article line 96 and XF2 v1 step 1 both print a UV-C dose in '
               'mJ/cm² (0.15 and 0.15–0.2), so the literal value is kept without repair. The article '
               'production PCR lists 20+1+1+9+8 µL; v1 lists 10 µL Q5 and 19 µL water. These are '
               'different revisions, not a published error; the article formulation is used.'))
    g.annotate(SourceDiscrepancy(
        's_oligo', 'Spacer description in the Methods and supplier order',
        (SourceClaim('Published FLASH Methods, oligonucleotide design',
                     'The prose describes the spacer as eight atoms.'),
         SourceClaim('IDT internal Spacer 18 catalogue and FLASH Supplementary Table S1',
                     'The ordered /iSp18/ code identifies an 18-atom hexaethylene glycol spacer.')),
        'Follow the supplier code for the nonnucleotide connector in the s-oligo.',
        'The Methods name IDT and the study table prints the same order code as the catalogue.',
        'The origin of the eight-atom wording remains unresolved.',
    ))
    return g

def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    start = graph.materials['rt_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('rnase_h_product', 'Remove the RNA from the hybrid',
         'The copied tags stay on the DNA. Cleavage exposes the 5′ phosphate at the first DNA base.'),
        ('circle_product', 'Close the recovered first-strand cDNA',
         'The compatible 5′ phosphate and 3′ hydroxyl permit circularization. The source-derived tags are already DNA.'),
        ('production_pcr_product', 'Copy the retained cDNA circle with the P5 and P3 primers',
         'INFERRED — copying runs from the second s-oligo arm through the tags and insert to the first arm, '
         'because polymerase cannot cross the spacer. The primers add P5, P7 and the P3 barcode.'),
        ('library', 'Recover the sequenced cDNA library',
         'The cleanup retains the amplified products. The separate analytical qPCR determines the cycle count.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=title, note=caption)
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>The QKI XF2 library sequences cDNA copied from RNA recovered with QKI. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the article names a universal P5 and a barcoded P3 primer without sequences. '
             'The P5/P7 bodies follow NEBNext references, which the cited XF2 v1 recipe names as compatible. '
             'The read primer contacts follow the standard Illumina arms printed in the s-oligo. '
             'The study P3 barcode and the RNA insert are placeholders.'),
        '<p>The diagram uses the /iSp18/ connector printed in the order table. '
        'The Methods describe a spacer of a different length.</p>',
        AnnotationSlot.INTRO,
        '<h2>From the RNA–cDNA hybrid to the sequenced library</h2>',
        workflow_panel(retained),
        '<details><summary>Full retained preparation and independent qPCR</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — FLASH library with standard Illumina read primer contacts.',
            note='Read 2 starts with five random positions for deduplication, six bases for the '
                 'pull-down condition and two semi-random replicate positions, then enters the cDNA. '
                 'Read 1 reads the cDNA from the other end; 13 bases are clipped from its 3′ end to '
                 'remove possible read-through into the tags.',
            reads=(SourceRead('Read 1', 75, 'cDNA from the P5 end', 'include'),
                   SourceRead('Read 2', 75, 'UMI, condition tag and replicate tag, then cDNA',
                              'extract_then_include'))),
        '<details><summary>XF2 v1 and kit comparisons</summary>',
        info(f'The cited <a href="{XF2_V1}">XF2 v1 recipe</a> gives separate protocol settings. '
             'For example, step 19 lists 10 µL Q5 mix and 19 µL water, while the article lists '
             '20 µL mix and 8 µL water. The schematic follows the article formulation. '
             'Step 21 labels the first 13 Read 2 bases for its general tag interpretation.'),
        info('XF2 v1 names NEBNext E7600 and NEBNext Index Primers Set 1 as compatible primer sets. '
             'The article specifies a universal P5 and barcoded P3. The exact study stocks '
             'and how its index read was configured remain open.'),
        f'<p><a href="{CIRCLIGASE_GUIDE}">Lucigen CircLigase II manual</a></p>',
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<p class="research-notes"><a href="01_flash.html">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Exact13bpDNAstem',LEFT[:13],revcomp(RIGHT[6:]))
    c('Sourceadapterpolymer50not68nt',len(polymer('r2A-P')),50)
    c('Adapter5Pphysicalmark',oligo_scene().strands['oligo'].mod5,'P')
    c('Spacer separates nucleotide tracts of one source oligo',tuple(''.join(x.top for x in strand.segs)for strand in oligo_scene().strands.values()),(polymer('r2A-P')[:31],polymer('r2A-P')[31:]))
    c('Healingbeforeligation',list(g.steps).index('rna_heal')<list(g.steps).index('adapter_ligate'),True)
    c('TaggedpoolbeforefreshPNK',g.steps['adapter_deprotect'].inputs[0].material,'tagged_pool')
    c('RTnineulcomesfromeluate',g.steps['rt'].inputs[0].material,'rt_input_selected')
    c('NoaddedRTprimer',all(x.material not in('production_p5','production_p3','s_oligo')for x in g.steps['rt'].inputs),True)
    c('RNase H exposes the terminal phosphate while retaining the copied tags',
      (list(g.materials['rt_product'].state.strands), g.materials['rt_product'].state.strands['cDNA'].mod5,
       list(g.materials['rnase_h_product'].state.strands), g.materials['rnase_h_product'].state.strands['cDNA'].mod5),
      (['cDNA', 'RNA tag tract'], '', ['cDNA'], 'phosphate'))
    c('RNaseHnotNaOHselectedXF2',g.steps['rnase_h'].kind,S.DIGESTION)
    c('Circle6ulstockremainder',g.materials['circle_input_remainder'].id,'circle_input_remainder')
    c('qPCRandproductiondistinctactualaliquots',g.steps['production_pcr'].inputs[0].material,'production_aliquot')
    c('ProductionprimersnotqPCR410',tuple(x.material for x in g.steps['production_pcr'].inputs[1:3]),('production_p5','production_p3'))
    c('CopiedRNAdegradationqualified','originalRNAadaptersegment'in g.materials['rnase_h_product'].label,True)
    output = g.materials['library'].state.strands['top'].segs
    c('Library retains the same copied tag and insert interval as the circle',
      tuple(output[4:-2]), tuple(g.materials['production_aliquot'].state.linear.segments[3:]))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkz1141_supp_gkz1141_supplemental_files_Supplementary_Table_1.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1093/nar/gkz1141')):
        rows={}
        for line in p.read_text().split('## sheet s-oligos')[1].splitlines():
            cols=line.split('\t')
            if len(cols)>1:rows[cols[0]]=cols[1].strip()
        for name,raw in SOURCE_ORDERINGS.items():c('Wholeoriginalmodifiedordering '+name,rows.get(name),raw);oligo_scene(name)
    archive = Source(p.parent / 'sra-SRX4519265-full.xml', 'Official SRA XML for QKI-A XF2 replicate A')
    if have(c, archive):
        import xml.etree.ElementTree as ET
        record = ET.parse(archive.path)
        reads = record.findall(f".//RUN[@accession='{ARCHIVE.accession}']/Statistics/Read")
        c('Matched QKI-A XF2 record stores both 75-base mates',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [(str(length), '0') for _, length in ARCHIVE.reads])
    c('Publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
