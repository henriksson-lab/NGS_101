"""Private2014DSB-specific TdT/biotin/S1 route, locally source-qualified."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature
from endprep import dA_tail_only, dA_tailed_scene
from copy import deepcopy
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceClaim,SourceCoverage,SourceDiscrepancy,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL,*,source_id='source'):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input(source_id,start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def recover_gel_band(self, key, gel_label, band_label, extraction_label):
        g = self.g
        source = 'Published PMC4139894 section 3.5, library preparation'
        gel = g.input(key + '_matrix', gel_label, K.SELECTION, source=source)
        band = g.product(key + '_band', band_label, K.MOLECULAR, state=self.x.state)
        excluded = g.product(key + '_excluded', 'Excluded gel regions and fragments', K.WASTE)
        g.react(key + '_excise', f'Excise {band_label}', S.SELECTION,
                ((self.x, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
                changes_molecule=False, source=source)
        g.discard(excluded, 'Gel regions outside the selected band.')
        extraction = g.input(key + '_extraction', extraction_label, K.SELECTION, source=source)
        eluate = g.product(key + '_kept', 'DNA eluate recovered from the excised region',
                           K.MOLECULAR, state=band.state)
        waste = g.product(key + '_extraction_waste', 'Residual gel and extraction fractions', K.WASTE)
        g.react(key, 'Extract the DNA from the excised gel region', S.CLEANUP,
                ((band, R.TEMPLATE), (extraction, R.SELECTION)), (eluate, waste),
                changes_molecule=False, source=source)
        g.discard(waste, 'Residual gel and excluded extraction material.')
        self.x = eluate

    def split(self,key,label,selected,remainder):
        y = self.g.product(key + '_selected', selected, K.MOLECULAR, state=self.x.state)
        r = self.g.product(key + '_remainder', remainder, K.MOLECULAR, state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

VENDOR_SOURCE = ('INFERRED standard Illumina Genomic DNA single-read sample preparation (Genome Analyzer era): '
                 'forked adapter and PCR primers 1.1/2.1 from Illumina Adapter Sequences #1000000002694 v22, '
                 'Genomic DNA oligos (obsolete), p. 99; drawn under the 2026-12-20 standard-vendor-chemistry rule')
ADAPTER_P = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"


def adapter_arms():
    return (
        [Segment("dT strand fork", TRUSEQ_READ1[:-13], inferred=True),
         Segment("dT strand stem", TRUSEQ_READ1[-13:-1], inferred=True),
         Segment("adapter dT", TRUSEQ_READ1[-1], inferred=True)],
        [Segment("phosphorylated strand stem", ADAPTER_P[:12], inferred=True),
         Segment("phosphorylated strand fork", ADAPTER_P[12:], inferred=True)],
    )


def adapter_reference():
    long_arm, short_arm = adapter_arms()
    scene = Scene()
    scene.strand("dT strand", long_arm)
    scene.anneal("phosphorylated strand", short_arm, to="dT strand",
                 pair=(short_arm[0].name, long_arm[1].name), mod5="phosphate",
                 unpaired=(short_arm[1].name,))
    scene.ligation_end("dT strand", long_arm[-1].name, kind="cohesive", polarity="3-prime")
    return scene


def forked_reference(recipient, donor):
    *insert, tail = recipient.strands["top"].segs
    *insert_b, tail_b = recipient.strands["bottom"].segs
    long_arm = donor.strands["dT strand"].segs
    short_arm = donor.strands["phosphorylated strand"].segs
    rename = lambda seg: Segment(seg.name + " (bottom)", seg.top, seg.tag, seg.placeholder,
                                 seg.inferred, seg.bottom, seg.note, seg.feature, seg.length_bp)
    long_b, short_b = [rename(x) for x in long_arm], [rename(x) for x in short_arm]
    scene = Scene()
    scene.strand("top", [*long_arm, *insert, tail, *short_arm],
                 label="INFERRED — adapter-ligated DSB-derived fragment")
    scene.anneal("bottom", [*long_b, *insert_b, tail_b, *short_b], to="top",
                 pair=(insert_b[-1].name, insert[0].name),
                 unpaired=(long_b[0].name, short_b[1].name), label="")
    scene.junction("top", long_arm[-1].name, insert[0].name)
    scene.junction("top", tail.name, short_arm[0].name)
    scene.junction("bottom", long_b[-1].name, insert_b[0].name)
    scene.junction("bottom", tail_b.name, short_b[0].name)
    return scene


def oligo_construct(seq, name):
    return Construct([Segment(name, seq, inferred=True)], name=name)

from illumina import TRUSEQ_P5_FULL,TRUSEQ_READ1,P7
FW=TRUSEQ_READ1[:22]
RV=P7[:22]+'C'
PCR_PRIMER_1=TRUSEQ_P5_FULL
PCR_PRIMER_2='CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT'  # Illumina Adapter Sequences v22 p. 99, PCR Primer 2.1
if not PCR_PRIMER_2.startswith(RV) or PCR_PRIMER_1[25:47]!=FW:raise AssertionError('printed DSB-seq primers are not parts of the Illumina genomic PCR primers')
P5_ARM=TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)]
SEQ_PRIMERS=(sp.custom('Read 1','Illumina Genomic DNA sequencing primer',TRUSEQ_READ1,VENDOR_SOURCE),)
LITERAL_TE_ML=200
AUTHORITY='Published2014PMC4139894main3.4DSB/common3.5/3.1/Fig1b/5/3.7; actualPDFp9 verified200mL/Fw/Rv. One original, not later2018chapter.'
def oligo(seq):
    s=Scene();s.strand('primer',[Segment('whole source primer',seq)]);return s

def negative_control_graph():
    control_source = 'Published DSB-seq Results §2.2, Figure 3 and Methods §3.4'
    b = B('Independent DSB-seq negative-label control', control_source,
          'Separate high-molecular-weight DNA for the negative-label control',
          K.MOLECULAR, source_id='control_dna')
    g = b.g
    b.op('control_tail','Tail free 3′ ends with dC and unlabelled dT instead of biotin-dU',S.TAILING,(b.stock('control_tdt','SourcecontrolTdT24000U',K.CATALYST,R.CATALYST),b.stock('control_dctp','Sourcecontrol0.5mMdCTP',K.MOLECULAR,R.STRUCTURAL),b.stock('control_ttp','SourceTTP substitutesbiotin16dUTP, exactsourceorderingretained',K.MOLECULAR,R.STRUCTURAL),b.cond('control_conditions','Source same3mlTdTbuffer37C30min exceptlabelsubstitution')),
       product='Unlabelled tailing mixture; complete end distribution remains unassigned')
    b.op('control_workup','Carry the unlabelled DNA through the same capture and recovery',S.MAGIC,(b.stock('control_preparation','Actual source parallelworkup/selectionpreparation; internalstocks/fractionsunassembled',K.MOLECULAR,R.STRUCTURAL),),reason='Source Results §2.2 and Figure 3 define a negative control of labeling and selection. Its full workup and S1 allocation remain open.')
    measured = g.product('control_measured', 'Assayed negative-label recovery control', K.QC)
    g.react('control_measure', 'Quantify DNA recovered from the negative-label control',
            S.GENERIC, ((b.x, R.TEMPLATE),), (measured,), changes_molecule=False,
            source=control_source,
            reason='Figure 3 reports recovered DNA normalized to cell count. The assay stock is unassigned.')
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independent analytical control.'))
    g.declare_reviewed_scope((
        'control_dna', 'control_tdt', 'control_dctp', 'control_ttp', 'control_conditions',
        'control_tail', 'control_preparation', 'control_workup', 'control_measure',
    ), control_source)
    return g


def protocol_graph():
    b=B('DSB-Seq2014 source-specific biotin/TdT preparation',AUTHORITY,'Source500ug preparedHCT116HMWgDNA; common3.1/3.2upstream extraction/ETOexposure outside graph',K.MOLECULAR);g=b.g
    b.op('tdt','Add dC and biotin-16-dU tails to free 3′ ends with TdT',S.TAILING,(b.stock('tdt_enzyme','Terminal transferase (Roche), 24,000 U',K.CATALYST,R.CATALYST),b.stock('dctp','dCTP tailing substrate, 0.5 mM',K.MOLECULAR,R.STRUCTURAL),b.stock('biotin_dutp','Biotin-16-dUTP tail label, 0.02 mM',K.MOLECULAR,R.STRUCTURAL),b.cond('tdt_conditions','3 mL Roche TdT buffer, 37 °C for 30 min')),
       product='Source biotin-nucleotide-containing3tails plus unreactedDNA/freeNTPs; no quantitative DSB specificity/yield claim')
    b.op('tdt_stop','Stop the tailing reaction with EDTA',S.QUENCHING,(b.cond('edta','EDTA to 20 mM'),))
    b.clean('tail_extract', 'Recover aqueous DNA after phenol/chloroform extraction')
    b.clean('tail_precipitate_first', 'Precipitate the DNA to remove unincorporated label')
    b.clean('tail_clean', 'Repeat the precipitation and resuspend the labelled DNA in TE')
    b.op('sonicate','Sonicate the labelled DNA into short fragments',S.FRAGMENTATION,(b.cond('sonication','Bioruptor, 30 × 30 s at medium power with 30 s on ice, to 200–400 bp'),))
    bound=g.product('streptavidin_bound','Source kilobaseBINDER bead-retained preparation; exactbound/freeDNA classes unassigned',K.MOLECULAR);flow=g.product('streptavidin_unbound','Actual nonretained selection fraction; laterfateunassigned',K.MOLECULAR)
    g.react('capture','Capture biotin-tailed fragments on streptavidin beads',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('streptavidin_beads','Source streptavidin-coatedkilobaseBINDERbeads',K.SELECTION,R.SELECTION)),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Nonretained fraction not implicitly sequenced.'));b.x=bound
    b.clean('capture_wash','Wash away unbound fragments in high-salt buffer')
    b.op('release', 'Heat the bead preparation to release captured DNA',
         S.THERMAL_TREATMENT,
         (b.cond('release_buffer', '10 mM Tris pH 7.5, 1 mM EDTA, 1 M NaCl and '
                 '2 M β-mercaptoethanol, 75 °C for 4 h'),),
         product='Released DNA with terminal biotin tails and possible residual bead-associated '
                 'material; recovery unassigned')
    b.clean('release_clean', 'Purify released DNA with QIAquick before removing biotin tails')
    b.op('s1','Remove the single-stranded biotin tails with S1 nuclease',S.DIGESTION,(b.stock('s1_enzyme','S1 nuclease (Fermentas), 30 U',K.CATALYST,R.CATALYST),b.cond('s1_conditions','110 µL recommended buffer, 37 °C for 30 min')),product='Source tail-removal DNA classes plus remaining/incompletelycleaved/damagedDNA and tailfragments; exact molecular ends unassembled')
    b.clean('s1_clean','Purify the tail-trimmed DNA')
    g.declare_reviewed_scope((
        'source', 'tdt_enzyme', 'dctp', 'biotin_dutp', 'tdt_conditions', 'tdt', 'edta',
        'tdt_stop', 'tail_extract_condition', 'tail_extract', 'tail_precipitate_first_condition',
        'tail_precipitate_first', 'tail_clean_condition', 'tail_clean', 'sonication', 'sonicate',
        'streptavidin_beads', 'capture', 'capture_wash_condition', 'capture_wash',
        'release_buffer', 'release', 'release_clean_condition', 'release_clean',
        's1_enzyme', 's1_conditions', 's1', 's1_clean_condition', 's1_clean',
    ), 'Published PMC4139894 Methods §3.4 and Figure 1b, DSB label and recovery. '
       'The precursor reference is a tagging and enrichment precedent. The local paper '
       'specifies these DSB steps, including release and S1 tail removal.')
    body = Construct([Segment('Unknown duplex insert', 'XXXX', placeholder=True,
                              note='Schematic region; sequence and length unassigned')])
    blunt = Scene.duplex(tuple(body), label='Selected blunt end-repaired duplex', mod5='p', mod3='OH')
    blunt.strands['top'].mod5 = 'p'
    blunt.strands['top'].mod3 = 'OH'
    b.op('end_repair','Blunt and phosphorylate the fragment ends',S.END_REPAIR,(b.stock('end_enzymes','Epicentre End-Repair enzyme mix (T4 DNA polymerase and T4 PNK), 1 µL',K.CATALYST,R.CATALYST),b.stock('end_dntps','dNTPs, 0.25 mM each',K.MOLECULAR,R.STRUCTURAL),b.stock('end_atp','ATP, 1 mM',K.MOLECULAR,R.STRUCTURAL),b.cond('end_buffer','End-repair buffer (33 mM Tris-acetate, 66 mM potassium acetate, 10 mM magnesium acetate, 0.5 mM DTT), room temperature for 45 min')),
         state=blunt, product='Selected blunt end-repaired DNA and other reaction material')
    b.clean('end_clean','Purify the blunt-ended DNA')
    b.op('a_tail','Add a 3′ dA to each blunt end with Klenow exo−',S.TAILING,(b.stock('klenow','Klenow fragment (3′→5′ exo−), 15 U',K.CATALYST,R.CATALYST),b.stock('datp','dATP, 0.2 mM',K.MOLECULAR,R.STRUCTURAL),b.cond('atail_conditions','37 °C for 30 min')),product='Source dA-tailed DNA mixture; incomplete and unreacted molecules may remain',
         state=dA_tailed_scene(
             dA_tail_only(body, top_five_prime_phosphate=True, bottom_five_prime_phosphate=True),
             'Selected dA-tailed duplex'))
    adapter_view = adapter_reference()
    ligation_source = 'Published PMC4139894 §3.5, Template Preparation for Sequencing Analysis'
    adapter = b.stock('adapters', '0.1 µL Illumina genomic adaptor oligo mix (forked, 3′ dT)',
                      K.ADAPTER, R.STRUCTURAL, state=adapter_view, source=VENDOR_SOURCE,
                      inferred=True)
    ligase = b.stock('ligase', '1000 U T4 DNA ligase', source=ligation_source)
    incubation = b.cond('ligation_conditions', 'Room-temperature ligation for 30 minutes')
    tailed = b.x
    contact = deepcopy(tailed.state)
    donor_tip = adapter_view.strands['dT strand'].segs[-1]
    contact.anneal('reference adapter tip', [donor_tip], to='top',
                   pair=(donor_tip.name, 'top 3-prime dA'),
                   label='INFERRED — adapter dT paired to the fragment dA')
    geometry = AdapterLigationGeometry.known(
        'cohesive', adapter_view, tailed.state, contact,
        statement='Section 3.5 adds a protruding 3′ dA before Illumina adaptor ligation. '
                  'INFERRED — the standard Illumina genomic forked adapter supplies the '
                  'pairing 3′ dT.')
    b.op('adapter_ligate', 'INFERRED — ligate the Illumina genomic adapter to both dA-tailed ends',
         S.LIGATION, (adapter, ligase, incubation), geometry=geometry,
         state=forked_reference(tailed.state, adapter_view),
         product='Adapter-bearing DSB-derived fragments and unligated reaction material')
    b.clean('postligation','Purify the ligation products')
    b.recover_gel_band('pre_pcr_gel', '2% Invitrogen E-Gel', 'the 200–400 bp region',
                       'QIAGEN MinElute Gel Extraction Kit; recovered in 12 µL')
    stock=g.input('pcr_stock','Illumina genomic PCR mix used for 18 cycles; exact quantities unreported',K.MOLECULAR,source=ligation_source)
    f=g.product('fw','Illumina genomic PCR primer 1.1 (P5 + Read 1 site); printed in part as Fw',K.OLIGO,state=oligo_construct(PCR_PRIMER_1,'Illumina genomic PCR primer 1.1'),inferred=True)
    r=g.product('rv','Illumina genomic PCR primer 2.1 (P7 arm); printed in part as Rv',K.OLIGO,state=oligo_construct(PCR_PRIMER_2,'Illumina genomic PCR primer 2.1'),inferred=True)
    nts=g.product('pcr_nts','SamepreparedPCR nucleotidecomponent',K.MOLECULAR);enzyme=g.product('pcr_enzyme','SamePCR enzymecomponent, identityunassembled',K.CATALYST);buf=g.product('pcr_buffer','SamepreparedPCRconditions',K.CONDITION)
    g.react('pcr_components','Same source preparedPCRstockcomponents, not freshduplicateadditions',S.GENERIC,((stock,R.TEMPLATE),),(f,r,nts,enzyme,buf),changes_molecule=False)
    long_arm, short_arm = adapter_arms()
    insert = tailed.state.strands['top'].segs[0]
    body_parts = [Segment('P5 arm', P5_ARM, inferred=True), *long_arm, insert,
                  Segment('insert 3′ dA', 'A', inferred=True), *short_arm]
    amplified = Scene.duplex(body_parts, label='INFERRED — Illumina genomic single-read DSB-seq library')
    amplified.junction('top', long_arm[-1].name, insert.name, 'adapter–fragment junction')
    pcr_geometry = StrandPCRGeometry(b.x.state, (
        PCRStrandContact('top', r.id, r.state,
                         len(PCR_PRIMER_2)),),
        statement='INFERRED — primer 2.1 pairs across the phosphorylated adapter strand and the '
                  'adjacent fragment dA. Primer 1.1 ends in the Read 1 site, so it primes the first copy.')
    b.op('pcr','Amplify the selected band for 18 cycles with the Illumina genomic PCR primers',S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(nts,R.STRUCTURAL),(enzyme,R.CATALYST),(buf,R.CONDITION)),geometry=pcr_geometry, state=amplified,
         product='Amplified adapter-bounded DSB-derived fragments')
    g.annotate(SourceDiscrepancy(
        'pcr', 'Printed PCR primers are partial Illumina genomic primer sequences',
        (SourceClaim('DSB-seq Methods §3.5 (PMC4139894, p. 13119–13120)',
                     'Amplified using Illumina primers Fw 5′-ACACTCTTTCCCTACACGACGC-3′ '
                     'and Rv 5′-CAAGCAGAAGACGGCATACGAGC-3′; the purified product was used directly '
                     'for Genome Analyzer cluster generation.'),
         SourceClaim('Illumina Adapter Sequences #1000000002694 v22, Genomic DNA oligos (obsolete), p. 99',
                     'PCR Primer 1.1 is 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT-3′ '
                     'and PCR Primer 2.1 is 5′-CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT-3′. The printed Fw is '
                     'an internal 22-nt segment of Primer 1.1 without the P5 flow-cell sequence; the '
                     'printed Rv is the 5′ 23 nt of Primer 2.1.')),
        model_choice='The model draws the complete Illumina genomic PCR primers 1.1 and 2.1, marked inferred.',
        evidence='The article calls them Illumina primers, both printed sequences are exact parts of the kit '
                 'primers, and a product made with the printed Fw alone would lack the P5 end needed for '
                 'the reported cluster generation.',
        uncertainty='Whether the printed sequences are abbreviations or the oligos actually ordered is not stated. '
                    'The study PCR stock is otherwise unreported.'))
    b.recover_gel_band('post_pcr_gel', '2.5% agarose gel', 'the 220–500 bp region',
                       'QIAGEN gel extraction kit')
    b.split('load_aliquot','Sourceclusterloadingallocation, exactamountunassigned','ActualGenomeAnalyzerloadingaliquot','Untransferredsourcepurifiedlibrarystock, fateunassigned')
    lib = g.product('library', 'Selected purified DSB-seq library for cluster generation',
                    K.LIBRARY, state=b.x.state, inferred=True)
    g.react('load', 'Submit the recovered library aliquot for Genome Analyzer cluster generation',
            S.GENERIC, ((b.x, R.TEMPLATE),), (lib,), changes_molecule=False,
            source='Published Methods §3.5, Template Preparation for Sequencing Analysis')
    g.declare_reviewed_scope(
        ('end_repair', 'end_enzymes', 'end_dntps', 'end_atp', 'end_buffer',
         'end_clean', 'end_clean_condition', 'a_tail', 'klenow', 'datp',
         'atail_conditions', 'adapter_ligate', 'adapters', 'ligase', 'ligation_conditions',
         'postligation', 'postligation_condition', 'pre_pcr_gel', 'pre_pcr_gel_matrix',
         'pre_pcr_gel_excise', 'pre_pcr_gel_extraction', 'pcr_stock', 'pcr_components', 'pcr',
         'post_pcr_gel', 'post_pcr_gel_matrix', 'post_pcr_gel_excise',
         'post_pcr_gel_extraction', 'load_aliquot', 'load', lib.id),
        'JATS PMC4139894 §3.5, Template Preparation for Sequencing Analysis. '
        'The stock classes, named PCR primers and excised bands are source-scoped. '
        'Complete sequence, occupied adapter and PCR contacts remain open.')
    library_construct = Construct(list(lib.state.strands['top'].segs), name='INFERRED DSB-seq library')
    g.sequence(lib, SequencingPlan(
        library=library_construct, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1',), read_lengths={'Read 1': 36}, read_uses={'Read 1': 'include'},
        limitation='The published Methods specify Illumina Genome Analyzer sequencing and '
                   'alignment of 36-base reads to hg19 with redundant reads removed. Figure 5 '
                   'reports tag densities across gene regions. The S1 workup removes the '
                   'biotinylated tail before library construction, so reads report the recovered '
                   'fragments rather than an exact break base. The Read 1 primer is the standard '
                   'Illumina genomic sequencing primer, drawn as inferred; no index read is described.'))
    g.annotate(SourceDiscrepancy(
        'tdt', 'Printed TE volume and etoposide exposure',
        (SourceClaim('Methods §3.4 (original PDF p. 9)',
                     'After the second precipitation the DNA is dissolved in 200 mL of TE buffer.'),
         SourceClaim('Methods §3.1', 'Cells were exposed to 20 µM etoposide for 20 minutes.'),
         SourceClaim('Figure 5 caption', 'The displayed DSB and SSB profiles used 20 µM etoposide for 5 minutes.')),
        model_choice='The model starts at prepared high-molecular-weight DNA and records the printed 200 mL value '
                     'without converting it.',
        evidence='The 500 µg preparation was tailed in 3 mL, so a 200 mL resuspension is out of scale with the '
                 'surrounding steps. Neither printed value changes the molecular route drawn.',
        uncertainty='The intended resuspension volume and the exposure time of the sequenced preparation remain open.'))
    g.add_source_item(SourceItem(
        'source_discrepancy', 'Unresolved values in the source DSB preparation',
        'Methods §3.4 prints 200 mL for TE resuspension. Methods §3.1 reports 20 '
        'minutes of exposure and Figure 5 reports 5 minutes. The intended volume '
        'and exposure of the sequenced preparation remain open.',
    ))
    g.cover_source_item(SourceCoverage(
        'source_discrepancy', 'modelled', 'tdt',
        reason='Declared as a published discrepancy on the TdT labeling step and shown on the page.'))
    g.add_source_item(SourceItem(
        'native_library_ends', 'Historical Illumina adapter and native acquisition',
        'Methods §§3.5 and 3.7 give the PCR primer orders and mapped read length. '
        'Historical adapter stock, the occupied PCR and sequencing-primer contacts, '
        'and the instrument recipe remain open.',
    ))
    g.cover_source_item(SourceCoverage(
        'native_library_ends', 'modelled', 'pcr',
        reason='Reviewed 2026-12-21: §3.5 names the Illumina adaptor oligo mix and Illumina primers without '
               'modification; the Kouzine et al. 2013 published Extended Experimental Procedures (Cell, mmc2) '
               'add no library oligos. Under the 2026-12-20 standard-vendor-chemistry rule the Illumina Genomic '
               'DNA forked adapter, PCR primers 1.1/2.1 and sequencing primer are drawn as inferred from '
               'Illumina Adapter Sequences v22 p. 99; the partial printed primers are a declared discrepancy.'))
    return g

PAGE_FILE = 'dsb-seq.html'


TITLE = 'DSB-seq library preparation'
NOTES = '01_dsb-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    tailed = graph.materials['a_tail_product']
    route = Workflow(MolecularState('DSB-enriched fragment after S1 tail removal, end repair and dA tailing',
                                    tuple(tailed.state.rows())), track_graph=False)
    for key, name, note in (
        ('adapter_ligate_product', 'INFERRED — the genomic adapter joins both dA-tailed ends',
         'The adapter dT pairs with each fragment dA. The fork leaves the Read 1 arm and the P7-side arm unpaired.'),
        ('pre_pcr_gel_kept', 'Gel selection keeps the adapter-bearing fragments',
         'The 200–400 bp band is the template for amplification.'),
        ('pcr_product', 'INFERRED — PCR adds the P5 end and copies the fragment between the adapters',
         'Primer 2.1 copies the P7-side arm and primer 1.1 adds P5 to the Read 1 side.'),
        ('post_pcr_gel_kept', 'Gel selection keeps the final library band',
         'The 220–500 bp PCR products are loaded for cluster generation.'),
    ):
        route.react(name, graph.materials[key].state.rows(), name=name, note=note)
    readout = SequencingReadout(
        'library',
        caption='INFERRED — DSB-seq library with the standard Illumina genomic single-read adapter',
        note='The drawn library is the etoposide-treated HCT116 DSB-seq library. The labeling, capture and '
             'S1 steps come from Methods §3.4; the adapter, PCR primers and Read 1 site are the standard '
             'Illumina Genomic DNA design and are inferred. Instrument cycles are not reported.',
        reads=(SourceRead('Read 1', '36 aligned bases',
                          'Genomic sequence from one end of a recovered DSB-associated fragment, mapped '
                          'to hg19 and summed into break-enrichment profiles.', 'include'),),
    )
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info('<a href="https://doi.org/10.3390/ijms150713111">Published defining article (2014)</a>. '
             'Terminal transferase adds biotin-containing tails to the 3′ ends of DNA breaks. After '
             'sonication, streptavidin recovers the labelled fragments, S1 nuclease removes the tails, '
             'and the recovered DNA becomes an Illumina genomic library.'),
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the recovered DSB fragments to the sequenced library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        workflow_panel(route),
        readout,
        '<details><summary>Full DSB labeling, capture and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Independent negative-label recovery control</summary>',
        workflow_panel(workflow_from_protocol_graph(negative_control_graph(), 'control_measured'),
                       reference=True),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Biotintailing precedesphysicalshear',g.steps['sonicate'].inputs[0].material,'tail_clean_kept')
    c('S1usesreleasedpurifiedDNA',g.steps['s1'].inputs[0].material,'release_clean_kept')
    c('LibraryrepairfollowsS1',g.steps['end_repair'].inputs[0].material,'s1_clean_kept')
    c('PCRusesactualselectedband',g.steps['pcr'].inputs[0].material,'pre_pcr_gel_kept')
    control = negative_control_graph()
    c('ControlisactualindependentDNA',control.steps['control_tail'].inputs[0].material,'control_dna')
    c('Controlisnotproductionreads',control.terminals['control_measured'].disposition,Disposition.QC)
    c('Sourceunitnotnormalized',LITERAL_TE_ML,200)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'ijms150713111_PMC4139894.xml.txt'
    if have(c,Source(p,'https://doi.org/10.3390/ijms150713111')):
        t=''.join(p.read_text().split());c('ActualwholeFwtranscription',FW in t,True);c('ActualwholeRvtranscription',RV in t,True);c('Sourcebiotin/S1inventory','Biotin-16-dUTP'in t and '30UofS1'in t,True);c('Literal200mLsource','200mLofTEbuffer'in t,True)
    c('Graph is publishable',g.publication_problems(),[]);c('Page carries the finished marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
