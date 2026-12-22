from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import complement_segments, Construct, Scene, Segment, feature, revcomp
import illumina as il
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_model import molecule, role
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=(),*,state=None):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder,disposition=Disposition.UNRESOLVED):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.QC if disposition==Disposition.QC else K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,disposition,remainder));self.x=y;return y

PAGE_FILE = 'chip-dip.html'

AUTHORITY='Published final PerezGoronzy2024 PDF mainMethods3235–3285; publishedSI1 Methods380–587/originalp26; publishedSupplementaryData1(MOESM4) originalZIP/XMLA1–A97. Three originals; AM/preprint excluded.'
ZYMOSPIN = ('Published Supplementary Information, Library Preparation; Zymo Research DNA Clean & '
            'Concentrator-5 D4014 guide v1.2.1, Product Contents and Protocol.')
EGEL = ('Published Supplementary Information, Library Preparation; Invitrogen E-Gel EX '
        'G401002 certificate and E-Gel user guide MAN0017050, pp. 44–45.')
ANTIBODY_ORDERING='/5phos/TGACTTGNNNNNNNNTATTATGGTAGATCGGAAGAGCGTCGTGTACACAGAGTC/3Bio/'
WORKBOOK_FIRST='/5phos/TGACTTGNNNNNNNNAACTGTTCCAGATCGGAAGAGCGTCGTGTACACAGAGTC/3Bio/'
REPORTER_I5_SITE = 'AGATCGGAAGAGCGTCGTGTA'
REPORTER_SPACER = 'CACAGAGTC'
DPM_READ_EXAMPLE = 'TGGGTGTTTT'
# Cited SPRITE protocol (Quinodoz et al., Nat. Protoc. 2022; ChIP-DIP SI ref. 5,
# "as previously described ... with modifications"), Supplementary Table 2, sheets
# DPM_Top_Plate6 well A1 and DPM_Bottom_Plate6 DPM6bot1. The ChIP-DIP publication
# pipeline's dpm96.fasta names the same 96 Plate-6 members (DPM6A1 = TGGGTGTTTT, the
# 3' ten bases of DPM6bot1). Which DPM members each ChIP-DIP well received is not
# printed, so DPM6A1 is a representative inferred member.
DPM_TOP_WRITTEN = '/5Phos/AAACACCCAAGATCGGAAGAGCGTCGTGTA/3SpC3/'
DPM_BOTTOM_WRITTEN = '/5Phos/TGACTTGTCATGTCTTCCGATCTTGGGTGTTTT'
DPM_SOURCE = ('Cited SPRITE protocol (Quinodoz et al. 2022, doi:10.1038/s41596-021-00633-y), '
              'Supplementary Table 2, DPM_Top_Plate6 A1 and DPM_Bottom_Plate6 DPM6bot1; member '
              'identity matched to the ChIP-DIP publication pipeline dpm96.fasta DPM6A1')
PCR_ARMS_SOURCE = ('ChIP-DIP Supplementary Note 1, Library Preparation and Antibody-ID oligo '
                   'design; GuttmanLab Paper v1.0_publication trimming references; '
                   'cited SPRITE 2022 protocol Box 1.')
PCR_PRIMER_EXCEPTIONS = {
    'pcr': 'Supplementary Note 1 specifies unique i5/i7 primer pairs that add the full Illumina '
           'adapters. The inferred constant arms are shown, and the 21-base antibody reporter '
           'site supports the proposed i5 contact. The selected index lengths and sequences '
           'are unassigned for this aliquot.',
}


def indexed_primer(end, read_site, index):
    return Construct([
        Segment("P5" if index == 'i5' else "P7", end, 'p5' if index == 'i5' else 'p7',
                inferred=True),
        Segment(index + " aliquot index", "XXXXXXXX", "cbc", placeholder=True, inferred=True,
                feature=feature('chipdip.' + index, 'sample_index', 'unknown',
                                note='Length in this view is schematic. The selected index is unassigned.')),
        Segment('Read 1 site' if index == 'i5' else 'Read 2 site', read_site,
                'r1' if index == 'i5' else 'r2', inferred=True),
    ], name='Inferred Illumina ' + index + ' primer family')


I5_PRIMER = indexed_primer(il.P5, il.TRUSEQ_READ1, 'i5')
I7_PRIMER = indexed_primer(il.P7, il.TRUSEQ_READ2, 'i7')


def dpm_parts():
    """DPM6A1 top and bottom strands, 5'->3', split at their paired interval."""
    top = DPM_TOP_WRITTEN.removeprefix('/5Phos/').removesuffix('/3SpC3/')
    bottom = DPM_BOTTOM_WRITTEN.removeprefix('/5Phos/')
    dpm_id = feature('chipdip.dpm', 'inline_barcode', 'whitelist',
                     whitelist='ChIP-DIP pipeline dpm96.fasta (SPRITE Plate 6 DPM members)')
    top_parts = (
        Segment('DPM identifier complement', top[:9], inferred=True),
        Segment('DPM paired core', top[9:20], inferred=True),
        Segment('DPM i5-site tail', top[20:], inferred=True),
    )
    bottom_parts = (
        Segment('DPM Odd-compatible sticky end', bottom[:7], inferred=True),
        Segment('DPM spacer', bottom[7:12], inferred=True),
        Segment('DPM core complement', bottom[12:23], inferred=True),
        Segment('DPM identifier', bottom[23:32], 'cbc', inferred=True, feature=dpm_id),
        Segment('DPM 3′ dT', bottom[32:], inferred=True),
    )
    if (revcomp(top_parts[0].top + top_parts[1].top) != bottom[12:32]
            or top_parts[1].top + top_parts[2].top != REPORTER_I5_SITE
            or bottom_parts[3].top + bottom_parts[4].top != DPM_READ_EXAMPLE
            or bottom_parts[0].top != ANTIBODY_ORDERING[7:14]):
        raise ValueError('DPM strands no longer match the reporter/pipeline references')
    return top_parts, bottom_parts


def dpm_adapter_scene():
    top, bottom = dpm_parts()
    sc = Scene()
    sc.strand('DPM top', top, mod5='P', mod3='C3', label='INFERRED — DPM top strand (SPRITE DPM6 A1)')
    sc.anneal('DPM bottom', bottom, to='DPM top', pair=('DPM identifier', 'DPM identifier complement'),
              mod5='P', unpaired=('DPM Odd-compatible sticky end', 'DPM spacer'),
              label='INFERRED — DPM bottom strand (DPM6bot1)')
    sc.overhang('DPM bottom', 'DPM 3′ dT', polarity='3-prime', owner='adapter', text='3′ dT')
    return sc


def antibody_scene():
    sc=Scene();sc.strand('antibody_id',[
        Segment('Odd tag-compatible sticky end','TGACTTG'),
        Segment('Antibody oligo deduplication UMI','NNNNNNNN',placeholder=True,feature=feature('chipdip.antibody_umi','umi','random')),
        Segment('Antibody-ID identity barcode','TATTATGGT',feature=feature('chipdip.antibody_identity','feature_barcode','fixed',note='Antibody identity; not cell or sample identity')),
        Segment('i5 primer-binding site', REPORTER_I5_SITE),
        Segment('3′ spacer', REPORTER_SPACER)],mod5='P',mod3='biotin');return sc


def indexed_libraries():
    """Illustrative dual-index products in Read 1 sense."""
    sticky, umi, identity, _, _ = antibody_scene().strands['antibody_id'].segs
    tag = Segment('Split-pool barcode', 'X' * 24, "cbc", placeholder=True, inferred=True,
                  feature=feature('chipdip.bead_tag','molecular_complex_barcode','combinatorial'))
    genomic_body = (
        Segment('DPM trim reference', DPM_READ_EXAMPLE, 'cbc', inferred=True,
                note='Read reference for DPM6A1, including the terminal T that reports genomic dA.'),
        Segment('Genomic insert', 'X' * 14, placeholder=True),
        Segment('Far-end DPM copy', revcomp(DPM_BOTTOM_WRITTEN.removeprefix('/5Phos/')),
                inferred=True, note='Copy of the DPM bottom strand ligated at the opposite '
                                    'genomic end; it links the insert to the split-pool tags.'),
    )
    reporter_body = tuple(complement_segments([sticky, umi, identity]))
    return tuple(
        Construct([*I5_PRIMER.segments, *body, tag, *complement_segments(I7_PRIMER.segments)],
                  name=label)
        for body, label in ((genomic_body, 'Genomic DNA library'), (reporter_body, 'Antibody-ID library'))
    )


def indexed_molecules(libraries):
    scene = Scene()
    for lib in libraries:
        scene.strand(lib.name, lib.segments, label=lib.name)
        scene.anneal(lib.name + ' complement', complement_segments(lib.segments), to=lib.name,
                     pair=("P5'", 'P5'), label='Complementary PCR product')
    return scene

def tagged_dna(dpm_state):
    """Native pre-PCR strands retained after split-and-pool tagging."""
    sc = Scene()
    bead_tag = feature('chipdip.bead_tag', 'molecular_complex_barcode', 'combinatorial')
    for strand in ('genomic DNA', 'antibody-ID DNA'):
        tag = Segment('shared split-pool barcode region', '[split-pool barcode]',
                      placeholder=True, feature=bead_tag)
        if strand == 'antibody-ID DNA':
            reporter_strand = dpm_state.strands['antibody_id']
            reporter = reporter_strand.segs
            sc.strand(strand, [tag, *reporter], mod3=reporter_strand.mod3,
                      label='Representative tagged antibody-ID PCR precursor')
            sc.junction(strand, tag.name, reporter[0].name,
                        'Odd ligation at the reporter 5′ end; Odd member per bead not printed')
            continue
        incoming = dpm_state.strands['DPM-tagged DNA']
        sc.strand(strand, [tag, *incoming.segs], mod5='', mod3=incoming.mod3,
                  label='Representative DPM-tagged genomic DNA after split-and-pool')
        sc.junction(strand, tag.name, incoming.segs[0].name,
                    'Odd ligation at the DPM sticky end; tag member not printed')
        opposite = dpm_state.strands['DPM-tagged DNA complement']
        other_tag = Segment('opposite-end split-pool barcode region', '[split-pool barcode]',
                            placeholder=True, feature=bead_tag)
        insert = next(seg for seg in incoming.segs if seg.placeholder)
        sc.anneal('genomic DNA complement', [other_tag, *opposite.segs], to=strand,
                  pair=(insert.name + "'", insert.name), mod3=opposite.mod3,
                  unpaired=(other_tag.name, 'DPM Odd-compatible sticky end', 'DPM spacer',
                            'DPM i5-site tail'),
                  label='Opposite strand, tagged at its own DPM end')
    return sc


def protocol_graph():
    b=B('ChIP-DIP selected equal-bead pool and joint DNA/antibody barcode readout',AUTHORITY,'Actual prepared FA-crosslinked sonicated chromatin lysate; upstream fixation/nuclear factory outside selected boundary');g=b.g;chromatin=b.x
    oligo=g.input('antibody_id_oligo','Actual SI1 example modified antibody-ID oligo, study antibody assignment unassembled',K.OLIGO,state=antibody_scene(),chemical_state={'source_ordering':ANTIBODY_ORDERING,'umi_meaning':'Antibody oligo deduplication only, not genomic DNA dedup','barcode_meaning':'9nt antibody identity, no sample-target assignment invented'})
    b.x=oligo;b.op('oligo_streptavidin','Source20ul10uMoligo+75ulPBS+5ul1mgmlstreptavidin,30minRT',S.BINDING,(b.stock('streptavidin','Actual5ulstreptavidin',K.MOLECULAR,R.STRUCTURAL),),state=oligo.state);oligocomplex=b.x
    b.op('oligo_dilute','909nMstreptavidinmolecule-basedstock diluted1:4 to227nM; fresh1:40 gives5.675nM',S.GENERIC,(b.cond('oligo_dilution','SourcePBS; coupling uses14ul5.675nM'),),state=b.x.state);b.split('coupling_oligo_aliquot','Actual14ul from freshly diluted5.675nM stock','Actual14ul coupling input','Actual untransferred oligo-streptavidin stock; not fresh duplicate');oligocomplex=b.x
    bead=g.input('protein_g_beads','Actual ProteinG Dynabeads molecular stock1ml, storagebuffer retained',K.MOLECULAR)
    beads=g.product('separated_beads','Actual original ProteinG beads after storagebuffer separation',K.MOLECULAR);saved=g.product('saved_storage_buffer','Actual original ProteinG storagebuffer saved for later resuspension; composition unassembled',K.MOLECULAR)
    g.react('save_storage_buffer','Physically retain original ProteinG storagebuffer before PBSt washes',S.SPLIT,((bead,R.TEMPLATE),),(beads,saved));b.x=beads
    b.clean('bead_wash','OncePBSt; original storagebuffer retained for subsequent resuspension')
    b.op('biotinylate','Source1mlbeads+20ul5mMSulfoNHSbiotin30minRT',S.CHEMICAL_CONVERSION,(b.stock('nhs_biotin','ActualNHSbiotin',K.MOLECULAR,R.STRUCTURAL),b.cond('nhs_condition','SourceRT30min')))
    b.split('quench_volume','Source magnetic remove500ul buffer before Tris replacement','Actual bead-containing retained fraction','Actual removed500ul buffer; fate unassigned')
    b.op('nhs_quench','Add500ul1MTris7.4,30minRT',S.QUENCHING,(b.cond('tris','Actual500ul1MTris7.4'),));b.clean('biotin_wash','2x1mlPBSt; wash fractions distinct from saved original storagebuffer')
    b.op('storage_resuspend','Resuspend biotinylated beads using actual saved original storagebuffer',S.GENERIC,((saved,R.STRUCTURAL),))
    b.split('selected_beads','Select10ulbeads for one antibody; other factory stock retained','Actual10ulbeads in200ulbindingbuffer','Other preparedbiotinylated beads outside selected factory')
    b.op('couple_oligo','14ul5.675nM oligo-streptavidin30minRT1200rpm',S.BINDING,((oligocomplex,R.STRUCTURAL),b.cond('coupling_buffer','.5xPBSt/5mMTris8/.5mMEDTA/1MNaCl')),state=oligocomplex.state)
    b.clean('oligo_bead_wash','2xM2/2xPBSt; resuspend200ulPBSt',state=b.x.state)
    qc_source = 'Published Supplementary Note 1, Estimating number of oligos per bead, lines 455–462'
    production = g.product('oligo_qc_selected', 'Production oligo-coupled beads',
                           K.MOLECULAR, state=b.x.state)
    qc_stock = g.product('oligo_qc_remainder', 'Representative well aliquot for oligo-load estimation',
                         K.QC)
    g.react('oligo_qc', 'Reserve an analytical sample from a representative oligo-coupled bead well',
            S.SPLIT, ((b.x, R.TEMPLATE),), (production, qc_stock), source=qc_source)
    b.x = production
    analyzer = g.input('oligo_qc_analyzer', 'Agilent TapeStation with D1000 tape',
                       K.CONDITION, source=qc_source)
    qc_result = g.product('oligo_qc_result', 'Analytical material measured to estimate oligos per bead',
                          K.QC)
    g.react('measure_oligo_qc', 'Submit the analytical aliquot for oligo-load estimation',
            S.GENERIC, ((qc_stock, R.TEMPLATE), (analyzer, R.CONDITION)), (qc_result,),
            changes_molecule=False, source=qc_source,
            reason='Analytical submission only. The terminal tag ligation, PCR and '
                   'unused analytical fraction are unassembled.')
    g.mark_terminal(Terminal(qc_result.id, Disposition.QC, 'Separate analytical result.'))
    g.declare_reviewed_scope((analyzer.id, 'measure_oligo_qc'), qc_source)
    b.op('antibody_couple','2.5ugantibody overnight4C,30sshakingevery15min',S.BINDING,(b.stock('antibody','Actual2.5ug selected antibody; identity-to-exampleoligo assignment unassembled',K.MOLECULAR,R.STRUCTURAL),),state=b.x.state)
    b.clean('antibody_wash','2xPBSt',state=b.x.state)
    b.op('block_sites','Source200ulPBSt+4mMbiotin+2.5ugHumanIgGFc15minRT',S.BINDING,(b.stock('block_biotin','Actualfreebiotin',K.MOLECULAR,R.STRUCTURAL),b.stock('block_fc','ActualHumanIgGFc',K.MOLECULAR,R.STRUCTURAL)),state=b.x.state)
    b.clean('block_wash','2x200ulPBSt+2mMbiotin; remove finalsupernatant',state=b.x.state)
    selected=b.x;others=g.input('other_antibody_beads','Actual distinct oligo/antibody-conjugated bead factories; whole per-antibody preparations outside selected boundary',K.MOLECULAR)
    pool=g.product('bead_pool','Equal-amount bead pool; one representative antibody-ID is shown',K.MOLECULAR,state=selected.state)
    g.react('pool_beads','Source selected equal-bead pooling; titrated alternative not merged',S.POOL,((selected,R.TEMPLATE),(others,R.TEMPLATE)),(pool,),changes_molecule=False)
    b.x=chromatin;b.op('pooled_ip','Source labeled beadpool added lysate1hRT',S.BINDING,((pool,R.STRUCTURAL),b.stock('ip_biotin_fc','ActualPBSt+10mMbiotin+1xPIC+2.5ugHumanIgGFc per10ulbeads',K.MOLECULAR,R.STRUCTURAL)))
    b.clean('ip_washes','2xIPwashI150mMNaCl/2xII500mMNaCl/2xM2; retain physical antibody/bead/oligo/chromatin complexes')
    insert = Segment("bead-associated genomic DNA", "XXXX", placeholder=True)
    repaired = Scene.duplex((insert,), mod5="p", label="Representative blunt genomic duplex")
    tailed = dA_tailed_scene(repair_and_dA_tail(Construct((insert,))),
                             label="Representative dA-tailed genomic duplex")
    reporter = antibody_scene().strands['antibody_id']
    for state in (repaired, tailed):
        state.strand('antibody_id', reporter.segs, mod5='P', mod3='biotin',
                     label='Representative antibody-ID oligo on the same bead')
    b.op('end_repair', 'Repair and phosphorylate bead-bound DNA ends', S.END_REPAIR, (
        b.stock('repair_mix', 'E6050L enzyme cocktail containing T4 DNA polymerase and T4 PNK'),
        b.cond('repair_buffer', 'NEBNext End Repair Reaction Buffer'),
        b.stock('repair_blockers', 'Biotin and human IgG Fc', K.MOLECULAR, R.STRUCTURAL),
    ), state=repaired)
    b.op('repair_quench', 'Quench end repair with the reported EDTA in PBSt', S.QUENCHING, (
        b.stock('repair_edta', 'EDTA in the 100 mM stop solution', K.MOLECULAR, R.STRUCTURAL),
        b.cond('repair_quench_buffer', 'Three sample volumes of PBSt stop solution'),
    ), state=b.x.state)
    b.clean('repair_stop', 'Wash the quenched beads twice with fresh PBSt', state=b.x.state)
    b.op('da_tail', 'A-tail the repaired DNA', S.TAILING, (
        b.stock('tail_mix', 'E6053L Klenow preparation; SI exonuclease descriptions conflict'),
        b.cond('tail_buffer', 'NEBNext dA-tailing reaction buffer'),
        b.stock('tail_blockers', 'Biotin and human IgG Fc', K.MOLECULAR, R.STRUCTURAL),
    ), state=tailed)
    b.op('tail_quench', 'Quench dA-tailing with the reported EDTA in PBSt', S.QUENCHING, (
        b.stock('tail_edta', 'EDTA in the 100 mM stop solution', K.MOLECULAR, R.STRUCTURAL),
        b.cond('tail_quench_buffer', 'Three sample volumes of PBSt stop solution'),
    ), state=b.x.state)
    b.clean('tail_stop', 'Wash the quenched beads twice with fresh PBSt', state=b.x.state)
    dpm_contact = deepcopy(b.x.state)
    incoming_genomic = b.x.state.strands['top']
    incoming_reporter = b.x.state.strands['antibody_id']
    retained_insert, genomic_tail = incoming_genomic.segs
    dpm_terminal = Segment('DPM6bot1 3′ dT', 'T', inferred=True)
    dpm_contact.anneal('DPM contact', [dpm_terminal], to='top',
                       pair=(dpm_terminal.name, genomic_tail.name),
                       label='INFERRED — DPM terminal contact')
    dpm = dpm_adapter_scene()
    dpm_top, dpm_bottom = dpm_parts()
    dpm_beads = Scene()
    dpm_beads.strand('antibody_id', incoming_reporter.segs,
                     mod5=incoming_reporter.mod5, mod3=incoming_reporter.mod3,
                     label=incoming_reporter.label)
    complement, bottom_tail = b.x.state.strands['bottom'].segs
    dpm_beads.strand('DPM-tagged DNA', (*dpm_bottom, retained_insert, genomic_tail, *dpm_top),
                     mod5='P', mod3='C3', label='INFERRED — DPM-ligated genomic DNA on the same bead')
    dpm_beads.anneal('DPM-tagged DNA complement',
                     (*dpm_bottom, complement, bottom_tail, *dpm_top), to='DPM-tagged DNA',
                     pair=(complement.name, retained_insert.name), mod5='P', mod3='C3',
                     unpaired=('DPM Odd-compatible sticky end', 'DPM spacer', 'DPM i5-site tail'),
                     label='Opposite genomic strand with its own DPM')
    for name in ('DPM-tagged DNA', 'DPM-tagged DNA complement'):
        dpm_beads.junction(name, 'DPM 3′ dT', complement.name if 'complement' in name
                           else retained_insert.name, 'DPM-to-genomic bond')
    b.op('dpm_tag', 'Ligate the DPM tag to bead-associated genomic DNA', S.LIGATION, (
        b.stock('dpm_stock', 'INFERRED — DPM adapter (SPRITE Plate 6 member)', K.ADAPTER,
                R.STRUCTURAL, state=dpm, inferred=True, source=DPM_SOURCE),
        b.stock('dpm_ligase', 'Ligase activity of the DPM reaction'),
        b.cond('dpm_blockers', 'Supplemental biotin and Protein G in the ligation reaction'),
    ), geometry=AdapterLigationGeometry.known(
        'cohesive', b.x.state, dpm,
        statement='The DPM bottom strand’s 3′ dT pairs with each genomic 3′ dA; its 5′ '
                  'TGACTTG becomes the common sticky end for the Odd tags. Strands are the '
                  'cited SPRITE Plate 6 DPM6 A1 member, whose identifier matches the ChIP-DIP '
                  'pipeline reference. ChIP-DIP does not print which DPM member each well used.'),
        state=dpm_beads)
    tags = molecule('Odd, Even and Terminal tag stocks', (role('Odd, Even and Terminal tag duplexes; ChIP-DIP lists only their read identifiers (pipeline config), not the ordered strands'),))
    retained_reporter = b.x.state.strands['antibody_id']
    reporter_contact = Scene()
    reporter_contact.strand('antibody_id', retained_reporter.segs,
                            mod5=retained_reporter.mod5, mod3=retained_reporter.mod3,
                            label=retained_reporter.label)
    reporter_contact.anneal(
        'SPRITE Odd2Top1 reference', [Segment('Published Odd 5′ tip', 'CAAGTCA')],
        to='antibody_id', pair=('Published Odd 5′ tip', 'Odd tag-compatible sticky end'),
        mod5='P', label='Representative SPRITE Odd contact')
    b.op('split_pool', 'Ligate successive Odd, Even and Terminal split-pool tags', S.LIGATION, (
        b.stock('tag_plates', 'Round-specific Odd, Even and Terminal tags', K.ADAPTER, R.STRUCTURAL, state=tags),
        b.stock('tag_ligase', 'Ligase activity of the split-pool reactions'),
        b.cond('tag_blockers', 'Supplemental biotin and Protein G per round'),
    ), geometry=AdapterLigationGeometry.unavailable(
        'Genomic and antibody-ID molecules on the same bead receive matching barcode sequences. '
        'The sequence members and occupied ends of the individual rounds remain open.',
        b.x.state, tags), state=tagged_dna(b.x.state))
    b.split('library_aliquot','Resuspend1mlPKbuffer; source selected.05–4percent bead aliquot','Actual chosen bead aliquot; unique library-index pair later','Actual remaining barcoded bead stock/other aliquots, no duplicated fullstock')
    b.op('deproteinize', 'Digest proteins in the selected aliquot', S.DEPROTEINIZATION,
         (b.stock('pk', 'Source Proteinase K'),), state=b.x.state)
    b.op('reverse_crosslinks', 'Reverse crosslinks by overnight incubation', S.CHEMICAL_CONVERSION,
         (b.cond('reversal_conditions', 'Source 65 °C incubation'),), state=b.x.state)
    binding_buffer = g.input('dna_binding_buffer', 'Six sample volumes of D4014 DNA Binding Buffer',
                             K.CONDITION, source=ZYMOSPIN)
    column = g.input('dna_spin_column', 'Source Zymo-Spin IC column', K.SELECTION, source=ZYMOSPIN)
    bound_dna = g.product('dna_column_bound', 'Column-retained genomic and antibody-ID DNA classes',
                          K.MOLECULAR, state=b.x.state, inferred=True, source=ZYMOSPIN)
    load_filtrate = g.product('dna_column_filtrate', 'Separated column load filtrate',
                              K.WASTE, inferred=True, source=ZYMOSPIN)
    g.react('dna_column_bind', 'Bind DNA to the Zymo-Spin column using the reported 6× buffer',
            S.AFFINITY_CAPTURE, ((b.x, R.TEMPLATE), (binding_buffer, R.CONDITION),
                                 (column, R.SELECTION)), (bound_dna, load_filtrate), source=ZYMOSPIN)
    g.discard(load_filtrate, 'The D4014 reference workup removes the column load filtrate.')
    wash = g.input('dna_column_wash_buffer', 'Zymo DNA Wash Buffer from the D4014 reference',
                   K.CONDITION, source=ZYMOSPIN)
    washed_dna = g.product('dna_column_wash_kept', 'DNA retained on the washed column',
                           K.MOLECULAR, state=bound_dna.state, inferred=True, source=ZYMOSPIN)
    wash_filtrate = g.product('dna_column_wash_waste', 'Separated wash liquid',
                              K.WASTE, inferred=True, source=ZYMOSPIN)
    g.react('dna_column_wash', 'Wash the DNA-loaded column with DNA Wash Buffer',
            S.CLEANUP, ((bound_dna, R.TEMPLATE), (wash, R.CONDITION)),
            (washed_dna, wash_filtrate), source=ZYMOSPIN)
    g.discard(wash_filtrate, 'The D4014 reference workup removes the wash filtrate.')
    water = g.input('dna_elution_water', 'Source 21 µL water', K.CONDITION, source=ZYMOSPIN)
    eluate = g.product('dna_isolate_kept', 'Recovered genomic and antibody-ID DNA for indexing PCR',
                       K.MOLECULAR, state=bound_dna.state)
    spent_column = g.product('dna_spent_column', 'Used column with possible residual DNA',
                             K.MOLECULAR, inferred=True, source=ZYMOSPIN)
    g.react('dna_isolate', 'Recover both DNA classes in the 21 µL water eluate', S.CLEANUP,
            ((washed_dna, R.TEMPLATE), (water, R.CONDITION)), (eluate, spent_column), source=ZYMOSPIN)
    g.mark_terminal(Terminal(spent_column.id, Disposition.UNRESOLVED,
                             'The used column is outside the PCR input; its fate remains open.'))
    b.x = eluate
    g.declare_reviewed_scope((
        'dna_binding_buffer', 'dna_spin_column', 'dna_column_bind', 'dna_column_wash_buffer',
        'dna_column_wash', 'dna_elution_water', 'dna_isolate',
    ), ZYMOSPIN)
    b.op('pcr', 'Amplify both DNA classes and add the Illumina arms with the aliquot’s i5/i7 pair', S.PCR, (
        b.stock('pcr_mix', '25 µL Q5 Hot-Start High-Fidelity 2× Master Mix (M0294L)'),
        b.stock('pcr_i5', '2 µL of aliquot-specific i5 primer (12.5 µM)', K.OLIGO, R.STRUCTURAL,
                state=I5_PRIMER, inferred=True, source=PCR_ARMS_SOURCE),
        b.stock('pcr_i7', '2 µL of aliquot-specific i7 primer (12.5 µM)', K.OLIGO, R.STRUCTURAL,
                state=I7_PRIMER, inferred=True, source=PCR_ARMS_SOURCE),
    ), geometry=StrandPCRGeometry(
        b.x.state,
        tuple(PCRStrandContact(strand, 'pcr_i5', I5_PRIMER, len(REPORTER_I5_SITE))
              for strand in ('genomic DNA', 'antibody-ID DNA')),
        'Both tagged classes carry the same 21-base i5 site at their 3′ ends: the DPM top '
        'strand on genomic DNA and the printed reporter region on antibody-ID DNA. The '
        'i7 primer anneals to the Terminal-tag end of the copies; ChIP-DIP does not print '
        'its Terminal tags or the selected i5/i7 index sequences.'),
        product='Mixed indexed genomic DNA and antibody-ID amplicons',
        state=indexed_molecules(indexed_libraries()))
    reporter_template = eluate.state.strands['antibody-ID DNA']
    first_copy = PrimerExtension(
        Construct(reporter_template.segs, name='Tagged antibody reporter'),
        I5_PRIMER, len(REPORTER_I5_SITE),
        'The inferred i5 primer pairs to the published 21-base footprint and copies '
        'the antibody identity before the UMI. The 3′ biotin spacer is outside the copy.',
        template_mod3=reporter_template.mod3,
    )
    g.annotate(DetailView('pcr', 'Antibody-reporter i5 contact', first_copy.statement,
                          state=first_copy))
    b.clean('library_clean', 'Purify PCR products by 1.2× SPRI', state=b.x.state)
    cassette = g.input('library_gel_cassette', 'Invitrogen E-Gel EX 2% agarose, G401002',
                        K.SELECTION, source=EGEL)
    gel_slice = g.product('library_gel_slice', 'Selected DNA-bearing agarose slice',
                          K.MOLECULAR, state=b.x.state, source=EGEL, inferred=True)
    gel_excluded = g.product('library_gel_excluded', 'Other gel regions and excluded DNA',
                             K.WASTE, source=EGEL, inferred=True)
    g.react('library_gel', 'Separate the indexed libraries from excess primers on the 2% E-Gel',
            S.SELECTION, ((b.x, R.TEMPLATE), (cassette, R.SELECTION)),
            (gel_slice, gel_excluded), source=EGEL)
    g.discard(gel_excluded, 'Gel regions outside the selected library fraction do not proceed.')
    recovered = g.product('library_gel_eluate', 'Indexed genomic and antibody-ID DNA recovered from agarose',
                    K.MOLECULAR, state=gel_slice.state)
    residual = g.product('library_gel_residual', 'Remaining agarose and possible residual DNA',
                         K.MOLECULAR, source=EGEL, inferred=True)
    recovery = g.input('library_gel_recovery_conditions',
                       'Study gel extraction chemistry and conditions unresolved', K.CONDITION, source=EGEL)
    g.react('load', 'Recover the selected DNA from the gel slice for sequencing', S.EXTRACTION,
            ((gel_slice, R.TEMPLATE), (recovery, R.CONDITION)), (recovered, residual), source=EGEL,
            reason='The study reports gel purification. Its target size window remains open.')
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'The residual matrix lies outside the recovered library.'))
    g.declare_reviewed_scope(('library_gel_cassette', 'library_gel', 'library_gel_recovery_conditions', 'load'), EGEL)
    sequencing_source = 'Published ChIP-DIP Supplementary Information, Sequencing'
    selected = g.product('joint_loading_selected', 'Recovered genomic and reporter DNA allocated to the same run',
                         K.MOLECULAR, state=recovered.state)
    reserve = g.product('joint_loading_remainder', 'Untransferred recovered stock, amount unassigned',
                        K.MOLECULAR, state=recovered.state)
    g.react('joint_loading_allocation', 'Allocate recovered DNA for the paired sequencing run',
            S.SPLIT, ((recovered, R.TEMPLATE),), (selected, reserve),
            source=sequencing_source, changes_molecule=False)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'The fraction of extracted DNA allocated to this run is unassigned.'))
    run = g.input('joint_run_context', 'Source 300-cycle Illumina sequencing context',
                  K.CONDITION, source=sequencing_source)
    lib = g.product('joint_library', 'Recovered genomic and reporter libraries for the same run',
                    K.LIBRARY, state=recovered.state)
    g.react('submit_library', 'Submit both recovered DNA classes for paired sequencing',
            S.GENERIC, ((selected, R.TEMPLATE), (run, R.CONDITION)),
            (lib,), source=sequencing_source, changes_molecule=False)
    g.declare_reviewed_scope((run.id, 'joint_loading_allocation', 'submit_library'), sequencing_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 100, 'Read 2': 200},
        read_uses={
            'Read 1': 'Identify the molecule class, trim its tag, then map genomic DNA or extract the antibody-ID UMI.',
            'Read 2': 'Extract the split-and-pool barcode and check its round positions.',
        },
        limitation='The Supplementary Information reports an alternative 200-cycle NextSeq run '
                   'with 50 and 150 cycles. The exact selected i5/i7 orders and index acquisition '
                   'remain open.'))
    g.annotate(SourceDiscrepancy(
        'da_tail', 'Two Klenow descriptions in the same dA-tailing paragraph', (
            SourceClaim('Supplementary Information, p. 29, first sentence of dA-tailing',
                        'Klenow fragment (3′→5′ exo)'),
            SourceClaim('Supplementary Information, p. 29, following incubation sentence',
                        'Klenow fragment (exo−)'),
        ), 'The schematic shows reported dA-tailing with the named E6053L kit.',
        'Both expressions appear in the same published paragraph.',
        'The first expression lacks a minus sign. Exact historical enzyme formulation remains open.'))
    g.annotate(DetailView(
        'antibody_id_oligo', 'Example ordered antibody-ID oligo',
        'The 5′ sticky-end segment precedes the 8-base UMI and 9-base antibody identity. '
        'The 3′ biotin couples the oligo to streptavidin.',
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    g.annotate(DetailView(
        'dpm_tag', 'Local DPM contact at one genomic end',
        'The cited SPRITE DPM6bot1 strand ends in the dT that contacts the genomic 3′ dA. '
        'Its last ten bases are the ChIP-DIP pipeline’s DPM6A1 read reference.',
        state=dpm_contact))
    g.annotate(DetailView(
        'split_pool', 'Representative Odd contact on the ordered antibody reporter',
        'The source names Odd as the reporter ligation partner. SPRITE Table S5 '
        'gives a seven-base 5′ tip that pairs with the reporter. This reference '
        'leaves the selected study tag member and remaining junctions open.',
        state=reporter_contact))
    g.annotate(DetailView(
        'joint_library', 'Separate library molecules, shared barcode',
        'The shared bead barcode links genomic and antibody-ID reads during analysis. '
        'The drawn read-primer contacts are inferred from the Illumina-arm model.',
        slot=AnnotationSlot.SEQUENCING))
    g.declare_reviewed_scope((
        'source', 'antibody_id_oligo', 'streptavidin', 'oligo_streptavidin',
        'oligo_dilution', 'oligo_dilute', 'coupling_oligo_aliquot', 'protein_g_beads',
        'save_storage_buffer', 'bead_wash_condition', 'bead_wash', 'nhs_biotin',
        'nhs_condition', 'biotinylate', 'quench_volume', 'tris', 'nhs_quench',
        'biotin_wash_condition', 'biotin_wash', 'storage_resuspend', 'selected_beads',
        'coupling_buffer', 'couple_oligo', 'oligo_bead_wash_condition', 'oligo_bead_wash',
        'oligo_qc', 'antibody', 'antibody_couple', 'antibody_wash_condition', 'antibody_wash',
        'block_biotin', 'block_fc', 'block_sites', 'block_wash_condition', 'block_wash',
        'other_antibody_beads', 'pool_beads', 'ip_biotin_fc', 'pooled_ip',
        'ip_washes_condition', 'ip_washes', 'repair_mix', 'repair_buffer',
        'repair_blockers', 'end_repair', 'repair_edta', 'repair_quench_buffer',
        'repair_quench', 'repair_stop_condition', 'repair_stop',
        'tail_mix', 'tail_buffer', 'tail_blockers', 'da_tail', 'tail_edta',
        'tail_quench_buffer', 'tail_quench', 'tail_stop_condition',
        'tail_stop', 'dpm_stock', 'dpm_ligase', 'dpm_blockers', 'dpm_tag',
        'tag_plates', 'tag_ligase', 'tag_blockers', 'split_pool', 'library_aliquot',
        'pk', 'deproteinize', 'reversal_conditions', 'reverse_crosslinks',
        'pcr_mix', 'pcr_i5', 'pcr_i7', 'pcr',
        'library_clean_condition', 'library_clean',
        'joint_library',
    ), AUTHORITY)
    return g

def render_page():
    import seqprimers as sp
    from page import head, info
    from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
    from protocol_views import assemble_page, PlanLimitationSection

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["joint_library"]
    joint = graph.materials['joint_library'].state
    primers = (sp.TRUSEQ['R1'], sp.TRUSEQ['R2'])
    role_labels = {'Read 1': 'Read 1 (inferred contact)', 'Read 2': 'Read 2 (inferred contact)'}
    library_diagrams = [
        sp.diagram(Construct(joint.strands[name].segs), primers,
                   caption='INFERRED — ' + name, label_segments=True, short_labels=True,
                   role_labels=role_labels)
        for name in ('Genomic DNA library', 'Antibody-ID library')
    ]
    return assemble_page(graph, [
        head('ChIP-DIP — multiplexed chromatin immunoprecipitation'),
        '<main class="wrap" data-protocol-complete="true"><h1>ChIP-DIP</h1>',
        '<p class="research-notes"><a href="01_chip-dip.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('Source: <a href="https://doi.org/10.1038/s41588-024-02000-5">Pérez-Goronzy et al. '
             '(2024)</a>, Methods and Supplementary Information. This view follows the '
             'equal-bead-pool preparation and its reported 100/200-cycle Illumina branch.'),
        '<h2>From the on-bead genomic duplex to the shared-barcode library</h2>',
        '<p>On antibody beads, genomic ends are repaired and dA-tailed. A DPM tag '
        'gives genomic DNA a ligatable handle for the same split-pool tags captured '
        'by the antibody reporter. Protein digestion and crosslink reversal '
        'release both DNA classes from the selected bead aliquot. They remain '
        'separate molecules through a shared indexing PCR and gel selection.</p>',
        AnnotationSlot.INTRO,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("end_repair_product", "ip_washes_kept"),
            ("da_tail_product", "repair_stop_kept"),
            ("split_pool_product", "tail_stop_kept"),
            ("reverse_crosslinks_product", "library_aliquot_selected"),
            ("pcr_product", "dna_isolate_kept"),
            ("library_gel_eluate", "library_clean_kept"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The two library molecules share a split-pool barcode if they came from the same bead. '
        'Genomic reads are assigned to antibody targets using the reporter reads in that barcode group. '
        'Both diagrams show inferred full Illumina arms. The indexes and variable split-pool tags '
        'are schematic. The DPM and reporter sequences are source examples.</p>',
        *library_diagrams,
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                         'Genomic DNA after DPM trimming, or antibody identity followed by '
                         'the reporter UMI.', 'extract_then_include'),
            sp.read_spec('Read 2', plan.read_lengths['Read 2'],
                         'Split-pool barcode, starting at its Terminal-tag end.',
                         'extract'),
        ), 'Reported 300-cycle Illumina run.'),
        '</section>',
        '<details><summary>Alternative read lengths and index acquisition</summary>',
        PlanLimitationSection('joint_library'),
        '</details>',
        '<details><summary>Column workup</summary>',
        info('The Zymo-Spin workup uses the D4014 vendor guide for the column wash. '
             'The study specifies six volumes of binding buffer and a 21 µL water eluate. '
             'The study wash settings and recovery of individual DNA species remain open.'),
        '</details>',
        '<details><summary>Ordered antibody-ID oligo</summary>',
        AnnotationSlot.BEFORE_WORKFLOW, '</details>',
        '<details><summary>Oligo load on a representative bead well</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'oligo_qc_result', stop_steps={'oligo_qc'})),
        '</details>',
        '<details><summary>Conditional contacts and library reference</summary>',
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING, '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as ET
    c=Check();g=protocol_graph();c('Antibody oligo whole source ordering', ''.join(s.top for s in antibody_scene().strands['antibody_id'].segs),ANTIBODY_ORDERING.removeprefix('/5phos/').removesuffix('/3Bio/'));c('Reuses produced original storagebuffer',g.steps['storage_resuspend'].inputs[1].material,'saved_storage_buffer');c('Initial wash consumes separated beads',g.steps['bead_wash'].inputs[0].material,'separated_beads');c('Actual pooledIP precedes DNA repair',g.steps['end_repair'].inputs[0].material,'ip_washes_kept');c('DPM precedes shared bead tagging',g.steps['split_pool'].inputs[0].material,'dpm_tag_product');c('PK uses actual selected aliquot',g.steps['deproteinize'].inputs[0].material,'library_aliquot_selected');c('No covalent DNA antibody fusion constructor',not any('fusion' in x for x in g.steps),True)
    root=sources_root()/Path(__file__).resolve().parents[1].name;p=root/'s41588-024-02000-5_41588_2024_2000_MOESM4_ESM.xlsx'
    if have(c,Source(p,'https://doi.org/10.1038/s41588-024-02000-5')):
        z=zipfile.ZipFile(p);ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'};strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)];c('Original workbook first whole modified oligo',strings[0],WORKBOOK_FIRST)
    p=root/'s41588-024-02000-5_41588_2024_2000_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41588-024-02000-5')):
        t=p.read_text().replace('\n','');c('Original SI example whole modified oligo',ANTIBODY_ORDERING in t.replace(' ',''),True);c('Original genomic dedup positional','alignment position for DNA reads or UMI' in p.read_text(),True)
    c('Published reporter footprint matches the i5 primer 3′ suffix',
      il.TRUSEQ_READ1[-len(REPORTER_I5_SITE):],revcomp(REPORTER_I5_SITE))
    expected_arms = (il.P5, revcomp(il.P7))
    for lib in indexed_libraries():
        c(f'PCR supplies both {lib.name} ends',
          (lib.segments[0].top, lib.segments[-1].top),expected_arms)
    c('Reporter Read 1 starts with the reverse complement of the printed identity',
      indexed_libraries()[1].segments[3].top,revcomp('TATTATGGT'))
    c('Selected preparation passes publication gate', g.publication_problems(), []);c.report()
if __name__=='__main__':selftest()
