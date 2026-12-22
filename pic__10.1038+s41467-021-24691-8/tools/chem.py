"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage,DetailView
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.DEPROTEINIZATION,S.TRANSCRIPTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state,inferred=x.inferred);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state,inferred=x.inferred) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g, key, preparation, instrument, measurement):
    source = 'Published PIC Library preparation and sequencing, Methods text line 172'
    retained = g.product(key + '_0', 'Retained library preparation',
                         K.MOLECULAR, state=preparation.state, inferred=preparation.inferred)
    sample = g.product(key + '_1', 'Separate library analytical aliquot', K.QC,
                       state=preparation.state, inferred=preparation.inferred)
    g.react(key, 'Withdraw a separate analytical aliquot', S.SPLIT,
            ((preparation, R.TEMPLATE),), (retained, sample),
            changes_molecule=False, source=source)
    device = g.input(key + '_assay', instrument, K.CONDITION, source=source)
    measured = g.product(key + '_measured', measurement, K.QC)
    g.react(key + '_measure', measurement, S.GENERIC,
            ((sample, R.TEMPLATE), (device, R.CONDITION)), (measured,),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material outside the retained library.'))
    return retained

def pcr(g, key, template, label):
    forward = Construct([Segment('RNA PCR1', PCR1)], name='Source RNA PCR1')
    reverse_stock = pcr_reverse()
    reverse = Construct(reverse_stock.strands['RNA PCR primer2'].segs, name='Source RNA PCR2')
    p1 = g.input(key + '_p0', forward.name, K.OLIGO, state=forward)
    p2 = g.input(key + '_p1', reverse.name, K.OLIGO, state=reverse_stock, chemical_state=reverse)
    source = 'Published PMC8292322, Methods, cDNA library preparation, line 172'
    enzyme = g.input(key + '_enzyme', 'Catalyst in 22.5 µL Phusion High-Fidelity PCR Master Mix',
                     K.CATALYST, source=source)
    water = g.input(key + '_water', '9.9 µL water added to the 9 µL RT allocation',
                    K.CONDITION, source=source)
    program = g.input(key + '_program', '1.8 µL each 10 µM RNA PCR primer; 98 °C 30 s, 11 cycles of '
                      '98 °C 10 s, 60 °C 30 s, 72 °C 30 s; 72 °C 10 min', K.CONDITION, source=source)
    g.declare_reviewed_scope((water.id, program.id), source)
    geometry = StrandPCRGeometry(
        template.state, (PCRStrandContact('RT copy', p1.id, forward, len(pcr1_contact())),),
        'INFERRED — RNA PCR1 can prime on the retained representative randomhexRT copy '
        'when it extends through the uncaged primer-derived region.')
    first_copy = geometry.bindings()[0].product('Conditional RNA PCR1-derived strand')
    handle = RANDOM_HEX[:-6]
    contact = next(PCR2[i:] for i in range(len(PCR2)) if handle.endswith(PCR2[i:]))
    opposite = PrimerExtension(
        first_copy, reverse, len(contact),
        'RNA PCR2 pairs to the copied randomhexRT handle after the selected first extension.')
    duplex = Scene.duplex(opposite.product().segments,
                          label='INFERRED — selected PIC amplicon with the retained inline identifiers')
    product = g.product(key + '_product', 'New DNA copies plus original DNA/free primers/reagents',
                        K.MOLECULAR, state=duplex, inferred=True)
    g.react(key, label, S.PCR, ((template, R.TEMPLATE), (p1, R.STRUCTURAL),
                               (p2, R.STRUCTURAL), (enzyme, R.CATALYST), (water, R.CONDITION),
                               (program, R.CONDITION)),
            (product,), geometry=geometry, source=source)
    g.annotate(DetailView(key, 'INFERRED — RNA PCR2 on the selected first daughter',
                          opposite.statement, state=opposite))
    return product

def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

def finish(g,x,limitation):
 source = 'Published PMC8292322, Methods, cDNA library preparation, line 172'
 platform = g.input('hiseq1500', 'Illumina HiSeq 1500', K.CONDITION, source=source)
 lib = g.product('library', 'Recovered PIC library submitted for sequencing',
                 K.LIBRARY, state=x.state, inferred=x.inferred)
 g.react('library_identity', 'Submit the recovered library to the HiSeq 1500', S.GENERIC,
         ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,), changes_molecule=False, source=source)
 g.declare_reviewed_scope((platform.id, 'library_identity', lib.id), source)
 g.sequence(lib, SequencingPlan(
     acquired_roles=('Read 1', 'Read 2'),
     deposited_reads=(ARCHIVE,),
     read_uses={'Read 1': 'Extract the six-base UMI and six-base RT sample barcode',
                'Read 2': 'Map the expression read to the reference genome'},
     limitation=limitation));g.add_source_item(SourceItem('pending','Full source-specific substrate/adapter/end/read geometry and historical kit originals','Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
 g.cover_source_item(SourceCoverage('pending', 'not applicable', reason=(
     'Reviewed 2026-12-20: the published Methods (PMC8292322 lines 136–176) specify every '
     'library reagent and the whole oligo table (MOESM1 Supplementary Table) without '
     'delegating a step to CEL-seq2 or another protocol; CEL-seq2 is cited as background. '
     'The kits named (SuperScript II, MinElute, MEGAscript T7, ExoSAP-IT, Phusion, AMPure, '
     'RNAClean, Clontech quantification) are used in their standard roles, and the final '
     'P5/P7 arms are standard Illumina TruSeq Small RNA chemistry whose orders are printed '
     'in the study table, so no historical manual revision is needed (2026-12-20 rule). '
     'Random aRNA fragment ends stay placeholders and sequencing-primer landing stays a '
     'stated read limitation; neither is a claim of source absence.')))
 return g

from dataclasses import dataclass, replace
from illumina import P5,P7,TRUSEQ_SMALL_RNA_RA5,TRUSEQ_SMALL_RNA_RA3
SOURCE='Published PMC8292322.1 main56–66/136–176 and published MOESM1 SI p7 whole oligo table (rendered). PubMed identity counts as original1; three-original cap closed. Selected eight-NPOM-cage RT primer, not all optimization controls.'
CAGED_WRITTEN='GCCGGTAATACGACTCACTATAGGGtttGAGttCtACAGTCCGACGATCNNNNNNTCGAAGttTTTTTTTTTTTTTTTTTTTTTTV'
RANDOM_HEX='GCCTTGGCACCCGAGAATTCCA'+'N'*6
PCR1=P5+'GTTCAGAGTTCTACAGTCCGA'
PCR2=P7+'CGTGAT'+'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
ARCHIVE = DepositedReadLayout('SRR10867798', (('Read 1', 15), ('Read 2', 45)),
                             'https://www.ncbi.nlm.nih.gov/sra/SRR10867798')
@dataclass(frozen=True)
class SourceCagedODN:
 written:str=CAGED_WRITTEN
 @property
 def cage_positions(self):return tuple(i for i,b in enumerate(self.written) if b=='t')
 def scene(self):
  # Lowercase t is source NPOM-dT, never silently erased from the reagent identity.
  s=Scene();prefix,tail=self.written.split('NNNNNN');segs=[]
  for i,b in enumerate(prefix):segs.append(Segment('NPOM-caged dT' if b=='t' else 'source backbone',b.upper(),note='Source NPOM-caged dT at this position; pairing/read-through not predicted' if b=='t' else ''))
  segs.append(Segment('source random molecular identifier','N'*6,placeholder=True,feature=feature('pic_umi','umi','random')))
  segs.append(Segment('source selected inline sample barcode',tail[:6],feature=feature('pic_rt_sample','sample_index','fixed')))
  for b in tail[6:]:segs.append(Segment('NPOM-caged dT' if b=='t' else 'source oligo-dT / anchor',b.upper(),placeholder=b=='V',note='Source NPOM-caged dT at this position' if b=='t' else ''))
  s.strand('selected eight-cage RT ODN',segs);return s

def pcr_reverse():
 s=Scene();s.strand('RNA PCR primer2',[Segment('source P7',P7),Segment('source sequencer-index window','CGTGAT',feature=feature('pic_pcr_sample','sample_index','fixed')),Segment('source remainder','GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA')]);return s

def pcr1_contact():
    before_umi = CAGED_WRITTEN.upper().split('NNNNNN', 1)[0]
    return next(PCR1[i:] for i in range(len(PCR1)) if PCR1[i:] in before_umi)


def uncaged_cdna_reference():
    before_umi, after_umi = CAGED_WRITTEN.upper().split('NNNNNN', 1)
    upstream, contact, spacer = before_umi.partition(pcr1_contact())
    return (
        Segment('Promoter-side interval', upstream, inferred=True),
        Segment('Primer-derived PCR1 contact', contact, inferred=True),
        Segment('Primer spacer', spacer, inferred=True),
        Segment('First RT UMI', 'N' * 6, placeholder=True,
                feature=feature('pic_umi', 'umi', 'random')),
        Segment('Source-example first RT sample barcode', after_umi[:6],
                feature=feature('pic_rt_sample', 'sample_index', 'fixed')),
        Segment('First RT poly(dT) segment', after_umi[6:-1], inferred=True),
        Segment('First RT anchor', after_umi[-1], placeholder=True),
        Segment('Selected transcript-derived interval', 'N' * 20, placeholder=True,
                note='Symbolic span with unassigned sequence and length.'),
    )


def amplified_rna_reference(cdna):
    scene = Scene()
    parts = cdna.strands['top'].segs[1:]
    scene.strand('aRNA', tuple(replace(part, top=part.top.replace('T', 'U')) for part in parts),
                 label='INFERRED internal interval of tag-bearing amplified RNA')
    return scene


def final_rt_reference(fragment):
    """Representative PCR-eligible copy from the fragmented aRNA preparation."""
    scene = Scene()
    scene.strand("RT copy", [
        Segment("randomhexRT handle", RANDOM_HEX[:-6]),
        Segment("randomhexRT N6", "N" * 6, placeholder=True),
        *complement_segments(fragment.strands['aRNA'].segs),
    ], label="INFERRED eligible randomhexRT product")
    return scene

def rt(g,key,x,label,primer,conditions,*,primer_name,state=None):
 pr=g.input(key+'_primer',primer_name,K.OLIGO,state=primer);e=g.input(key+'_enzyme','SuperScript II with dNTPs, DTT, RNaseOUT and First-Strand Buffer',K.CATALYST);cond=g.input(key+'_condition',conditions,K.CONDITION);y=g.product(key+'_product','Source RNA/cDNA hybrids plus original RNA, unextended primers, enzyme/reagents and biological companions',K.MOLECULAR,state=state);g.react(key,label,S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(pr,R.STRUCTURAL),(e,R.CATALYST),(cond,R.CONDITION)),(y,));return y

def allocated(g,key,x,label):
 used,rest=split(g,key,x,(label,'Untransferred source stock; actual remainder/fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Exact source aliquot is not assumed to consume entire stock.'));return used

def protocol_graph():
 g=ProtocolGraph('PIC — selected eight-cage transcript preparation',authority=SOURCE,representation='published_instance')
 x=g.input('specimen','Source E14.5 mouse neural-tube section; region-of-interest coordinates unassigned',K.BIOLOGICAL,primary=True)
 x=cleanup(g,'prefixed_rinse',x,'Wash the section in PBS-DEPC before fixation')
 x=op(g,'fix',x,'Fix the section',S.CROSS_LINKING,'Formaldehyde in PBS-DEPC')
 x=op(g,'permeabilize_detergent',x,'Permeabilize with detergent',S.PERMEABILIZATION,'Triton X-100 in PBS-DEPC')
 x=op(g,'permeabilize_acid',x,'Permeabilize with acid',S.PERMEABILIZATION,'Hydrochloric acid')
 x=op(g,'neutralize',x,'Neutralize the acid treatment',S.QUENCHING,'Tris-HCl buffer')
 g.declare_reviewed_scope(('specimen','prefixed_rinse_condition','prefixed_rinse','fix_stock','fix',
                           'permeabilize_detergent_stock','permeabilize_detergent',
                           'permeabilize_acid_stock','permeabilize_acid','neutralize_stock','neutralize'),
                          'Published PMC8292322, Methods, Fixation and permeabilisation')
 x=op(g,'rt_heat',x,'Warm the permeabilized section in PBS-DEPC',
      S.THERMAL_TREATMENT,'Source specimen treatment before RT')
 x=op(g,'rt_cool',x,'Cool the permeabilized section before RT',
      S.THERMAL_TREATMENT,'Ice-cold PBS-DEPC')
 g.declare_reviewed_scope(('rt_heat_stock','rt_heat','rt_cool_stock','rt_cool'),
                          'Published PMC8292322, Methods, In situ RT')
 x=rt(g,'in_situ_rt',x,'Reverse transcribe RNA in situ with the caged RT primer',SourceCagedODN().scene(),'Primer mix (250 ng caged ODN, dNTPs) heated to 65 °C then cooled to 4 °C before adding 1× First-Strand Buffer, DTT, RNaseOUT and 100 U SuperScript II; 42 °C for 60 min, then 70 °C PBS for 10 min',primer_name='Selected eight-cage caged RT ODN')
 uncaged = Scene()
 uncaged.strand('cDNA', uncaged_cdna_reference(), label='INFERRED selected uncaged cDNA')
 x=op(g,'image_and_uncage',x,'Remove NPOM cages from the irradiated region',
      S.CHEMICAL_CONVERSION, 'Region-selective UV exposure. Nonirradiated molecules remain in the specimen.',
      state=uncaged)
 g.declare_reviewed_scope(('image_and_uncage_stock', 'image_and_uncage'),
                          'Published PMC8292322, Methods, UV irradiation')
 x=op(g,'lysis',x,'Lyse the specimen and digest proteins',S.DEPROTEINIZATION,'Proteinase K in 0.1% Tween PBS (400 µg/mL, 55 °C, 30 min); DNA/RNA are not declared digested by proteolysis',state=x.state)
 other=g.input('other_barcode_lysates','Actual independently prepared source replicates carrying distinct RT sample barcodes; identities unassigned',K.MOLECULAR,primary=True);pooled=g.product('pooled_lysates','Source physically combined distinct-barcode lysates and companions',K.MOLECULAR,state=x.state);g.react('pool_replicates','Pool lysates carrying distinct RT barcodes',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,));x=cleanup(g,'minelute',pooled,'Purify cDNA:mRNA hybrids on a MinElute column')
 x=allocated(g,'second_strand_allocation',x,'Carry 15 µL of recovered hybrids into second-strand synthesis')
 second_strand_source = 'Published PMC8292322, Methods, Second-strand DNA synthesis'
 polymerase = g.input('second_strand_polymerase', 'DNA polymerase in the second-strand reaction',
                      K.CATALYST, source=second_strand_source)
 ligase = g.input('second_strand_ligase', 'DNA ligase in the same reaction',
                  K.CATALYST, source=second_strand_source)
 rnase_h = g.input('second_strand_rnase_h', 'RNase H in the same reaction',
                  K.CATALYST, source=second_strand_source)
 nucleotides = g.input('second_strand_dntps', 'dNTPs for second-strand synthesis',
                       K.MOLECULAR, source=second_strand_source)
 buffers = g.input('second_strand_buffers', 'First- and Second-Strand buffers',
                   K.CONDITION, source=second_strand_source)
 cdna = g.product('second_strand_product', 'Second-strand cDNA copies and retained reaction mixture',
                  K.MOLECULAR, source=second_strand_source,
                  state=Scene.duplex(x.state.strands['cDNA'].segs,
                                     label='INFERRED promoter-bearing cDNA duplex'))
 g.react('second_strand', 'Copy cDNA in the coupled second-strand reaction', S.EXTENSION,
         ((x, R.TEMPLATE), (polymerase, R.CATALYST), (ligase, R.CATALYST),
          (rnase_h, R.CATALYST), (nucleotides, R.NUCLEOTIDES), (buffers, R.CONDITION)),
         (cdna,), source=second_strand_source,
         reason='The enzymes are supplied together. Exact promoter copying and remaining hybrid strands are unresolved.')
 g.declare_reviewed_scope((polymerase.id, ligase.id, rnase_h.id, nucleotides.id, buffers.id,
                           'second_strand'), second_strand_source)
 x=cdna
 x=cleanup(g,'ampure_ds',x,'Recover double-stranded cDNA on AMPure XP beads')
 x=allocated(g,'ivt_allocation',x,'Carry 6.4 µL of double-stranded cDNA into transcription')
 ivt_source = 'Published PMC8292322, Methods, IVT, lines 166–168'
 t7 = g.input('ivt_stock', 'MEGAscript T7 RNA polymerase', K.CATALYST, source=ivt_source)
 rntps = g.input('ivt_ntps', 'Source A/G/C/UTP stocks', K.MOLECULAR, source=ivt_source)
 ivt_buffer = g.input('ivt_buffer', 'MEGAscript T7 reaction buffer', K.CONDITION,
                      source=ivt_source)
 amplified = g.product('ivt_product', 'New RNA copies of the selected cDNA', K.MOLECULAR,
                       state=amplified_rna_reference(x.state), inferred=True)
 retained_dna = g.product('ivt_template_dna', 'Parental promoter-bearing DNA after transcription',
                          K.MOLECULAR, state=x.state, inferred=True)
 g.react('ivt', 'Transcribe the promoter-bearing PIC cDNA', S.TRANSCRIPTION,
         ((x, R.TEMPLATE), (t7, R.CATALYST), (rntps, R.NUCLEOTIDES), (ivt_buffer, R.CONDITION)),
         (amplified, retained_dna), source=ivt_source)
 dnase = g.input('turbo_dnase_stock', 'TURBO DNase', K.CATALYST, source=ivt_source)
 digested = g.product('turbo_dnase_product', 'Amplified RNA with DNA hydrolysis products',
                      K.MOLECULAR, state=amplified.state, inferred=True)
 g.react('turbo_dnase', 'Digest the parental DNA in the RNA amplification mixture', S.DIGESTION,
         ((retained_dna, R.TEMPLATE), (amplified, R.STRUCTURAL), (dnase, R.CATALYST)),
         (digested,), source=ivt_source)
 x = digested
 x=op(g,'exosap',x,'Remove leftover primers and nucleotides with ExoSAP-IT',S.DIGESTION,'ExoSAP-IT PCR Product Cleanup Reagent (6 µL, 37 °C, 15 min)',state=x.state)
 fragment_view = Scene()
 fragment_view.strand('aRNA', x.state.strands['aRNA'].segs,
                      label='INFERRED fragment retaining the RNA identifiers')
 fragment_view.note('aRNA', 'The selected fragment contains the displayed interval. '
                    'Its physical ends remain open.')
 x=op(g,'fragment',x,'Fragment amplified RNA',S.FRAGMENTATION,
      'Tris-acetate, potassium acetate and magnesium acetate fragmentation buffer (94 °C, 3 min)',
      state=fragment_view)
 x=op(g,'fragment_quench',x,'Add EDTA before RNAClean XP recovery',S.QUENCHING,
      '2.75 µL of 0.5 M EDTA, pH 8.0, published Methods PMC8292322 line 168',state=x.state)
 x=cleanup(g,'rnaclean',x,'Recover fragmented amplified RNA on RNAClean XP beads')
 x=allocated(g,'second_rt_allocation',x,'Carry 5 µL of amplified RNA into random-primed RT')
 x=rt(g,'randomhex_rt',x,'Copy amplified RNA fragments with the randomhexRT primer',oligo_scene('source randomhexRT',RANDOM_HEX),'Primer mix (250 ng randomhexRT, dNTPs) 65 °C for 5 min then 4 °C before SuperScript II; 25 °C for 10 min, then 42 °C for 1 h',primer_name='randomhexRT primer',state=final_rt_reference(x.state))
 x=allocated(g,'pcr_allocation',x,'Carry 9 µL of RT product into library PCR')
 x=pcr(g,'library_pcr',x,'Amplify the library with RNA PCR primers 1 and 2')
 x=cleanup(g,'library_size',x,'Size-select 250–500 bp library fragments on AMPure XP beads')
 x=assay(g,'bioanalyzer_qc',x,'Agilent Bioanalyzer 2100 high-sensitivity DNA assay', 'Measured library fragment profile')
 x=assay(g,'quant_qc',x,'Clontech Library Quantification Kit', 'Measured library quantity')
 g.declare_reviewed_scope(
     ('in_situ_rt', 'in_situ_rt_primer', 'in_situ_rt_enzyme', 'in_situ_rt_condition'),
     'Published PMC8292322, Methods, In situ RT, and published MOESM1 oligo table.')
 g.declare_reviewed_scope(
     ('lysis', 'lysis_stock', 'minelute', 'minelute_condition', 'other_barcode_lysates',
      'pool_replicates', 'second_strand_allocation'),
     'Published PMC8292322, Methods, UV irradiation and second-strand DNA synthesis.')
 g.declare_reviewed_scope(
     ('ampure_ds', 'ampure_ds_condition', 'ivt_allocation', 'ivt', 'ivt_stock', 'ivt_ntps', 'ivt_buffer',
      'turbo_dnase', 'turbo_dnase_stock', 'exosap', 'exosap_stock', 'fragment', 'fragment_stock',
      'fragment_quench', 'fragment_quench_stock', 'rnaclean', 'rnaclean_condition'),
     'Published PMC8292322, Methods, Second-strand DNA synthesis and IVT, lines 164–168.')
 g.declare_reviewed_scope(
     ('second_rt_allocation', 'randomhex_rt', 'randomhex_rt_enzyme', 'randomhex_rt_primer',
      'randomhex_rt_condition',
      'pcr_allocation', 'library_pcr', 'library_pcr_enzyme', 'library_pcr_p0', 'library_pcr_p1',
      'library_size', 'library_size_condition', 'bioanalyzer_qc', 'bioanalyzer_qc_assay',
      'bioanalyzer_qc_measure', 'quant_qc', 'quant_qc_assay', 'quant_qc_measure'),
     'Published PMC8292322, Methods, Library preparation and sequencing, line 172 and MOESM1 oligo table.')
 return finish(g, x, 'The Methods describe HiSeq 1500 and extract the six-base UMI followed by '
               'the six-base RT sample barcode from Read 1. Read 2 supplies the expression sequence. '
               'The dorsolateral neural-tube replicate GSM4258767 links to paired run SRR10867798, '
               'which stores fixed 15-base and 45-base fields. The index cycle mask and full '
               'primer contacts remain unassigned.')



PAGE_FILE = 'pic.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    retained = Workflow(MolecularState(
        'Selected uncaged first-strand cDNA',
        tuple(graph.materials['image_and_uncage_product'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('second_strand_product', 'Copy the selected cDNA into a promoter-bearing duplex',
         'Second-strand synthesis copies through the uncaged primer-derived region. The same '
         'six-base UMI and inline sample-code region remain on the cDNA.'),
        ('ivt_product', 'Amplify the selected cDNA as RNA',
         'T7 transcription copies the identifier-bearing segment into amplified RNA. '
         'The drawing shows an internal interval with unresolved transcript ends.'),
        ('rnaclean_kept', 'Fragment and recover amplified RNA',
         'A retained fragment can carry the identifier region and the downstream contact.'),
        ('randomhex_rt_product', 'Copy a retained amplified-RNA fragment back into DNA',
         'A selected fragment retains both identifiers and the primer-derived contact. '
         'The random-hexamer primer supplies the other PCR handle.'),
        ('library', 'Add the final sequencing arms and recover the library',
         'The two conditional PCR contacts produce the modeled duplex. The separate PCR index '
         'region stays distinct from the inline RT sample barcode.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return assemble_page(graph, (
        head('PIC'), '<main class="wrap" data-protocol-complete="true"><h1>PIC</h1>',
        '<p>PIC profiles RNA from an imaged region of the E14.5 mouse neural tube. '
        'Light exposes the primer-derived region needed for downstream copying. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<h2>From the uncaged cDNA to the sequenced RNA-derived library</h2>',
        workflow_panel(retained),
        '<details><summary>Full PIC preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Conditional PCR contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — size-selected PIC library with distinct inline identifiers and PCR index',
            reads=tuple(SourceRead(role, length, plan.read_uses[role], handling)
                        for (role, length), handling in zip(ARCHIVE.reads, ('extract', 'include'),
                                                            strict=True)),
            after_html=('<p>The inline barcode identifies a specimen and the imaged region supplies '
                        'spatial assignment. The displayed barcode sequences are published primer '
                        'examples. The study does not assign them to this archived replicate or '
                        'specify a separate index acquisition.</p>')),
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        "</main>",
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();c('NPOM source identity retains eight positions',len(SourceCagedODN().cage_positions),8);c('All four source aliquots retain physical stock',all(k+'_1' in g.terminals for k in ('second_strand_allocation','ivt_allocation','second_rt_allocation','pcr_allocation')),True);c('Proteolysis is deproteinization',g.steps['lysis'].kind,S.DEPROTEINIZATION);c('Graph passes the publication contract',g.publication_problems(),[])
 c('The same inline barcode and UMI persist through both copies and the final library',
   tuple(tuple(sorted(part.feature.id for part in g.materials[key].state.strands[strand].segs
                      if part.feature and part.feature.id != 'pic_pcr_sample'))
         for key, strand in (('ivt_product', 'aRNA'), ('randomhex_rt_product', 'RT copy'),
                             ('library', 'top'))),
   (('pic_rt_sample', 'pic_umi'),) * 3)
 src=Source(sources_root()/'pic__10.1038+s41467-021-24691-8'/'s41467-021-24691-8_supp_41467_2021_24691_MOESM1_ESM.pdf.txt','PublishedSIp7 whole oligo table rendered')
 if have(c,src,label='PublishedSI'):
  t=''.join(src.path.read_text().split());c('Whole selected eight-cage modification pattern exact',CAGED_WRITTEN in t,True);c('Whole randomhex and both final PCR primers exact',all(x in t for x in (RANDOM_HEX,PCR1,PCR2)),True)
 c('DNase consumes the parental DNA from IVT', g.steps['turbo_dnase'].inputs[0].material, 'ivt_template_dna')
 c.report()
if __name__=='__main__':selftest()
