"""Xu et al. 2023; source-owned snRandom reaction and identifier declarations."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[2]; sys.path[:0]=[str(ROOT/'lib')]
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from protocol_model import role
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
import seqprimers as sp
TITLE='snRandom-seq — FFPE single-nucleus total RNA'
NOTES='01_snrandom-seq.html'
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41467-023-38409-5">Xu et al., Nature Communications (2023)</a>; published Methods and SI Table1.'
GSA_EXPERIMENT = 'CRX737303'
GSA_RUN = 'CRR820073'
GSA_SAMPLE = 'SAMC1213855'
GSA_PROJECT = 'https://ngdc.cncb.ac.cn/gsa/browse/CRA010745'
GSA_LIBRARY_METADATA = f'https://ngdc.cncb.ac.cn/search/api/specific?q={GSA_EXPERIMENT}&db=gsa&size=10'
ND607_V231_ARCHIVE = (
    'https://web.archive.org/web/20240706105811id_/https://v4.cecdn.yun300.cn/'
    '100001_2005205005%2FND607%EF%BC%88%E5%8D%95%E9%A1%B5%EF%BC%89V23.1.pdf'
)
SUMMARY='Nuclear DNA blocking, random/oligo(dT) RT and variable dA tailing precede droplet bead extension, PFO recovery, cDNA PCR and ND607-01 library preparation.'
CAVEAT=('ND607 v8.1 and v23.1 document compatible 3′ dT adapter geometry and multiple adapter and PCR-primer options. '
        'The exact stock, primer orders and index allocation remain open. The bead oligo contains deoxyuridine. '
        'The precise release enzyme and retained tether end remain open.')
BLOCK_PRIMER="GAGAATGTGAGTGAAGATGTATGGTGANNNNNNN"
RT_HANDLE="GGAGTTGGAGTGAGTGGATGAGTGATGGAAGGAAT"
BEAD_LINKER_12="TGGT"
BEAD_LINKER_23="GAGA"
BEAD_ANCHOR_WRITTEN="/5Acryd/ATTATATATATUGTGAGTGATGGTTGAGGATGTGTGGAGATA"

# Vazyme N801/N802 and N805–N808 Version 5.1, under library structure and sequences.
SINGLE_INDEX_LEFT = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
SINGLE_INDEX_READ2 = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
SINGLE_INDEX_RIGHT = "ATCTCGTATGCCGTCTTCTGCTTG"
SINGLE_INDEX_CONTACTS = tuple(sp.TRUSEQ[role] for role in ("R1", "R2", "I1"))


PCR1='GGAGTTGGAGTGAGTGGATGAGTGATG'
PCR2='GTGAGTGATGGTTGAGGATGTGTGGAGATA'
cbc1=Segment('cell barcode 1','B'*10,'cbc',placeholder=True,feature=feature('cell_barcode_1','cell_barcode','combinatorial',group='cell_barcode',part='round 1'))
cbc2=Segment('cell barcode 2','C'*10,'cbc',placeholder=True,feature=feature('cell_barcode_2','cell_barcode','combinatorial',group='cell_barcode',part='round 2'))
cbc3=Segment('cell barcode 3','D'*10,'cbc',placeholder=True,feature=feature('cell_barcode_3','cell_barcode','combinatorial',group='cell_barcode',part='round 3'))
umi=Segment('UMI','U'*8,'umi',placeholder=True,feature=feature('umi','umi','random'))
def barcode_parts():
 return [cbc1,Segment('TGGT linker',BEAD_LINKER_12),cbc2,Segment('GAGA linker',BEAD_LINKER_23),cbc3,umi,Segment('poly(dT)','T'*20)]
SOURCE_OLIGO_EXCEPTIONS={'barcoded_bead':'Published SI Table1 prints /5Acryd/ATTATATATAT U GTG AGT GAT GGT TGA GGA TGT GTG GAGATA followed by three [10 bases barcode] slots, TGGT/GAGA linkers, N8 and T20. Verified both lines directly; the guard cannot match the assembled class-expanded string against those named placeholders. Molecular dU and 5′ acrydite are retained.'}
# Standard Illumina P5/P7 outer primers of the full-length-adapter route (ND607 PCR Primer
# Mix 3). Drawn inferred under the 2026-12-20 standard-chemistry rule; the study does not
# state its adapter or primer stock.
PRIMER_MIX3_P5 = SINGLE_INDEX_LEFT[:25]
PRIMER_MIX3_P7 = revcomp(SINGLE_INDEX_RIGHT)
INDEX_I7 = feature('i7', 'sample_index', 'fixed', note='Vazyme N805–N808 eight-base i7 field; stock unassigned')

def nuclear_scene(stage):
 sc=Scene(); sc.strand('genome',[role('genomic DNA with accessible single-strand regions')],label='genomic DNA; retained nuclear population'); sc.strand('RNA',[role('nuclear RNA template')],label='independent RNA population')
 if stage != 'initial':
  sc.strand('blocked_copy', [Segment('Source block primer handle',BLOCK_PRIMER[:-7]),
                             Segment('Block primer N7','N'*7,placeholder=True),
                             role('Extension on accessible genomic DNA')],
            label='Inferred representative blocking copy retained with the genome')
 if stage in ('rt','tail'):
  parts=[Segment('representative variant1 RT handle',RT_HANDLE),role('RNA-derived first-strand cDNA')]
  if stage=='tail': parts.append(role('variable-length 3′ dA tail'))
  sc.strand('cDNA',parts,label='cDNA; other four RT handle variants are distinct molecules')
 return sc

def barcoded_scene():
 sc=Scene(); sc.strand('barcoded',[role('5′ cleavage-site chemistry unresolved'),Segment('bead-side PCR2 handle',PCR2),*barcode_parts(),
                                  role('Variable extra dA-tail-derived sequence'),role('RNA-derived copied insert'),
                                  Segment('copy of representative RT handle',revcomp(RT_HANDLE))],label='barcoded DNA product; release-site boundary unassigned'); sc.strand('genome',[role('genomic DNA remaining in droplet mixture')],label='independent genomic DNA population'); sc.strand('RNA',[role('RNA remaining in droplet mixture')],label='independent RNA population'); return sc

def oligos():
 yield oligo('DNA blocking primer',[Segment('block',BLOCK_PRIMER)])
 yield oligo('Representative random RT primer1',[Segment('RT handle',RT_HANDLE),Segment('N7','N'*7,placeholder=True)])
 yield oligo('Bead anchor as written',[Segment('acrydite/deoxyuridine anchor',BEAD_ANCHOR_WRITTEN,placeholder=True)])
 yield oligo('PCR primer1',[Segment('primer1',PCR1)])
 yield oligo('PCR primer2',[Segment('primer2',PCR2)])

def native_duplex(parts,*,label):
 sc=Scene(); sc.strand('DNA',parts,label=label+'; declared strand roles'); sc.strand('opposite',[role('opposite DNA strand; exact paired geometry unassigned')],label='separate complementary strand role'); return sc


def single_index_reference(library):
    """The drawn library already carries the shared single-index ends; show it with I1."""
    return library


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nucleus=g.input('nucleus','Qualified FFPE mouse-liver nuclei',MaterialKind.BIOLOGICAL,state=nuclear_scene('initial'),primary=True)
 block=g.input('block_primer','N7 genomic DNA block primer',MaterialKind.OLIGO,state=Construct([Segment('block primer',BLOCK_PRIMER)]))
 pol=g.input('block_polymerase','M20 DNA Polymerase kit',MaterialKind.CATALYST)
 blocked=g.product('blocked','DNA-blocked nuclei',MaterialKind.BIOLOGICAL,state=nuclear_scene('blocked'))
 g.react('block_dna','Extend the blocking primer on accessible genomic DNA',StepKind.EXTENSION,
         ((nucleus,InputRole.TEMPLATE),(block,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(blocked,))
 wash=g.input('wash_buffer','PBS+0.05% Tween20',MaterialKind.CONDITION)
 washed=g.product('washed_block','washed DNA-blocked nuclei',MaterialKind.BIOLOGICAL,state=blocked.state)
 waste=g.product('wash_block_waste','PBST washes with residual blocking primers/dimers',MaterialKind.WASTE)
 g.react('wash_block','Wash nuclei three times; remove residual blocking primers/dimers',StepKind.CLEANUP,((blocked,InputRole.TEMPLATE),(wash,InputRole.CONDITION)),(washed,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 rtprim=g.input('rt_primers','five randomN7 plus five oligo(dT) primer variants, SI Table1',MaterialKind.OLIGO)
 rt=g.input('reverse_transcriptase','M20 reverse transcriptase kit',MaterialKind.CATALYST)
 cdna=g.product('cdna','in-nucleus RNA/cDNA mixture',MaterialKind.MOLECULAR,state=nuclear_scene('rt'))
 g.react('reverse_transcribe','Copy nuclear RNA with random or oligo(dT) primers',
         StepKind.REVERSE_TRANSCRIPTION,((washed,InputRole.TEMPLATE),(rtprim,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
 rtwashed=g.product('washed_rt','washed in-nucleus cDNA',MaterialKind.MOLECULAR,state=cdna.state)
 waste=g.product('wash_rt_waste','PBST washes with residual RT primers/dimers',MaterialKind.WASTE)
 g.react('wash_rt','Three PBST washes remove residual RT primers/dimers',StepKind.CLEANUP,((cdna,InputRole.TEMPLATE),(wash,InputRole.CONDITION)),(rtwashed,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 tdt=g.input('tdt','TdT+dATP+CoCl2',MaterialKind.CATALYST)
 tailed=g.product('tailed','variable-length dA-tailed cDNA in nuclei',MaterialKind.MOLECULAR,state=nuclear_scene('tail'))
 g.react('da_tail','Add a variable dA tail to the cDNA 3′ end',StepKind.TAILING,
         ((rtwashed,InputRole.TEMPLATE),(tdt,InputRole.CATALYST)),(tailed,))
 tailwashed=g.product('washed_tail','washed dA-tailed nuclei',MaterialKind.MOLECULAR,state=tailed.state)
 waste=g.product('wash_tail_waste','tailing wash fractions; composition unassigned',MaterialKind.WASTE)
 g.react('wash_tail','Three PBS/Tween washes',StepKind.CLEANUP,((tailed,InputRole.TEMPLATE),(wash,InputRole.CONDITION)),(tailwashed,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 bead_sc=Scene(); bead_sc.strand('bead',[Segment('anchor before dU','ATTATATATAT'),Segment('deoxyuridine','U',note='source deoxyuridine, not ribouridine'),Segment('bead PCR handle',PCR2),*barcode_parts()],label='bead-linked primer; split-pool assembly documented separately',mod5='acrydite')
 bead=g.input('barcoded_bead','bead primers assembled by three split-pool ligations',MaterialKind.OLIGO,state=bead_sc)
 droplet_source = 'Xu et al. Results Fig. 1 and Methods Droplet barcoding; references 16–17 and 19'
 extension = g.input('extension_mix', 'M20 2X DNA extension reaction mix', MaterialKind.CATALYST)
 partitioning = g.input('droplet_device', 'snRandom-seq droplet device', MaterialKind.CONDITION,
                        source=droplet_source)
 droplets = g.product('droplet_input', 'Co-encapsulated tailed nuclei and bead-bound primers',
                      MaterialKind.MOLECULAR, state=tailwashed.state)
 other_droplets = g.product('other_droplets', 'Other partition classes in the same emulsion',
                            MaterialKind.MOLECULAR, inferred=True, source=droplet_source)
 g.react('encapsulate', 'Co-encapsulate dA-tailed nuclei with barcoded beads',
         StepKind.PARTITION, ((tailwashed, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                              (partitioning, InputRole.CONDITION)),
         (droplets, other_droplets), source=droplet_source)
 release_state = Scene()
 release_state.strand('cDNA', tailwashed.state.strands['cDNA'].segs,
                      label='Released dA-tailed nuclear cDNA')
 release_state.strand('remainder', [role('Bead tether remnants, degraded RNA and other droplet material')])
 released = g.product('released_cdna', 'Co-present cDNA and released-tether remainder',
                      MaterialKind.MOLECULAR, state=release_state, source=droplet_source)
 primer_state = Construct([role('5′ cleavage-site chemistry unresolved'),
                           Segment('bead PCR handle', PCR2), *barcode_parts()],
                          name='Reported released barcode primer')
 primer = g.product('released_bead_primer', 'Barcode primer released in the same droplet',
                    MaterialKind.OLIGO, state=primer_state, inferred=True, source=droplet_source)
 g.react('release_droplet_templates', 'Release the bead primer and make dA-tailed cDNA accessible',
         StepKind.CHEMICAL_CONVERSION, ((droplets, InputRole.TEMPLATE), (extension, InputRole.CATALYST)),
         (released, primer), source=droplet_source,
         reason='Xu reports cleavage at a deoxyuridine-bearing tether and release of nuclear cDNA '
                'during RNA degradation. The study does not identify the release enzyme, splint '
                'or exact 5′ end product of the released primer.')
 barcoded = g.product('barcoded', 'Droplet barcoding mixture',
                      MaterialKind.MOLECULAR, state=barcoded_scene())
 g.react('bead_extend', 'Copy dA-tailed cDNA from the released barcode primer',
         StepKind.EXTENSION, ((released, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                              (extension, InputRole.CATALYST)), (barcoded,), source=droplet_source)
 g.declare_reviewed_scope((partitioning.id, 'encapsulate', 'release_droplet_templates'), droplet_source)
 pfo=g.input('pfo','PFO buffer',MaterialKind.CONDITION)
 aqueous=g.product('aqueous','recovered aqueous phase',MaterialKind.MOLECULAR,state=barcoded.state)
 g.react('break_emulsion','Break droplets with PFO; recover aqueous phase',StepKind.EXTRACTION,((barcoded,InputRole.TEMPLATE),(other_droplets,InputRole.TEMPLATE),
          (pfo,InputRole.CONDITION)),(aqueous,))
 beads=g.input('ampure','AMPure XP',MaterialKind.SELECTION)
 representative = Construct(list(barcoded.state.strands['barcoded'].segs)[1:],
                            name='Representative productive window of bead-extended cDNA')
 precursor_view = Scene()
 precursor_view.strand('productive window', list(representative), label=representative.name)
 purified=g.product('purified','bead-purified barcoded DNA precursor',MaterialKind.MOLECULAR,
                    state=precursor_view,chemical_state=representative)
 waste=g.product('purify_preamp_waste','pre-PCR AMPure non-retained fraction; composition unassigned',MaterialKind.WASTE)
 g.react('purify_preamp','AMPure XP before cDNA PCR',StepKind.CLEANUP,((aqueous,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(purified,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 primers=g.input('preamp_primers','SI Table1 PCR Primer1',MaterialKind.OLIGO,state=Construct([Segment('PCR1',PCR1)]))
 reverse=g.input('preamp_reverse','SI Table1 PCR Primer2',MaterialKind.OLIGO,state=Construct([Segment('PCR2',PCR2)]))
 pcr_source = 'Xu et al., published snRandom-seq Methods line 252 and Supplementary Table 1'
 catalyst = g.input('preamp_polymerase', 'Source preamplification polymerase; formulation unassigned',
                    MaterialKind.CATALYST, source=pcr_source)
 first = PrimerExtension(purified.chemical_state, primers.state, len(PCR1),
                         'PCR1 binds the copied RT handle in the selected region.')
 first_copy = first.product('Representative PCR1 first strand')
 first_view = Scene()
 first_view.strand('PCR1 daughter', list(first_copy), label=first_copy.name)
 copied = g.product('preamp_first_copy','Representative new strand from PCR1',
                    MaterialKind.MOLECULAR,state=first_view,chemical_state=first_copy)
 g.react('preamp_copy1','INFERRED — PCR1 copies the purified barcoded cDNA',StepKind.EXTENSION,
         ((purified,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),(catalyst,InputRole.CATALYST)),
         (copied,),geometry=first,source=pcr_source)
 second = PrimerExtension(copied.chemical_state, reverse.state, len(PCR2),
                          'PCR2 binds the complementary bead handle made by PCR1.')
 duplex = second.product('Representative preamplification duplex interval')
 founding_view = native_duplex(list(duplex), label='Paired interval created by the two PCR copies')
 founder = g.product('preamp_founder','Representative paired precursor after the second PCR copy',
                     MaterialKind.MOLECULAR,state=founding_view,chemical_state=duplex)
 g.react('preamp_copy2','INFERRED — PCR2 copies the first PCR strand',StepKind.EXTENSION,
         ((copied,InputRole.TEMPLATE),(reverse,InputRole.STRUCTURAL),(catalyst,InputRole.CATALYST)),
         (founder,),geometry=second,source=pcr_source)
 g.declare_reviewed_scope((catalyst.id,'preamp_copy1','preamp_copy2'),pcr_source)
 geometry = PCRGeometry.exact(
     duplex, PCRPrimer('PCR2', PCR2), PCRPrimer('PCR1', PCR1),
     statement='Both primers face inward on the derived duplex from the selected cDNA class.')
 for anchor, title, copying in (
     (purified.id, 'PCR1 on copied RT handle', first),
     (copied.id, 'PCR2 on the newly copied bead handle', second),
 ):
     g.annotate(DetailView(anchor, 'INFERRED — '+title, copying.statement, state=copying.rows()))
 g.annotate(DetailView(founder.id, 'INFERRED — paired PCR1 and PCR2 sites',
                       geometry.statement, state=geometry.rows()))
 amp_sc = native_duplex(list(duplex), label='representative barcoded cDNA amplicon')
 amp = g.product('amplified','barcoded cDNA PCR product',MaterialKind.MOLECULAR,state=amp_sc,
                 chemical_state=Construct(duplex.segments, name='Representative selected amplicon'))
 other = g.product('nonamplified','nonamplified RNA/genomic DNA; partition unassigned',MaterialKind.MOLECULAR)
 g.react('preamp','Amplify the cDNA between Primer1 and Primer2 for 20 cycles',StepKind.PCR,
         ((founder,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),
          (catalyst,InputRole.CATALYST)),(amp,other),geometry=geometry,
         source='Xu et al., Supplementary Note 1 §5 and Supplementary Table 1')
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,reason='Non-amplification or cleanup does not establish a genomic DNA/RNA discard fraction.'))
 clean=g.product('clean_amp','AMPure-purified cDNA amplicons',MaterialKind.MOLECULAR,state=amp.state,
                 chemical_state=amp.chemical_state)
 waste=g.product('clean_amplicon_waste','post-PCR AMPure non-retained fraction; composition unassigned',MaterialKind.WASTE)
 g.react('clean_amplicon','AMPure purification after cDNA amplification',StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(clean,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 qc_input_source = 'Xu et al. published Methods, Library preparation, and matched GSA CRX737303 library design.'
 input_quant = g.product('input_qubit_sample','Input DNA sample for Qubit 2.0',
                         MaterialKind.QC,state=clean.state)
 input_size = g.product('input_qsep_sample','Input DNA sample for Qsep100',
                         MaterialKind.QC,state=clean.state)
 endprep_input = g.product('endprep_input','Retained 50 ng DNA input reported for end repair',
                           MaterialKind.MOLECULAR,state=clean.state,
                           chemical_state=clean.chemical_state)
 g.react('allocate_input_qc','Sample input DNA for concentration and fragment sizing',
         StepKind.SPLIT,((clean,InputRole.TEMPLATE),),(input_quant,input_size,endprep_input),
         changes_molecule=False,source=qc_input_source)
 g.declare_reviewed_scope(('allocate_input_qc', endprep_input.id), qc_input_source)
 for key, aliquot, instrument_name, measurement in (
     ('qubit', input_quant, 'Qubit 2.0', 'input DNA concentration'),
     ('qsep', input_size, 'Qsep100 DNA Fragment Analyzer', 'input DNA fragment size'),
 ):
  instrument = g.input('input_' + key + '_instrument', instrument_name,
                       MaterialKind.CONDITION, source=qc_input_source)
  result = g.product('input_' + key + '_result', measurement, MaterialKind.QC)
  step = 'measure_input_' + key
  g.react(step, 'Measure ' + measurement, StepKind.GENERIC,
          ((aliquot, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
          (result,), changes_molecule=False, source=qc_input_source)
  g.mark_terminal(Terminal(result.id, Disposition.QC, reason='Separate analytical material.'))
  g.declare_reviewed_scope((instrument.id, step), qc_input_source)
 endmix=g.input('endprep_reagents','ND607-01 end-repair/adenylation reagents',MaterialKind.CATALYST)
 insert = endprep_input.chemical_state
 prepared = dA_tailed_scene(EndPreparedDuplex(
     insert, five_prime_phosphate=True, three_prime_overhang='A'),
     label='End-repaired and dA-tailed cDNA')
 endprep_source = 'Published Xu et al., PMC10182092 Methods, Library preparation line 256'
 buffer = g.input('endprep_buffer', 'ND607-01 end-repair buffer', MaterialKind.CONDITION)
 water = g.input('endprep_water', 'Nuclease-free water in end preparation', MaterialKind.CONDITION)
 repaired=g.product('endprepped','End-repaired and adenylated cDNA in the enzyme mixture',
                    MaterialKind.MOLECULAR,state=prepared)
 endprep_program = g.input('endprep_program', '30 °C for 30 min', MaterialKind.CONDITION, source=endprep_source)
 g.react('endprep','Repair the cDNA ends and add a 3′ dA',StepKind.END_REPAIR,
         ((endprep_input,InputRole.TEMPLATE),(endmix,InputRole.CATALYST),
          (buffer,InputRole.CONDITION),(water,InputRole.CONDITION),(endprep_program,InputRole.CONDITION)),(repaired,),source=endprep_source)
 heat = g.input('endprep_heat', '65 °C for 30 min', MaterialKind.CONDITION)
 stopped = g.product('stopped_endprep', 'Heat-inactivated end-prepared cDNA reaction',
                     MaterialKind.MOLECULAR,state=repaired.state)
 g.react('stop_endprep','Heat-inactivate end preparation before adding the working adapter',
         StepKind.THERMAL_TREATMENT,((repaired,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
         (stopped,),changes_molecule=False,source=endprep_source)
 g.declare_reviewed_scope((buffer.id,water.id,heat.id,endprep_program.id,'stop_endprep'),endprep_source)
 adapter_source = 'snRandom-seq Methods, Library preparation; Vazyme ND607 v8.1 manual, Fig. 2 and Steps 1–2.'
 geometry = reported_adapter_end(
     'ND607-family working adapter', kind='cohesive', polarity='3-prime',
     terminal_sequence='T', substrate_scenes=(stopped.state,), inferred=True,
     statement='The ND607 guide pairs its adapter 3′ dT with the dA-tailed, '
               '5′-phosphorylated substrate. The adapter is drawn as the standard '
               'full-length TruSeq-style single-index adapter (inferred); the study does '
               'not name its stock.',
 )
 adapter=g.input('adapter','Vazyme full-length single-index adapter (standard TruSeq-style, inferred)',
                 MaterialKind.ADAPTER,state=geometry.scenes[0],source=adapter_source,inferred=True)
 ligase=g.input('ligase','Vazyme Rapid DNA Ligase kit role',MaterialKind.CATALYST,
                source=adapter_source,inferred=True)
 insert_a = Segment('Insert-derived dA', 'A', inferred=True)
 retained_library = Construct((
     Segment('P5 and Read 1 arm (standard full-length adapter)', SINGLE_INDEX_LEFT[:-1], 'p5', inferred=True),
     Segment('Adapter-derived dT', 'T', inferred=True),
     *insert, insert_a,
     Segment('Read 2 arm (standard full-length adapter)', SINGLE_INDEX_READ2, 'p7', inferred=True),
     Segment('i7 index', 'I' * 8, 'idx', placeholder=True, inferred=True, feature=INDEX_I7),
     Segment('P7 end (standard full-length adapter)', SINGLE_INDEX_RIGHT, 'p7', inferred=True),
 ), name='INFERRED — snRandom-seq library with standard full-length adapter ends')
 junction = ligation_product_scene(
     retained_library, insert.segments[0].name, insert_a.name,
     label='INFERRED — standard full-length adapter ligated at both cDNA ends',
 )
 adapted=g.product('adapted','adapter-ligated DNA',MaterialKind.MOLECULAR,state=junction, inferred=True)
 ligation_program = g.input('ligation_program', '20 °C for 15 min', MaterialKind.CONDITION, source=adapter_source)
 g.react('ligate_adapter','INFERRED — ligate the full-length adapter to both cDNA ends',StepKind.LIGATION,
         ((stopped,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
          (ligation_program,InputRole.CONDITION)),
         (adapted,),geometry=geometry,source=adapter_source)
 selected=g.product('selected','AMPure size-selected adapted DNA',MaterialKind.MOLECULAR,state=adapted.state)
 waste=g.product('select_library_waste','AMPure size-selection rejected fraction; size boundaries unassigned',MaterialKind.WASTE)
 g.react('select_library','Purify and size-select ligated DNA with AMPure XP',StepKind.SELECTION,((adapted,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(selected,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 kitpcr=g.input('kit_pcr','ND607 library-amplification polymerase mix',MaterialKind.CATALYST)
 libraryamp=g.product('library_amp','amplified native library',MaterialKind.LIBRARY,state=junction, inferred=True)
 primer_reference = 'Vazyme ND607 v8.1 components and Step 3, historical comparator'
 kit_primers=g.input('kit_primers','PCR Primer Mix 3 (standard P5/P7 primers, inferred)',
                     MaterialKind.OLIGO, source=primer_reference, inferred=True)
 kitf=g.product('kit_forward','P5 primer (inferred)',MaterialKind.OLIGO, inferred=True,
                state=Construct([Segment('P5 primer', PRIMER_MIX3_P5, 'p5', inferred=True)]))
 kitr=g.product('kit_reverse','P7 primer (inferred)',MaterialKind.OLIGO, inferred=True,
                state=Construct([Segment('P7 primer', PRIMER_MIX3_P7, 'p7', inferred=True)]))
 g.react('kit_primer_inventory','The primer mix supplies both outer primers',
         StepKind.GENERIC,((kit_primers,InputRole.TEMPLATE),),(kitf,kitr),changes_molecule=False)
 g.react('library_pcr','Kit library amplification',StepKind.PCR,
         ((selected,InputRole.TEMPLATE),(kitf,InputRole.STRUCTURAL),(kitr,InputRole.STRUCTURAL),(kitpcr,InputRole.CATALYST)),
         (libraryamp,),geometry=PCRGeometry.exact(
             retained_library, PCRPrimer('P5 primer', PRIMER_MIX3_P5, len(PRIMER_MIX3_P5), inferred=True),
             PCRPrimer('P7 primer', PRIMER_MIX3_P7, len(PRIMER_MIX3_P7), inferred=True),
             statement='INFERRED — ND607 PCR Primer Mix 3 is drawn as the standard P5/P7 outer primers '
                       'of the full-length-adapter route. The study does not name its adapter or primer stock.'),
         source=SOURCE)
 library=g.product('library',retained_library.name,MaterialKind.LIBRARY,state=libraryamp.state, inferred=True)
 waste=g.product('final_cleanup_waste','final AMPure non-retained fraction; composition unassigned',MaterialKind.WASTE)
 g.react('final_cleanup','Final AMPure XP purification',StepKind.CLEANUP,((libraryamp,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(library,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 qc_source = 'Xu et al. published Methods, Library preparation, and matched GSA CRX737303 library design.'
 concentration = g.product('final_qubit_sample','Library sample for Qubit 2.0 concentration',
                          MaterialKind.QC,state=library.state)
 sizing = g.product('final_qsep_sample','Library sample for Qsep100 fragment sizing',
                    MaterialKind.QC,state=library.state)
 retained = g.product('retained_after_final_qc_allocation','Retained mouse-liver library for sequencing',
                      MaterialKind.LIBRARY,state=library.state, source=GSA_LIBRARY_METADATA)
 g.react('allocate_final_qc','Sample purified library for concentration and fragment sizing',
         StepKind.SPLIT,((library,InputRole.TEMPLATE),),(concentration,sizing,retained),
         changes_molecule=False,source=qc_source)
 measurements = []
 for key, aliquot, instrument_id, measurement in (
     ('qubit', concentration, 'input_qubit_instrument', 'final library concentration'),
     ('qsep', sizing, 'input_qsep_instrument', 'final library fragment size'),
 ):
  result = g.product('final_' + key + '_result', 'Measured ' + measurement, MaterialKind.CONDITION)
  assayed = g.product('final_' + key + '_assayed', 'Assayed material for ' + measurement, MaterialKind.QC)
  step = 'measure_final_' + key
  g.react(step, 'Measure ' + measurement, StepKind.GENERIC,
          ((aliquot, InputRole.TEMPLATE), (g.materials[instrument_id], InputRole.CONDITION)),
          (result, assayed), changes_molecule=False, source=qc_source)
  g.mark_terminal(Terminal(assayed.id, Disposition.QC, reason='Separate analytical material.'))
  g.declare_reviewed_scope((step,), qc_source)
  measurements.append((result, InputRole.CONDITION))
 novaseq = g.input('mouse_liver_novaseq', 'Illumina NovaSeq 6000 with S4 reagent kit',
                    MaterialKind.CONDITION, source=GSA_LIBRARY_METADATA)
 sequencing = g.product('sequencing_stock','Mouse-liver library at the NovaSeq sequencing handoff',
                        MaterialKind.LIBRARY,state=retained.state, source=GSA_LIBRARY_METADATA)
 g.react('load_mouse_liver_library', 'Carry the retained library to NovaSeq 6000 after quality checks',
         StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (novaseq, InputRole.CONDITION), *measurements),
         (sequencing,), changes_molecule=False, source=GSA_LIBRARY_METADATA,
         reason='Matched metadata reports both measurements and sequencing. The acceptance criteria and loading concentration remain open.')
 g.declare_reviewed_scope(('allocate_final_qc',),qc_source)
 g.declare_reviewed_scope((novaseq.id, 'load_mouse_liver_library', sequencing.id),GSA_LIBRARY_METADATA)
 g.sequence(sequencing,SequencingPlan(library=retained_library, acquired_roles=('Read 1', 'Read 2'),
                                      read_lengths={'Read 1': 150, 'Read 2': 150},
                                      read_uses={'Read 1': 'extract', 'Read 2': 'include'},
                                      primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
                                      limitation='The adapter ends and sequencing-primer contacts are the standard '
                                                 'full-length TruSeq-style adapter, inferred: the study does not name '
                                                 'its stock. Index acquisition is not reported.'))
 g.declare_reviewed_scope(('kit_primers','kit_primer_inventory'),primer_reference)
 g.declare_reviewed_scope(('preamp_reverse','nucleus','block_primer','block_polymerase','block_dna','blocked','wash_buffer','wash_block','washed_block','rt_primers','reverse_transcriptase','reverse_transcribe','cdna','wash_rt','washed_rt','tdt','da_tail','tailed','wash_tail','washed_tail','barcoded_bead','extension_mix','bead_extend','barcoded','pfo','break_emulsion','aqueous','ampure','purify_preamp','purified','preamp_primers','preamp','amplified','clean_amplicon','clean_amp','endprep','endprep_reagents','ligation_program','endprepped','adapter','ligase','ligate_adapter','adapted','select_library','selected','kit_pcr','library_pcr','library_amp','final_cleanup','library'),SOURCE)
 return g.require_publishable()
