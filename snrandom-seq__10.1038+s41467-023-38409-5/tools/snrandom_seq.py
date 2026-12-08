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
SUMMARY='Nuclear DNA blocking, random/oligo(dT) RT and variable dA tailing precede droplet bead extension, PFO recovery, cDNA PCR and ND607-01 library preparation.'
CAVEAT='The 3′ dT adapter end is inferred from the matching ND607 kit-family guide. The study stock strands, PCR ends and index allocation remain unassigned. No TruSeq shell or fixed index lengths are supplied. The molecular release site at the bead deoxyuridine is not assigned from the inspected Methods; no cleavage reaction is invented. For the human–mouse mixture, Results (Fig. 2c) describe amplified cDNA as suitable for sequencing without further fragmentation. Library preparation Methods call the end-prep input “fragmented DNA” and do not describe a separate cut. The graph takes the purified amplicons directly into end preparation for the Fig. 2c example. Fragmentation for other preparations remains unresolved.'
BLOCK_PRIMER="GAGAATGTGAGTGAAGATGTATGGTGANNNNNNN"
RT_HANDLE="GGAGTTGGAGTGAGTGGATGAGTGATGGAAGGAAT"
BEAD_LINKER_12="TGGT"
BEAD_LINKER_23="GAGA"
BEAD_ANCHOR_WRITTEN="/5Acryd/ATTATATATATUGTGAGTGATGGTTGAGGATGTGTGGAGATA"


PCR1='GGAGTTGGAGTGAGTGGATGAGTGATG'
PCR2='GTGAGTGATGGTTGAGGATGTGTGGAGATA'
cbc1=Segment('cell barcode 1','B'*10,'cbc',placeholder=True,feature=feature('cell_barcode_1','cell_barcode','combinatorial',group='cell_barcode',part='round 1'))
cbc2=Segment('cell barcode 2','C'*10,'cbc',placeholder=True,feature=feature('cell_barcode_2','cell_barcode','combinatorial',group='cell_barcode',part='round 2'))
cbc3=Segment('cell barcode 3','D'*10,'cbc',placeholder=True,feature=feature('cell_barcode_3','cell_barcode','combinatorial',group='cell_barcode',part='round 3'))
umi=Segment('UMI','U'*8,'umi',placeholder=True,feature=feature('umi','umi','random'))
def barcode_parts():
 return [cbc1,Segment('TGGT linker',BEAD_LINKER_12),cbc2,Segment('GAGA linker',BEAD_LINKER_23),cbc3,umi,Segment('poly(dT)','T'*20)]
FINAL_LIBRARY=Construct([role('Vazyme native end A; strand geometry unassigned'),*barcode_parts(),role('RNA-derived insert; fragment boundary unassigned'),role('Vazyme native end B; strand geometry unassigned')],name='snRandom-seq source-limited native endpoint')
SOURCE_OLIGO_EXCEPTIONS={'barcoded_bead':'Published SI Table1 prints /5Acryd/ATTATATATAT U GTG AGT GAT GGT TGA GGA TGT GTG GAGATA followed by three [10 bases barcode] slots, TGGT/GAGA linkers, N8 and T20. Verified both lines directly; the guard cannot match the assembled class-expanded string against those named placeholders. Molecular dU and 5′ acrydite are retained.'}
SEQ_PRIMERS=()
FINAL_CAPTION='Published barcode and UMI structure, with native vendor-end roles; no canonical Illumina outer sequence assignment.'
SEQUENCING_INTRO='NovaSeq6000 S4 PE150. The paper extracts 30 barcode bases and eight UMI bases from Read1; Read2 supplies expression sequence. Positions relative to unassigned native primer landing are source-declared, not computed.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SHOW_READ_CONTENT=False
READ_SPECS = (
    sp.read_spec("Read 1", 150, "Three 10-base barcode blocks separated by linkers, "
                 "followed by an eight-base UMI. Exact cycle offsets are unassigned.", "extract"),
    sp.read_spec("Read 2", 150, "Transcript sequence after trimming primer and tail-derived bases.",
                 "include"),
    sp.read_spec("Index 1 (i7)", None, "Native index acquisition unassigned", "undetermined"),
    sp.read_spec("Index 2 (i5)", None, "Native index acquisition unassigned", "undetermined"),
)
def nuclear_scene(stage):
 sc=Scene(); sc.strand('genome',[role('genomic DNA; '+('block-primer extension present' if stage!='initial' else 'accessible ssDNA'))],label='genomic DNA; retained nuclear population'); sc.strand('RNA',[role('nuclear RNA template')],label='independent RNA population')
 if stage in ('rt','tail'):
  parts=[Segment('representative variant1 RT handle',RT_HANDLE),role('RNA-derived first-strand cDNA')]
  if stage=='tail': parts.append(role('variable-length 3′ dA tail'))
  sc.strand('cDNA',parts,label='cDNA; other four RT handle variants are distinct molecules')
 return sc

def barcoded_scene():
 sc=Scene(); sc.strand('barcoded',[role('upstream acrydite–ATTATATATAT–dU boundary; release and retention unassigned'),Segment('bead-side PCR2 handle',PCR2),*barcode_parts(),role('RNA-derived copied insert'),Segment('copy of representative RT handle',revcomp(RT_HANDLE))],label='barcoded DNA product; release-site boundary unassigned'); sc.strand('genome',[role('genomic DNA remaining in droplet mixture')],label='independent genomic DNA population'); sc.strand('RNA',[role('RNA remaining in droplet mixture')],label='independent RNA population'); return sc

def oligos():
 yield oligo('DNA blocking primer',[Segment('block',BLOCK_PRIMER)])
 yield oligo('Representative random RT primer1',[Segment('RT handle',RT_HANDLE),Segment('N7','N'*7,placeholder=True)])
 yield oligo('Bead anchor as written',[Segment('acrydite/deoxyuridine anchor',BEAD_ANCHOR_WRITTEN,placeholder=True)])
 yield oligo('PCR primer1',[Segment('primer1',PCR1)])
 yield oligo('PCR primer2',[Segment('primer2',PCR2)])

def native_duplex(parts,*,label):
 sc=Scene(); sc.strand('DNA',parts,label=label+'; declared strand roles'); sc.strand('opposite',[role('opposite DNA strand; exact paired geometry unassigned')],label='separate complementary strand role'); return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nucleus=g.input('nucleus','qualified fixed permeabilized FFPE nuclei',MaterialKind.BIOLOGICAL,state=nuclear_scene('initial'),primary=True)
 block=g.input('block_primer','N7 genomic DNA block primer',MaterialKind.OLIGO,state=Construct([Segment('block primer',BLOCK_PRIMER)]))
 pol=g.input('block_polymerase','M20 DNA Polymerase kit',MaterialKind.CATALYST)
 blocked=g.product('blocked','DNA-blocked nuclei',MaterialKind.BIOLOGICAL,state=nuclear_scene('blocked'))
 g.react('block_dna','Block accessible ssDNA: 37°C 30 min',StepKind.EXTENSION,((nucleus,InputRole.TEMPLATE),(block,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(blocked,))
 wash=g.input('wash_buffer','PBS+0.05% Tween20',MaterialKind.CONDITION)
 washed=g.product('washed_block','washed DNA-blocked nuclei',MaterialKind.BIOLOGICAL,state=blocked.state)
 waste=g.product('wash_block_waste','PBST washes with residual blocking primers/dimers',MaterialKind.WASTE)
 g.react('wash_block','Wash nuclei three times; remove residual blocking primers/dimers',StepKind.CLEANUP,((blocked,InputRole.TEMPLATE),(wash,InputRole.CONDITION)),(washed,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 rtprim=g.input('rt_primers','five randomN7 plus five oligo(dT) primer variants, SI Table1',MaterialKind.OLIGO)
 rt=g.input('reverse_transcriptase','M20 reverse transcriptase kit',MaterialKind.CATALYST)
 cdna=g.product('cdna','in-nucleus RNA/cDNA mixture',MaterialKind.MOLECULAR,state=nuclear_scene('rt'))
 g.react('reverse_transcribe','12 annealing ramps8–42°C then42°C30min',StepKind.REVERSE_TRANSCRIPTION,((washed,InputRole.TEMPLATE),(rtprim,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
 rtwashed=g.product('washed_rt','washed in-nucleus cDNA',MaterialKind.MOLECULAR,state=cdna.state)
 waste=g.product('wash_rt_waste','PBST washes with residual RT primers/dimers',MaterialKind.WASTE)
 g.react('wash_rt','Three PBST washes remove residual RT primers/dimers',StepKind.CLEANUP,((cdna,InputRole.TEMPLATE),(wash,InputRole.CONDITION)),(rtwashed,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 tdt=g.input('tdt','TdT+dATP+CoCl2',MaterialKind.CATALYST)
 tailed=g.product('tailed','variable-length dA-tailed cDNA in nuclei',MaterialKind.MOLECULAR,state=nuclear_scene('tail'))
 g.react('da_tail','TdT dA tailing:37°C30min',StepKind.TAILING,((rtwashed,InputRole.TEMPLATE),(tdt,InputRole.CATALYST)),(tailed,))
 tailwashed=g.product('washed_tail','washed dA-tailed nuclei',MaterialKind.MOLECULAR,state=tailed.state)
 waste=g.product('wash_tail_waste','tailing wash fractions; composition unassigned',MaterialKind.WASTE)
 g.react('wash_tail','Three PBS/Tween washes',StepKind.CLEANUP,((tailed,InputRole.TEMPLATE),(wash,InputRole.CONDITION)),(tailwashed,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 bead_sc=Scene(); bead_sc.strand('bead',[Segment('anchor before dU','ATTATATATAT'),Segment('deoxyuridine','U',note='source deoxyuridine, not ribouridine'),Segment('bead PCR handle',PCR2),*barcode_parts()],label='bead-linked primer; split-pool assembly documented separately',mod5='acrydite')
 bead=g.input('barcoded_bead','bead primers assembled by three split-pool ligations',MaterialKind.OLIGO,state=bead_sc)
 extension=g.input('extension_mix','M20 2X DNA extension reaction mix',MaterialKind.CATALYST)
 barcoded=g.product('barcoded','droplet barcoding mixture',MaterialKind.MOLECULAR,state=barcoded_scene())
 g.react('bead_extend','Encapsulate nuclei/bead;37°C1h,50°C30min,60°C30min,75°C20min',StepKind.EXTENSION,((tailwashed,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(extension,InputRole.CATALYST)),(barcoded,))
 pfo=g.input('pfo','PFO buffer',MaterialKind.CONDITION)
 aqueous=g.product('aqueous','recovered aqueous phase',MaterialKind.MOLECULAR,state=barcoded.state)
 g.react('break_emulsion','Break droplets with PFO; recover aqueous phase',StepKind.EXTRACTION,((barcoded,InputRole.TEMPLATE),(pfo,InputRole.CONDITION)),(aqueous,))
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
 pcr_source = 'Sun et al., published snRandom-seq Methods line 252 and Supplementary Table 1'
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
 g.react('preamp','Amplify purified product with Primer1/2; cycle count unassigned',StepKind.PCR,
         ((founder,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),
          (catalyst,InputRole.CATALYST)),(amp,other),geometry=geometry)
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,reason='Non-amplification or cleanup does not establish a genomic DNA/RNA discard fraction.'))
 clean=g.product('clean_amp','AMPure-purified cDNA amplicons',MaterialKind.MOLECULAR,state=amp_sc)
 waste=g.product('clean_amplicon_waste','post-PCR AMPure non-retained fraction; composition unassigned',MaterialKind.WASTE)
 g.react('clean_amplicon','AMPure purification after cDNA amplification',StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(clean,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 qc_input_source = 'Sun et al. published Methods, Library preparation'
 input_quant = g.product('input_qubit_sample','Input DNA sample for Qubit 2.0',
                         MaterialKind.QC,state=clean.state)
 input_size = g.product('input_qsep_sample','Input DNA sample for Qsep100',
                         MaterialKind.QC,state=clean.state)
 endprep_input = g.product('endprep_input','Retained DNA input for end repair',
                           MaterialKind.MOLECULAR,state=clean.state)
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
 insert = Construct([Segment('barcoded cDNA fragment','XXXX',placeholder=True,
                             note='Representative duplex region; insert bases and length unassigned')])
 prepared = dA_tailed_scene(EndPreparedDuplex(
     insert, five_prime_phosphate=True, three_prime_overhang='A'),
     label='End-repaired and dA-tailed cDNA')
 endprep_source = 'Published Sun et al., PMC10182092 Methods, Library preparation line 256'
 buffer = g.input('endprep_buffer', 'ND607-01 end-repair buffer', MaterialKind.CONDITION)
 water = g.input('endprep_water', 'Nuclease-free water in end preparation', MaterialKind.CONDITION)
 repaired=g.product('endprepped','End-repaired and adenylated cDNA in the enzyme mixture',
                    MaterialKind.MOLECULAR,state=prepared)
 g.react('endprep','End repair and adenylation at 30 °C for 30 min',StepKind.END_REPAIR,
         ((endprep_input,InputRole.TEMPLATE),(endmix,InputRole.CATALYST),
          (buffer,InputRole.CONDITION),(water,InputRole.CONDITION)),(repaired,),source=endprep_source)
 heat = g.input('endprep_heat', '65 °C for 30 min', MaterialKind.CONDITION)
 stopped = g.product('stopped_endprep', 'Heat-inactivated end-prepared cDNA reaction',
                     MaterialKind.MOLECULAR,state=repaired.state)
 g.react('stop_endprep','Heat-inactivate end preparation before adding the working adapter',
         StepKind.THERMAL_TREATMENT,((repaired,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
         (stopped,),changes_molecule=False,source=endprep_source)
 g.declare_reviewed_scope((buffer.id,water.id,heat.id,'stop_endprep'),endprep_source)
 adapter_source = 'snRandom-seq Methods, Library preparation; Vazyme ND607 v8.1 manual, Fig. 2 and Steps 1–2.'
 geometry = reported_adapter_end(
     'ND607-family working adapter', kind='cohesive', polarity='3-prime',
     terminal_sequence='T', substrate_scenes=(stopped.state,), inferred=True,
     statement='The ND607 guide pairs its adapter 3′ dT with the dA-tailed, '
               '5′-phosphorylated substrate. The study’s exact adapter stock, complete '
               'oligos and sealed junction remain open.',
 )
 adapter=g.input('adapter','working Vazyme adapter; native strands unassigned',
                 MaterialKind.ADAPTER,state=geometry.scenes[0],source=adapter_source,inferred=True)
 ligase=g.input('ligase','Vazyme Rapid DNA Ligase kit role',MaterialKind.CATALYST,
                source=adapter_source,inferred=True)
 barcodes = barcode_parts()
 junction_insert = Segment('Selected cDNA insert; bases and length unknown', 'X' * 12,
                           placeholder=True, inferred=True)
 junction_a = Segment('Insert-derived dA', 'A', inferred=True)
 junction = ligation_product_scene(
     Construct((
         Segment('Opposite adapter window', 'X' * 8, placeholder=True, inferred=True),
         Segment('Adapter-derived dT', 'T', inferred=True),
         *barcodes, junction_insert, junction_a,
         Segment('Guide-compatible adapter window', 'X' * 8, placeholder=True, inferred=True),
     )),
     barcodes[0].name, junction_a.name, label='INFERRED — ND607-family local ligation ends',
 )
 adapted=g.product('adapted','adapter-ligated DNA',MaterialKind.MOLECULAR,state=junction, inferred=True)
 g.react('ligate_adapter','INFERRED adapter tip — 20°C15min adapter ligation',StepKind.LIGATION,
         ((stopped,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
         (adapted,),geometry=geometry,source=adapter_source)
 selected=g.product('selected','AMPure size-selected adapted DNA',MaterialKind.MOLECULAR,state=adapted.state)
 waste=g.product('select_library_waste','AMPure size-selection rejected fraction; size boundaries unassigned',MaterialKind.WASTE)
 g.react('select_library','Purify and size-select ligated DNA with AMPure XP',StepKind.SELECTION,((adapted,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(selected,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 kitpcr=g.input('kit_pcr','native kit PCR reagents/primers; identities unassigned',MaterialKind.CATALYST)
 libraryamp=g.product('library_amp','amplified native library',MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 primer_reference = 'Vazyme ND607 v8.1 components and Step 3, historical comparator'
 kit_primers=g.input('kit_primers','Library-PCR primer contribution; stock assignment unresolved',
                     MaterialKind.OLIGO, source=primer_reference)
 kitf=g.product('kit_forward','Forward primer function of the selected stock',MaterialKind.OLIGO)
 kitr=g.product('kit_reverse','Reverse primer function of the selected stock',MaterialKind.OLIGO)
 g.react('kit_primer_inventory','Identify both primer roles; stock packaging unresolved',
         StepKind.GENERIC,((kit_primers,InputRole.TEMPLATE),),(kitf,kitr),changes_molecule=False)
 g.react('library_pcr','Kit library amplification',StepKind.PCR,
         ((selected,InputRole.TEMPLATE),(kitf,InputRole.STRUCTURAL),(kitr,InputRole.STRUCTURAL),(kitpcr,InputRole.CATALYST)),
         (libraryamp,),geometry=PCRGeometry.unavailable(
             selected.state, reason='The selected adapter-ligated stock is the PCR input. The guide lists Primer Mix 3 for full-length adapters and '
             'separate DM5XX/DM7XX primers for N321/N322. The study leaves its working adapter '
             'and primer stock unspecified, so neither contact can be assigned on this precursor.'),source=SOURCE)
 library=g.product('library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 waste=g.product('final_cleanup_waste','final AMPure non-retained fraction; composition unassigned',MaterialKind.WASTE)
 g.react('final_cleanup','Final AMPure XP purification',StepKind.CLEANUP,((libraryamp,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(library,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 qc_source = 'Sun et al. published Methods, Library preparation; Figs. 2c and 3c'
 concentration = g.product('final_qubit_sample','Library sample for Qubit 2.0 concentration',
                          MaterialKind.QC,state=library.state)
 sizing = g.product('final_qsep_sample','Library sample for Qsep100 fragment sizing',
                    MaterialKind.QC,state=library.state)
 sequencing = g.product('sequencing_stock','Retained library for NovaSeq sequencing',
                        MaterialKind.LIBRARY,state=library.state)
 g.react('allocate_final_qc','Sample purified library for concentration and fragment sizing',
         StepKind.SPLIT,((library,InputRole.TEMPLATE),),(concentration,sizing,sequencing),
         changes_molecule=False,source=qc_source)
 g.mark_terminal(Terminal(concentration.id,Disposition.QC,reason='Final library concentration assay.'))
 g.mark_terminal(Terminal(sizing.id,Disposition.QC,reason='Final library fragment-size assay.'))
 g.declare_reviewed_scope(('allocate_final_qc',sequencing.id),qc_source)
 g.sequence(sequencing,SequencingPlan(library=FINAL_LIBRARY, acquired_roles=('Read 1', 'Read 2'),
                                      read_lengths={'Read 1': 150, 'Read 2': 150},
                                      read_uses={'Read 1': 'extract', 'Read 2': 'include'}, limitation='PE150 and identifier extraction source-declared; exact native sequencing primer landing and index allocation unassigned.'))
 g.declare_reviewed_scope(('kit_primers','kit_primer_inventory'),primer_reference)
 g.declare_reviewed_scope(('preamp_reverse','nucleus','block_primer','block_polymerase','block_dna','blocked','wash_buffer','wash_block','washed_block','rt_primers','reverse_transcriptase','reverse_transcribe','cdna','wash_rt','washed_rt','tdt','da_tail','tailed','wash_tail','washed_tail','barcoded_bead','extension_mix','bead_extend','barcoded','pfo','break_emulsion','aqueous','ampure','purify_preamp','purified','preamp_primers','preamp','amplified','clean_amplicon','clean_amp','endprep','endprep_reagents','endprepped','adapter','ligase','ligate_adapter','adapted','select_library','selected','kit_pcr','library_pcr','library_amp','final_cleanup','library'),SOURCE)
 return g.require_publishable()
