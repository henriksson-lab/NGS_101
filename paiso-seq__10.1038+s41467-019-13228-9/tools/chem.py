"""PAIso-seq2019 source-owned mixed RNA/DNA extension, ssPCR and nativeSMRTbell boundary."""
from dataclasses import replace
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from chemdraw import (Construct, HairpinCapVisual, MolecularState, Row, Scene,
                      Segment, complement_segments, feature, revcomp)
from dumbbell import Dumbbell, dumbbell_rows, smrtbell_circuit, smrtbell_sequencing_plan
import pacbio
from protocol_model import role
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from protocol_graph import (DetailView, Disposition, InputRole as I, MaterialKind as M,
                            ProtocolGraph, SourceClaim, SourceDiscrepancy, StepKind as K, Terminal)
import seqprimers as sp
TITLE="PAIso-seq — poly(A)-inclusive full-length isoform sequencing"
NOTES="01_paiso-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41467-019-13228-9">Liu et al., <i>Nature Communications</i> (2019)</a>; detailed protocol <a href="https://doi.org/10.1038/s41596-022-00704-8">Nat. Protocols (2022)</a>.'
PRIMER_V3_COMPARATOR = (
    "https://www.pacb.com/wp-content/uploads/Insert-Sequencing-Primer-v3-new.pdf")
BULK_REP1_ARCHIVE = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=7537878&retmode=xml"
)
BULK_REP2_ARCHIVE = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=7930170&retmode=xml"
)
SPV3_PERIOD_ORDER = (
    "https://smlouvy.gov.cz/smlouva/soubor/7692687/RS_Potvrzeni%20objednavky%20c.%201800000254.pdf"
)
SEQUEL_MAGBEAD_GUIDE = (
    "https://web.archive.org/web/20240513151434id_/http://www.pacb.com/"
    "wp-content/uploads/SMRT-Link-Getting-Started-Guide-v4.0.0.pdf#page=6")
EXPRESS_V4_COMPARATOR = (
    "https://public-pages-files-2025.frontiersin.org/articles/705973/file/data_sheet_1.pdf/"
    "705973_supplementary-materials_datasheets_1_pdf/1#page=19")
C2_GUIDE = (
    "https://www.pacb.com/wp-content/uploads/2015/09/"
    "Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf"
)
C2_BLUNT_CAP = pacbio.SMRTBELL_HAIRPIN
C2_PRIMER_TAIL = "A" * 18 + "TT"
C2_PRIMER_FOOTPRINT = "AACGGAGGAGGAGGA"
CAVEAT = (
    'The 2019 Methods report a SMRTbell Template Prep Kit and Sequel MagBeads. The '
    '<a href="https://doi.org/10.1038/s41596-022-00704-8">2022 author protocol</a> '
    'specifies kit 1.0-SPv3 and adds blocks to the TSO. '
    'The <a href="https://www.pacb.com/wp-content/uploads/2015/09/Insert-SMRTbell-Template-Prep-Kit-1.0.pdf">'
    'PacBio 1.0 insert</a> lists a blunt adapter. The '
    '<a href="https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf">'
    'Express 2.0 overview</a> illustrates A/T ligation. '
    f'<a href="{PRIMER_V3_COMPARATOR}">PacBio 100-997-400 Rev02</a> identifies '
    'primer v3 (101-374-000) as a Sequel MagBead option. The bundled v4 primer in '
    f'<a href="{EXPRESS_V4_COMPARATOR}">Express procedure 101-693-800 v01</a> '
    'requires diffusion loading. The 2019 Methods state neither the kit revision nor the primer stock; '
    'the standard hairpin and primer contact are therefore drawn as inferences. '
    'Both caps are drawn as the standard SMRTbell hairpin (inferred; the study does not print its cap); blunt and A/T caps give the same closed sequence.'
)

PCR_HANDLE="AAGCAGTGGTATCAACGCAGAGT"
GUIDE_LINKER="AC"
TSO_LINKER="ACAT"
TSO_ORDERING=PCR_HANDLE+TSO_LINKER+"rGrG+G"
RT_PRIMER=PCR_HANDLE+GUIDE_LINKER
PCR_PRIMER=PCR_HANDLE
BARCODES = (
    "TCAGACGATGCGTCAT", "CTATACATGACTCTGC", "TACTAGAGTAGCACTC",
    "TGTGTATCAGTACATG", "GATCTCTACTATATGC", "ACAGTCTATACTGCTG",
    "ATGATGTGCTACATCT", "CTGCGTGCTCTACGAC", "GCGCGATACGATGACT",
    "CGCGCTCAGCTGATCG", "GCGCACGCACTACAGA", "ACACTGACGTCGCGAC",
    "CGTCTATATACGTATA", "ATAGAGACTCAGAGCT", "TAGATGCGAGAGTAGA",
)
DU_TAIL="dUTTTTTTTTdUTTTTTTTT"
SAMPLE_BARCODE=feature("sample_barcode","sample_index","whitelist",whitelist="original2019TableS1 2dU-BC1..15")
REPRESENTATIVE_BARCODE=BARCODES[2]
BC3_TRIMMING_TARGET = revcomp(REPRESENTATIVE_BARCODE) + revcomp(RT_PRIMER)[:6]
FIGURE_ONE = '<a href="https://www.nature.com/articles/s41467-019-13228-9/figures/1">Liu et al. Figure 1a</a>'
EXAMPLE_TAIL_CONTACT = 'A' * 18

def seg(name,seq,tag=None,**kw):return Segment(name,seq,tag,**kw)
def extension_oligo(sample):
 if not 1<=sample<=15:raise ValueError('sourceBCmember mustbe1..15')
 return RT_PRIMER+BARCODES[sample-1]+DU_TAIL

def extension_oligo_state(sample=3):
 return Construct([seg('RTprimerDNA',RT_PRIMER),seg('BC'+str(sample),BARCODES[sample-1],'cbc',feature=SAMPLE_BARCODE),seg('firstdU','U',note='DNAdeoxyuridine; USERsite'),seg('firstT8','T'*8),seg('seconddU','U',note='DNAdeoxyuridine; USERsite'),seg('secondT8','T'*8)],name='source2dUguideBC'+str(sample))
def tso_state():return Construct([seg('sourceTSODNAprefix',PCR_HANDLE+TSO_LINKER),seg('rG1','G',note='physicalRNA G'),seg('rG2','G',note='physicalRNA G'),seg('LNA-G','G',note='physical+G lockednucleicacid')],name='original2019TSO')

def first_parts(switched=False):
 parts=[seg('RT primer',RT_PRIMER),seg('BC3 copy',REPRESENTATIVE_BARCODE,'cbc',feature=SAMPLE_BARCODE),
        seg('Copy of the illustrated terminal RNA tract',revcomp(EXAMPLE_TAIL_CONTACT),inferred=True),
        role('copy of the native RNA tail'),role('antisense transcript cDNA')]
 parts.append(seg('Template-switch C interval','CCC',inferred=True,
                  note='Representative C addition drawn in Figure 1a; actual junction can vary.'))
 if switched:parts.append(seg('TSO copy',revcomp(PCR_HANDLE+TSO_LINKER)))
 return parts
PCR_REFERENCE=Construct(first_parts(True),name='Representative switched cDNA')
PCR_BODY=Construct([seg('PCR primer',PCR_PRIMER)],name='Published PAIso-seq PCR primer')
FIRST_COPY=PrimerExtension(PCR_REFERENCE,PCR_BODY,len(PCR_PRIMER),
    'The printed PCR primer binds the copied TSO site on the native switched single strand.')
INSERT=FIRST_COPY.product('PAIso2019 BC3 representative PCR daughter')

SEQUENCING_ENDING = (
    'Figure 1a illustrates TSO-side entry. The primer contact is drawn with the standard '
    'PacBio 15-base loop footprint (INFERRED; the 2019 primer is not printed); '
    'both caps are drawn as the standard SMRTbell hairpin (inferred; the study does not print its cap). The 2019 bulk libraries used Sequel MagBead '
    'loading. The polymerase read includes the adapters, and circular consensus uses '
    'insert subreads after adapter separation.'
)
POLYMERASE_HANDLING = 'Yes — derive consensus and use the inline barcode for demultiplexing'
READ_SPECS = (sp.ReadContent('Polymerase read', 'not fixed',
                            'Repeated passes across both cDNA strands, including the copied RNA tail '
                            'and the two hairpins',
                            POLYMERASE_HANDLING),)

def original_rna_parts(extended=False, show_tail_contact=False):
 parts = [role('original RNA transcript'),
          role('native poly(A) tail with possible non-A bases')]
 if show_tail_contact:
  parts.append(seg('Example terminal RNA A tract',EXAMPLE_TAIL_CONTACT,inferred=True,
                   note='All-A matching register illustrated in Figure 1a using the 18 bases of '
                        'the Table 1 dU/T tract. Actual tail sequence and pairing register can vary.'))
 if extended:
  parts += [seg('BC3 copied into DNA',revcomp(REPRESENTATIVE_BARCODE),'cbc',feature=SAMPLE_BARCODE),
            seg('RT landing site in DNA',revcomp(RT_PRIMER))]
 return parts


def _rt_contact(released, primer):
    scene = Scene()
    scene.strand('template', released.strands['originalRNA'].segs,
                 label='RNA with a 3′ DNA extension')
    scene.anneal('primer', list(primer), to='template',
                 pair=('RT primer', 'RT landing site in DNA'), label='2019 RT primer')
    return scene


def _smrtbell(captured_duplex):
    # Standard SMRTbell hairpin, inferred (2026-12-20 standard-chemistry rule). The 2019 kit
    # revision is open, but blunt and A/T caps give the same closed sequence (lib/pacbio.py).
    return Dumbbell(
        Construct(captured_duplex.strands['daughter'].segs),
        pacbio.SMRTBELL_HAIRPIN, pacbio.SMRTBELL_HAIRPIN,
        name='INFERRED — closed 2019 SMRTbell with standard hairpins',
        insert_overhang='', adapter_overhang='',
        left_stem_length=pacbio.SMRTBELL_STEM, right_stem_length=pacbio.SMRTBELL_STEM,
    )


def c2_contact_reference():
    """The straightened legacy C2 cap and the Figure 6 primer contact."""
    footprint = revcomp(C2_PRIMER_FOOTPRINT)
    lo = C2_BLUNT_CAP.index(footprint)
    hi = lo + len(footprint)
    loop = Segment("C2 primer binding window", footprint, "r3")
    view = Scene()
    cap = view.strand("cap", [
        Segment("cap sequence before contact", C2_BLUNT_CAP[:lo], "r3"),
        loop,
        Segment("cap sequence after contact", C2_BLUNT_CAP[hi:], "r3"),
    ], label="2014 blunt cap, straightened", mod5="p")
    tail = Segment("primer 5′ tail", C2_PRIMER_TAIL, "r1")
    primer = Segment("C2 paired interval", C2_PRIMER_FOOTPRINT, "r2",
                     note="Figure 6 marks paired positions 2–10 as 2′-methoxy modified.")
    view.anneal("primer", [tail, primer], to=cap, pair=(primer.name, loop.name),
                unpaired=(tail.name,), label="C2 sequencing primer")
    view.mark("primer", primer.name, "occupied loop window")
    return view


STANDARD_PRIMER = C2_PRIMER_TAIL + pacbio.SEQUENCING_PRIMER_FOOTPRINT


def standard_primer_contact():
    """INFERRED standard PacBio primer contact on the TSO-side hairpin loop.

    2026-12-20 standard-chemistry rule: the 2019 Sequel primer (v3) is not printed; the
    primer order printed in the PacBio template-preparation guide (Figure 6) and its
    15-base loop contact, shared by the C2/v4 primers, stand in for it.
    """
    footprint = revcomp(pacbio.SEQUENCING_PRIMER_FOOTPRINT)
    lo = pacbio.SMRTBELL_HAIRPIN.index(footprint)
    hi = lo + len(footprint)
    loop = Segment("primer binding window in the hairpin loop", footprint, "r3", inferred=True)
    view = Scene()
    cap = view.strand("cap", [
        Segment("TSO-side hairpin before contact", pacbio.SMRTBELL_HAIRPIN[:lo], "r3", inferred=True),
        loop,
        Segment("TSO-side hairpin after contact", pacbio.SMRTBELL_HAIRPIN[hi:], "r3", inferred=True),
    ], label="INFERRED — TSO-side standard SMRTbell hairpin, straightened")
    tail = Segment("primer 5′ poly(A) tail", C2_PRIMER_TAIL, "r1", inferred=True)
    primer = Segment("primer 3′ loop contact", pacbio.SEQUENCING_PRIMER_FOOTPRINT, "r2", inferred=True)
    view.anneal("primer", [tail, primer], to=cap, pair=(primer.name, loop.name),
                unpaired=(tail.name,), label="INFERRED — standard PacBio sequencing primer")
    return view


def native_cap_rows(template):
    rows = dumbbell_rows(template)
    cap_row = rows[2]
    rails, tso_cap, rt_cap = cap_row.visual
    assert isinstance(tso_cap, HairpinCapVisual) and isinstance(rt_cap, HairpinCapVisual)
    cap_row.visual = (rails, replace(tso_cap, label="TSO cap"), replace(rt_cap, label="RT cap"))
    return tuple(rows)


def native_state(stage):
 sc=Scene()
 if stage in ('rna','annealed','extended','user'):
  parts = original_rna_parts(extended=stage in ('extended','user'),
                             show_tail_contact=stage != 'rna')
  sc.strand('originalRNA',parts,label='RNA with its DNA extension' if stage in ('extended','user')
            else 'Native RNA')
  if stage in ('annealed','extended'):
   guide = list(extension_oligo_state())
   sc.anneal('guide',guide,to='originalRNA',
             pair=('firstdU','Example terminal RNA A tract'),shift=len(EXAMPLE_TAIL_CONTACT) - 1,
             unpaired=('RTprimerDNA','BC3') if stage=='annealed' else (),
             label='BC3 DNA guide at an illustrative all-A tail register')
  if stage=='user':
   guide = list(extension_oligo_state())
   sc.strand('guide head',guide[:2],label='Cleaved guide head with PCR handle and BC3')
   sc.strand('internal guide tract',[guide[3]],label='Guide bases between the dU sites')
   sc.strand('terminal guide tract',[guide[5]],label='Guide bases beyond the distal dU site')
 elif stage in ('first','switched'):
  sc.strand('cDNA',first_parts(stage=='switched'),label='switched cDNA' if stage=='switched' else 'first-strand cDNA')
  sc.strand('originalRNA',original_rna_parts(extended=True,show_tail_contact=True),
            label='Original RNA with DNA extension (its pairing and later fate are not described)')
 elif stage in ('amplified','selected'):
  parts=list(INSERT)
  sc.strand('daughter',parts,label='tail-inclusive PCR daughter')
  sc.anneal('daughteropposite',complement_segments(parts),to='daughter',pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name+"'" for p in parts if p.is_role_token()))
 return sc

def oligos():
 return [f'TSO—5′-{TSO_ORDERING}-3′',f'RTprimer—5′-{RT_PRIMER}-3′',f'PCRprimer—5′-{PCR_PRIMER}-3′',*[f'2dU-BC{i}—5′-{extension_oligo(i)}-3′' for i in range(1,16)]]

def protocol_graph():
 graph=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CATALYST,state=None):return graph.input(i,l,k,state=state)
 def prod(i,l,stage,kind=M.MOLECULAR):return graph.product(i,l,kind,state=native_state(stage))
 def clean(step_id, label, material, selection):
  selector = inp(step_id + '_selection', selection, M.SELECTION)
  retained = graph.product(step_id + '_out', material.label + ' after selection',
                           material.kind, state=material.state)
  waste = graph.product(step_id + '_waste', 'Excluded fraction', M.WASTE)
  graph.react(step_id, label, K.CLEANUP,
              ((material, I.TEMPLATE), (selector, I.SELECTION)), (retained, waste))
  graph.discard(waste, 'The Methods carry the selected material forward. Excluded composition is open.')
  return retained
 rna=graph.input('rna','RNA from bulk mouse GV oocytes',M.BIOLOGICAL,state=native_state('rna'),primary=True)
 guide=inp('extension_oligo','Original BC3 guide with two dU sites and the Table 1 dU/T spacing',M.OLIGO,extension_oligo_state())
 annealed_guide=prod('guide_bound','Guide annealed at the native RNA tail','annealed')
 graph.react('anneal_guide','The poly(dT/dU) guide pairs with the native RNA tail',
             K.HYBRIDIZATION,((rna,I.TEMPLATE),(guide,I.STRUCTURAL)),(annealed_guide,),
             source=FIGURE_ONE + ' and Supplementary Table 1')
 kl = inp('extension_polymerase', 'Klenow fragment (exo−)')
 nucleotides = inp('extension_nucleotides', 'Source dNTP substrate for end extension', M.MOLECULAR)
 extension_heat = inp('extension_temperature', '37 °C for 1 hour', M.CONDITION)
 extended=prod('extended','RNA with a barcoded 3′ DNA extension and its guide','extended')
 graph.react('extend_tail','The RNA 3′ end gains a DNA copy of the barcode and RT landing site',K.EXTENSION,((annealed_guide,I.TEMPLATE),(kl,I.CATALYST),
             (nucleotides,I.NUCLEOTIDES),(extension_heat,I.CONDITION)),(extended,))
 graph.declare_reviewed_scope((nucleotides.id, extension_heat.id),
                              'Published PAIso-seq Methods, PMC6876564 JATS 144')
 user = inp('user', 'USER enzyme (NEB)')
 cleavage_conditions = inp('user_incubation', '37 °C for 30 min', M.CONDITION)
 digested=prod('digested','Extended RNA and cleaved guide fragments','user')
 graph.react('open_du','USER cleaves the DNA guide at its two dU sites',K.DIGESTION,((extended,I.TEMPLATE),(user,I.CATALYST),(cleavage_conditions,I.CONDITION)),(digested,))
 graph.declare_reviewed_scope((cleavage_conditions.id,),
                              'Published PAIso-seq Methods, PMC6876564 JATS 144')
 binding_buffer = inp('rna_binding_buffer', '50 µL RNA-binding buffer', M.CONDITION)
 binding_ethanol = inp('rna_binding_ethanol', '50 µL absolute ethanol', M.MOLECULAR)
 binding_mix = graph.product('rna_binding_mix', 'End-extended RNA and cleaved DNA guide fragments in the column loading mix',
                             M.MOLECULAR, state=digested.state)
 graph.react('prepare_rna_column', 'Add RNA-binding buffer and ethanol before column loading',
             K.GENERIC, ((digested,I.TEMPLATE),(binding_buffer,I.CONDITION),
                         (binding_ethanol,I.STRUCTURAL)),
             (binding_mix,),changes_molecule=False)
 graph.declare_reviewed_scope((binding_buffer.id, binding_ethanol.id, 'prepare_rna_column'),
                              'Published PAIso-seq Methods, PMC6876564 JATS 144')
 column = inp('rna_column', 'Zymo-Spin IC column', M.SELECTION)
 bound_rna = graph.product('column_bound_rna', 'End-extended RNA retained on the loaded column',
                           M.MOLECULAR, state=binding_mix.state)
 flowthrough = graph.product('rna_column_flowthrough', 'Separated column load flow-through', M.WASTE)
 graph.react('bind_rna_column', 'Capture the selected RNA fraction on the Zymo column',
             K.AFFINITY_CAPTURE, ((binding_mix,I.TEMPLATE),(column,I.SELECTION)),
             (bound_rna,flowthrough), changes_molecule=False, source=SOURCE)
 graph.discard(flowthrough,'The Methods carry the column-bound fraction into washing.')
 washed_rna = clean('clean_rna', 'Wash the RNA-loaded Zymo column', bound_rna,
                    'Column wash in the Zymo RNA Clean & Concentrator-5 procedure')
 elution_water=inp('rna_elution_water','6–8 µL nuclease-free water',M.CONDITION)
 released_state=Scene()
 released_state.strand('originalRNA',original_rna_parts(extended=True,show_tail_contact=True),
                       label='Recovered RNA with its barcoded 3′ DNA extension')
 released=graph.product('eluted_rna','End-extended RNA in the column eluate',M.MOLECULAR,
                        state=released_state)
 spent_column=graph.product('spent_rna_column','Column after elution',M.WASTE)
 graph.react('elute_rna','Elute the washed column into nuclease-free water',K.EXTRACTION,
             ((washed_rna,I.TEMPLATE),(elution_water,I.CONDITION)),(released,spent_column),
             changes_molecule=False)
 graph.discard(spent_column,'The original carries the eluate forward.')
 graph.declare_reviewed_scope((column.id,'bind_rna_column',elution_water.id,'elute_rna'),SOURCE)
 rp=inp('rt_primer','Supplementary Table 1 RT primer',M.OLIGO,Construct([seg('RT primer',RT_PRIMER)]))
 rtase=inp('reverse_transcriptase','SuperScript II reverse transcriptase (template switching as in Smart-seq2)')
 rt_primed = graph.product("rt_primed_rna", "RT primer annealed beyond the native tail",
                           M.MOLECULAR, state=_rt_contact(released.state, rp.state))
 carried_rt_primer = graph.product("carried_rt_primer", "RT primer carried in the same annealed complex",
                                   M.OLIGO, state=rp.state)
 graph.react("anneal_rt_primer", "The RT primer pairs to the copied landing site beyond the RNA tail",
             K.HYBRIDIZATION, ((released, I.TEMPLATE), (rp, I.STRUCTURAL)),
             (rt_primed, carried_rt_primer), source=SOURCE + " " + FIGURE_ONE)
 first=prod('first','Tail-inclusive first-strand cDNA and original RNA','first')
 graph.react('rt','RT copies the RNA tail and transcript, then adds a terminal C tract',K.REVERSE_TRANSCRIPTION,
             ((rt_primed,I.TEMPLATE),(carried_rt_primer,I.STRUCTURAL),(rtase,I.CATALYST)),(first,))
 tso=inp('tso','original 2019 TSO with physical rGrG+G',M.OLIGO,tso_state())
 switched_scene=native_state('switched')
 switched=graph.product('switched','Switched ssDNA and co-present source templates',
                        M.MOLECULAR,state=MolecularState('Switched cDNA mixture',tuple(switched_scene.rows())),
                        chemical_state=PCR_REFERENCE)
 graph.react('switch','A template switch adds the opposite PCR handle',K.TEMPLATE_SWITCHING,
             ((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rtase,I.CATALYST)),(switched,))
 pp=inp('pcr_primer','original Table S1 single PCR primer stock',M.OLIGO,PCR_BODY)
 pol=inp('pcr_polymerase','KAPA HiFi HotStart ReadyMix (cycle number not printed by the authors)')
 initial=graph.product('first_primer','Primer molecules contributing to the first copy',
                       M.OLIGO,state=PCR_BODY)
 later=graph.product('later_primer','Remaining molecules from the same primer addition',
                     M.OLIGO,state=PCR_BODY)
 graph.react('primer_allocation','Account for primer contributions within the source PCR',
             K.SPLIT,((pp,I.TEMPLATE),),(initial,later))
 paired=graph.product('paired_pcr_input','Representative paired cDNA within amplification',
                      M.MOLECULAR,state=native_state('amplified'),chemical_state=INSERT,inferred=True)
 graph.react('first_pcr_copy','The first PCR copy forms the paired template',
             K.EXTENSION,((switched,I.TEMPLATE),(initial,I.STRUCTURAL),(pol,I.CATALYST)),
             (paired,),geometry=FIRST_COPY)
 amp=prod('amplified','Tail-inclusive PCR daughters plus residual templates','amplified')
 geometry=PCRGeometry.symmetric(paired.chemical_state,
    PCRPrimer('Published PCR primer',PCR_PRIMER,anneal_nt=len(PCR_PRIMER)),
    statement='The same printed PCR primer binds opposite sites after the first copy. '
              'The RT and TSO linker tracts, unresolved switch junction and source '
              'tail remain internal to the selected amplification reference.')
 graph.react('pcr','The same primer species amplifies the cDNA from both ends',K.PCR,
             ((paired,I.TEMPLATE),(later,I.STRUCTURAL),(pol,I.CATALYST)),(amp,),geometry=geometry)
 cleaned = graph.product('cleaned_cdna', 'Cleaned tail-inclusive cDNA before size selection',
                         M.MOLECULAR, state=amp.state)
 cleanup_residual = graph.product('cdna_cleanup_residual', 'Material excluded during PCR cleanup',
                                  M.MOLECULAR)
 graph.react('clean_cdna', 'Recover amplified cDNA after PCR cleanup', K.CLEANUP,
             ((amp,I.TEMPLATE),), (cleaned, cleanup_residual), changes_molecule=False,
             source=FIGURE_ONE)
 graph.mark_terminal(Terminal(cleanup_residual.id, Disposition.UNRESOLVED,
                              'Figure 1a reports cleanup but does not describe the excluded material.'))
 graph.declare_reviewed_scope(('clean_cdna', 'cleaned_cdna'), FIGURE_ONE)
 a=graph.product('allocated_200','portion allocated to >200-bp selection',M.MOLECULAR,state=cleaned.state)
 b=graph.product('allocated_2000','independent portion allocated to >2-kb selection',M.MOLECULAR,state=cleaned.state)
 graph.react('allocate','Divide cleaned cDNA between two independent bead selections',K.SPLIT,((cleaned,I.TEMPLATE),),(a,b),changes_molecule=False)
 a = clean('select_200', 'Recover the >200 bp cDNA fraction', a, '1× Pure PB beads')
 b = clean('select_2000', 'Recover the >2 kb cDNA fraction', b, '0.4× Pure PB beads')
 molarity=inp("equimolar_rule","Equal molar contribution from each selected cDNA fraction",M.CONDITION)
 chosen=[]
 for name, material, cutoff in (('shortcutoff', a, '>200 bp'), ('longcutoff', b, '>2 kb')):
  take = graph.product(name + '_equimolar', f'Equimolar contribution from the {cutoff} selection',
                       M.MOLECULAR, state=material.state)
  left = graph.product(name + '_remainder', f'Untransferred cDNA from the {cutoff} selection',
                       M.MOLECULAR, state=material.state)
  graph.react(name + '_sample', f'Take an equimolar contribution from the {cutoff} selection',
              K.SAMPLING, ((material, I.TEMPLATE), (molarity, I.CONDITION)), (take, left),
              changes_molecule=False)
  graph.mark_terminal(Terminal(left.id, Disposition.UNRESOLVED,
                               'The source leaves the remainder’s disposition open.'))
  chosen.append(take)
 pool=graph.product('selected','Equimolar pool of independently selected cDNA populations',
                    M.MOLECULAR,state=chosen[0].state)
 graph.react('pool','Pool equimolar contributions from both cDNA selections',K.POOL,tuple((x,I.TEMPLATE) for x in chosen),(pool,),changes_molecule=False)
 kit=inp('native_kit','SMRTbell Template Prep Kit (the 2019 Methods do not state the revision)',M.CONDITION)
 native_stock = Scene()
 native_stock.strand('2019 kit hairpin', [seg('standard SMRTbell hairpin', pacbio.SMRTBELL_HAIRPIN, inferred=True)],
                     label='INFERRED — standard SMRTbell hairpin; the 2019 Methods do not state the adapter version or its ligating ends')
 adapter=inp('native_hairpin','SMRTbell hairpin adapter (standard sequence, INFERRED)',
             M.ADAPTER, state=native_stock)
 template = _smrtbell(pool.state)
 residual = Scene()
 residual.strand('residual', [role('possible unclosed products (workup not described)')])
 bell_state = MolecularState('Closed SMRTbell and unresolved remainder',
                            (*native_cap_rows(template), *residual.rows()))
 lib=graph.product('library','Closed SMRTbell template with possible unclosed products',
                   M.LIBRARY,state=bell_state,chemical_state=template)
 graph.react('native_smrtbell','Two hairpins close the selected cDNA duplex into a SMRTbell',K.LIGATION,
             ((pool,I.TEMPLATE),(adapter,I.STRUCTURAL),(kit,I.CONDITION)),(lib,),
             geometry=AdapterLigationGeometry.unavailable(
                 '2019 Fig. 1a identifies circular adapter ligation. The selected pool carries the '
                 'source PCR duplex interior. The Methods do not state the kit revision, precursor end '
                 'processing, hairpin ends or nuclease workup. The PacBio 1.0 insert '
                 'lists a blunt adapter; the distinct Express 2.0 guide describes A/T '
                 'ligation. Neither document establishes the 2019 study stock.',
                 pool.state, adapter.state))
 reference_end = dA_tailed_scene(
     EndPreparedDuplex(Construct(pool.state.strands['daughter'].segs),
                       five_prime_phosphate=None, overhang_inferred=True),
     label='INFERRED — same insert in the Express 2.0 A/T comparator')
 tip = Segment('Express 2.0 Overhang Adapter v3 terminal dT', 'T', inferred=True)
 reference_end.anneal('reference hairpin tip', (tip,), to='top',
                      pair=(tip.name, 'top 3-prime dA'))
 reference_end.overhang('reference hairpin tip', tip.name, polarity='3-prime', owner='adapter',
                        text='Vendor T overhang paired to the comparator insert dA')
 graph.annotate(DetailView(
     'native_smrtbell', 'INFERRED — Express 2.0 adapter contact for comparison',
     'PacBio Express 2.0 overview pp. 6 and 8 identifies Overhang Adapter v3 with a T '
     'overhang and A/T ligation. The same selected PCR interior is shown as a comparison. '
     'The 2019 study did not specify this version or establish the native junction.',
     state=reference_end))
 primer=graph.input('sequencing_primer','Standard PacBio sequencing primer (INFERRED; the 2019 Sequel primer is not printed)',
                    M.OLIGO,state=Construct([seg('primer 5′ poly(A) tail',C2_PRIMER_TAIL,inferred=True),
                                             seg('primer 3′ loop contact',pacbio.SEQUENCING_PRIMER_FOOTPRINT,inferred=True)],
                                            name='standard PacBio sequencing primer'),inferred=True)
 closed_rows = native_cap_rows(template)
 primer_state = MolecularState("Primer-annealed 2019 SMRTbell", (*closed_rows, *standard_primer_contact().rows()))
 ann=graph.product('annealed_library','Sequencing-primer-annealed SMRTbell',M.LIBRARY,
                   state=primer_state,chemical_state=template)
 graph.react('anneal_sequencing','The sequencing primer anneals at a hairpin',
             K.HYBRIDIZATION,((lib,I.TEMPLATE),(primer,I.STRUCTURAL)),(ann,),
             source=SOURCE + ' ' + FIGURE_ONE)
 polymerase=inp('sequencing_polymerase','PacBio sequencing polymerase',M.MOLECULAR)
 polymerase_state = MolecularState("Polymerase-bound 2019 SMRTbell", (*closed_rows, Row(chunks=[
     ("Sequencing polymerase at the illustrated primer contact.", None, False),
 ])))
 loaded=graph.product('polymerase_loaded','Polymerase-bound SMRTbell',M.LIBRARY,
                      state=polymerase_state,chemical_state=template)
 graph.react('bind_polymerase','Polymerase binds the primed SMRTbell',K.BINDING,
             ((ann,I.TEMPLATE),(polymerase,I.STRUCTURAL)),(loaded,))
 mag=inp('magbeads','Sequel loading MagBeads',M.SELECTION)
 on_bead_state = MolecularState("MagBead-bound 2019 SMRTbell", (*closed_rows, Row(chunks=[
     ("Primed polymerase–SMRTbell complex carried on a Sequel loading MagBead.", None, False),
 ])))
 final=graph.product('sequencing_library','MagBead-bound polymerase–template complex',M.LIBRARY,
                     state=on_bead_state,chemical_state=template)
 graph.react('load_magbeads','MagBeads capture the polymerase–template complex for Sequel loading',
             K.BINDING,((loaded,I.TEMPLATE),(mag,I.SELECTION)),(final,))
 instrument=graph.input('sequel','PacBio Sequel at Annoroad or Novogene',M.CONDITION,source=SOURCE)
 acquisition_state = MolecularState("2019 SMRTbell delivered to a Sequel sequencing well", (
     *closed_rows, Row(chunks=[
         ("The MagBead station delivers the primed polymerase–SMRTbell complex to a zero-mode waveguide.",
          None, False),
     ]),
 ))
 on_instrument=graph.product('loaded_smrtbell','Primed SMRTbell at a Sequel sequencing well',
                            M.LIBRARY,state=acquisition_state,chemical_state=template)
 delivery_source = SOURCE + f' <a href="{SEQUEL_MAGBEAD_GUIDE}">Sequel MagBead loading, p. 6</a>.'
 graph.react('load_sequel','Magnetic loading delivers the bound template to the Sequel sequencing wells',
             K.GENERIC,((final,I.TEMPLATE),(instrument,I.CONDITION)),(on_instrument,),
             changes_molecule=False,source=delivery_source)
 graph.declare_reviewed_scope(('sequel','load_sequel','loaded_smrtbell'),delivery_source)
 plan = smrtbell_sequencing_plan(template, smrtbell_circuit(template), limitation=SEQUENCING_ENDING)
 graph.sequence(on_instrument, replace(plan, read_uses={'Polymerase read': POLYMERASE_HANDLING}))
 graph.declare_reviewed_scope(('anneal_guide','guide_bound'), FIGURE_ONE)
 graph.declare_reviewed_scope(('equimolar_rule','rna','extension_oligo','extension_polymerase','extend_tail','user','open_du','clean_rna_selection','clean_rna','rt_primer','anneal_rt_primer','reverse_transcriptase','rt','tso','switch','pcr_primer','pcr_polymerase','primer_allocation','first_pcr_copy','pcr','allocate','select_200_selection','select_200','select_2000_selection','select_2000','shortcutoff_sample','longcutoff_sample','pool','native_kit','native_hairpin','native_smrtbell','sequencing_primer','anneal_sequencing','sequencing_polymerase','bind_polymerase','magbeads','load_magbeads','sequencing_library'),SOURCE)
 graph.annotate(SourceDiscrepancy("extension_oligo","Guide-oligo dU/T spacing differs between Results and Supplementary Table 1",
     (SourceClaim("Results, first PAIso-seq paragraph (PMC6876564 JATS text line 54; article PDF text line 158)","3′ end 5′-dUTTTTTTTdUTTTTTTT-3′ (seven T after each dU)"),
         SourceClaim("Supplementary Table 1, rows 2dU-BC1–2dU-BC15","3′ end dUTTTTTTTTdUTTTTTTTT (eight T after each dU)")),
        "The drawn ordering strings use the Supplementary Table 1 oligos.",
        "The table is the base-level ordering list for every barcode member; the Results value is an in-text summary.",
        "The inspected 2019 article and supplement do not reconcile the two values; the later 2022 protocol was not used to settle it."))
 graph.annotate(SourceDiscrepancy("rt_primer","Primer handles described as 'TSO minus triple G'",
     (SourceClaim("Results, first PAIso-seq paragraph (JATS text line 54)","guide, RT and PCR primers carry the TSO sequence minus the triple G"),
         SourceClaim("Supplementary Table 1, rows TSO / RT primer / PCR primer","TSO …GAGTACATrGrG+G; RT primer ends …GAGTAC; PCR primer ends …GAGT")),
        "The exact Supplementary Table 1 primers are drawn.",
        "Removing rGrG+G from the TSO leaves …GAGTACAT, which neither printed primer matches.",
        "The Results wording is likely descriptive; no source states why the RT and PCR primers stop short of ACAT."))
 return graph.require_publishable()
