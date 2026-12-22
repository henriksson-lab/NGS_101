"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, iupac_complement, panel, revcomp)
import rt
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceItem, SourceCoverage, StepKind as S, Terminal)
from pcr import PCRStrandContact, StrandPCRGeometry
import nextera as nx
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g,key,x,label):
 kept = g.product(key+'_0','Production preparation retained after assay allocation',K.MOLECULAR,state=x.state)
 measured = g.product(key+'_1',label,K.QC)
 g.react(key,'Allocate a separate analytical aliquot',S.SPLIT,((x,R.TEMPLATE),),(kept,measured))
 g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
 return kept

def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

def finish(g, x, limitation):
 source = SOURCE + '; Methods, sequencing, and Supplementary Table 1 CR1P ordering'
 primer = g.input('seqwell_cr1p', 'Seq-Well custom Read 1 primer', K.OLIGO,
                  state=oligo_scene('CR1P', CR1P), source=source)
 run_kit = g.input('nextseq_run_kit', 'NextSeq 500/550 High Output v2 kit, nominal 75 cycles',
                   K.CONDITION, source=source)
 lib = g.product('library', 'Source recovered sequencing preparation', K.LIBRARY,
                 state=x.state)
 g.react('library_identity', 'Submit the array library pool and custom Read 1 primer',
         S.GENERIC, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (run_kit, R.CONDITION)),
         (lib,), changes_molecule=False, source=source)
 g.declare_reviewed_scope((primer.id, run_kit.id, 'library_identity', lib.id), source)
 g.sequence(lib, SequencingPlan(library=lib.state, primers=sequencing_primers(),
                               acquired_roles=('Read 1', 'Read 2', 'Index 1 (i7)'),
                               read_lengths={'Read 1': 20, 'Read 2': 50, 'Index 1 (i7)': 8},
                               read_uses={'Read 1': 'extract', 'Read 2': 'include', 'Index 1 (i7)': 'demultiplex'},
                               deposited_reads=(ARCHIVE,),
                               limitation=limitation))
 g.add_source_item(SourceItem(
     'pending', 'Historical Nextera XT kit and occupied sequencing template',
     'The study prints CR1P. Native contacts, exact adapter ends and index members remain open.'))
 g.cover_source_item(SourceCoverage('pending', 'modelled', 'xt_index', reason=PENDING_REVIEW))
 return g


PENDING_REVIEW = (
    'Reviewed 2026-12-21: published PMC8371137 Methods (tissue SPACECAT, Seq-Well library '
    'preparation and sequencing, lines 298–312), Supplementary Table 1 and the formal correction '
    'PMC8417131; the cited Seq-Well S3 master protocol Nextera section. Nextera XT tagmentation and '
    'N7xx primers are standard vendor chemistry (2026-12-20 rule). The printed CR1P '
    '(GCCTGTCCGCGG + SMART handle + AC) fixes the Read 1 end of the library, which the cited Seq-Well '
    'New-P5-SMART hybrid oligo supplies after P5. The N7 index member remains a read limitation.')

SOURCE = ("Published PMC8371137 Methods and Supplementary Table 1, plus the formal "
          "figure correction PMC8417131.")
TABLE_1 = "SPACECAT Supplementary Table 1, published MOESM1"
SEQWELL_BEAD = ("Hughes et al. 2020, cited ref. 27, supplementary master protocol "
                "p. 39, ChemGenes Barcoded Bead SeqB")
RANDOMER_TAIL = "NNNGGNNNB"
SEQWELL_TSO = rt.SMART_HANDLE + "GAAT"
CR1P = "GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC"
P5_SMART_HYBRID = il.P5 + 'GCCTGTCCGCGG' + rt.SMART_HANDLE + 'AC'
SEQWELL_S3 = ('Seq-Well S3 master protocol (Shalek lab, June 2019; cited Seq-Well refs. 25–27), '
              'Nextera PCR mix and reagent list: New-P5-SMART PCR hybrid oligo and Nextera N70X oligo')
I7_FEATURE = feature('spacecat_i7', 'sample_index', 'unknown')
ARCHIVE = DepositedReadLayout('SRR14699768', (('Read 1', 20), ('Read 2', 50)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR14699768')


def hybrid_primer():
 return Construct((Segment('P5', il.P5, 'p5', inferred=True),
                   Segment('CR1P 5′ extension', 'GCCTGTCCGCGG', 'r1', inferred=True),
                   Segment('SMART handle', rt.SMART_HANDLE, 'tso', inferred=True),
                   Segment('bead AC', 'AC', inferred=True)),
                  name='INFERRED — New-P5-SMART PCR hybrid oligo; terminal *A*C')


def n7_primer():
 return Construct((Segment('P7', il.P7, 'p7', inferred=True),
                   Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
                   Segment('Nextera S7 arm', nx.S7, 'r2', inferred=True)),
                  name='INFERRED — Nextera N7xx index primer; member unassigned')


def sequencing_primers():
 return (sp.custom('Read 1', 'Seq-Well CR1P', CR1P, TABLE_1),
         sp.NEXTERA['I1'], sp.NEXTERA['R2'])


def final_library(retained_parts):
 lib = Construct((Segment('P5', il.P5, 'p5', inferred=True),
                  Segment('CR1P 5′ extension', 'GCCTGTCCGCGG', 'r1', inferred=True),
                  *retained_parts,
                  Segment('Mosaic end complement', nx.ME_RC, 'r2', inferred=True),
                  Segment('Nextera S7 complement', nx.S7_RC, 'r2', inferred=True),
                  Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
                  Segment('P7 complement', il.P7_RC, 'p7', inferred=True)),
                 name='INFERRED — Seq-Well Nextera XT library (barcode-end fragment)')
 primers = sequencing_primers()
 problems = sp.verify(lib, primers, tuple(p.role for p in primers))
 if problems:
  raise ValueError('invalid SPACECAT library: ' + '; '.join(problems))
 return lib


def randomer():
 return (Segment("dN-SMRT SMART handle", rt.SMART_HANDLE, "tso"),
         Segment("dN-SMRT spacer", "GA"),
         Segment("dN-SMRT priming window", RANDOMER_TAIL, placeholder=True,
                 bottom=iupac_complement(RANDOMER_TAIL)))


def first_strand_parts():
 return (Segment("SMART handle", rt.SMART_HANDLE, "tso"),
         Segment("bead AC", "AC"),
         *read1_interval().strands["Source R1 identifier interval only"].segs,
         Segment("poly(dT)", "T" * 30),
         Segment("copied transcript toward bead", "X" * 24, placeholder=True))


def second_strand():
 return Construct((*randomer(), *complement_segments(first_strand_parts())),
                  name="representative dN-SMRT/Klenow second strand")


def second_strand_scene():
 first = first_strand_parts()
 landing = Segment("compatible priming register", revcomp(RANDOMER_TAIL),
                   placeholder=True, inferred=True)
 distal = Segment("distal first-strand sequence", "X" * 12, placeholder=True)
 scene = Scene()
 scene.strand("bead template", (*first, landing, distal), label="bead-bound original cDNA",
              mod5="bead-linked")
 scene.anneal("Klenow copy", tuple(second_strand()), to="bead template",
              pair=("dN-SMRT priming window", landing.name),
              unpaired=("dN-SMRT SMART handle", "dN-SMRT spacer"),
              label="Klenow second strand")
 return scene


def first_wta_copy() -> PrimerExtension:
 return PrimerExtension(
     second_strand(), Construct((Segment("ISPCR", rt.SMART_HANDLE, "tso"),), name="ISPCR"),
     len(rt.SMART_HANDLE),
     "ISPCR binds the complementary bead handle in a representative Klenow strand. "
     "Extension copies the SMART handle carried by dN-SMRT to the far end.")


CORRECTION='10.1038/s41467-021-25672-7 corrects two white dots accidentally introduced in Fig3C furthest-rightpanel; original correction gives no recipe change.'
def read1_interval():
 s=Scene();s.strand('Source R1 identifier interval only',[Segment('12ntcellbarcode','N'*12,placeholder=True,feature=feature('spacecat_cell','cell_barcode','unknown')),Segment('8ntmolecularUMI','N'*8,placeholder=True,feature=feature('spacecat_umi','umi','random'))]);return s


def protocol_graph():
 g=ProtocolGraph('SPACECAT — selected calceinNVOC tissue-to-SeqWell route',authority=SOURCE,representation='published_instance')
 x=g.input('live_section','Source~1mm lungtumor tissue slice; livecell phenotypicROI,actualspecimenidentityunassigned; cellculture/organoid routesseparate',K.BIOLOGICAL,primary=True)
 x=op(g,'stain',x,'SourcecalceinNVOC staining≥30min37C5%CO2;sourceprinted6M DMSOstock diluted1:100PEG200 thenfinal1:5000fortissue;actualstockunitnotnormalized ornewmolarspeciespredicted')
 x=op(g,'photoactivate',x,'Sourcestainingmediumretainedfortissue;405nm12s pulses4x ROIillumination;fluorescenceencodesselectionhistory,notDNAbarcode')
 x=op(g,'dissociate',x,'SourcegentleMACS mechanical/enzymaticdissociation afterphotoactivation;exactkitinternalchemistryunassembled')
 x=op(g,'viability_stain',x,'Sourcecalceinviolet1:1000PBS0 indicatespostdissociationviability;notanothersequencingindex')
 x=cleanup(g,'facs',x,'SourceSonySH800ZselectcalceinNVOC+ANDviabilitycalceinviolet+;unstimulatednegativecontrolsets gate;collect500ulRPMI10%FBS/onice;purity/recoveryunquantified')
 x=op(g,'seqwell_load',x,'SourceChemGenesbarcodedcapturebeads/preparedPDMSSeqWellarray;15000cellsorallFACSisolatedsettlebygravity. Exact bead lot and finished adapter bodies remain open')
 x=cleanup(g,'array_wash',x,'Source4xPBS0thenRPMIwashbeforesealing;unloadedcells/fractionsremainphysicalwaste')
 x=op(g,'seal_lysis_capture',x,'Sourceplasmafunctionalized0.01umporepolycarbonatemembrane,37Cdry40min;lysis5Mguanidiniumthiocyanate/1mMEDTA/1%betaME/0.05%sarkosyl20minRT;hybridize2MNaCl8%PEG40minRT')
 x=cleanup(g,'collect_beads',x,'SourcecollectmRNAcapturebeadsin2MNaCl/3mMMgCl2/20mMTris/8%PEGwashbuffer,pellet1000g3min;actualarray/solution fractionsseparated')
 tso=g.input('tso','5 µL of 100 µM Seq-Well TSO from Supplementary Table 1', K.OLIGO,
             state=oligo_scene("Seq-Well TSO", SEQWELL_TSO + "GGG", mod3="terminal rGrGrG"),
             source=TABLE_1)
 captured_rna = g.product('rt_template', 'RNA held on the Seq-Well beads', K.MOLECULAR)
 bead_primer = g.product('rt_bead_primer', 'Oligo(dT) primer already attached to the capture beads',
                         K.OLIGO, state=Construct(first_strand_parts()[:-1]), source=SEQWELL_BEAD)
 g.react('rt_capture_components', 'Identify the RNA and primer in the same captured preparation',
         S.GENERIC, ((x, R.TEMPLATE),), (captured_rna, bead_primer), changes_molecule=False)
 enzyme = g.input('rt', '10 µL Maxima H Minus reverse transcriptase', K.CATALYST)
 nts = g.input('rt_nts', '20 µL of 10 mM dNTPs in the shared reaction', K.MOLECULAR)
 buffer = g.input('rt_buffer', 'Shared 200 µL RT mix with buffer, PEG and RNase inhibitor; 30 min at room temperature and overnight at 52 °C', K.CONDITION)
 cdna = g.product('rt_first_copy', 'Bead-linked nascent first-strand cDNA and RNA template', K.MOLECULAR)
 g.react('rt_copy', 'Copy bead-captured RNA from the bead oligo(dT) primer', S.REVERSE_TRANSCRIPTION,
         ((captured_rna, R.TEMPLATE), (bead_primer, R.STRUCTURAL), (enzyme, R.CATALYST),
          (nts, R.NUCLEOTIDES), (buffer, R.CONDITION)), (cdna,))
 copied = Scene()
 copied.strand('First strand', list(first_strand_parts()), label='Selected bead-linked cDNA after template switching')
 copied.note('First strand', 'The TSO-derived end is outside this displayed interval.')
 xrt = g.product('rt_product', 'Bead-linked first-strand cDNA after template switching and reaction companions',
                 K.MOLECULAR, state=copied, inferred=True)
 g.react('rt_ts', 'INFERRED — copy the switching oligo in the same RT reaction', S.TEMPLATE_SWITCHING,
         ((cdna, R.TEMPLATE), (tso, R.STRUCTURAL), (enzyme, R.CATALYST),
          (nts, R.NUCLEOTIDES), (buffer, R.CONDITION)), (xrt,))
 x = cleanup(g, 'rt_wash', xrt, 'Source 1000g 1 min bead washes, 1× TE-SDS and 2× TE-Tween')
 x=op(g,'exoi',x,'Source170ulH2O/20ul10xExoIbuffer/10ulExoI37C1h endoverend;hydrolysisproductsretaineduntilwash',S.DIGESTION,'SourceExonucleaseI')
 x=cleanup(g,'exoi_wash',x,'SourceTE-SDSonce/TE-TWtwice physicalbeadwashes')
 x=op(g,'alkali',x,'Source500ul0.1MNaOH5minRT denaturation;bothstrandclasses/reagentsremainuntilwash')
 x=cleanup(g,'alkali_wash',x,'Source500ulTE-TWonce/TEonce;retainedbeads,otherphysicalfractions')
 primer=g.input('second_primer','dN-SMRT from Supplementary Table 1', K.OLIGO,
                state=Construct(randomer(), name="dN-SMRT"), source=TABLE_1)
 enzyme=g.input('klenow','Klenow for random second-strand synthesis',K.CATALYST)
 second_nts = g.input('second_nts', 'Fresh dNTPs in the second-strand reaction mix', K.MOLECULAR)
 second_buffer = g.input('second_buffer', 'Maxima RT buffer, water and PEG in the second-strand mix',
                         K.CONDITION)
 y=g.product('second_product','random-primed second strand on bead-bound cDNA',
             K.MOLECULAR, state=second_strand_scene())
 g.react('second_strand','INFERRED register — Klenow copies toward the bead (37 °C, 1 h)',
         S.EXTENSION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (enzyme, R.CATALYST),
                       (second_nts, R.NUCLEOTIDES), (second_buffer, R.CONDITION)), (y,),
         source=TABLE_1 + "; " + SEQWELL_BEAD)
 x=y
 for suffix, buffer in (('tw_1','TE-Tween'),('tw_2','TE-Tween'),('te','TE'),('water','water')):
  step=f'second_wash_{suffix}'
  wash=g.input(step+'_buffer',buffer,K.CONDITION)
  retained=g.product(step+'_retained','Beads retained after the wash',K.MOLECULAR,state=x.state)
  waste=g.product(step+'_waste','Separated bead-wash fraction',K.WASTE)
  g.react(step,f'Wash the second-strand beads with {buffer}',S.CLEANUP,
          ((x,R.TEMPLATE),(wash,R.CONDITION)),(retained,waste),changes_molecule=False)
  g.discard(waste,'Physical wash fraction.')
  x=retained
 resuspension=g.input('wta_resuspension','240 µL resuspension; medium unassigned',K.CONDITION)
 resuspended=g.product('wta_bead_stock','Washed second-strand beads resuspended for WTA',
                       K.MOLECULAR,state=x.state)
 g.react('resuspend_wta','Resuspend the washed beads before well allocation',S.GENERIC,
         ((x,R.TEMPLATE),(resuspension,R.CONDITION)),(resuspended,),changes_molecule=False)
 x=resuspended
 geometry = first_wta_copy()
 aliquots=g.product('wta_aliquots','24 parallel 10 µL bead aliquots from 240 µL',
                    K.MOLECULAR, state=tuple(second_strand_scene().rows()),
                    chemical_state=geometry.template)
 g.react('allocate_wta','Distribute the bead preparation into 24 WTA wells',S.GENERIC,
         ((x,R.TEMPLATE),),(aliquots,),changes_molecule=False)
 ispcr=g.input('wta_p0','ISPCR from Supplementary Table 1',K.OLIGO,
               state=geometry.primer,source=TABLE_1)
 polymerase=g.input('wta_enzyme','KAPA HiFi HotStart ReadyMix (25 µL 2× mix per well)',K.CATALYST,source=SOURCE)
 first_copy=geometry.product("ISPCR copy containing both WTA sites")
 duplex=Scene()
 duplex.strand("new copy", tuple(first_copy), label="ISPCR copy")
 duplex.anneal("retained Klenow strand", tuple(geometry.template), to="new copy",
               pair=("SMART handle'", first_copy.segments[0].name),
               label="retained Klenow strand")
 copied=g.product('wta_first_copy','representative first ISPCR copy and its Klenow template',
                 K.MOLECULAR,state=duplex,chemical_state=first_copy,inferred=True,source=TABLE_1)
 g.react('wta_first_extension','INFERRED — initial ISPCR extension within WTA',S.EXTENSION,
         ((aliquots,R.TEMPLATE),(ispcr,R.STRUCTURAL),(polymerase,R.CATALYST)),(copied,),
         geometry=geometry,source=TABLE_1)
 x=g.product('wta_product','amplified cDNA in the WTA wells',K.MOLECULAR,
             state=Scene.duplex(tuple(first_copy)))
 g.react('wta','Continue the same WTA (4 cycles at 65 °C anneal and 12 at 67 °C, total)',S.PCR,
         ((copied,R.TEMPLATE),(ispcr,R.STRUCTURAL),(polymerase,R.CATALYST)),(x,),
         geometry=PCRGeometry.symmetric(first_copy,PCRPrimer("ISPCR", geometry.primer.top()),
                                        statement="The published single ISPCR species binds both inward-facing sites on the completed WTA representative."),
         source=SOURCE)
 x=op(g,'wta_pool',x,'Source post-WTA workflow follows earlierSMARTseq2libraryworkup;parallelPCRproductcollection retained,exactpool-transferdetailsunassembled',state=x.state)
 x=cleanup(g,'wta_clean',x,'SourceAMPure0.6xfollowed0.8x postWTAcleanup')
 x=assay(g,'tapestation_qc',x,'Separate sourceTapestationhsD5000peak~1000bp/primerpeaksQC')
 x=assay(g,'qubit_qc',x,'Separate sourceQubitHighSensitivityDNAquantification')
 used,rest=split(g,'tag_allocation',x,('Source900pgcDNAforNexteraXT','UntransferredsourceWTAstock;mass/fateunassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'NotallamplifiedcDNAistagmented.'))
 loaded_mix = g.input('xt_tagmentation_mix','Nextera XT tagmentation reagent',K.MOLECULAR)
 transposase = g.product('xt_transposase','Nextera XT tagmentation catalyst component',K.CATALYST)
 adapters = g.product('xt_loaded_adapters','Adapter components in the same tagmentation reagent',K.ADAPTER)
 g.react('xt_tagmentation_components','Identify components of the same tagmentation reagent',
         S.GENERIC,((loaded_mix,R.TEMPLATE),),(transposase,adapters),changes_molecule=False)
 retained_parts = used.state.strands['top'].segs[:6]
 tagged_view = Scene.duplex(
     [*retained_parts, Segment('Unassigned tagmentation end', 'X' * 8, placeholder=True)],
     label='INFERRED — one retained Seq-Well barcode-bearing fragment')
 tagged = g.product('xt_tagged','Tagmented Seq-Well cDNA preparation',K.MOLECULAR,
                    state=tagged_view,inferred=True)
 g.react('nextera_xt','Tagment the selected 900 pg cDNA preparation',S.TAGMENTATION,
         ((used,R.TEMPLATE),(transposase,R.CATALYST),(adapters,R.STRUCTURAL)),(tagged,),source=SOURCE)
 stop_source = 'Illumina Nextera XT 15031942 Rev. C, Tagment DNA'
 neutralizer = g.input('xt_neutralizer', 'Guide Neutralize Tagment Buffer (NT)', K.CONDITION,
                       inferred=True, source=stop_source)
 neutralized = g.product('xt_neutralized', 'Retained library fragments after guide neutralization',
                          K.MOLECULAR, state=tagged.state, inferred=True, source=stop_source)
 g.react('xt_neutralize', 'INFERRED — stop tagmentation before library amplification',
         S.QUENCHING, ((tagged, R.TEMPLATE), (neutralizer, R.CONDITION)),
         (neutralized,), changes_molecule=False, source=stop_source)
 g.declare_reviewed_scope((neutralizer.id, 'xt_neutralize'), stop_source)
 forward = g.input('xt_forward','INFERRED — New-P5-SMART PCR hybrid oligo',K.OLIGO,
                   state=hybrid_primer(),inferred=True,source=SEQWELL_S3)
 reverse = g.input('xt_reverse','INFERRED — Nextera N7xx index primer',K.OLIGO,
                   state=n7_primer(),inferred=True,source=SEQWELL_S3)
 pcr_reference = 'Illumina Nextera XT 15031942 Rev. C, Library Amplification'
 mix = g.input('xt_pcr_mix','Reference Nextera XT PCR Master Mix',K.MOLECULAR,
               source=pcr_reference,inferred=True)
 enzyme = g.product('xt_pcr_enzyme','Polymerase in the same PCR Master Mix',K.CATALYST,
                    inferred=True)
 components = g.product('xt_pcr_components','Other co-present PCR Master Mix components',
                        K.MOLECULAR,inferred=True)
 g.react('xt_pcr_inventory','INFERRED — identify PCR Master Mix contributions',
         S.GENERIC,((mix,R.TEMPLATE),),(enzyme,components),changes_molecule=False,
         source=pcr_reference)
 amplified = g.product('xt_indexed','Amplified Nextera XT library preparation',K.MOLECULAR,
                       state=final_library(retained_parts),inferred=True)
 g.react('xt_index','Amplify the barcode-end fragments with the P5-SMART and N7 primers',S.PCR,
         ((neutralized,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(enzyme,R.CATALYST),(components,R.STRUCTURAL)),(amplified,),
         geometry=StrandPCRGeometry(
             neutralized.state,
             (PCRStrandContact('bottom', forward.id, forward.state, len(rt.SMART_HANDLE) + 2),),
             'INFERRED — the hybrid oligo 3′ tract (SMART handle + AC) pairs with the complement of '
             'the bead handle on the barcode-end fragment; its P5 and CR1P extension become the Read 1 '
             'end. The N7 primer pairs with the copied Nextera S7 arm at the tagmented end. Fragments '
             'without the bead handle lack the hybrid contact.', template_id=neutralized.id),
         source=SEQWELL_S3)
 x=cleanup(g,'final_clean',amplified,'Source first final library AMPure XP cleanup, 0.6×')
 x=cleanup(g,'final_clean2',x,'Source second final library AMPure XP cleanup, 0.8×')
 other=g.input('other_arrays','TwootherindependentlypreparedsourceSeqWellarraylibrariesforactual3arraypool;identities/massesunassigned',K.LIBRARY,primary=True);pool=g.product('array_pool','Source3arrayphysicallibrarypool',K.LIBRARY,state=x.state);g.react('pool_arrays','Source3SeqWellarraylibrariespooledforsequencing',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
 g.declare_reviewed_scope(
     ('live_section', 'stain', 'stain_stock', 'photoactivate', 'photoactivate_stock', 'dissociate',
      'dissociate_stock', 'viability_stain', 'viability_stain_stock', 'facs', 'facs_condition'),
     'Published PMC8371137 Methods, SPACECAT staining, photoactivation and tissue sorting, lines 298–300.')
 g.declare_reviewed_scope(
     ('seqwell_load', 'seqwell_load_stock', 'array_wash', 'array_wash_condition',
      'seal_lysis_capture', 'seal_lysis_capture_stock', 'collect_beads', 'collect_beads_condition'),
     'Published PMC8371137 Methods, Seq-Well library preparation, line 304.')
 g.declare_reviewed_scope(
     ('tso', 'rt', 'rt_nts', 'rt_buffer', 'rt_capture_components', 'rt_copy', 'rt_ts',
      'rt_wash', 'rt_wash_condition', 'exoi', 'exoi_stock', 'exoi_wash', 'exoi_wash_condition',
      'alkali', 'alkali_stock', 'alkali_wash', 'alkali_wash_condition',
      'second_primer', 'klenow', 'second_nts', 'second_buffer', 'second_strand',
      'second_wash_tw_1', 'second_wash_tw_1_buffer', 'second_wash_tw_2',
      'second_wash_tw_2_buffer', 'second_wash_te', 'second_wash_te_buffer',
      'second_wash_water', 'second_wash_water_buffer', 'wta_resuspension', 'resuspend_wta',
      'allocate_wta', 'wta_p0', 'wta_enzyme', 'wta_first_extension', 'wta'),
     'Published PMC8371137 Methods, Seq-Well library preparation, line 306 '
     'and Supplementary Table 1 for the listed oligos. Primer registers are inferred.')
 g.declare_reviewed_scope(('wta_pool', 'wta_pool_stock', 'wta_clean', 'wta_clean_condition', 'tapestation_qc',
                           'qubit_qc', 'tag_allocation', 'xt_tagmentation_mix',
                           'xt_tagmentation_components', 'nextera_xt', 'xt_forward',
                           'xt_reverse', 'xt_pcr_mix', 'xt_pcr_inventory', 'xt_index',
                           'final_clean_condition', 'final_clean', 'final_clean2_condition',
                           'final_clean2', 'other_arrays', 'pool_arrays'),
                          'Published PMC8371137 Methods lines 306–308, and Nextera XT '
                          'Rev. C for the separately qualified amplification reagent classes.')
 return finish(g,pool,'SourceNextSeq500/550HighOutputv2kit75cycles,PEreadstructureR1=20/R2=50/I1=8;custom Seq-Well CR1P sequence printed in Table 1. Main312R1=12ntcellbarcode+8ntUMI,notcalcein-spatialDNAbarcode. Exactmolecularprimerlanding/indexmembersunassembled. CorrectedFig3Cwhitedotsimage-onlynotice: '+CORRECTION+' Co-cultureSMARTseq2/organoidcollectionchoicesnotmergedintoKProute. Computation/QCfiltersnotphysicalDNAremoval.')

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();c('DyesarenotDNAspatialbarcode',tuple(seg.feature.role for seg in read1_interval().strands['Source R1 identifier interval only'].segs),('cell_barcode','umi'));c('SecondstrandafterphysicalNaOHwash',g.steps['second_strand'].inputs[0].material,'alkali_wash_kept');c('NexteraaliquotretainsWTAstock','tag_allocation_1' in g.terminals,True);c('WTAusesactual24aliquotcollection',g.steps['wta_first_extension'].inputs[0].material,'wta_aliquots');c('Graph passes the publication contract',g.publication_problems(),[]);c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
 corr=Source(sources_root()/'spacecat__10.1038+s41467-021-25279-y'/'s41467-021-25672-7_PMC8417131.xml.txt','Mandatoryformalcorrection')
 if have(c,corr,label='Formalcorrection'):
  c('ActualcorrectionisFig3Ctwoaccidentaldots','two white dots were inadvertently introduced' in corr.path.read_text(),True)
 table = Source(sources_root()/Path(__file__).resolve().parents[1].name/'s41467-021-25279-y_supp_41467_2021_25279_MOESM1_ESM.pdf.txt',
                TABLE_1)
 if have(c,table,label="Original Supplementary Table 1"):
  table_text = table.path.read_text().split("Supplementary Table 1: Primer names and sequences")[1]
  c("Seq-Well TSO including terminal RNA Gs", SEQWELL_TSO + "rGrGrG" in table_text, True)
  c("dN-SMRT sequence and variant tail", "".join(segment.top for segment in randomer()) in table_text, True)
  c("ISPCR sequence", first_wta_copy().primer.top() in table_text, True)
  c("Custom Read 1 primer sequence", CR1P in table_text, True)
 c('RT and second strand use separate nucleotide supplies',
   tuple((step, tuple(port.material for port in g.steps[step].inputs if port.role is R.NUCLEOTIDES))
         for step in ('rt_copy', 'rt_ts', 'second_strand')),
   (('rt_copy', ('rt_nts',)), ('rt_ts', ('rt_nts',)), ('second_strand', ('second_nts',))))
 library = g.materials['library'].state
 c('The selected WTA barcode-bearing interval survives in the library',
   library.segments[2:8], g.materials['wta_product'].state.strands['top'].segs[:6])
 c('The library places the full CR1P order at its Read 1 end', ''.join(x.top for x in library.segments[1:4]).endswith(CR1P), True)
 archive = Source(table.path.parent / 'sra-SRX11037847-full.xml',
                  'Official SRA XML for the matched tumor_1_outer Seq-Well library')
 if have(c, archive):
  import xml.etree.ElementTree as ET
  record = ET.parse(archive.path)
  reads = record.findall(f".//RUN[@accession='{ARCHIVE.accession}']/Statistics/Read")
  c('Matched archive stores 20-base and 50-base mates',
    [(read.get('average'), read.get('stdev')) for read in reads],
    [(str(length), '0') for _, length in ARCHIVE.reads])
 c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'spacecat.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    start = graph.materials['rt_product']
    retained = Workflow(MolecularState('Seq-Well bead-linked cDNA after template switching',
                                       tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('second_product', 'Copy the bead-linked cDNA to make a second strand',
         'Klenow extends a dN-SMRT primer toward the capture bead. The copy preserves the '
         'cell barcode and molecular UMI interval.'),
        ('wta_first_copy', 'Extend the first ISPCR copy',
         'The first copy makes a duplex with the Klenow strand and supplies both ISPCR sites.'),
        ('wta_product', 'Amplify the cDNA with ISPCR',
         'The same ISPCR oligo binds both ends of the WTA duplex; the identifier interval is carried along.'),
        ('xt_tagged', 'Tagment the selected amplified cDNA',
         'The representative barcode-end fragment keeps its bead handle, cell barcode and UMI.'),
        ('xt_indexed', 'Amplify with the P5-SMART and N7 primers',
         'INFERRED — the hybrid oligo adds P5 and the CR1P landing site at the barcode end; '
         'the N7 primer adds the i7 index and P7 at the tagmented end.'),
    ):
        state = graph.materials[key].state
        rows = state.rows() if hasattr(state, 'rows') else Scene.duplex(list(state.segments), label=state.name).rows()
        retained.react(title, rows, name=title, note=caption)
    return assemble_page(graph, (
        head('SPACECAT'), '<main class="wrap" data-protocol-complete="true"><h1>SPACECAT</h1>',
        info('SPACECAT photoactivates calcein NVOC in a chosen region of a live tissue slice, sorts the '
             'fluorescent cells and profiles them by Seq-Well. The cell barcode and UMI come from the '
             'Seq-Well bead; the dye records only the spatial selection. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — Nextera XT and the N7xx index primer are standard vendor chemistry. The '
             'printed custom Read 1 primer CR1P fixes the barcode end of the library, which the cited '
             'Seq-Well New-P5-SMART hybrid oligo supplies.'),
        AnnotationSlot.INTRO,
        '<h2>From the recovered Seq-Well bead to the transcript library</h2>',
        workflow_panel(retained),
        '<details><summary>Full tissue selection and Seq-Well preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('library', note=(
            'Read 1 uses the custom CR1P primer and reads the 12-base cell barcode then the 8-base '
            'UMI. Read 2 reads transcript sequence from the tagmented end. The 8-base i7 index '
            'demultiplexes the pooled arrays.'),
            caption='INFERRED — Seq-Well Nextera XT library and read directions'),
        '<details><summary>Matched mouse tumor-border archive</summary>',
        deposited_read_layouts(plan), '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '</main>',
    ))
