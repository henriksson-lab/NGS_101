"""RAISIN2020 plate route: native particle/RNA populations and actual PCR inputs."""
from chemdraw import Construct, MolecularState, Scene, Segment, complement_segments, oligo, revcomp
from protocol_model import role,molecule
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from assembly_geometry import pcr_product
from protocol_graph import DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, SequencingPlan, Terminal, Disposition
from tagmentation import compact_gapped_duplex, loaded_tn5_adapter
from types import SimpleNamespace
import seqprimers as sp
import nextera as nx
RAISIN_CST=(("CHAPS","0.49% w/v"),("NaCl","146 mM"),("CaCl2","1 mM"),("MgCl2","21 mM"),("Tris pH 8.0","10 mM"))
RAISIN_RT_PRIMER='AAGCAGTGGTATCAACGCAGAGTACT(30)VN'
RAISIN_RT_HANDLE=RAISIN_RT_PRIMER.removesuffix('T(30)VN')
RAISIN_LOCKED_TSO='AAGCAGTGGTATCAACGCAGAGTACrGrG+G'
TSO_HANDLE=RAISIN_LOCKED_TSO.removesuffix('rGrG+G')
RAISIN_PCR_PRIMER='AAGCAGTGGTATCAACGCAGAGT'
if not all(x.startswith(RAISIN_PCR_PRIMER) for x in (RAISIN_RT_HANDLE,TSO_HANDLE)):raise ValueError('Source SMART amplification primer must match both native handles')
TITLE='RAISIN RNA-seq — intact nuclei with ribosome-bound RNA'
NOTES='01_raisin_rna_seq.html'
SOURCE='Drokhlyansky et al., Cell2020, <a href="https://doi.org/10.1016/j.cell.2020.08.003">doi:10.1016/j.cell.2020.08.003</a>; PMC8358727 Methods1032–1076/KeyResources3032–3040; expressly inherited Shekhar2016 plateMethods290.'
SUMMARY = ("The selected plate library pools 384 indexed wells for NextSeq 500. "
           "Well identifiers are installed after the Nextera XT tagmentation of amplified SMART cDNA.")
CAVEAT = ("The selected workflow profiles endogenous RNA from a plate-sorted mammalian sample. "
          "The known Nextera XT stock windows support one compatible tagmented fragment. "
          "The actual custom barcode orders and the physical outer termini remain open.")
XT_ORDERS = "Illumina Adapter Sequences 1000000002694 v11 (2019), Nextera transposase adapters and PCR primers, pp. 3–4"
XT_PROCEDURE = "Illumina Nextera XT Sample Preparation Guide 15031942 Rev. C, Tagmentation and PCR Amplification"
RT_PREDECESSOR = (
    "Shekhar et al., Plate-based RNA-seq experiments, citing Picelli et al. 2014 "
    "(10.1038/nprot.2014.006), steps 8–11. RAISIN STAR Methods give the local Maxima and locked TSO."
)
SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["R2"])
READ_LENGTHS = None
SEQUENCING_INTRO = ("Plate libraries pool 384 uniquely barcoded wells for NextSeq 500 with "
                    "FC-404-2005, the 75-cycle high-output v2 reagent kit.")
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = (
    "Candidate Nextera read-primer sites come from the transferred stock arms. The study leaves "
    "the actual read-cycle allocation, custom adapter orders, and barcode positions open."
)
FINAL_CAPTION = "Candidate Nextera XT contact windows with unresolved custom outer library ends"
PCR_PRIMER_EXCEPTIONS = {
    "library_pcr": (
        "Drokhlyansky et al., STAR Methods (PMC8358727 lines 1067–1072), identify separately "
        "supplied custom barcode adapters and make their sequences available upon request. "
        "The named Nextera XT stock supplies compatible inner recognition sites only."
    ),
}


def rt_parts():return [Segment('SMART RT handle',RAISIN_RT_HANDLE),Segment('oligo(dT)30','T'*30),Segment('anchoredVN','VN',placeholder=True,length_bp=2)]
def cdna_parts(*,switched=True):
 p=[*rt_parts(),role('RNA-derived first-strand cDNA interval')]
 if switched:p += [role('template-switch junction; native terminal-C extent unassigned',inferred=True),Segment('copied locked TSO handle',revcomp(TSO_HANDLE),inferred=True)]
 return p

def cdna_scene(*,switched=True):
 sc=Scene();sc.strand('cDNA',cdna_parts(switched=switched),label='INFERRED — representative switched ssDNA' if switched else 'actual first-strand target',mod3='OH')
 if switched:sc.note('cDNA','Source locked3rG/rG/+G template is not covalently attached; copied handle is a derived representative, native terminal-C variation unassigned.')
 return sc

def same_tube_cdna(view, *, switched=False):
 sc=rna_scene()
 sc.note('nuclearRNA', 'Source RNA may remain in the RT preparation; pairing and recovery are unassigned.')
 sc.note('exteriorRNA', 'Only a poly(A)-bearing source RNA class is represented.')
 if switched:
  sc.strand('TSO companions',[role('Possible unused or copied-from TSO; recovery unassigned')])
 return MolecularState('Selected cDNA and companion material', (*view.rows(),*sc.rows()))


def particle_scene():
 sc=Scene()
 for k,label in (('nucleus','intact nucleus'),('ribosomes','nucleus-associated roughER/ribosome population'),('RNA','associated poly(A) RNA population')):sc.strand(k,[role(label)],label=label)
 return sc

def rna_scene():
 sc = Scene()
 sc.strand('nuclearRNA', [role('nuclear RNA templates')], label='Independent nuclear RNA population')
 sc.strand('exteriorRNA', [role('associated RNA transcript of unassigned extent'),
                           Segment('3′ terminal poly(A) motif', 'AAA', inferred=True)],
           label='INFERRED — representative associated poly(A) RNA; tail length unassigned')
 return sc

def _tag_arm(side, sequence):
    return [Segment(side + " recognition handle", sequence, side, inferred=True),
            Segment("mosaic end", nx.ME, "me", inferred=True)]


def _stock_adapters():
    stock = loaded_tn5_adapter(_tag_arm("s5", nx.S5), mosaic_end="mosaic end",
                               label="Nextera XT stock s5 transfer strand")
    stock.strand("s7 transfer", _tag_arm("s7", nx.S7), label="Nextera XT stock s7 transfer strand")
    stock.anneal("s7 partner", [Segment("mosaic complement", nx.ME_RC, "me")],
                 to="s7 transfer", pair=("mosaic complement", "mosaic end"), mod5="p")
    return stock


def _xt_fragment():
    """Represent one internal dual-arm cDNA fragment, with symbolic insert length."""
    interior = Segment("transcript cDNA interior", "X" * 24, placeholder=True,
                       note="Schematic width; insert length varies.")
    left = Segment("left stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    right = Segment("right stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    s5, s7 = _tag_arm("s5", nx.S5), _tag_arm("s7", nx.S7)
    gapped = Scene()
    gapped.strand("s5 strand", [*s5, left, interior], label="s5 transfer at the cDNA 5′ end")
    gapped.anneal("s7 strand", [*s7, *complement_segments([interior, right])], to="s5 strand",
                  pair=(interior.name + "'", interior.name), label="s7 transfer at the other cDNA 5′ end")
    for short, parent in (("left annealer", "s5 strand"), ("right annealer", "s7 strand")):
        gapped.anneal(short, [Segment("mosaic complement", nx.ME_RC, "me")],
                      to=parent, pair=("mosaic complement", "mosaic end"),
                      above=parent == "s7 strand")
    compact_gapped_duplex(gapped, top="s5 strand", bottom="s7 strand",
                         left_short="left annealer", right_short="right annealer",
                         gap_nt=nx.TAGMENTATION_GAP)
    filled = [*s5, left, interior, right, *complement_segments(s7)]
    return gapped, Scene.duplex(filled, label="Candidate gap-filled Nextera XT fragment"), filled


def oligos():return (oligo('Source SMART oligo-dT RT primer',rt_parts()),'5′-'+RAISIN_LOCKED_TSO+'-3′ — source locked SMART TSO; rG/rG/+G as printed',oligo('Source single SMART cDNA PCR species',[Segment('SMART PCR primer',RAISIN_PCR_PRIMER)]))

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 tissue=g.input('tissue','frozen tissue',MaterialKind.BIOLOGICAL,state=molecule('frozen tissue',(role('frozen tissue sample'),)),primary=True)
 cst=g.input('cst','CST extraction: '+', '.join(k+' '+v for k,v in RAISIN_CST),MaterialKind.CONDITION)
 particles=g.product('particles','RAISIN particles: intact nuclei plus associated ribosomes/RNA',MaterialKind.MOLECULAR,state=particle_scene())
 g.react('extract','Extract RAISIN particles using source CST',StepKind.EXTRACTION,((tissue,InputRole.TEMPLATE),(cst,InputRole.CONDITION)),(particles,))
 rule=g.input('sort_rule','Ruby-stained single RAISIN into each well;96well plate',MaterialKind.SELECTION)
 selected=g.product('single_raisin','one sorted RAISIN per well',MaterialKind.MOLECULAR,state=particles.state)
 other=g.product('other_particles','particles outside selected single-RAISIN well',MaterialKind.MOLECULAR)
 g.react('sort','Sort one RAISIN per source well',StepKind.SAMPLING,((particles,InputRole.TEMPLATE),(rule,InputRole.SELECTION)),(selected,other),changes_molecule=False);g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Not selected into this well; collection/disposal of other particles is unassigned.'))
 lysis=g.input('lysis','5µLTCL+1%βME;centrifuge800g3min,freeze−80°C',MaterialKind.CONDITION)
 lysate=g.product('lysate','lysed nuclear and associated RNA populations',MaterialKind.MOLECULAR,state=rna_scene())
 g.react('lyse','Lyse the sorted particle before RNA purification',StepKind.EXTRACTION,((selected,InputRole.TEMPLATE),(lysis,InputRole.CONDITION)),(lysate,))
 beads=g.input('rnaclean','RNACleanXP; inherited Shekhar plate route2.2×,no final elution',MaterialKind.SELECTION)
 rna=g.product('purified_rna','bead-purified RNA; intact particle no longer the RT substrate',MaterialKind.MOLECULAR,state=rna_scene())
 washes=g.product('rnaclean_washes','excluded lysate/supernatant and bead washes',MaterialKind.WASTE)
 g.react('rna_cleanup','Purify RNA from lysed RAISIN wells',StepKind.CLEANUP,((lysate,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(rna,washes));g.discard(washes,'Source bead/supernatant removal, not retention of intact nuclei as RT substrate.')
 primer=g.input('rt_primer','source SMART anchored oligo-dT',MaterialKind.OLIGO,state=Construct(rt_parts(),name='source RT primer'))
 rt=g.input('reverse_transcriptase','MaximaHMinus EP0753; selected source replacement',MaterialKind.CATALYST)
 tso=g.input('locked_tso','Source locked SMART TSO with the printed rGrG+G 3′ end',
             MaterialKind.OLIGO,state=RAISIN_LOCKED_TSO,source=RT_PREDECESSOR)
 available_tso=g.product('rt_tso','Locked TSO already present in the reverse-transcription mixture',
                         MaterialKind.OLIGO,state=tso.state,source=RT_PREDECESSOR)
 first=g.product('first_strand','first-strand RAISIN cDNA target in the RT mixture',
                 MaterialKind.MOLECULAR,state=same_tube_cdna(cdna_scene(switched=False)))
 g.react('reverse_transcribe','Oligo-dT reverse-transcribe purified RNA',StepKind.REVERSE_TRANSCRIPTION,
         ((rna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
          (tso, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
         (first, available_tso), source=RT_PREDECESSOR)
 native=Construct(cdna_parts(),name='Representative switched RAISIN cDNA')
 switched=g.product('switched','representative template-switched ssDNA target',
                    MaterialKind.MOLECULAR,state=same_tube_cdna(cdna_scene(),switched=True),chemical_state=native,
                    inferred=True)
 g.react('template_switch','INFERRED — template-switch copy within same RT incubation',
         StepKind.TEMPLATE_SWITCHING, ((first, InputRole.TEMPLATE), (available_tso, InputRole.STRUCTURAL),
                                       (rt, InputRole.CATALYST)), (switched,), source=RT_PREDECESSOR)
 body=Construct([Segment('SMART PCR primer',RAISIN_PCR_PRIMER)],name='Source SMART PCR primer')
 stock=g.input('preamp_primer','Single source SMART cDNA PCR primer stock',MaterialKind.OLIGO,state=body)
 kapa=g.input('preamp_polymerase','KAPA HiFi HotStart ReadyMix; source 21-cycle program',MaterialKind.CATALYST)
 first_copy=PrimerExtension(switched.chemical_state,body,len(RAISIN_PCR_PRIMER),
     'The primer first binds the copied TSO site on the native switched single strand.',
     template_mod3='OH')
 second=first_copy.product('First complementary SMART copy')
 paired_view=Scene.duplex(list(native),label='Paired intermediate within SMART amplification',
                          unpaired=tuple(s.name+"'" for s in native if s.is_role_token()))
 paired=g.product('paired_preamp','Representative paired intermediate',MaterialKind.MOLECULAR,
                  state=same_tube_cdna(paired_view,switched=True),chemical_state=second,inferred=True)
 g.react('preamp_first_copy','INFERRED representative first copy within the source PCR',
         StepKind.EXTENSION,((switched,InputRole.TEMPLATE),(stock,InputRole.STRUCTURAL),
         (kapa,InputRole.CATALYST)),(paired,),geometry=first_copy)
 geometry=PCRGeometry.symmetric(paired.chemical_state,
     PCRPrimer('Source SMART PCR primer',RAISIN_PCR_PRIMER,anneal_nt=len(RAISIN_PCR_PRIMER)),
     statement='Both opposing copied handles support the single reported SMART primer; '
               'the terminal-C register and transcript remain symbolic.')
 con=pcr_product(geometry,body,body,name='Representative amplified full-length SMART cDNA',
                 whole_placeholders=True)
 ampstate=Scene.duplex(list(con),unpaired=tuple(s.name+"'" for s in con if s.is_role_token()))
 amplified=g.product('amplified','21-cycle amplified duplex cDNA',MaterialKind.MOLECULAR,
                     state=ampstate,chemical_state=con,inferred=True)
 g.react('preamp','Amplify the paired cDNA within the source 21-cycle program',StepKind.PCR,
         ((paired,InputRole.TEMPLATE),(stock,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),
         (amplified,),geometry=geometry)
 clean = amplified
 for number, suffix in ((1, ''), (2, '_2')):
  beads = g.input('ampure' + suffix, f'AMPure XP beads for cleanup {number}', MaterialKind.SELECTION)
  recovered = g.product('purified_cdna' + suffix, f'cDNA recovered after cleanup {number}',
                        MaterialKind.MOLECULAR, state=clean.state,
                        chemical_state=clean.chemical_state, inferred=True)
  waste = g.product('cdna_wash' + suffix, f'Excluded fractions from cleanup {number}', MaterialKind.WASTE)
  step_id = 'cdna_cleanup' + suffix
  g.react(step_id, f'Recover amplified cDNA on AMPure XP beads ({number} of 2)',
          StepKind.CLEANUP, ((clean, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
          (recovered, waste), changes_molecule=False)
  g.discard(waste, 'Physically excluded supernatant and washes.')
  g.declare_reviewed_scope((beads.id, step_id), SOURCE)
  clean = recovered
 stock=g.input('xt_tagment_stock','Nextera XT loaded reagent (FC-131-1096)',MaterialKind.MOLECULAR)
 xt=g.product("transposome","Compatible transferred strands from the named Nextera XT stock",
              MaterialKind.ADAPTER, state=_stock_adapters(), inferred=True, source=XT_ORDERS)
 tn5=g.product('tn5','Catalytic contribution of the same Nextera XT reagent',MaterialKind.CATALYST)
 g.react('xt_tagment_roles','Identify adapter and catalyst roles of the Nextera XT reagent',
         StepKind.GENERIC,((stock,InputRole.TEMPLATE),),(xt,tn5),changes_molecule=False)
 gapped, filled, filled_parts = _xt_fragment()
 tagged = g.product("tagged", "Representative s5/s7-tagged cDNA", MaterialKind.MOLECULAR,
                    state=gapped, inferred=True, source=XT_ORDERS)
 final_library = Construct([
     role("Custom outer 5′ end; sequence and index register open"),
     *filled_parts,
     role("Custom outer 3′ end; sequence and index register open"),
 ], name="Plate RAISIN library with resolved inner Nextera XT windows")
 nonamp=g.product('nonamplifying','candidate same-end/non-library tagged molecules',MaterialKind.MOLECULAR)
 g.react("tagment","Tagment amplified cDNA with the loaded Nextera XT stock",StepKind.TAGMENTATION,
         ((clean, InputRole.TEMPLATE),(xt, InputRole.STRUCTURAL),(tn5, InputRole.CATALYST)),
         (tagged, nonamp), source=XT_ORDERS,
         reason="The representative selected class inherits compatible s5 and s7 arms, while other tagged classes remain in the tube.")
 neutral_source = "Drokhlyansky et al. plate library Methods; cited Shekhar 2016 plate library quarter-volume Nextera XT; 15031942 Rev C reference"
 nt=g.input('xt_neutralization','Nextera XT NT neutralization condition',MaterialKind.CONDITION,
            source=neutral_source,inferred=True)
 neutralized=g.product('neutralized_tagged','Conditionally neutralized tagged cDNA reaction',
                       MaterialKind.MOLECULAR,state=tagged.state,inferred=True)
 g.react('neutralize_xt','INFERRED — neutralize the tagged cDNA in the same well',
         StepKind.QUENCHING,((tagged,InputRole.TEMPLATE),(nonamp,InputRole.TEMPLATE),
                             (nt,InputRole.CONDITION)),(neutralized,),
         changes_molecule=False,source=neutral_source)
 g.declare_reviewed_scope((nt.id,'neutralize_xt'),neutral_source)
 lf=g.input("library_forward", "Custom XT forward indexing adapter; complete order open", MaterialKind.OLIGO)
 lr=g.input("library_reverse", "Custom XT opposing indexing adapter; complete order open", MaterialKind.OLIGO)
 library_mix_source = ("Drokhlyansky et al., plate library preparation; Shekhar et al., "
                       "Single-cell library preparation; Illumina Nextera XT 15031942 Rev C, PCR Amplification")
 pol = g.input('library_polymerase', 'Nextera PCR Master Mix (NPM) for inherited quarter-volume PCR',
               MaterialKind.CATALYST, source=library_mix_source)
 ready = g.product("gap_filled", "Candidate cDNA ends filled in the first PCR extension",
                   MaterialKind.MOLECULAR, state=filled, inferred=True)
 carried = []
 for reagent in (lf, lr, pol):
  carried.append(g.product(reagent.id + "_carried", reagent.label + " in the same PCR tube",
                           reagent.kind, source=library_mix_source))
 g.react("fill_gaps", "INFERRED — fill the two recessed 3′ ends before cycling",
         StepKind.EXTENSION, ((neutralized, InputRole.TEMPLATE), (pol, InputRole.CATALYST),
                              (lf, InputRole.STRUCTURAL), (lr, InputRole.STRUCTURAL)),
         (ready, *carried), source=XT_PROCEDURE)
 g.declare_reviewed_scope(("fill_gaps", ready.id), library_mix_source)
 well=g.product('indexed_well','Indexed library from one RAISIN or nucleus well',
                MaterialKind.LIBRARY,state=final_library,inferred=True)
 residual=g.product('pcr_residual','Other material outside the tracked indexed-library class',
                    MaterialKind.MOLECULAR)
 g.react('library_pcr','Index-amplify actual tagged cDNA targets',StepKind.PCR,
         ((ready, InputRole.TEMPLATE), (carried[0], InputRole.STRUCTURAL),
          (carried[1], InputRole.STRUCTURAL), (carried[2], InputRole.CATALYST)),
         (well,residual), geometry=PCRGeometry.unavailable(
          ready.state, reason="The compatible stock windows remain in this reference library. "
                              "The actual custom primer contacts, orders and barcode register remain open."),
         source=SOURCE)
 g.annotate(DetailView("library_pcr", "Compatible Nextera XT internal windows",
                       "The reference preserves both transposase arms. The customized oligos may supply "
                       "additional sequence outside those windows.", state=final_library))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,
                          'Fate of material outside the indexed library class is unassigned.'))
 acquisition_source = "Drokhlyansky et al., plate-based RAISIN RNA-seq, PMC8358727 JATS lines 1067–1072."
 other=g.input('other_indexed_wells',
               'Independent indexed libraries from the other 383 wells; each carries its own barcode',
               MaterialKind.LIBRARY, source=acquisition_source)
 lib=g.product('library','Pool of uniquely barcoded RAISIN or nucleus libraries from 384 wells',
               MaterialKind.LIBRARY,state=well.state)
 g.react('pool_wells','Combine uniquely barcoded libraries from 384 wells',StepKind.POOL,
         ((well,InputRole.TEMPLATE),(other,InputRole.TEMPLATE)),(lib,),
         changes_molecule=False,source=acquisition_source)
 run = g.input('plate_nextseq', 'Illumina NextSeq 500, reagent kit FC-404-2005',
               MaterialKind.CONDITION, source=acquisition_source)
 submitted = g.product('submitted_pool', 'Plate RAISIN library pool submitted for sequencing',
                       MaterialKind.LIBRARY,state=lib.state)
 g.react('submit_pool', 'Submit the pooled 384-well library to the NextSeq 500',
         StepKind.GENERIC,((lib,InputRole.TEMPLATE),(run,InputRole.CONDITION)),
         (submitted,), changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((run.id, 'submit_pool', submitted.id), acquisition_source)
 g.sequence(submitted, SequencingPlan(
     library=final_library, primers=SEQ_PRIMERS, acquisition="unspecified",
     limitation=SEQUENCING_ENDING + " " + SEQUENCING_UNAVAILABLE,
 ))
 g.declare_reviewed_scope(('tissue','cst','extract','sort_rule','sort','lysis','lyse','rnaclean','rna_cleanup','rt_primer','reverse_transcriptase','reverse_transcribe','locked_tso','template_switch','preamp_primer','preamp_polymerase','preamp_first_copy','preamp','xt_tagment_stock','xt_tagment_roles','transposome','tn5','tagment','library_forward','library_reverse','library_polymerase','library_pcr','other_indexed_wells','pool_wells','library'),SOURCE)
 return g.require_publishable()
SPEC=SimpleNamespace(**{k:v for k,v in globals().copy().items() if k.isupper()},oligos=oligos,protocol_graph=protocol_graph)
