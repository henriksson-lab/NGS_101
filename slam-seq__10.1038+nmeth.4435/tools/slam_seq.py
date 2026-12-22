"""Herzog et al. 2017; source-owned metabolic conversion and QuantSeq boundary."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from base_conversion import BasePath
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
from protocol_model import role
from pcr import PCRGeometry
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
import seqprimers as sp
def slam_path(*, labelled: bool) -> BasePath:
    """SLAM readout path: terminal C/T is RNA-sense sequencing, not first-strand cDNA G/A."""
    return BasePath(("s4U", "IAA-s4U", "C")) if labelled else BasePath(("U", "T"))


TITLE='SLAM-seq — thiol-linked metabolic RNA sequencing'
NOTES='01_slam-seq.html'
SOURCE='Defining source: <a href="https://doi.org/10.1038/nmeth.4435">Herzog et al., Nature Methods (2017)</a>, published Online Methods.'
KIT_GUIDE='https://www.lexogen.com/wp-content/uploads/2017/02/015UG009V0220_QuantSeq-Illumina.pdf'
KIT_SOURCE = "Lexogen QuantSeq 015UG009V0220, §5.1–5.2 and Appendix I p. 29"
CAVEAT = (f'<a href="{KIT_GUIDE}">Lexogen’s 2017 guide</a> prints the complete finished '
          'catalog 015 FWD library with six-base i7. The displayed ends follow that '
          'compatible configuration. The actual study kit revision, primer stocks, '
          'index member and use of the optional i5 add-on remain open.')
ALKYLATION={'IAA_mM':10,'DMSO_percent':50,'phosphate_mM':50,'pH':8,'temperature_C':50,'minutes':15}
P5_ARM = (
    Segment("P5 extension", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
    Segment("Read 1 priming site", il.TRUSEQ_READ1, "r1", inferred=True),
)
P7_ARM = (
    Segment("Read 2 arm copy", revcomp(il.TRUSEQ_READ2), "r2", inferred=True),
    Segment("i7", "N" * 6, "cbc", inferred=True, feature=feature(
        "slam.quantseq.i7", "sample_index", "whitelist", whitelist=KIT_SOURCE)),
    Segment("P7 copy", revcomp(il.P7), "p7", inferred=True),
)
READ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])
FINAL_CAPTION = "Inferred QuantSeq FWD library ends · catalog 015 i7 reference"
PCR_PRIMER_EXCEPTIONS = {
    "index_library": "Lexogen 015UG009V0220 §5.2 identifies the PCR mix and the separate i7 "
                     "primer. Appendix I prints both product arms and sequencing primers. "
                     "The exact ordered PCR substrates and their contacts on the two "
                     "partial pre-PCR handles remain unassigned.",
}


def mixture(label):
 sc = Scene()
 sc.strand('labelled', [role(label)], label='RNA carrying pulse-incorporated 4sU')
 sc.note('labelled', 'Transcription can begin before the pulse. Only the incorporated positions mark pulse synthesis.')
 sc.strand('other', [role('RNA without pulse-incorporated label')], label='RNA without pulse label')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cells=g.input('cells','mESC population',MaterialKind.BIOLOGICAL,primary=True)
 s4u=g.input('s4u','100 µM s4U in medium; exchange every 3 h during pulse',MaterialKind.CONDITION)
 pulse=g.product('pulse','cells containing labelled and unlabelled RNA',MaterialKind.BIOLOGICAL,state=mixture('new RNA with stochastic s4U incorporation'))
 rnap=g.input('rnap','cellular RNA polymerase',MaterialKind.CATALYST)
 g.react('pulse_label','Metabolic pulse; selected duration is experiment-specific',StepKind.TRANSCRIPTION,((cells,InputRole.TEMPLATE),(s4u,InputRole.CONDITION),(rnap,InputRole.CATALYST)),(pulse,))
 trizol=g.input('trizol','TRIzol extraction reagent',MaterialKind.CONDITION)
 extracted=g.product('trizol_rna_fraction','TRIzol-extracted RNA fraction before precipitation',
                     MaterialKind.MOLECULAR,state=mixture('s4U-bearing RNA'))
 extraction_waste=g.product('trizol_waste','Material excluded by TRIzol extraction',MaterialKind.WASTE)
 g.react('isolate_rna','Extract RNA from the harvested cells with TRIzol',StepKind.EXTRACTION,
         ((pulse,InputRole.TEMPLATE),(trizol,InputRole.CONDITION)),(extracted,extraction_waste))
 g.discard(extraction_waste,'Excluded during TRIzol extraction; composition unassigned.')
 isopropanol=g.input('rna_precipitation_conditions','Isopropanol with 0.1 mM DTT',
                     MaterialKind.CONDITION)
 pellet=g.product('rna_pellet','Precipitated total RNA',MaterialKind.MOLECULAR,state=extracted.state)
 supernatant=g.product('rna_precipitation_waste','Isopropanol precipitation supernatant',
                       MaterialKind.WASTE)
 g.react('precipitate_extracted_rna','Precipitate extracted RNA with isopropanol',
         StepKind.CLEANUP,((extracted,InputRole.TEMPLATE),(isopropanol,InputRole.CONDITION)),
         (pellet,supernatant),changes_molecule=False)
 g.discard(supernatant,'Excluded during recovery of the RNA pellet; composition unassigned.')
 resuspension=g.input('rna_resuspension_solution','1 mM DTT resuspension solution',MaterialKind.CONDITION)
 total=g.product('total_rna','total RNA resuspended in 1 mM DTT',MaterialKind.MOLECULAR,state=pellet.state)
 g.react('resuspend_extracted_rna','Resuspend the RNA pellet in 1 mM DTT',StepKind.GENERIC,
         ((pellet,InputRole.TEMPLATE),(resuspension,InputRole.CONDITION)),(total,),
         changes_molecule=False)
 g.declare_reviewed_scope(('rna_precipitation_conditions','precipitate_extracted_rna',
                           'rna_resuspension_solution','resuspend_extracted_rna'),
                          'Published Online Methods, SLAM-seq in mESCs (PMC5712218 JATS line 134).')
 iaa=g.input('iaa','10 mM IAA, 50% DMSO, 50 mM sodium phosphate pH8',MaterialKind.CONDITION)
 alk=g.product('alkylated','IAA-reacted total RNA',MaterialKind.MOLECULAR,state=mixture('RNA bearing carboxyamidomethyl-s4U; conversion yield unassigned'))
 g.react('alkylate','Attach the carboxyamidomethyl group to incorporated 4sU',StepKind.CHEMICAL_CONVERSION,((total,InputRole.TEMPLATE),(iaa,InputRole.CONDITION)),(alk,))
 dtt=g.input('dtt','excess DTT',MaterialKind.CONDITION)
 quenched=g.product('quenched','quenched total RNA reaction',MaterialKind.MOLECULAR,state=alk.state)
 g.react('quench','Quench excess IAA with DTT',StepKind.QUENCHING,((alk,InputRole.TEMPLATE),(dtt,InputRole.CONDITION)),(quenched,))
 ethanol=g.input('ethanol','ethanol precipitation reagents',MaterialKind.CONDITION)
 recovered=g.product('recovered','precipitated total RNA for QuantSeq',MaterialKind.MOLECULAR,state=alk.state)
 waste=g.product('precipitate_waste','ethanol precipitation supernatant; molecular composition unassigned',MaterialKind.WASTE)
 g.react('precipitate','Ethanol precipitate RNA after alkylation',StepKind.CLEANUP,((quenched,InputRole.TEMPLATE),(ethanol,InputRole.CONDITION)),(recovered,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 cdna_sc=Scene()
 tail=Segment('window into RNA poly(A)', 'AAAAAA', inferred=True)
 primer=Segment('window into primer oligo(dT)', 'TTTTTT', inferred=True)
 cdna_sc.strand('RNA', [Segment('alkylated RNA transcript body', 'XXX', placeholder=True), tail], label='RNA template')
 cdna_sc.anneal('cDNA', [role('partial Read 2 handle from the oligo(dT) primer'), primer,
                         Segment('first-strand cDNA', 'xxx', placeholder=True)],
                to='RNA', pair=(primer.name, tail.name), label='First-strand cDNA; G may be incorporated opposite IAA-s4U')
 cdna=g.product('cdna','first-strand RNA/cDNA reaction',MaterialKind.MOLECULAR,state=cdna_sc)
 rtp=g.input('rt_primer','QuantSeq oligo(dT) RT primer bearing a partial Read 2 handle',MaterialKind.OLIGO)
 rtenz=g.input('rt_enzyme','QuantSeq RT enzyme',MaterialKind.CATALYST)
 g.react('reverse_transcribe','QuantSeq oligo(dT) reverse transcription',StepKind.REVERSE_TRANSCRIPTION,((recovered,InputRole.TEMPLATE),(rtp,InputRole.STRUCTURAL),(rtenz,InputRole.CATALYST)),(cdna,))
 # The authors' protocol identifies FWD catalog 015. The period guide supplies
 # operation order, while exact study stock, end chemistry and individual sites stay open.
 reagent_source = KIT_SOURCE
 removal = g.input('rna_removal', 'QuantSeq RNA-removal reagent supply', MaterialKind.CONDITION)
 first_strand_state = Scene()
 first_strand_state.strand(
     'first cDNA', cdna.state.strands['cDNA'].segs,
     label='Same first cDNA after RNA removal')
 first_strand_state.strand(
     'RNA products', [role('independent degraded RNA products; lengths and recovery unassigned')],
     label='Separate RNA degradation products')
 first_strand = g.product('first_strand', 'First-strand cDNA and RNA removal products',
                          MaterialKind.MOLECULAR, state=first_strand_state)
 g.react('remove_template_rna', 'Remove the RNA template after first-strand synthesis',
         StepKind.CHEMICAL_CONVERSION, ((cdna,InputRole.TEMPLATE),(removal,InputRole.CONDITION)),
         (first_strand,), source=reagent_source)
 second_primer = g.input('random_second_strand_primer', 'FWD random primer bearing a Read 1 handle',
                         MaterialKind.OLIGO)
 second_polymerase = g.input('second_strand_polymerase', 'QuantSeq second-strand enzyme stock',
                             MaterialKind.CATALYST)
 handle, oligo_dt, copied_body = first_strand.state.strands['first cDNA'].segs
 second_end = role('copy of the partial Read 1 handle from the random primer')
 paired_interior = Scene.duplex(
     [handle, oligo_dt, copied_body, second_end],
     unpaired=tuple(part.name + "'" for part in (handle, second_end)),
     label='Partial QuantSeq FWD duplex with opposite primer-derived handles',
 )
 paired_interior.note('top', 'The representative fully copied window includes the retained '
                      'RT-primer dT interval. Exact adaptor footprints and random-priming register remain open.')
 duplex = g.product('second_strand_duplex', 'Double-stranded cDNA with primer-derived handle regions',
                     MaterialKind.MOLECULAR, state=paired_interior, inferred=True)
 g.react('make_second_strand', 'Make the second cDNA strand from the FWD random primer',
         StepKind.EXTENSION, ((first_strand,InputRole.TEMPLATE),
                              (second_primer,InputRole.STRUCTURAL),(second_polymerase,InputRole.CATALYST)),
         (duplex,), source=reagent_source)

 def recover_beads(key, label, material, *, name, kind=MaterialKind.MOLECULAR):
  beads = g.input(key + '_beads', 'QuantSeq magnetic bead purification', MaterialKind.SELECTION)
  kept = g.product(name, label, kind, state=material.state, chemical_state=material.chemical_state, inferred=material.inferred)
  waste = g.product(key + '_waste', 'Separated magnetic bead purification fractions', MaterialKind.WASTE)
  g.react(key, label, StepKind.CLEANUP, ((material,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
          (kept,waste), source=reagent_source)
  g.discard(waste, 'Outside the recovered library preparation.')
  return kept

 captured = recover_beads('purify_second_strand', 'Retain the double-stranded cDNA on beads',
                          duplex, name='purified_duplex')
 elution_source = 'Lexogen QuantSeq 015UG009V0220, steps 24–25'
 eb = g.input('cdna_elution_buffer','QuantSeq magnetic-bead Elution Buffer',
              MaterialKind.CONDITION,inferred=True,source=elution_source)
 purified = g.product('pcr_eluate','Recovered double-stranded cDNA in the kit-family reference',
                      MaterialKind.MOLECULAR,state=captured.state,inferred=True)
 g.react('elute_second_strand','INFERRED — recover the cDNA eluate for library PCR',
         StepKind.EXTRACTION,((captured,InputRole.TEMPLATE),(eb,InputRole.CONDITION)),
         (purified,),changes_molecule=False,source=elution_source,
         reason='The period guide transfers cleared cDNA eluate to endpoint PCR. '
                'The study kit subrevision and actual elution volume remain unassigned.')
 g.declare_reviewed_scope((eb.id,'elute_second_strand'),elution_source)
 pcr_source = KIT_SOURCE
 pcr_stock = g.input('library_pcr_stock', 'QuantSeq PCR Mix tube', MaterialKind.MOLECULAR,
                     inferred=True, source=pcr_source)
 e3_stock = g.input('library_e3_stock', 'QuantSeq Enzyme Mix 3 tube', MaterialKind.MOLECULAR,
                    inferred=True, source=pcr_source)
 premix = g.product('library_pcr_premix', 'Prepared QuantSeq PCR/E3 premix',
                    MaterialKind.MOLECULAR, inferred=True)
 g.react('prepare_library_pcr_mix', 'INFERRED — combine PCR Mix and Enzyme Mix 3',
         StepKind.GENERIC, ((pcr_stock,InputRole.TEMPLATE),(e3_stock,InputRole.STRUCTURAL)),
         (premix,), changes_molecule=False, source=pcr_source)
 forward = g.product('library_forward', 'Forward amplification role in the reference preparation',
                     MaterialKind.OLIGO, inferred=True)
 pcr_enzyme = g.product('library_pcr_enzyme', 'Polymerase in the prepared QuantSeq mix',
                        MaterialKind.CATALYST, inferred=True)
 components = g.product('library_pcr_components', 'Other co-present premix components',
                        MaterialKind.MOLECULAR, inferred=True)
 g.react('library_pcr_mix_inventory', 'INFERRED — identify PCR premix contributions',
         StepKind.GENERIC, ((premix,InputRole.TEMPLATE),), (forward,pcr_enzyme,components),
         changes_molecule=False, source=pcr_source)
 reverse = g.input('library_reverse', 'Separately dispensed QuantSeq i7-indexing primer',
                   MaterialKind.OLIGO, inferred=True, source=pcr_source)
 _, copied_dt, copied_insert, _ = purified.state.strands['top'].segs
 sense_insert = complement_segments((copied_dt, copied_insert), suffix=' sense copy')
 amplified_state = Construct(
     (*P5_ARM, *sense_insert, *P7_ARM), name="FWD QuantSeq library, Appendix I i7 example",
 )
 amplified = g.product('amplified_library', 'Indexed QuantSeq PCR products', MaterialKind.MOLECULAR,
                        state=amplified_state, chemical_state=amplified_state, inferred=True)
 g.react('index_library', 'Amplify the cDNA library and add the i7 index',
         StepKind.PCR, ((purified,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                        (reverse,InputRole.STRUCTURAL),(pcr_enzyme,InputRole.CATALYST),
                        (components,InputRole.STRUCTURAL)),
         (amplified,), geometry=PCRGeometry.unavailable(
             purified.state, reason=PCR_PRIMER_EXCEPTIONS["index_library"]),
         source=pcr_source)
 g.declare_reviewed_scope(('library_pcr_stock','library_e3_stock','prepare_library_pcr_mix',
                           'library_pcr_mix_inventory'), pcr_source)
 library = recover_beads('purify_library', 'Purify indexed QuantSeq PCR products',
                         amplified, name='library', kind=MaterialKind.LIBRARY)
 g.declare_reviewed_scope((
     'rna_removal', 'remove_template_rna', 'random_second_strand_primer', 'second_strand_polymerase',
     'make_second_strand', 'purify_second_strand_beads', 'purify_second_strand',
     'library_forward', 'library_reverse', 'library_pcr_enzyme', 'index_library',
     'purify_library_beads', 'purify_library', 'library',
 ), reagent_source)
 g.sequence(library, SequencingPlan(
     library=library.chemical_state, primers=READ_PRIMERS, acquired_roles=("Read 1",),
     unassigned_roles=("Index 1 (i7)",), read_uses={"Read 1": "include"},
     limitation="Appendix I supplies Read 1 and candidate i7 contacts. The study reports "
                "barcode demultiplexing. The exact index recipe and physical primer stocks remain open.",
 ))
 g.declare_reviewed_scope(('rnap','rt_primer','rt_enzyme','cells','s4u','pulse_label','pulse','trizol','isolate_rna','total_rna','iaa','alkylate','alkylated','dtt','quench','quenched','ethanol','precipitate','recovered','reverse_transcribe','cdna'),SOURCE)
 return g.require_publishable()
