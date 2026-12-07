"""Source-owned original TUC-seq model (Riml et al. 2017, Angewandte SI)."""
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from pcr import PCRGeometry
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role
import seqprimers as sp

TITLE='TUC-seq — original thiouridine-to-cytidine conversion'
NOTES='01_tuc_seq.html'
SOURCE='<a href="https://doi.org/10.1002/anie.201707465">Riml et al., Angewandte Chemie International Edition (2017)</a> and its Supporting Information (anie201707465-sup-0001). Later TUC-seq DUAL and protocol chapters are version-scoped comparisons.'
SUMMARY = ("The readout counts U-to-C changes in gene-specific amplicons. Analysis uses both "
           "sample barcode windows but their read assignments and the provider's primer "
           "geometry remain open. The recovered input RNA already carries cytidine "
           "formed from pulse-incorporated 4sU. The full preparation shows that recoding; "
           "gene-specific PCR introduces the assay barcodes later.")
SI='Riml et al. 2017 Supporting Information (anie201707465-sup-0001)'
CAVEAT=('Sources: the 2017 Supporting Information (metabolic labelling, RNA isolation, tRNA and amplicon methods, Supporting Fig. 1 and Table 4) and the PubMed abstract. The main article, whose Experimental Section the SI cites for the 4sU-to-C conversion, has not been read. '
        'Conversion conditions are therefore partial: Supporting Fig. 1 gives OsO4 450 µM in 180 mM ammonium chloride for synthetic oligoribonucleotides, and the amplicon section gives 3 h at room temperature for cellular RNA; pH, the cellular-RNA OsO4 concentration and the post-conversion purification are unassigned. '
        'The barcode overhangs on the gene-specific PCR primers are not printed, and library preparation and Illumina HiSeq sequencing were a GATC Biotech service with no adapter, index or read-length details; that step is a warned boundary. '
        'Published cross-reference discrepancy: the SI amplicon section (page 15) says the primer sequences "are listed in Supporting Table S1", but Supporting Table 1 lists T-to-C mutation frequencies and the amplicon primers are printed in Supporting Table 4 ("Amplicon Sequencing"). The model uses the Table 4 primers. '
        'The tRNA-Val stem-loop RT-PCR branch ends in cloning and Sanger sequencing of 40 clones and is not drawn. '
        'The eGFP panel shows the primer-derived regions in a representative PCR duplex. Its interior and both sample-barcode sequences remain open. '
        'INFERRED — RNA classes distinguished by pulse-label incorporation and a possible unconverted labelled class express population possibilities, not physical fractions or quantitative conversion yields.')
RECODING_SOURCE=(SI + ': Supporting Fig. 1 legend (OsO4 450 µM in 180 mM ammonium chloride, synthetic 17- and 42-nt 4sU RNAs) and the amplicon-sequencing section ("treated with OsO4 as described above for 3 h at room temperature"); the SI defers the conversion protocol to the unread main-text Experimental Section.')
AMPLICON_PRIMERS=(
    ('CcnA2', 'CCAGAAGTAGCAGAGTTTGT', 'TTGAGGAGAGAAACACCATG'),
    ('CcnB1', 'ACATCGAAGCATGCTAAGAT', 'CTATGCAGCAGATTCTCCAT'),
    ('CcnD1', 'GAGGGCAGTTTTCTAATGGA', 'ATCAAGGGGAGATTGCATTT'),
    ('CcnE1', 'CTGATGAAGATGCACACAAC', 'CTTTTGTTGTTGTGGGAGTC'),
    ('p21/Cdkn1A', 'CTTGAGTGGGGTTATCTCTG', 'ATATTCAGCATTGTGGGAGG'),
    ('eGFP', 'CCATCTTCTTCAAGGACGAC', 'TACTTGTACAGCTCGTCCAT'),
    ('PCNA', 'ACCAAACCAGGAGAAAGTTT', 'TCCTTCTTCATCCTCGATCT'),
)
FINAL_LIBRARY=Construct((role('GATC Biotech left adapter end; unassigned'),role('forward sample barcode overhang (not printed)'),
                         role('gene-specific amplicon with U-to-C readout'),role('reverse sample barcode overhang (not printed)'),
                         role('GATC Biotech right adapter end; unassigned')),
                        name='original TUC-seq barcoded amplicon library (service library preparation unassigned)')
FINAL_CAPTION='Barcoded gene-specific amplicons as far as the SI describes them. The barcode overhangs, the service-provider library adapters, indices and loaded run primers are not printed.'
SEQ_PRIMERS=()
SEQUENCING_ENDING='SI: reads were demultiplexed by sample-specific forward and reverse barcodes (flexbar), aligned to amplicon references (bowtie2) and U-to-C positions called within 146 bases of the amplicon ends. Illumina HiSeq (GATC Biotech); read length not stated.'
SEQUENCING_UNAVAILABLE='The service-provider library architecture and the acquired read layout are not printed in the SI; the barcode overhang sequences are also not printed.'
READ_SPECS = (sp.read_spec(
    "Sequencing output", None,
    "Barcoded gene-specific amplicons for U-to-C analysis; read roles and start sites unassigned",
    "undetermined"),)


def oligos():
    for gene, fw, rv in AMPLICON_PRIMERS:
        yield oligo(f'{gene}_fw (Supporting Table 4; barcode overhang not printed)', [Segment('gene-specific', fw)])
        yield oligo(f'{gene}_rv (Supporting Table 4; barcode overhang not printed)', [Segment('gene-specific', rv)])


def rna_pool(converted=False):
    sc=Scene()
    sc.strand('old',[role('RNA without a pulse-installed label')],label='RNA without a pulse-installed label')
    mark=Segment('native cytidine formed from 4sU','C','r1') if converted else Segment('pulse-labelled 4sU','4sU',placeholder=True,length_bp=1)
    sc.strand('new',[role('RNA flank before the marked site; synthesis time unassigned'),mark,role('RNA continuation after the marked site; synthesis time unassigned')],
        label='RNA with a representative pulse-derived converted site' if converted else 'RNA with a representative pulse-incorporated 4sU site')
    sc.note('new','Representative site only; conversion completeness and fraction sizes are not asserted.')
    if converted:
        sc.strand('possible_unconverted',[role('possible pulse-labelled RNA with unconverted 4sU',inferred=True)],label='INFERRED — possible unconverted labelled RNA')
    return sc

def _primer_set(direction):
    col = 1 if direction == 'fw' else 2
    return [Construct([role(f'{"forward" if direction == "fw" else "reverse"} sample barcode overhang (not printed)'),
                       Segment(f'{row[0]}_{direction}', row[col])], name=f'{row[0]}_{direction}')
            for row in AMPLICON_PRIMERS]


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SI)
    cells=graph.input('cells','HEK293 (293-HA-StrepIII-eGFP) cells, 5 × 10^5 per well, Dox-inducible eGFP',MaterialKind.BIOLOGICAL,state=molecule('cells',(role('cellular RNA populations'),)),primary=True)
    label=graph.input('four_su','4-thiouridine 0.05 or 0.1 mM in DMEM, 1 h; doxycycline 1 µg/ml added after 30 min',MaterialKind.MOLECULAR)
    polymerase=graph.input('cellular_rna_polymerase','cellular RNA polymerases',MaterialKind.CATALYST)
    labelled=graph.product('labelled_rna','RNA classes distinguished by pulse-label incorporation',MaterialKind.MOLECULAR,state=rna_pool())
    graph.react('pulse_label','Metabolically label newly synthesized RNA',StepKind.TRANSCRIPTION,
        ((cells,InputRole.TEMPLATE),(label,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(labelled,))
    trizol = graph.input('rna_isolation', 'TRIzol extraction reagent', MaterialKind.CONDITION)
    extracted = graph.product('extracted_rna', 'RNA isolated from the labelled HEK293 sample',
                              MaterialKind.MOLECULAR, state=labelled.state)
    isolation_waste = graph.product('rna_isolation_waste', 'Material outside the retained RNA fraction',
                                    MaterialKind.WASTE)
    graph.react('rna_isolation_step', 'Isolate total RNA with TRIzol', StepKind.EXTRACTION,
                ((labelled, InputRole.TEMPLATE), (trizol, InputRole.CONDITION)),
                (extracted, isolation_waste))
    graph.discard(isolation_waste, 'Outside the isolated RNA fraction.')
    dnase = graph.input('total_rna_dnase', 'DNase I', MaterialKind.CATALYST)
    treated = graph.product('dnase_treated_rna', 'RNA and DNA digestion products',
                            MaterialKind.MOLECULAR, state=extracted.state)
    graph.react('digest_residual_dna', 'Digest residual DNA in the RNA preparation',
                StepKind.DIGESTION, ((extracted, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)),
                (treated,))
    solvent = graph.input('phenol_chloroform', 'Phenol–chloroform', MaterialKind.CONDITION)
    aqueous = graph.product('post_dnase_aqueous', 'RNA-containing aqueous fraction',
                            MaterialKind.MOLECULAR, state=treated.state)
    excluded = graph.product('post_dnase_extraction_waste', 'Separated extraction fractions',
                             MaterialKind.WASTE)
    graph.react('extract_after_dnase', 'Recover the RNA-containing aqueous fraction',
                StepKind.EXTRACTION, ((treated, InputRole.TEMPLATE), (solvent, InputRole.CONDITION)),
                (aqueous, excluded))
    graph.discard(excluded, 'Separated during phenol–chloroform extraction.')
    acetate = graph.input('rna_acetate', 'Sodium acetate precipitation condition', MaterialKind.CONDITION)
    ready = graph.product('rna_for_conversion', 'Recovered DNase-treated RNA for conversion',
                          MaterialKind.MOLECULAR, state=aqueous.state)
    supernatant = graph.product('rna_precipitation_supernatant', 'Separated precipitation supernatant',
                                MaterialKind.WASTE)
    graph.react('precipitate_rna', 'Precipitate and recover total RNA',
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (acetate, InputRole.CONDITION)),
                (ready, supernatant), changes_molecule=False)
    graph.discard(supernatant, 'Separated when the precipitated RNA is recovered.')
    chemistry=graph.input('recoding_chemistry','OsO4 in ammonium chloride buffer, 3 h room temperature (Supporting Fig. 1: 450 µM OsO4, 180 mM NH4Cl for synthetic RNAs); pH and cellular-RNA concentration unassigned',MaterialKind.CONDITION,source=RECODING_SOURCE)
    recoded=graph.product('recoded_rna','RNA with representative native cytidine conversion',MaterialKind.MOLECULAR,state=rna_pool(True))
    graph.react('recode','Convert 4sU to native cytidine with OsO4/NH4Cl',StepKind.CHEMICAL_CONVERSION,
        ((ready,InputRole.TEMPLATE),(chemistry,InputRole.CONDITION)),(recoded,))
    purification_source = SI + ' p. 15, Amplicon sequencing of metabolically labeled transcripts'
    selection = graph.input('post_conversion_selection', 'Post-conversion purification; method unassigned',
                            MaterialKind.SELECTION, source=purification_source)
    purified = graph.product('purified_converted_rna', 'Purified, converted RNA for reverse transcription',
                             MaterialKind.MOLECULAR, state=recoded.state)
    separated = graph.product('post_conversion_separated', 'Material excluded by post-conversion purification',
                              MaterialKind.WASTE)
    graph.react('purify_converted_rna', 'Purify converted RNA before making cDNA', StepKind.CLEANUP,
                ((recoded, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (purified, separated), changes_molecule=False, source=purification_source)
    graph.discard(separated, 'The supplement specifies purification and leaves the rejected material unassigned.')
    graph.declare_reviewed_scope((selection.id, 'purify_converted_rna', purified.id), purification_source)
    hexamers=graph.input('random_hexamers','random hexamer primers',MaterialKind.OLIGO)
    goscript=graph.input('goscript','GoScript Reverse Transcriptase (Promega)',MaterialKind.CATALYST)
    cdna_state=Construct((role('random-hexamer-primed cDNA; converted sites read as G opposite C'),),name='TUC-seq cDNA (role level)')
    cdna=graph.product('cdna','random-primed first-strand cDNA',MaterialKind.MOLECULAR,state=cdna_state)
    graph.react('reverse_transcribe','Reverse-transcribe with random hexamers',StepKind.REVERSE_TRANSCRIPTION,
        ((purified,InputRole.TEMPLATE),(hexamers,InputRole.STRUCTURAL),(goscript,InputRole.CATALYST)),(cdna,))
    fwd=graph.input('amplicon_forward','forward gene-specific primers (_fw) with sample barcode overhangs for CcnA2, CcnB1, CcnD1, CcnE1, p21/Cdkn1A, eGFP and PCNA (cores in Supporting Table 4; overhangs not printed)',MaterialKind.OLIGO,
        state=_primer_set('fw'),source=SI+' Supporting Table 4 (Amplicon Sequencing)')
    rev=graph.input('amplicon_reverse','reverse gene-specific primers (_rv) with sample barcode overhangs (cores in Supporting Table 4; overhangs not printed)',MaterialKind.OLIGO,
        state=_primer_set('rv'),source=SI+' Supporting Table 4 (Amplicon Sequencing)')
    pcr_pol=graph.input('pcr_polymerase','"standard PCR conditions" (polymerase and cycles not stated)',MaterialKind.CATALYST)
    _, egfp_forward, egfp_reverse = next(row for row in AMPLICON_PRIMERS if row[0] == 'eGFP')
    forward_barcode = feature('tuc.forward_barcode', 'sample_index', 'unknown')
    reverse_barcode = feature('tuc.reverse_barcode', 'sample_index', 'unknown')
    amp_state = Scene.duplex((
        Segment('Forward sample barcode window', 'XXXXXXXX', placeholder=True, inferred=True,
                feature=forward_barcode),
        Segment('eGFP forward primer core', egfp_forward),
        Segment('eGFP amplicon interior', 'XXXXXXXX', placeholder=True, inferred=True),
        Segment('copied eGFP reverse primer core', revcomp(egfp_reverse), inferred=True),
        Segment('Copied reverse sample barcode window', 'XXXXXXXX', placeholder=True, inferred=True,
                feature=reverse_barcode),
    ), label='INFERRED — representative eGFP duplex with symbolic interior and barcode widths')
    amplicons=graph.product('amplicons','barcoded gene-specific amplicons',MaterialKind.MOLECULAR,state=amp_state)
    graph.react('amplicon_pcr','INFERRED — eGFP product ends from the published cores of the barcoded PCR primers',StepKind.PCR,
        ((cdna,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),(rev,InputRole.STRUCTURAL),(pcr_pol,InputRole.CATALYST)),(amplicons,),
        geometry=PCRGeometry.unavailable(cdna.state,reason='Supporting Table 4 prints only the gene-specific primer cores; barcode overhangs, target sequences and amplicon lengths are not printed, so primer landing cannot be drawn.'))
    gel=graph.input('agarose_gel','2% agarose gel separation',MaterialKind.SELECTION)
    band=graph.product('selected_amplicon_band','Selected amplicon gel band',
                       MaterialKind.MOLECULAR,state=amp_state)
    gel_waste=graph.product('gel_excluded','Gel material outside the selected amplicon bands',MaterialKind.WASTE)
    graph.react('select_gel_band','Select amplicons on the agarose gel',StepKind.SELECTION,
                ((amplicons,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(band,gel_waste),
                changes_molecule=False)
    graph.discard(gel_waste,'Left outside the selected bands.')
    elution=graph.input('gel_recovery','Gel purification workup; formulation unassigned',MaterialKind.CONDITION)
    purified=graph.product('purified_amplicons','Recovered amplicons',MaterialKind.MOLECULAR,state=amp_state)
    residue=graph.product('gel_residue','Material excluded during gel recovery',MaterialKind.WASTE)
    graph.react('recover_amplicons','Purify the amplicons from the gel',StepKind.EXTRACTION,
                ((band,InputRole.TEMPLATE),(elution,InputRole.CONDITION)),(purified,residue),
                changes_molecule=False)
    graph.discard(residue,'Outside the recovered amplicons.')
    peers=graph.input('other_purified_amplicons','Other separately purified amplicon stocks',MaterialKind.MOLECULAR)
    pool_state=deepcopy(purified.state)
    pool_state.strand("other amplicons", (role("Separate gel-purified transcript amplicons"),),
                      label="Other sample and target classes in the equimolar pool")
    pool=graph.product('amplicon_pool','Equimolar amplicon pool',MaterialKind.MOLECULAR,state=pool_state)
    graph.react('pool_amplicons','Combine the recovered amplicons at equimolar amounts',StepKind.POOL,
                ((purified,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pool,),changes_molecule=False)
    service=graph.input('gatc_context','GATC Biotech sequencing service',MaterialKind.CONDITION)
    submitted=graph.product('submitted_pool','Pooled amplicons entering service preparation',
                            MaterialKind.MOLECULAR,state=pool.state)
    graph.react('submit_pool','Hand off the amplicon pool for outsourced library preparation',
                StepKind.GENERIC,((pool,InputRole.TEMPLATE),(service,InputRole.CONDITION)),
                (submitted,),changes_molecule=False)
    library_state=deepcopy(submitted.state)
    library_state.strand("service end context",
                         (role("Unknown service adapter and index arrangement", inferred=True),),
                         label="Unplaced library context; original amplicon intervals shown")
    library=graph.product('library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=library_state,inferred=True)
    graph.react('library_preparation','INFERRED — GATC Biotech library preparation from the amplicon pool (service; adapters unassigned)',StepKind.MAGIC,
        ((submitted,InputRole.TEMPLATE),),(library,),
        source='Published TUC-seq Supporting Information, Amplicon sequencing of metabolically labeled transcripts from HEK293 cells',
        reason='The submitted input is an equimolar pool of gel-purified amplicons. The study '
               'names GATC Biotech as the library preparation and HiSeq service. It describes '
               'computational demultiplexing by the amplicon barcodes separately. The '
               'provider’s physical adapter, end-processing and acquisition recipe remain unresolved. '
               'Both sample barcode windows are already present on the submitted amplicons, and the '
               'reported analysis uses the forward and reverse barcodes for demultiplexing. The '
               'Supporting Information names no service protocol or adapter document.')
    acquisition_source = "Published TUC-seq Supporting Information, HEK293 amplicon sequencing"
    hiseq = graph.input('hiseq_context', 'Illumina HiSeq acquisition at GATC Biotech',
                        MaterialKind.CONDITION, source=acquisition_source)
    acquired = graph.product('submitted_hiseq_library', 'Prepared amplicon library presented for HiSeq',
                             MaterialKind.LIBRARY, state=library.state)
    graph.react('submit_hiseq_library', 'Present the prepared library for HiSeq acquisition',
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                (acquired,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((hiseq.id, 'submit_hiseq_library', acquired.id), acquisition_source)
    graph.sequence(acquired, SequencingPlan(library=FINAL_LIBRARY, limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(('cells','four_su','cellular_rna_polymerase','pulse_label','rna_isolation','rna_isolation_step',
        'total_rna_dnase','digest_residual_dna','phenol_chloroform','extract_after_dnase','rna_acetate','precipitate_rna',
        'recoding_chemistry','recode','random_hexamers','goscript','reverse_transcribe','amplicon_forward','amplicon_reverse','pcr_polymerase',
        'amplicon_pcr','agarose_gel','select_gel_band','gel_recovery','recover_amplicons','other_purified_amplicons','pool_amplicons','gatc_context','submit_pool','library_preparation','library'),graph.authority)
    return graph.require_publishable()
