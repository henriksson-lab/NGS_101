"""Source-owned original TUC-seq model (Riml et al. 2017, Angewandte SI)."""
from copy import deepcopy
from illumina import P5, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ2
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DetailView, SourceClaim, SourceDiscrepancy, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

TITLE='TUC-seq — original thiouridine-to-cytidine conversion'
NOTES='01_tuc_seq.html'
SOURCE=('<a href="https://doi.org/10.1002/anie.201707465">Riml et al., Angewandte Chemie '
        'International Edition (2017)</a>, its Experimental Section, and its Supporting '
        'Information (anie201707465-sup-0001). '
        '<a href="https://patents.google.com/patent/US20200048700A1/en">Patent application '
        'US20200048700A1</a>, Example 1, independently describes the matched HEK293 experiment.')
SI='Riml et al. 2017 Supporting Information (anie201707465-sup-0001)'
PATENT = 'US20200048700A1, Example 1 ¶0126–0130'
ARTICLE = ('Riml et al. 2017, Angew. Chem. Int. Ed. 56:13479–13483, Experimental Section, '
           '"Procedure for total RNA from E. coli or HEK293 cells"')
RECODING_SOURCE = ARTICLE + '; ' + SI + ' pp. 14–15 and Fig. 1; corroborated by ' + PATENT
PLATFORM_SOURCE = (SI + ' p. 15: library preparation and Illumina HiSeq sequencing by GATC '
                   'Biotech; TruSeq-type ligation adapter from lib/illumina.py (inferred, kit unnamed)')
TARGET_SOURCE = SI + " Supporting Tables 1, 2 and 4; RefSeq NM_001237.5 nt 1072–1529"
PCR_SOURCE = SI + ' p. 15 and Supporting Table 4; ' + PATENT + ', Table 1'
PCR_PRIMER_EXCEPTIONS = {
    'amplicon_pcr': 'The 2017 Supporting Information p. 15 and Table 4 describe dual-tailed '
                    'amplicon PCR and give the 14 gene-specific primer cores. US20200048700A1 '
                    '¶0129 explicitly identifies the same orders in its Table 1 as sequences '
                    'without barcodes. The 2017 5′ tail lengths and sequences remain open.',
}
TARGET_LENGTH = 458
TARGET_POSITION = 93
ANALYSIS_END_DISTANCE = 146    # Original International Edition SI, pp. 15–16
ANALYSIS_MIN_BASE_QUALITY = 30
REFERENCE_WINDOW = "CTT"
CONVERTED_WINDOW = REFERENCE_WINDOW[0] + 'C' + REFERENCE_WINDOW[2]
FORWARD_REFERENCE_EDGE = "GTACATTACAGA"  # NM_001237.5 amplicon positions 21–32
REVERSE_REFERENCE_EDGE = "AATTCAAAGTAT"  # NM_001237.5 amplicon positions 427–438
CAVEAT=('The main article’s Experimental Section gives the total-RNA conversion and the '
        'Vivaspin 500 (3 kDa) cleanup with four water washes. It refers to the Supporting '
        'Information for all other methods, so it adds no amplicon, barcode or provider-library '
        'detail. The later application matches '
        'the HEK293 reporter, seven target-primer pairs, HiSeq service and analysis settings. '
        'INFERRED — the provider library is drawn with a standard TruSeq-type ligation adapter. '
        'The SI reports that GATC prepared the library from the amplicon pool for HiSeq and that '
        'reads were split by both amplicon barcodes, so both amplicon ends were kept intact, which '
        'fits adapter ligation rather than tagmentation. GATC does not name its kit or report its '
        'index, so the i7 index bases remain a placeholder. The six-base '
        'barcodes and paired 150-base reads recommended in the later TUC-seq chapter belong '
        'to that chapter’s preparation. The 2017 barcode sequences and service preparation '
        'remain open. The worked endogenous CCNA2 window combines the reference bases in '
        'Supporting Tables 1 and 2 and RefSeq with the reported conversion at position 93.')
AMPLICON_PRIMERS=(
    ('CcnA2', 'CCAGAAGTAGCAGAGTTTGT', 'TTGAGGAGAGAAACACCATG'),
    ('CcnB1', 'ACATCGAAGCATGCTAAGAT', 'CTATGCAGCAGATTCTCCAT'),
    ('CcnD1', 'GAGGGCAGTTTTCTAATGGA', 'ATCAAGGGGAGATTGCATTT'),
    ('CcnE1', 'CTGATGAAGATGCACACAAC', 'CTTTTGTTGTTGTGGGAGTC'),
    ('p21/Cdkn1A', 'CTTGAGTGGGGTTATCTCTG', 'ATATTCAGCATTGTGGGAGG'),
    ('eGFP', 'CCATCTTCTTCAAGGACGAC', 'TACTTGTACAGCTCGTCCAT'),
    ('PCNA', 'ACCAAACCAGGAGAAAGTTT', 'TCCTTCTTCATCCTCGATCT'),
)
_, TARGET_FORWARD, TARGET_REVERSE = AMPLICON_PRIMERS[0]
PROVIDER_INDEX = feature("tuc.provider_i7", "sample_index", "unknown",
                         note="GATC service index position of the inferred TruSeq-type adapter; bases not reported.")
FORWARD_BARCODE = feature("tuc.forward_barcode", "sample_index", "unknown")
REVERSE_BARCODE = feature("tuc.reverse_barcode", "sample_index", "unknown")
TARGET_REGIONS = (
    Segment("CCNA2 forward primer core", TARGET_FORWARD),
    Segment("CCNA2 reference positions 21–32", FORWARD_REFERENCE_EDGE, inferred=True),
    role("CCNA2 positions 33–91",
         length_bp=TARGET_POSITION - 2 - len(TARGET_FORWARD) - len(FORWARD_REFERENCE_EDGE)),
    Segment("CCNA2 DNA window at positions 92–94", CONVERTED_WINDOW, "r1", inferred=True),
    role("CCNA2 positions 95–426",
         length_bp=TARGET_LENGTH - len(TARGET_REVERSE) - len(REVERSE_REFERENCE_EDGE)
         - (TARGET_POSITION + 1)),
    Segment("CCNA2 reference positions 427–438", REVERSE_REFERENCE_EDGE, inferred=True),
    Segment("Copied CCNA2 reverse primer core", revcomp(TARGET_REVERSE), inferred=True),
)
AMPLICON = (
    role("Forward sample barcode", molecular_feature=FORWARD_BARCODE),
    *TARGET_REGIONS,
    role("Copied reverse sample barcode", molecular_feature=REVERSE_BARCODE),
)
FINAL_LIBRARY = Construct((
    Segment("Illumina P5 flow-cell end (inferred)", P5, "adapter", inferred=True),
    Segment("TruSeq Read 1 site (inferred)", TRUSEQ_P5_FULL[len(P5):], "adapter", inferred=True),
    *AMPLICON,
    Segment("TruSeq Read 2 site (inferred)", revcomp(TRUSEQ_READ2), "adapter", inferred=True),
    role("GATC i7 index; bases not reported", molecular_feature=PROVIDER_INDEX),
    Segment("Illumina P7 flow-cell end (inferred)", P7_RC, "adapter", inferred=True),
), name="CCNA2 amplicon in the original TUC-seq provider library")
FINAL_CAPTION = (
    "INFERRED — one representative orientation of the CCNA2 amplicon in the GATC HiSeq "
    "library, drawn with a standard TruSeq-type ligation adapter (GATC kit not named). "
    "The GATC i7 index and the 5′ sample-barcode bases were not reported."
)
SEQUENCING_UNAVAILABLE = (
    "The GATC kit, run lengths, read assignments, i7 index and barcode sequences "
    "were not reported; the TruSeq-type adapter is inferred."
)
SEQUENCING_CONTENT = (
    "CCNA2 target sequence and sample-specific forward and reverse barcodes used in demultiplexing"
)


def rna_pool(converted=False):
    sc=Scene()
    sc.strand('old',[role('RNA without a pulse-installed label')],label='RNA without a pulse-installed label')
    window = (
        (Segment("CCNA2 RNA window containing converted C93", "CCU", "r1", inferred=True),)
        if converted else (
            Segment("CCNA2 RNA C92", REFERENCE_WINDOW[0]),
            Segment("Pulse-labelled 4sU at CCNA2 position 93", "4sU", placeholder=True, length_bp=1),
            Segment("CCNA2 RNA U94", "U"),
        )
    )
    sc.strand('new', (role('Upstream RNA sequence'), *window, role('Downstream RNA sequence')),
              label="Inferred CCNA2 RNA with converted C at position 93" if converted else
              "Inferred CCNA2 RNA with pulse-incorporated 4sU at position 93")
    if converted:
        sc.strand('possible_unconverted',[role('possible pulse-labelled RNA with unconverted 4sU',inferred=True)],label='INFERRED — possible unconverted labelled RNA')
    return sc

def selected_primer(label, sequence, barcode):
    return Construct([role(label + " 5′ barcode", molecular_feature=barcode),
                      Segment(label + " core", sequence)], name=label)


def first_strand_cdna():
    state = Scene()
    state.strand("CCNA2 cDNA", [
        role("Random-primed interval outside the represented target"),
        *complement_segments(TARGET_REGIONS),
    ], label="Representative CCNA2 first-strand DNA")
    return state


def regional_duplex(parts, label):
    unspecified = tuple(part.name + "'" for part in parts if part.is_role_token())
    return Scene.duplex(parts, on="CCNA2 forward primer core", label=label, unpaired=unspecified)


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SI)
    cells=graph.input('cells',"HEK293 cells, selected endogenous CCNA2 transcript",MaterialKind.BIOLOGICAL,state=molecule('cells',(role('cellular RNA populations'),)),primary=True)
    label=graph.input('four_su',"4-thiouridine pulse in the selected original experiment",MaterialKind.MOLECULAR)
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
    chemistry=graph.input('recoding_chemistry',
        '10 µg RNA with 0.45 mM OsO4 and 180 mM NH4Cl (pH 8.88) in 44 µL, 3 h at room temperature',
        MaterialKind.CONDITION,source=RECODING_SOURCE)
    recoded=graph.product('recoded_rna','RNA with representative native cytidine conversion',MaterialKind.MOLECULAR,state=rna_pool(True))
    graph.react('recode','Convert 4sU to native cytidine with OsO4/NH4Cl',StepKind.CHEMICAL_CONVERSION,
        ((ready,InputRole.TEMPLATE),(chemistry,InputRole.CONDITION)),(recoded,),
        source=RECODING_SOURCE)
    selection = graph.input('post_conversion_selection',
        'Vivaspin 500 centrifugal concentrator (MWCO 3000, PES), four 500 µL water washes',
        MaterialKind.SELECTION, source=ARTICLE)
    purified = graph.product('purified_converted_rna', 'Converted RNA retained for reverse transcription',
                             MaterialKind.MOLECULAR, state=recoded.state)
    separated = graph.product('post_conversion_separated', 'Filtrate and washes from converted RNA cleanup',
                              MaterialKind.WASTE)
    graph.react('purify_converted_rna', 'Wash and retain the converted RNA before making cDNA',
                StepKind.CLEANUP,
                ((recoded, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (purified, separated), changes_molecule=False, source=ARTICLE,
                reason='The Experimental Section retains the RNA on the 3 kDa membrane, washes it four '
                       'times with water and uses the concentrate directly or after lyophilization. '
                       'Which of the two the HEK293 amplicon samples received is not stated.')
    graph.discard(separated, 'The Experimental Section washes OsO4 and NH4Cl through the 3 kDa membrane.')
    graph.declare_reviewed_scope((selection.id, 'purify_converted_rna', purified.id), RECODING_SOURCE)
    hexamers=graph.input('random_hexamers','random hexamer primers',MaterialKind.OLIGO)
    goscript=graph.input('goscript','GoScript Reverse Transcriptase (Promega)',MaterialKind.CATALYST)
    cdna_state = first_strand_cdna()
    cdna = graph.product("cdna", "Random-primed first-strand cDNA", MaterialKind.MOLECULAR,
                         state=cdna_state, inferred=True, source=TARGET_SOURCE)
    graph.react("reverse_transcribe", "Reverse transcription copies C93 as G",
                StepKind.REVERSE_TRANSCRIPTION,
                ((purified, InputRole.TEMPLATE), (hexamers, InputRole.STRUCTURAL),
                 (goscript, InputRole.CATALYST)), (cdna,),
                source=SI + " p. 15, amplicon sequencing; " + TARGET_SOURCE)
    fwd = graph.input("amplicon_forward", "CCNA2 forward primer with a sample barcode",
                      MaterialKind.OLIGO,
                      state=selected_primer("CCNA2 forward primer", TARGET_FORWARD, FORWARD_BARCODE),
                      source=PCR_SOURCE)
    rev = graph.input("amplicon_reverse", "CCNA2 reverse primer with a sample barcode",
                      MaterialKind.OLIGO,
                      state=selected_primer("CCNA2 reverse primer", TARGET_REVERSE, REVERSE_BARCODE),
                      source=PCR_SOURCE)
    pcr_pol = graph.input("pcr_polymerase", "Standard PCR conditions, exact enzyme and cycles open",
                          MaterialKind.CATALYST)
    amp_state = regional_duplex(AMPLICON, "Inferred CCNA2 amplicon duplex")
    amplicons = graph.product("amplicons", "Barcoded CCNA2 amplicon class", MaterialKind.MOLECULAR,
                              state=amp_state, inferred=True, source=TARGET_SOURCE)
    forward_geometry = StrandPCRGeometry(
        cdna.state, (PCRStrandContact("CCNA2 cDNA", fwd.id, fwd.state, len(TARGET_FORWARD)),),
        "The original forward core matches the reference-qualified first strand. The reverse "
        "core acts on a complementary daughter. Both ordered 5′ barcodes remain open.",
    )
    daughter = forward_geometry.bindings()[0].product("Reference-qualified forward PCR daughter")
    reverse_contact = PrimerExtension(
        daughter, rev.state, len(TARGET_REVERSE),
        "The reverse core matches the reference-qualified forward daughter.",
    )
    graph.react("amplicon_pcr", "Target PCR places two sample barcodes around the CCNA2 insert",
                StepKind.PCR,
                ((cdna, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
                 (rev, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST)), (amplicons,),
                source=PCR_SOURCE, geometry=forward_geometry)
    graph.annotate(DetailView(
        "amplicon_pcr", "CCNA2 reverse-primer contact on the forward daughter",
        "The reference-derived site pairs to the published core. The sample-specific "
        "5′ barcode remains unassigned.",
        state=reverse_contact,
    ))
    graph.annotate(SourceDiscrepancy(
        "amplicon_pcr", "Primer table cross-reference in the Supporting Information",
        (SourceClaim(SI + " p. 14, Amplicon sequencing (text lines 719–721)",
                     "primer sequences without barcodes \"are listed in Supporting Table S1\""),
         SourceClaim(SI + " Supporting Table 1 and Supporting Table 4 (text lines 27434–27490)",
                     "Table 1 reports T-to-C mutation frequencies; Table 4 \"Amplicon Sequencing\" "
                     "prints the 14 gene-specific primers")),
        "Use the gene-specific primer cores printed in Supporting Table 4.",
        "Table 1 contains no oligonucleotides; Table 4 is the only primer table and its CcnA2 "
        "pair matches RefSeq NM_001237.5 and US20200048700A1 Table 1.",
        "The cross-reference appears to name the wrong table. The barcode overhangs are in "
        "neither table.",
        slot=AnnotationSlot.SEQUENCING))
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
    library_state = regional_duplex(tuple(FINAL_LIBRARY), 'Inferred regional view of the GATC library')
    library=graph.product('library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=library_state,inferred=True)
    graph.react('library_preparation','INFERRED — GATC ligates TruSeq-type Illumina adapters to the pooled amplicons',StepKind.MAGIC,
        ((submitted,InputRole.TEMPLATE),),(library,),
        source=PLATFORM_SOURCE,
        reason='The study reports that GATC prepared the library from the gel-purified equimolar '
               'pool. The CCNA2 interval in the finished library is inferred from that handoff and '
               'from the reported use of both amplicon barcodes in read analysis. Splitting reads by '
               'both barcodes requires intact amplicon ends, which fits adapter ligation rather than '
               'tagmentation, so a standard TruSeq-type adapter is inferred. The provider’s kit, end '
               'processing, index bases and the amplicon orientation relative to P5 are not reported.')
    acquisition_source = "Published TUC-seq Supporting Information, HEK293 amplicon sequencing"
    hiseq = graph.input('hiseq_context', 'Illumina HiSeq acquisition at GATC Biotech',
                        MaterialKind.CONDITION, source=acquisition_source)
    acquired = graph.product('submitted_hiseq_library', 'Prepared amplicon library presented for HiSeq',
                             MaterialKind.LIBRARY, state=library.state)
    graph.react('submit_hiseq_library', 'Present the prepared library for HiSeq acquisition',
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                (acquired,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((hiseq.id, 'submit_hiseq_library', acquired.id), acquisition_source)
    graph.sequence(acquired, SequencingPlan(library=FINAL_LIBRARY, acquired_roles=("Sequencing output",),
                                            limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(('cells','four_su','cellular_rna_polymerase','pulse_label','rna_isolation','rna_isolation_step',
        'total_rna_dnase','digest_residual_dna','phenol_chloroform','extract_after_dnase','rna_acetate','precipitate_rna',
        'recoding_chemistry','recode','random_hexamers','goscript','reverse_transcribe','amplicon_forward','amplicon_reverse','pcr_polymerase',
        'amplicon_pcr','agarose_gel','select_gel_band','gel_recovery','recover_amplicons','other_purified_amplicons','pool_amplicons','gatc_context','submit_pool','library_preparation','library'),graph.authority)
    return graph.require_publishable()
