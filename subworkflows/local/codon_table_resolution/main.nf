//
// Resolve each genome's codon (translation) table: per-row known_ttable override ->
// gTranslate fallback for whatever's left unresolved.
//

include { GTRANSLATE_DETECTTABLE    } from '../../../modules/local/gtranslate/detecttable/main'

workflow CODON_TABLE_RESOLUTION {

    take:
    ch_samplesheet          //    channel: [ meta, fasta ] -- meta carries .id, .taxid, .known_ttable
    gtranslate_model_path   //    path: pre-staged gTranslate classifier model dir. Required --
                            //          this subworkflow expects pre-trained models to already exist;
                            //          downloading them is a separate, standalone workflow's job.
    gtranslate_chunk_size   //    int: max genomes per GTRANSLATE_DETECTTABLE call

    main:

    // known_ttable override -> gTranslate fallback for everything else
    ch_branched = ch_samplesheet
        .map { meta, fasta ->
            def resolved = meta.known_ttable ? meta.known_ttable as Integer : null
            [ meta + [ttable: resolved], fasta ]
        }
        .branch { meta, fasta ->
            override_hit:  meta.ttable != null
            override_miss: true
        }

    ch_model_dir = channel.value(file(gtranslate_model_path))

    ch_gtranslate_in = ch_branched.override_miss
        // Collect all [meta, fasta] tuples before chunking
        // This will hurt parallelization as gTranslate will only run once all the genomes have reach this step
        .toList()
        .flatMap { entries ->
            entries
                // Ensure deterministic ordering regardless of channel arrival order.
                .sort { a, b -> a[0].id <=> b[0].id }
                .collect { meta, fasta -> fasta }
                // Split the sorted entries into fixed-size chunks.
                .collate(gtranslate_chunk_size)
                // Add a stable index to each chunk.
                .withIndex()
                .collect { chunk, idx ->
                    [ [id: "gtranslate_chunk${idx}"], chunk ]
                }
        }
    GTRANSLATE_DETECTTABLE(ch_gtranslate_in, ch_model_dir)

    // Genomes gTranslate predicted a table for
    ch_detected = GTRANSLATE_DETECTTABLE.out.translation_table_summary
        .flatMap { meta, tsv -> tsv.splitCsv(header: true, sep: '\t') }
        .map { row -> [row.user_genome, [ttable: row.best_tln_table as Integer, gtranslate_failed: null]] }

    // Genomes gTranslate skipped, with gTranslate's reason (free text, often Prodigal's error).
    ch_gtranslate_failed = GTRANSLATE_DETECTTABLE.out.failed_genomes
        .flatMap { _meta, tsv ->
            tsv.readLines()
                .findAll { line -> line.trim() }
                .collect { line ->
                    def (genome_id, reason) = line.split('\t', 2) as List
                    [genome_id, [ttable: null, gtranslate_failed: reason ? reason.replace('\t', ' ') : 'no reason given']]
                }
        }

    // Each genome sent to gTranslate must be in exactly one of its two output files:
    // translation_table_summary.tsv or failed_genomes.tsv. A genome in neither file, or in
    // both, stops the run.
    ch_resolved_miss = ch_branched.override_miss
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_detected.mix(ch_gtranslate_failed), failOnMismatch: true, failOnDuplicate: true)
        .map { id, meta, fasta, result -> [meta + result, fasta] }

    ch_override_hit = ch_branched.override_hit
        .map { meta, fasta -> [meta + [gtranslate_failed: null], fasta] }

    ch_genomes_with_table = ch_override_hit.mix(ch_resolved_miss)

    emit:
    genomes_with_table = ch_genomes_with_table   // channel: [ meta (+ttable, +gtranslate_failed), fasta ]
                                                 //   gtranslate_failed: gTranslate's reason for skipping
                                                 //   the genome (ttable is then null), else null
}
