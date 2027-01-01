/*
 * Taxonomic classification with DADA2
 */

include { CUTADAPT as CUTADAPT_TAXONOMY  } from '../../../modules/nf-core/cutadapt/main'

include { DADA2_TAXONOMY                               } from '../../../modules/local/amplicon/dada2_taxonomy_modified'
include { DADA2_ADDSPECIES                             } from '../../../modules/local/amplicon/dada2_addspecies_modified'

include { makeComplement                 } from '../../../subworkflows/local/amplicon/utils_amplicon'

workflow DADA2_TAXONOMY_WF {
    take:
    ch_assigntax
    ch_addspecies
    val_dada_ref_taxonomy
    ch_fasta
    taxlevels

    main:
    ch_versions_dada_taxonomy = Channel.empty()

    //cut taxonomy to expected amplicon
    if (params.cut_dada_ref_taxonomy) {
        ch_assigntax
            .map {
                db ->
                    def meta = [:]
                    meta.single_end = true
                    meta.id = "assignTaxonomy"
                    meta.fw_primer = params.FW_primer
                    meta.rv_primer_revcomp = makeComplement ( "${params.RV_primer}".reverse() )
                    [ meta, db ] }
            .set { ch_assigntax }
        CUTADAPT_TAXONOMY ( ch_assigntax ).reads
            .map { meta, db -> db }
            .set { ch_assigntax }
        ch_versions_dada_taxonomy = ch_versions_dada_taxonomy.mix( CUTADAPT_TAXONOMY.out.versions )
    }

    //DADA2 assignTaxonomy
    DADA2_TAXONOMY (
        ch_fasta,
        ch_assigntax,
        "ASV_tax.${val_dada_ref_taxonomy}.tsv.gz",
        taxlevels )

    ch_versions_dada_taxonomy = ch_versions_dada_taxonomy.mix(DADA2_TAXONOMY.out.versions)

    //DADA2 addSpecies
    if (!params.skip_dada_addspecies) {
        DADA2_ADDSPECIES ( DADA2_TAXONOMY.out.rds, ch_addspecies, "ASV_tax_species.${val_dada_ref_taxonomy}.tsv.gz", taxlevels )
        ch_dada2_tax = DADA2_ADDSPECIES.out.tsv
    //no DADA2 addSpecies, use results from assignTaxonomy:
    } else {
        ch_dada2_tax = DADA2_TAXONOMY.out.tsv
    }

    emit:
    cut_tax  = params.cut_dada_ref_taxonomy ? CUTADAPT_TAXONOMY.out.log : [[],[]]
    tax      = ch_dada2_tax
    versions = ch_versions_dada_taxonomy
}
