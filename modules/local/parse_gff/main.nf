// the Ensembl GFF3 -> {gene symbol: gene ID}, for the joint call's annotation. Run only when params.gene_map is missing
process PARSE_GFF {
    input:
    path gff3
    val gene_map  // where it is published: read by publishDir (conf/base.config)

    output:
    path 'gene_symbol_to_id_map.json'

    script:
    """
    parse_gff_into_json.py --gff3 ${gff3} --output gene_symbol_to_id_map.json
    """

    stub:
    """
    echo '{}' > gene_symbol_to_id_map.json
    """
}
