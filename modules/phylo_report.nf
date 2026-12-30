process PHYLO_REPORT {
    tag "${report_name}"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(report_name), path(fasta), path(treefile)
    path kraken_files
    path ref_kraken_files
    path mlst_files
    path qualimap_dirs
    path checkm2_files

    output:
    path "${report_name}.html"

    script:
    // Nom de la référence : même règle que dans main.nf et kSNP4 — on retire
    // la seule extension finale, pas tout ce qui suit le premier point.
    def reference_name = params.reference_fasta
        ? file(params.reference_fasta).getName().replaceFirst(/\.(fasta|fa|fna)$/, '')
        : ''
    """
    python3 ${projectDir}/bin/phylo_report.py \\
        --fasta        ${fasta} \\
        --tree         ${treefile} \\
        --output       ${report_name}.html \\
        --title        "Comparaison génomique des souches bactériennes" \\
        --kraken_dir   ./ \\
        --mlst_dir     ./ \\
        --qualimap_dir ./ \\
        --checkm2_dir  ./ \\
        --reference_name "${reference_name}" \\
        --pipeline_version "${workflow.manifest.version}" \\
        --logo         ${projectDir}/assets/logo-hpsj.webp \\
        --min_compared_fraction ${params.min_compared_fraction} \\
        --version_chopper  ${params.versions.chopper} \\
        --version_flye     ${params.versions.flye} \\
        --version_medaka   ${params.versions.medaka} \\
        --version_ksnp4    ${params.versions.ksnp4} \\
        --version_iqtree   ${params.versions.iqtree} \\
        --version_kraken2  ${params.versions.kraken2} \\
        --version_bracken  ${params.versions.bracken} \\
        --version_mlst     ${params.versions.mlst} \\
        --version_checkm2  ${params.versions.checkm2} \\
        --version_quast    ${params.versions.quast} \\
        --version_qualimap ${params.versions.qualimap}
    """
}
