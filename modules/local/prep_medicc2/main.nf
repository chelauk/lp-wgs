process PREP_MEDICC2 {
    tag "$patient"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "docker.io/chelauk/ace-qdnaseq:1.0.1"

    input:
    tuple val(patient), val(samples), val(ids), val(ploidy),  path(ace_out)
    path(bin_dir)
    val(bin)

    output:
    tuple val(patient), path("*tsv"), emit: for_medicc
    tuple val(patient), path("*txt"), emit: for_report
    tuple val("${task.process}"),
      val('prep-medicc'),
      eval('prep_medicc.R --version'),
      emit: versions_prep_medicc,
      topic: versions
    
    tuple val("${task.process}"),
      val('r-base'),
      eval("Rscript --vanilla -e 'cat(as.character(getRversion()))'"),
      emit: versions_r,
      topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    export R_LIBS_USER=NULL
    prep_medicc.R $patient "${ploidy.join(' ')}" $bin_dir $bin
    """
    stub:
    """
    echo "prep_medicc.R $patient $ploidy $bin_dir $bin"

    touch ${patient}.tsv
    touch ${patient}.txt
    """
}
