process SAMBAMBA_MERGE {
    tag "$meta.id"
    label 'process_medium'

    conda     "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/sambamba:0.8.1--hadffe2f_1' :
        'quay.io/biocontainers/sambamba:0.8.1--hadffe2f_1' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam
    tuple val("${task.process}"),
      val('sambamba'),
      eval("sambamba --version 2>&1 | head -n 1 | cut -d ' ' -f 2"),
      topic: versions,
      emit: versions_sambamba

    script:
    def merge_cpus = Math.max(1, task.cpus.intdiv(2))
    def sort_cpus = Math.max(1, task.cpus - merge_cpus)
    def merge = "sambamba merge --nthreads=$merge_cpus"
    def sort = "sambamba sort --nthreads=$sort_cpus --tmpdir . -o ${meta.id}.bam"
    def inputs = bam.join(' ')
    def commands = task.cpus == 1
        ? "$merge merged.tmp.bam $inputs\n$sort merged.tmp.bam\nrm merged.tmp.bam"
        : "$merge /dev/stdout $inputs | $sort /dev/stdin"
    """
    $commands
    """

    stub:
    """
    touch ${meta.id}.bam
    """
}
