rule minimap2:
    input:
        assembly = "results/{run_id}/funannotate/assembly_cleaned.fasta",
        reads = config["seq_dir"]+"/{seq_id}.fastq.gz",
    output:
        bam = "results/{run_id}/quality_filter/alignment.bam"
    conda:
        "../envs/minimap2.yaml"
    threads: config["threads"]
    shell: """
        minimap2 -ax map-ont {input.assembly} {input.reads} | samtools sort -o {output.bam}
        samtools index {output.bam}
        """


rule samtools_coverage:
    input:
        bam = "results/{run_id}/quality_filter/alignment.bam"
    output:
        coverage_stats = "reports/{run_id}/coverage_stats.tsv"
    conda:
        "../envs/samtools.yaml"
    threads: config["threads"]
    shell: """
        samtools coverage -o {output.coverage_stats} {input.bam}
        """

rule seqkit_stats:
    input:
        reads = config["seq_dir"]+"/{seq_id}.fastq.gz",
    output:
        stats = "reports/{run_id}/seqkit_stats.tsv"
    conda:
        "../envs/seqkit.yaml"
    threads: config["threads"]
    shell: """
        seqkit stats {input.reads} > {output.stats}
        """
